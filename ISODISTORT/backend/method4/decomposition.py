"""Method 4 decomposition: Cartesian least squares, atom matching and strain."""
from __future__ import annotations

import math
import warnings
from collections.abc import Sequence
from dataclasses import dataclass
from numbers import Integral

import numpy as np
from pymatgen.core import Lattice, Structure
from scipy.optimize import linear_sum_assignment

from backend.input_cif import site_composition_key
from backend.utils.config_loader import get_config
from .strain import decompose_homogeneous_strain
from .strain_modes import finite_metric_coordinates


@dataclass
class Method4Query:
    atom_matching_method: str = "nearest-site"
    robust_distance_threshold: float = 0.25
    provided_origin_shift: Sequence[float] | None = None
    primitive_cell_multiplicity: int = 1
    supercell_size: float = 1.0
    reference_parent_lattice: Sequence[Sequence[float]] | None = None
    parent_to_child_basis: Sequence[Sequence[float]] | None = None
    strain_mode_labels: Sequence[str] | None = None
    strain_mode_irrep_labels: Sequence[str] | None = None
    strain_mode_q_raw: Sequence[Sequence[float]] | None = None
    strain_mode_q_unit: Sequence[Sequence[float]] | None = None
    strain_mode_normfactors: Sequence[float] | None = None
    strain_rotations_fractional: Sequence[Sequence[Sequence[float]]] = ()


@dataclass
class Method4Result:
    amplitudes: dict[str, float]
    parent_cell_amplitudes: dict[str, float]
    raw_coefficients: dict[str, float]
    mode_normfactors: dict[str, float]
    rms_residual: float
    max_abs_residual: float
    assignments: list[int]
    strain_mode_amplitudes: dict[str, float]
    strain_modes: list[dict[str, object]]
    strain_raw_coordinate_sum_parent_basis: dict[str, float] | None
    strain_applied_engineering_q_parent_basis: dict[str, float]
    strain_tensor_parent_basis: list[list[float]]
    strain_multiplier_parent_basis: list[list[float]]
    metadata: dict[str, object]

    @property
    def strain_voigt_engineering(self) -> dict[str, float]:
        warnings.warn(
            "strain_voigt_engineering is deprecated; use strain_applied_engineering_q_parent_basis",
            DeprecationWarning, stacklevel=2,
        )
        return self.strain_applied_engineering_q_parent_basis

    @property
    def strain_tensor(self) -> list[list[float]]:
        warnings.warn("strain_tensor is deprecated; use strain_tensor_parent_basis", DeprecationWarning, stacklevel=2)
        return self.strain_tensor_parent_basis


class ModeDecomposer:
    """Single owner of Method 4 decomposition and its coordinate conventions."""

    def method_4_decompose(
        self, parent_structure: Structure, distorted_structure: Structure,
        mode_displacements: dict[str, np.ndarray], query: Method4Query,
    ) -> Method4Result:
        if len(parent_structure) != len(distorted_structure):
            raise ValueError("Mode decomposition currently requires parent and distorted structures to have the same atom count")

        p_metric = np.asarray(parent_structure.lattice.metric_tensor, dtype=float)
        d_metric = np.asarray(distorted_structure.lattice.metric_tensor, dtype=float)
        lat_res = float(np.linalg.norm(d_metric - p_metric) / max(float(np.linalg.norm(p_metric)), 1.0))
        lat_tol = float(get_config().lattice_tolerance)
        if (query.reference_parent_lattice is None) != (query.parent_to_child_basis is None):
            raise ValueError("reference_parent_lattice and parent_to_child_basis must be provided together")
        ref_parent = np.asarray(query.reference_parent_lattice if query.reference_parent_lattice is not None else parent_structure.lattice.matrix, dtype=float)
        p2c = np.asarray(query.parent_to_child_basis if query.parent_to_child_basis is not None else np.eye(3), dtype=float)
        exp_ref = p2c @ ref_parent
        exp_metric = exp_ref @ exp_ref.T
        ref_res = float(np.linalg.norm(p_metric - exp_metric) / max(float(np.linalg.norm(exp_metric)), 1.0))
        if ref_res > lat_tol:
            raise ValueError(f"Selected Method 4 basis is incompatible with the undistorted reference cell (relative metric residual {ref_res:.6g} > {lat_tol:.6g})")
        strain = decompose_homogeneous_strain(ref_parent, p2c, distorted_structure.lattice.matrix)

        assignments, tied_species = self._match_atoms(parent_structure, distorted_structure, query)
        lattice = np.asarray(parent_structure.lattice.matrix, dtype=float)
        fractional, image_ties = self._build_delta_vector(parent_structure, distorted_structure, assignments, query)
        delta = (fractional @ lattice).reshape(-1)

        labels = list(mode_displacements.keys())
        if not labels:
            raise ValueError("No mode displacements are available for decomposition")
        exp_shape = (len(parent_structure), 3)
        cols = []
        for lb in labels:
            frac = np.asarray(mode_displacements[lb], dtype=float)
            if frac.shape != exp_shape:
                raise ValueError(f"Mode {lb} has incompatible shape {frac.shape}, expected {exp_shape}")
            if not bool(np.all(np.isfinite(frac))):
                raise ValueError(f"Mode {lb} contains non-finite displacements")
            cols.append((frac @ lattice).reshape(-1))
        a_mat = np.column_stack(cols)

        coeffs, _, rank, svals = np.linalg.lstsq(a_mat, delta, rcond=None)
        if int(rank) < len(labels):
            raise ValueError(f"Method 4 mode basis is linearly dependent: rank {rank} for {len(labels)} modes; amplitudes are not unique")
        residual = delta - a_mat @ coeffs

        multiplicity = query.primitive_cell_multiplicity
        if isinstance(multiplicity, bool) or not isinstance(multiplicity, Integral) or multiplicity <= 0:
            raise ValueError("primitive_cell_multiplicity must be a positive integer")
        prim_mult = int(multiplicity)
        sc_size = float(query.supercell_size)
        if isinstance(query.supercell_size, (bool, np.bool_)) or not sc_size.is_integer() or sc_size <= 0:
            raise ValueError("supercell_size must be a positive integer index")

        prim_norms = np.linalg.norm(a_mat, axis=0) / math.sqrt(prim_mult)
        if bool(np.any(prim_norms <= 0)):
            raise ValueError("Method 4 mode basis contains a zero-norm vector")
        canon_scales = np.asarray([float(np.max(np.abs(np.asarray(mode_displacements[lb], dtype=float)))) for lb in labels])
        if bool(np.any(canon_scales <= 0)):
            raise ValueError("Method 4 mode basis contains a zero fractional column")
        int_nf = 1.0 / prim_norms
        nf_arr = canon_scales * int_nf
        amplitudes = {labels[i]: float(coeffs[i] / int_nf[i]) for i in range(len(labels))}
        cond = float(svals[0] / svals[-1]) if len(svals) and svals[-1] > 0 else float("inf")

        s_labels = list(query.strain_mode_labels or [])
        s_irreps = list(query.strain_mode_irrep_labels or [])
        s_raw = list(query.strain_mode_q_raw or [])
        s_unit = list(query.strain_mode_q_unit or [])
        s_nf = list(query.strain_mode_normfactors or [])
        s_amps: dict[str, float] = {}
        s_defs: list[dict[str, object]] = []
        s_raw_sum: dict[str, float] | None = None
        s_status = "unresolved_missing_canonical_basis"
        chart, metric_error, coordinate_error, rotation_error = {}, None, None, None
        lens = {len(s_labels), len(s_irreps), len(s_raw), len(s_unit), len(s_nf)}
        if lens != {0}:
            if len(lens) != 1 or not s_labels:
                raise ValueError("Method 4 canonical strain mode fields must be supplied together with equal nonzero lengths")
            if len(set(s_labels)) != len(s_labels):
                raise ValueError("Method 4 canonical strain labels must be unique")
            raw_m = np.column_stack([np.asarray(r, dtype=float) for r in s_raw])
            unit_m = np.column_stack([np.asarray(r, dtype=float) for r in s_unit])
            if raw_m.shape != (6, len(s_labels)) or unit_m.shape != raw_m.shape:
                raise ValueError("Method 4 canonical strain modes must contain six-component rows")
            if not np.all(np.isfinite(raw_m)) or not np.all(np.isfinite(unit_m)):
                raise ValueError("Method 4 canonical strain modes must be finite")
            for ci, nf in enumerate(s_nf):
                if not math.isfinite(float(nf)) or float(nf) <= 0:
                    raise ValueError("Method 4 strain normfactors must be positive")
                if not np.allclose(unit_m[:, ci], float(nf) * raw_m[:, ci], rtol=5.0e-5, atol=5.0e-5):
                    raise ValueError("Method 4 q_unit must equal normfactor*q_raw")
            s_coeffs, _, s_rank, _ = np.linalg.lstsq(unit_m, strain.applied_engineering_q_parent_basis, rcond=None)
            if int(s_rank) < len(s_labels):
                raise ValueError("Method 4 canonical strain basis is dependent")
            metric_coeffs, metric_error, rotation_error = finite_metric_coordinates(
                ref_parent @ ref_parent.T, strain.multiplier_parent_basis, unit_m, relative_tolerance=lat_tol,
                rotations=query.strain_rotations_fractional)
            chart = {lb: float(v) for lb, v in zip(s_labels, metric_coeffs, strict=True)}
            coordinate_error = float(np.linalg.norm(unit_m @ s_coeffs - strain.applied_engineering_q_parent_basis))
            # Do not label a projected approximation as an exact ISO coordinate.
            # The input lattice tolerance governs the metric test above, not this identity.
            roundoff = 64 * np.finfo(float).eps * (
                1 + np.linalg.norm(unit_m) * np.linalg.norm(s_coeffs))
            if coordinate_error <= roundoff:
                s_amps = {lb: float(s_coeffs[i]) for i, lb in enumerate(s_labels)}
                s_raw_sum = {lb: float(v) for lb, v in zip(strain.voigt_order, raw_m @ s_coeffs, strict=True)}
            s_defs = [
                {"label": lb, "irrep_label": s_irreps[i], "q_raw": [float(v) for v in raw_m[:, i]], "q_unit": [float(v) for v in unit_m[:, i]], "normfactor": float(s_nf[i])}
                for i, lb in enumerate(s_labels)
            ]
            s_status = "canonical_iso_rank_12" if s_amps else "finite_metric_only"

        return Method4Result(
            amplitudes=amplitudes,
            parent_cell_amplitudes={lb: float(v / math.sqrt(sc_size)) for lb, v in amplitudes.items()},
            raw_coefficients={labels[i]: float(coeffs[i]) for i in range(len(labels))},
            mode_normfactors={labels[i]: float(nf_arr[i]) for i in range(len(labels))},
            rms_residual=float(np.sqrt(np.mean(residual ** 2))),
            max_abs_residual=float(np.max(np.abs(residual))),
            assignments=assignments,
            strain_mode_amplitudes=s_amps,
            strain_modes=s_defs,
            strain_raw_coordinate_sum_parent_basis=s_raw_sum,
            strain_applied_engineering_q_parent_basis={lb: float(v) for lb, v in zip(strain.voigt_order, strain.applied_engineering_q_parent_basis, strict=True)},
            strain_tensor_parent_basis=[[float(v) for v in r] for r in strain.strain_tensor_parent_basis],
            strain_multiplier_parent_basis=[[float(v) for v in r] for r in strain.multiplier_parent_basis],
            metadata={
                "atom_matching_method": query.atom_matching_method,
                "nearest_image_tie_indices": image_ties,
                "assignment_tie_species": tied_species,
                "matching_metric": "unstrained child lattice, angstrom",
                "provided_origin_shift": list(query.provided_origin_shift) if query.provided_origin_shift is not None else None,
                "residual_unit": "angstrom",
                "lattice_metric_relative_residual": lat_res,
                "reference_lattice_metric_relative_residual": ref_res,
                "strain_reconstruction_relative_metric_residual": strain.relative_metric_residual,
                "strain_coordinate_frame": strain.coordinate_frame,
                "strain_voigt_order": list(strain.voigt_order),
                "strain_column_lattice_action": strain.column_lattice_action,
                "strain_row_lattice_action": strain.row_lattice_action,
                "strain_child_lattice_action": strain.child_lattice_action,
                "strain_metric_equation": strain.metric_equation,
                "strain_convention": "parent-lattice-basis engineering q order (E11,E22,E33,2E23,2E13,2E12); M=I+E; child row lattice B@M@P",
                "strain_mode_status": s_status,
                "strain_metric_chart_coefficients": chart,
                "strain_metric_chart_relative_residual": metric_error,
                "strain_iso_coordinate_residual": coordinate_error,
                "strain_rotation_relative_residual": rotation_error,
                "deprecated_result_aliases": {"strain_voigt_engineering": "strain_applied_engineering_q_parent_basis", "strain_tensor": "strain_tensor_parent_basis"},
                "mode_matrix_rank": int(rank),
                "mode_matrix_columns": len(labels),
                "mode_matrix_condition_number": cond,
                "raw_coefficient_convention": "coefficient of the installed internal child-fractional column",
                "canonical_mode_fractional_scale": {labels[i]: float(canon_scales[i]) for i in range(len(labels))},
                "canonical_raw_coefficients": {labels[i]: float(coeffs[i] * canon_scales[i]) for i in range(len(labels))},
                "canonical_mode_convention": "q_canonical = q_internal / max(abs(q_internal))",
                "mode_normfactor_convention": "inverse Cartesian RSS of q_canonical over one primitive child cell",
                "amplitude_unit": "angstrom",
                "amplitude_convention": "As primitive-supercell normalized",
                "parent_cell_amplitude_convention": "Ap = As / sqrt(s)",
                "primitive_cell_multiplicity": prim_mult,
                "supercell_size": sc_size,
            },
        )

    @staticmethod
    def _fractional_delta(a: np.ndarray, b: np.ndarray, lattice: Lattice, shift: np.ndarray) -> tuple[np.ndarray, bool]:
        # Use a bounded representative before the Cartesian conversion.
        # Large cell offsets otherwise spoil the equal-distance comparison.
        delta = (np.remainder(b, 1.) - shift) - np.remainder(a, 1.)
        dist, image = lattice.get_distance_and_image(np.zeros(3), delta)
        # Keep the documented rounding convention for diagnostic fits. A
        # tie does not identify a signed displacement. Compare Cartesian
        # lengths at the scale of the lattice multiplication's roundoff.
        tol = 16 * np.finfo(float).eps * max(float(dist), float(np.linalg.norm(lattice.matrix)))
        near = lattice.get_points_in_sphere([delta], np.zeros(3), float(dist) + tol)
        minima = [point for point, d, _, _ in near if abs(float(d) - dist) <= tol]
        if len(minima) > 1:
            raw = b - shift - a
            rounded = raw - np.round(raw)
            for point in minima:
                if np.linalg.norm((point - rounded) @ lattice.matrix) <= tol:
                    return np.asarray(point), True
        return delta + image, len(minima) > 1

    def _match_atoms(self, parent_structure: Structure, distorted_structure: Structure, query: Method4Query) -> tuple[list[int], list[str]]:
        if query.atom_matching_method not in {"nearest-site", "robust"}:
            raise ValueError("atom_matching_method must be 'nearest-site' or 'robust'")
        thresh = float(query.robust_distance_threshold)
        if not math.isfinite(thresh) or thresh <= 0:
            raise ValueError("robust_distance_threshold must be a positive finite angstrom value")
        shift = self._origin_shift(query)
        d_coords = np.remainder(distorted_structure.frac_coords, 1.) - shift
        p_coords = np.remainder(parent_structure.frac_coords, 1.)
        assignments = [-1] * len(parent_structure)
        tied_species = []
        p_sp = [site_composition_key(s) for s in parent_structure]
        d_sp = [site_composition_key(s) for s in distorted_structure]
        for key in dict.fromkeys(p_sp + d_sp):
            p_idx = [i for i, v in enumerate(p_sp) if v == key]
            d_idx = [i for i, v in enumerate(d_sp) if v == key]
            site = parent_structure[p_idx[0]] if p_idx else distorted_structure[d_idx[0]]
            sp = site.species_string if site.is_ordered else str(site.species)
            if len(p_idx) != len(d_idx):
                raise ValueError(f"Cannot match species {sp}: parent has {len(p_idx)} site(s), distorted structure has {len(d_idx)}")
            dists = parent_structure.lattice.get_all_distances(p_coords[p_idx], d_coords[d_idx])
            if not np.all(np.isfinite(dists)):
                raise ValueError("Cannot match sites with non-finite Cartesian distances")
            if query.atom_matching_method == "robust":
                # The threshold constrains edges, not the unconstrained solution.
                dists[dists > thresh] = np.inf
            try:
                rows, cols = linear_sum_assignment(dists)
            except ValueError as exc:
                raise ValueError(f"Cannot match all {sp} sites within {thresh:.6g} angstrom") from exc
            if self._has_assignment_tie(dists, cols):
                tied_species.append(sp)
            for r, c in zip(rows, cols, strict=True):
                assignments[p_idx[int(r)]] = d_idx[int(c)]
        if any(i < 0 for i in assignments):
            raise ValueError("Cannot construct a complete species-preserving atom assignment")
        return assignments, tied_species

    @staticmethod
    def _has_assignment_tie(cost: np.ndarray, cols: np.ndarray) -> bool:
        """An alternative optimum differs by at least one zero-cost cycle."""
        n = len(cols)
        if n < 2:
            return False
        chosen = cost[np.arange(n), cols]
        # Cost of giving row i the current partner of row j instead.
        change = cost[:, cols] - chosen[:, None]
        np.fill_diagonal(change, np.inf)
        # Distances are in angstrom. Allow roundoff in differences and in
        # sums of at most n edges, never a fraction of the matching cutoff.
        scale = float(np.max(cost[np.isfinite(cost)]))
        tol = 16 * np.finfo(float).eps * n * scale
        if np.min(change) > tol:
            return False
        # Min-plus closure, initially excluding the empty cycle. A minimum
        # assignment has no improving cycle. An infinite edge stays forbidden.
        for k in range(n):
            np.minimum(change, change[:, k, None] + change[None, k, :], out=change)
            if np.min(change.diagonal()) <= tol:
                return True
        return False

    @staticmethod
    def _origin_shift(query: Method4Query) -> np.ndarray:
        if query.provided_origin_shift is None:
            return np.zeros(3, dtype=float)
        shift = np.asarray(query.provided_origin_shift, dtype=float)
        if shift.shape != (3,) or not bool(np.all(np.isfinite(shift))):
            raise ValueError("provided_origin_shift must contain three finite fractional values")
        return shift - np.rint(shift)

    def _build_delta_vector(self, parent_structure: Structure, distorted_structure: Structure, assignments: Sequence[int], query: Method4Query) -> tuple[np.ndarray, list[int]]:
        shift = self._origin_shift(query)
        rows = [
            self._fractional_delta(np.asarray(parent_structure[i].frac_coords), np.asarray(distorted_structure[j].frac_coords), parent_structure.lattice, shift)
            for i, j in enumerate(assignments)
        ]
        return np.asarray([v for v, _ in rows]), [i for i, (_, tied) in enumerate(rows) if tied]
