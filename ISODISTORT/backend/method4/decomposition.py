"""Method 4 decomposition: Cartesian least squares, atom matching and strain."""
from __future__ import annotations

import math
import warnings
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from pymatgen.core import Lattice, Structure
from scipy.optimize import linear_sum_assignment

from backend.utils.config_loader import get_config
from .strain import decompose_homogeneous_strain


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

        assignments = self._match_atoms(parent_structure, distorted_structure, query)
        lattice = np.asarray(parent_structure.lattice.matrix, dtype=float)
        delta = (self._build_delta_vector(parent_structure, distorted_structure, assignments, query).reshape((-1, 3)) @ lattice).reshape(-1)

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

        prim_mult = int(query.primitive_cell_multiplicity)
        if prim_mult <= 0:
            raise ValueError("primitive_cell_multiplicity must be a positive integer")
        sc_size = float(query.supercell_size)
        if not math.isfinite(sc_size) or sc_size <= 0:
            raise ValueError("supercell_size must be a positive finite value")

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
        lens = {len(s_labels), len(s_irreps), len(s_raw), len(s_unit), len(s_nf)}
        if lens != {0}:
            if len(lens) != 1 or not s_labels:
                raise ValueError("Method 4 canonical strain mode fields must be supplied together with equal nonzero lengths")
            raw_m = np.column_stack([np.asarray(r, dtype=float) for r in s_raw])
            unit_m = np.column_stack([np.asarray(r, dtype=float) for r in s_unit])
            if raw_m.shape[0] != 6 or unit_m.shape != raw_m.shape:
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
            if float(np.linalg.norm(unit_m @ s_coeffs - strain.applied_engineering_q_parent_basis)) > max(5.0e-7, lat_tol * 10.0):
                raise ValueError("Method 4 applied strain is outside the selected subgroup's canonical strain fixed space")
            s_amps = {lb: float(s_coeffs[i]) for i, lb in enumerate(s_labels)}
            s_raw_sum = {lb: float(v) for lb, v in zip(strain.voigt_order, raw_m @ s_coeffs, strict=True)}
            s_defs = [
                {"label": lb, "irrep_label": s_irreps[i], "q_raw": [float(v) for v in raw_m[:, i]], "q_unit": [float(v) for v in unit_m[:, i]], "normfactor": float(s_nf[i])}
                for i, lb in enumerate(s_labels)
            ]
            s_status = "canonical_iso_rank_12"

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
    def _fractional_delta(a: np.ndarray, b: np.ndarray, lattice: Lattice) -> np.ndarray:
        dist, image = lattice.get_distance_and_image(a, b)
        delta = b - a
        rounded = delta - np.round(delta)
        if math.isclose(float(np.linalg.norm(rounded @ lattice.matrix)), float(dist), rel_tol=16.0 * np.finfo(float).eps, abs_tol=0.0):
            return rounded
        return delta + image

    def _match_atoms(self, parent_structure: Structure, distorted_structure: Structure, query: Method4Query) -> list[int]:
        if query.atom_matching_method not in {"nearest-site", "robust"}:
            raise ValueError("atom_matching_method must be 'nearest-site' or 'robust'")
        thresh = float(query.robust_distance_threshold)
        if not math.isfinite(thresh) or thresh <= 0:
            raise ValueError("robust_distance_threshold must be a positive finite angstrom value")
        shift = self._origin_shift(query)
        d_coords = np.asarray(distorted_structure.frac_coords, dtype=float) - shift
        p_coords = np.asarray(parent_structure.frac_coords, dtype=float)
        assignments = [-1] * len(parent_structure)
        p_sp = [s.species_string for s in parent_structure]
        d_sp = [s.species_string for s in distorted_structure]
        for sp in sorted(set(p_sp) | set(d_sp)):
            p_idx = [i for i, v in enumerate(p_sp) if v == sp]
            d_idx = [i for i, v in enumerate(d_sp) if v == sp]
            if len(p_idx) != len(d_idx):
                raise ValueError(f"Cannot match species {sp}: parent has {len(p_idx)} site(s), distorted structure has {len(d_idx)}")
            if not p_idx:
                continue
            dists = parent_structure.lattice.get_all_distances(p_coords[p_idx], d_coords[d_idx])
            rows, cols = linear_sum_assignment(dists)
            for r, c in zip(rows, cols, strict=True):
                dist, pi = float(dists[r, c]), p_idx[int(r)]
                if query.atom_matching_method == "robust" and dist > thresh:
                    raise ValueError(f"Cannot match parent atom index {pi} ({sp}): best global assignment distance {dist:.6g} angstrom exceeds threshold {thresh:.6g} angstrom")
                assignments[pi] = d_idx[int(c)]
        if any(i < 0 for i in assignments):
            raise ValueError("Cannot construct a complete species-preserving atom assignment")
        return assignments

    @staticmethod
    def _origin_shift(query: Method4Query) -> np.ndarray:
        if query.provided_origin_shift is None:
            return np.zeros(3, dtype=float)
        shift = np.asarray(query.provided_origin_shift, dtype=float)
        if shift.shape != (3,) or not bool(np.all(np.isfinite(shift))):
            raise ValueError("provided_origin_shift must contain three finite fractional values")
        return shift

    def _build_delta_vector(self, parent_structure: Structure, distorted_structure: Structure, assignments: Sequence[int], query: Method4Query) -> np.ndarray:
        shift = self._origin_shift(query)
        rows = [
            self._fractional_delta(np.asarray(parent_structure[i].frac_coords), np.asarray(distorted_structure[j].frac_coords) - shift, parent_structure.lattice)
            for i, j in enumerate(assignments)
        ]
        return np.asarray(rows, dtype=float).reshape(-1)
