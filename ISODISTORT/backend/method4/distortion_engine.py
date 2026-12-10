"""Distortion engine: amplitude scaling, mode superposition, and supercell lifting."""
from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from pymatgen.core import Structure

from backend.input_cif import build_supercell, map_supercell_sites, wrap_to_unit_cell
from backend.method2.distortion_mapper import DistortionMapper
from backend.models.phase_path import require_supported_physical_types
from backend.utils import get_config
from backend.utils.affine_embeddings import parent_affine_group
from backend.utils.lattice import (
    RationalVector,
    is_sublattice,
    rational_matrix,
    rational_vector,
    real_translation_character_sign,
    wavevector_translation_phases,
)

SupercellSpec = Sequence[int] | Sequence[Sequence[float]] | None


def _as_basis_matrix(supercell: SupercellSpec) -> np.ndarray:
    arr = np.asarray(supercell, dtype=float)
    if arr.ndim == 1 and arr.size == 3:
        return np.diag(arr)
    if arr.shape == (3, 3):
        return arr
    raise ValueError(f"超胞必须是 [a,b,c] 或 3x3 矩阵，收到: {supercell}")


class DistortionEngine:
    """Applies displacive modes and lifts parent-cell columns to supercells."""

    def __init__(self, mapper: DistortionMapper | None = None) -> None:
        self.mapper = mapper or DistortionMapper()
        self.default_amplitude = get_config().defaults["default_amplitude"]

    def generate_single_mode(
        self, parent_structure: Structure, mode_displacements: np.ndarray,
        amplitude: float | None = None, supercell: SupercellSpec = None,
        k_vector: Sequence[float] | None = None, opd_direction: Sequence[float] | None = None,
    ) -> Structure:
        amp = self.default_amplitude if amplitude is None else amplitude
        if mode_displacements.shape[0] != len(parent_structure):
            raise ValueError(f"位移向量长度 {mode_displacements.shape[0]} 与母相原子数 {len(parent_structure)} 不一致")
        if not np.all(np.isfinite(mode_displacements)):
            raise ValueError("位移向量含 NaN/Inf，无法生成畸变结构（请检查模式计算是否出错）")
        if not np.isfinite(amp):
            raise ValueError(f"振幅必须为有限数值，收到 {amp!r}")
        if opd_direction is not None:
            raise ValueError("opd_direction cannot be interpreted from a single real parent-cell column; provide proven complete-supercell displacement columns")
        return self.generate_modes(
            parent_structure, supercell,
            parent_displacements=amp * np.asarray(mode_displacements, dtype=float),
            k_vector=k_vector,
        )

    def generate_modes(
        self, parent_structure: Structure, supercell: SupercellSpec = None,
        parent_displacements: np.ndarray | None = None,
        occupancy_patterns: list[tuple[np.ndarray, float]] | None = None,
        k_vector: Sequence[float] | None = None,
    ) -> Structure:
        if occupancy_patterns:
            require_supported_physical_types(["occupational"])
        if parent_displacements is not None and parent_displacements.shape[0] != len(parent_structure):
            raise ValueError(f"位移向量长度 {parent_displacements.shape[0]} 与母相原子数 {len(parent_structure)} 不一致")
        sc = build_supercell(parent_structure, supercell) if supercell is not None else parent_structure.copy()
        coords = np.asarray(sc.frac_coords, dtype=float)
        if parent_displacements is not None:
            basis = _as_basis_matrix(supercell) if supercell is not None else np.eye(3)
            coords = wrap_to_unit_cell(coords + self._lift_real_column(parent_structure, sc, basis, parent_displacements, k_vector))
        return Structure(sc.lattice, [s.species for s in sc], coords, coords_are_cartesian=False)

    @staticmethod
    def _real_parent_wavevector(parent: Structure, basis: np.ndarray, displacement: np.ndarray, k_vector: Sequence[float] | None) -> RationalVector | None:
        pg = parent_affine_group(parent)
        cb = rational_matrix(basis)
        if not is_sublattice(cb, pg.lattice):
            raise ValueError("requested child cell is not a sublattice of the parent translation lattice")
        if k_vector is None:
            k, phases, cov_gens = rational_vector((0, 0, 0)), (), cb
        else:
            k = rational_vector(k_vector)
            phases = wavevector_translation_phases(k, pg.lattice)
            if any((2 * v).denominator != 1 for v in phases):
                raise ValueError(
                    "Non-self-conjugate wavevector cannot be lifted from a single real "
                    "parent-cell column: paired real/complex Bloch columns, k-star/OPD "
                    "and phase-origin evidence are missing; use complete-supercell columns"
                )
            if any(v.denominator != 1 for v in wavevector_translation_phases(k, cb)):
                raise ValueError("wavevector is not periodic in the requested child cell")
            cov_gens = pg.lattice

        cart = displacement @ np.asarray(parent.lattice.matrix, dtype=float)
        vec_tol = 256.0 * np.finfo(float).eps * max(1.0, float(np.max(np.abs(cart))))
        pos_tol = get_config().symmetry_cartesian_tolerance_angstrom
        p_coords = np.asarray(parent.frac_coords, dtype=float)
        for tr in cov_gens:
            translated = p_coords + np.asarray(tr, dtype=float)
            dists = parent.lattice.get_all_distances(translated, p_coords)
            for src, site in enumerate(parent):
                cands = [tgt for tgt, cand in enumerate(parent) if cand.species == site.species and dists[src, tgt] <= pos_tol]
                if len(cands) != 1:
                    raise ValueError("parent translation cannot be mapped uniquely to equivalent sites")
                tgt = cands[0]
                img = np.round(translated[src] - p_coords[tgt]).astype(int)
                eff_tr = tuple(c - int(s) for c, s in zip(tr, img, strict=True))
                sign = real_translation_character_sign(k, eff_tr)
                if not np.allclose(cart[tgt], sign * cart[src], atol=vec_tol, rtol=0.0):
                    raise ValueError(
                        "parent-cell displacement column is not periodic in the requested child cell"
                        if k_vector is None
                        else "parent-cell displacement column does not prove the self-conjugate translation character on equivalent sites"
                    )
        return None if all(v.denominator == 1 for v in phases) else k

    def _lift_real_column(self, parent: Structure, child: Structure, basis: np.ndarray, values: np.ndarray, k_vector: Sequence[float] | None) -> np.ndarray:
        disp = np.asarray(values, dtype=float)
        if disp.shape != (len(parent), 3) or not np.all(np.isfinite(disp)):
            raise ValueError("parent-cell displacement column must be finite with shape (N, 3)")
        k = self._real_parent_wavevector(parent, basis, disp, k_vector)
        indices, translations = map_supercell_sites(parent, child, basis)
        lifted = disp[indices] @ np.linalg.inv(basis)
        if k is not None:
            for r, tr in enumerate(translations):
                lifted[r] *= real_translation_character_sign(k, tr)
        return lifted

    def lift_mode_displacements(
        self, parent_structure: Structure, supercell: SupercellSpec,
        mode_displacements: dict, k_vector: Sequence[float] | None = None,
    ) -> tuple[Structure, dict]:
        basis = _as_basis_matrix(supercell)
        sc = build_supercell(parent_structure, basis)
        return sc, {lb: self._lift_real_column(parent_structure, sc, basis, d, k_vector) for lb, d in mode_displacements.items()}
