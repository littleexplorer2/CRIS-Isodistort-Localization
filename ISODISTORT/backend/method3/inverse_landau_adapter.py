"""Bridge from exact Method-3 embeddings to inverse Landau fixed-space tests."""
from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import TypeAlias

import numpy as np
from pymatgen.core import Lattice, Structure

from backend.method3.inverse_landau import (
    ExactCharacterRepresentation,
    FiniteGroup,
    FixedSpaceFeasibility,
    FixedSpaceFeasibilityAnalyzer,
    FixedSpaceFeasibilitySummary,
    RationalRepresentation,
    analyze_fixed_space,
    character_representation,
    direct_sum_character_representations,
    direct_sum_representations,
    remove_uniform_site_vectors,
    site_vector_character_representation,
    site_vector_representation,
    symmetric_square_representation,
)
from backend.models.phase_path import TYPE_ALIASES, UNSUPPORTED_PHYSICAL_TYPES
from backend.utils.affine_embeddings import (
    AffineEmbedding,
    AffineOperation,
    AffineQuotient,
    ParentAffineGroup,
    build_affine_quotient,
    locate_embedding_subgroup,
    translation_cosets,
)
from backend.utils.config_loader import get_config
from backend.utils.lattice import (
    RationalMatrix,
    canonical_lattice_hnf,
    chemical_signature as _species_signature,
    determinant,
    inverse,
    matrix_key,
    rational_matrix,
    same_lattice,
)

RationalVector: TypeAlias = tuple[Fraction, Fraction, Fraction]

_TYPE_ALIASES = TYPE_ALIASES
_SUPPORTED_TYPES = frozenset({"strain", "displacive"})
_UNSUPPORTED_REASONS = UNSUPPORTED_PHYSICAL_TYPES


@dataclass(frozen=True)
class DiagnosticRepresentationBundle:
    group: FiniteGroup
    selected_types: tuple[str, ...]
    representation: RationalRepresentation | None
    component_names: tuple[str, ...]
    unsupported_types: tuple[tuple[str, str], ...]
    site_count: int | None = None
    max_site_match_error_angstrom: float | None = None


@dataclass(frozen=True)
class DiagnosticCharacterRepresentationBundle:
    group: FiniteGroup
    selected_types: tuple[str, ...]
    representation: ExactCharacterRepresentation | None
    component_names: tuple[str, ...]
    unsupported_types: tuple[tuple[str, str], ...]
    site_count: int | None = None
    max_site_match_error_angstrom: float | None = None


@dataclass(frozen=True)
class EmbeddingFeasibilityDiagnostic:
    embedding_id: str
    status: str
    route_status: str
    selectable: bool
    selected_types: tuple[str, ...]
    unsupported_types: tuple[tuple[str, str], ...]
    quotient_order: int
    subgroup_indices: tuple[int, ...]
    representation_dimension: int | None
    site_count: int | None
    max_site_match_error_angstrom: float | None
    fixed_space: FixedSpaceFeasibility | FixedSpaceFeasibilitySummary | None

    @property
    def is_symmetry_reachable(self) -> bool | None:
        return None if self.fixed_space is None else self.fixed_space.is_reachable


@dataclass(frozen=True)
class _SupercellSite:
    species: tuple[tuple[str, Fraction], ...]
    parent_fractional: tuple[float, float, float]


def quotient_finite_group(quotient: AffineQuotient) -> FiniteGroup:
    return FiniteGroup(
        elements=tuple(range(len(quotient.operations))),
        multiplication_table=quotient.multiplication_table,
        identity_index=quotient.identity_index,
        name="N_G(T_s)/T_s",
    )


def _canonical_lattice(lattice: RationalMatrix) -> RationalMatrix:
    return canonical_lattice_hnf(rational_matrix(lattice))


def _row_matrix(vector: RationalVector, matrix: RationalMatrix) -> RationalVector:
    return tuple(sum(vector[r] * matrix[r][c] for r in range(3)) for c in range(3))  # type: ignore[return-value]


def _canonical_translation(translation: RationalVector, canonical_lattice: RationalMatrix) -> RationalVector:
    reduced = tuple(v % 1 for v in _row_matrix(translation, inverse(canonical_lattice)))
    return _row_matrix(reduced, canonical_lattice)  # type: ignore[arg-type]


def _operator_set_payload(operations: tuple[AffineOperation, ...], lattice: RationalMatrix) -> tuple[object, ...]:
    cl = _canonical_lattice(lattice)
    return tuple(sorted(
        (matrix_key(op.rotation), tuple((v.numerator, v.denominator) for v in _canonical_translation(op.translation, cl)))
        for op in operations
    ))


def _sha256_payload(payload: object) -> str:
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()


def parent_frame_fingerprint(parent: ParentAffineGroup) -> str:
    cl = _canonical_lattice(parent.lattice)
    return _sha256_payload({
        "schema": "method3-parent-frame-v1",
        "space_group_number": parent.space_group_number,
        "lattice": matrix_key(cl),
        "operations": _operator_set_payload(parent.operations, cl),
    })


def stable_embedding_id(
    parent: ParentAffineGroup,
    embedding: AffineEmbedding,
    *,
    quotient: AffineQuotient | None = None,
    max_quotient_order: int = 512,
) -> str:
    q = quotient or build_affine_quotient(parent, embedding.lattice, max_quotient_order=max_quotient_order)
    locate_embedding_subgroup(embedding, q)
    cl = _canonical_lattice(embedding.lattice)
    return "m3e1-" + _sha256_payload({
        "schema": "method3-embedding-v1",
        "parent_frame": parent_frame_fingerprint(parent),
        "lattice": matrix_key(cl),
        "operations": _operator_set_payload(embedding.operations, cl),
    })


def _normalize_types(distortion_types: str | Sequence[str]) -> tuple[str, ...]:
    raw = (distortion_types,) if isinstance(distortion_types, str) else tuple(distortion_types)
    res: list[str] = []
    for item in raw:
        norm = _TYPE_ALIASES.get(str(item).strip().lower(), str(item).strip().lower())
        if norm not in _SUPPORTED_TYPES and norm not in _UNSUPPORTED_REASONS:
            raise ValueError(f"unknown distortion type {item!r}")
        if norm not in res:
            res.append(norm)
    if not res:
        raise ValueError("at least one distortion type is required")
    return tuple(res)


def _positive_cartesian_tolerance(value: float | None) -> float:
    tol = float(get_config().symmetry_cartesian_tolerance_angstrom if value is None else value)
    if not math.isfinite(tol) or tol <= 0:
        raise ValueError("site matching tolerance must be finite and positive in Å")
    return tol


def _supercell_sites_and_permutations(
    parent: ParentAffineGroup,
    quotient: AffineQuotient,
    structure: Structure,
    *,
    tolerance_angstrom: float,
    species_filter: Sequence[str] | None = None,
) -> tuple[tuple[tuple[int, ...], ...], int, float, bool]:
    child_f = np.asarray(quotient.lattice, dtype=float)
    parent_to_child = np.linalg.inv(child_f)
    child_cart = Lattice(child_f @ structure.lattice.matrix)
    cosets = translation_cosets(parent.lattice, quotient.lattice)
    sel_sp = None if species_filter is None else {str(x) for x in species_filter}
    sel_sites = [s for s in structure if sel_sp is None or s.species_string in sel_sp]
    all_parent = len(sel_sites) == len(structure)

    sites: list[_SupercellSite] = []
    for site in sel_sites:
        sig = _species_signature(site)
        ppos = np.asarray(site.frac_coords, dtype=float)
        for coset in cosets:
            pos = ppos + np.asarray(coset, dtype=float)
            pos_c = pos @ parent_to_child
            equiv = [
                ex for ex in sites
                if ex.species == sig
                and float(child_cart.get_distance_and_image(pos_c, np.asarray(ex.parent_fractional) @ parent_to_child)[0]) <= tolerance_angstrom
            ]
            if len(equiv) > 1:
                raise ValueError("site recovery is ambiguous within the Cartesian tolerance")
            if not equiv:
                sites.append(_SupercellSite(species=sig, parent_fractional=tuple(float(v) for v in pos)))  # type: ignore[arg-type]

    exp_cnt = Fraction(len(sel_sites)) * abs(determinant(quotient.lattice))
    if exp_cnt.denominator != 1 or len(sites) != int(exp_cnt):
        raise ValueError(
            "recovered supercell-site multiplicity disagrees with the exact "
            f"lattice-volume invariant: recovered={len(sites)}, expected={exp_cnt}"
        )
    if not sites:
        return tuple(() for _ in quotient.operations), 0, 0.0, all_parent

    perms: list[tuple[int, ...]] = []
    max_err = 0.0
    p_pos = np.asarray([s.parent_fractional for s in sites], dtype=float)
    c_pos = p_pos @ parent_to_child
    sigs = tuple(s.species for s in sites)
    for op in quotient.operations:
        rot = np.asarray(op.rotation, dtype=float)
        tr = np.asarray(op.translation, dtype=float)
        dists = child_cart.get_all_distances((p_pos @ rot.T + tr) @ parent_to_child, c_pos)
        perm: list[int] = []
        for si, s_sp in enumerate(sigs):
            matches = [ti for ti, t_sp in enumerate(sigs) if t_sp == s_sp and dists[si, ti] <= tolerance_angstrom]
            if len(matches) != 1:
                raise ValueError("affine operation does not give a unique species-preserving supercell-site permutation within the Cartesian tolerance")
            ti = matches[0]
            perm.append(ti)
            max_err = max(max_err, float(dists[si, ti]))
        if len(set(perm)) != len(sites):
            raise ValueError("affine operation site action is not bijective")
        perms.append(tuple(perm))
    return tuple(perms), len(sites), max_err, all_parent


def _prepare_rep_inputs(
    parent: ParentAffineGroup, quotient: AffineQuotient, structure: Structure,
    distortion_types: str | Sequence[str], site_tolerance_angstrom: float | None, displacive_species: Sequence[str] | None,
):
    selected = _normalize_types(distortion_types)
    unsupported = tuple((t, _UNSUPPORTED_REASONS[t]) for t in selected if t in _UNSUPPORTED_REASONS)
    group = quotient_finite_group(quotient)
    vector = RationalRepresentation(group, tuple(op.rotation for op in quotient.operations), name="fractional polar vector")
    disp_data = None
    if "displacive" in selected:
        disp_data = _supercell_sites_and_permutations(
            parent, quotient, structure,
            tolerance_angstrom=_positive_cartesian_tolerance(site_tolerance_angstrom),
            species_filter=displacive_species,
        )
    return selected, unsupported, group, vector, disp_data


def build_selected_representation(
    parent: ParentAffineGroup, quotient: AffineQuotient, structure: Structure,
    distortion_types: str | Sequence[str] = ("strain", "displacive"), *,
    site_tolerance_angstrom: float | None = None, displacive_species: Sequence[str] | None = None,
) -> DiagnosticRepresentationBundle:
    selected, unsupported, group, vector, disp_data = _prepare_rep_inputs(
        parent, quotient, structure, distortion_types, site_tolerance_angstrom, displacive_species,
    )
    comps: list[RationalRepresentation] = []
    names: list[str] = []
    site_cnt = max_err = None
    if "strain" in selected:
        comps.append(symmetric_square_representation(vector, name="homogeneous strain"))
        names.append("strain")
    if disp_data is not None:
        perms, site_cnt, max_err, all_parent = disp_data
        if site_cnt >= 1:
            full = site_vector_representation(group, perms, vector, name="finite-supercell atomic displacements")
            if all_parent:
                if site_cnt >= 2:
                    comps.append(remove_uniform_site_vectors(full, site_count=site_cnt, vector_dimension=3, name="internal finite-supercell atomic displacements"))
                    names.append("displacive")
            else:
                comps.append(full)
                names.append("displacive")
    rep = None if not comps else (comps[0] if len(comps) == 1 else direct_sum_representations(comps, name="selected physical distortion types"))
    return DiagnosticRepresentationBundle(group, selected, rep, tuple(names), unsupported, site_cnt, max_err)


def build_selected_character_representation(
    parent: ParentAffineGroup, quotient: AffineQuotient, structure: Structure,
    distortion_types: str | Sequence[str] = ("strain", "displacive"), *,
    site_tolerance_angstrom: float | None = None, displacive_species: Sequence[str] | None = None,
) -> DiagnosticCharacterRepresentationBundle:
    selected, unsupported, group, vector, disp_data = _prepare_rep_inputs(
        parent, quotient, structure, distortion_types, site_tolerance_angstrom, displacive_species,
    )
    comps: list[ExactCharacterRepresentation] = []
    names: list[str] = []
    site_cnt = max_err = None
    if "strain" in selected:
        comps.append(character_representation(symmetric_square_representation(vector, name="homogeneous strain")))
        names.append("strain")
    if disp_data is not None:
        perms, site_cnt, max_err, all_parent = disp_data
        if site_cnt >= 1 and (not all_parent or site_cnt >= 2):
            comps.append(site_vector_character_representation(
                group, perms, vector, remove_uniform_vectors=all_parent,
                name="internal finite-supercell atomic displacements" if all_parent else "selected-species finite-supercell atomic displacements",
            ))
            names.append("displacive")
    rep = None if not comps else (comps[0] if len(comps) == 1 else direct_sum_character_representations(comps, name="selected physical distortion types"))
    return DiagnosticCharacterRepresentationBundle(group, selected, rep, tuple(names), unsupported, site_cnt, max_err)


def _make_diagnostic(identifier: str, quotient: AffineQuotient, subgroup: tuple[int, ...], bundle, analyze_fn) -> EmbeddingFeasibilityDiagnostic:
    if bundle.unsupported_types:
        status, route_status, analysis = "unsupported_distortion_types", "not_analyzed_unsupported_types", None
    elif bundle.representation is None:
        status, route_status, analysis = "no_physical_degrees_of_freedom", "not_analyzed_no_physical_degrees_of_freedom", None
    else:
        analysis = analyze_fn(subgroup)
        status = "embedding_feasible" if analysis.is_reachable else "embedding_infeasible"
        route_status = "unresolved_irrep_decomposition"
    return EmbeddingFeasibilityDiagnostic(
        embedding_id=identifier, status=status, route_status=route_status, selectable=False,
        selected_types=bundle.selected_types, unsupported_types=bundle.unsupported_types,
        quotient_order=len(quotient.operations), subgroup_indices=subgroup,
        representation_dimension=(None if bundle.representation is None else bundle.representation.dimension),
        site_count=bundle.site_count, max_site_match_error_angstrom=bundle.max_site_match_error_angstrom,
        fixed_space=analysis,
    )


def diagnose_embedding_feasibility(
    parent: ParentAffineGroup, embedding: AffineEmbedding, structure: Structure,
    distortion_types: str | Sequence[str] = ("strain", "displacive"), *,
    max_quotient_order: int = 512, site_tolerance_angstrom: float | None = None, displacive_species: Sequence[str] | None = None,
) -> EmbeddingFeasibilityDiagnostic:
    quotient = build_affine_quotient(parent, embedding.lattice, max_quotient_order=max_quotient_order)
    subgroup = locate_embedding_subgroup(embedding, quotient)
    identifier = stable_embedding_id(parent, embedding, quotient=quotient)
    bundle = build_selected_representation(
        parent, quotient, structure, distortion_types,
        site_tolerance_angstrom=site_tolerance_angstrom, displacive_species=displacive_species,
    )
    return _make_diagnostic(identifier, quotient, subgroup, bundle, lambda sg: analyze_fixed_space(bundle.representation, sg))  # type: ignore[arg-type]


def diagnose_embeddings_feasibility(
    parent: ParentAffineGroup, embeddings: Sequence[AffineEmbedding], structure: Structure,
    distortion_types: str | Sequence[str] = ("strain", "displacive"), *,
    max_quotient_order: int = 512, site_tolerance_angstrom: float | None = None, displacive_species: Sequence[str] | None = None,
) -> list[EmbeddingFeasibilityDiagnostic]:
    items = list(embeddings)
    if not items:
        return []
    ref_lat = items[0].lattice
    if any(not same_lattice(item.lattice, ref_lat) for item in items[1:]):
        raise ValueError("batch feasibility embeddings must share one translation lattice")
    quotient = build_affine_quotient(parent, ref_lat, max_quotient_order=max_quotient_order)
    bundle = build_selected_character_representation(
        parent, quotient, structure, distortion_types,
        site_tolerance_angstrom=site_tolerance_angstrom, displacive_species=displacive_species,
    )
    analyzer = FixedSpaceFeasibilityAnalyzer(bundle.representation) if bundle.representation is not None and not bundle.unsupported_types else None
    return [
        _make_diagnostic(
            stable_embedding_id(parent, emb, quotient=quotient),
            quotient, locate_embedding_subgroup(emb, quotient), bundle,
            lambda sg: analyzer.analyze(sg),  # type: ignore[union-attr]
        )
        for emb in items
    ]


__all__ = [
    "DiagnosticCharacterRepresentationBundle", "DiagnosticRepresentationBundle",
    "EmbeddingFeasibilityDiagnostic", "build_selected_character_representation",
    "build_selected_representation", "diagnose_embedding_feasibility",
    "diagnose_embeddings_feasibility", "parent_frame_fingerprint",
    "quotient_finite_group", "stable_embedding_id",
]
