"""Exact models for ISO microscopic displacement and site-irrep data."""

from __future__ import annotations

import hashlib
import json
import math
import re
from collections.abc import Sequence
from dataclasses import dataclass, replace
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from typing import Literal, TypeAlias

import numpy as np

from backend.utils.lattice import (
    determinant as _determinant3,
    identity_matrix as _identity3,
    multiply as _matmul,
    rational_rref,
)

ExactVector: TypeAlias = tuple[Fraction, Fraction, Fraction]
ExactMatrix3: TypeAlias = tuple[ExactVector, ExactVector, ExactVector]
PrintedCoefficient: TypeAlias = Fraction | Decimal
TensorCoefficientQuality: TypeAlias = Literal["exact_rational", "printed_decimal", "unresolved"]
MacroscopicTensorStatus: TypeAlias = Literal["verified", "partial", "unresolved"]
ModeIdentityStatus: TypeAlias = Literal["verified", "partial", "unresolved"]
ModeIdentitySource: TypeAlias = Literal["iso_microscopic", "iso_macroscopic", "character_projector", "unresolved"]

_PROVENANCE_DIGEST_RE = re.compile(r"^[0-9a-f]{64}$")


def _payload_digest(payload: object) -> str:
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()


def _check_half_steps(steps: tuple[ExactVector, ...], expected_len: int, label: str) -> None:
    if steps and (len(steps) != expected_len or any(len(v) != 3 or any(x < 0 for x in v) for v in steps)):
        raise ValueError(f"{label} precision has the wrong shape")


def _canonical_rat_vec3(values: Sequence[str], what: str) -> tuple[str, ...]:
    if len(values) != 3:
        raise ValueError(f"{what} must be a three-component vector")
    try:
        norm = tuple(str(Fraction(str(v).strip())) for v in values)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError(f"{what} requires exact rational coordinates") from exc
    if tuple(values) != norm:
        raise ValueError(f"{what} must use canonical rational tokens")
    return norm


@dataclass(frozen=True)
class ModeIdentityFailure:
    amplitude_key: str
    orbit_id: str
    global_irrep: str
    k_coordinates: tuple[str, ...]
    reason: str


@dataclass(frozen=True)
class InvariantDirection:
    irrep_label: str
    direction_raw: str
    subgroup_number: int
    subgroup_symbol: str
    size: int
    k_parameters: tuple[str, ...] = ()
    k_coordinates: tuple[str, ...] = ()


@dataclass(frozen=True)
class SymbolicTensorComponent:
    expression_raw: str
    coefficient_basis: tuple[str, ...]
    coefficients: tuple[PrintedCoefficient, ...] | None
    quality: TensorCoefficientQuality
    reason: str | None = None

    def __post_init__(self) -> None:
        if self.coefficients is not None and len(self.coefficients) != len(self.coefficient_basis):
            raise ValueError("tensor coefficient vector has the wrong dimension")
        if self.quality == "unresolved" and self.coefficients is not None:
            raise ValueError("an unresolved tensor component cannot expose coefficients")
        if self.quality != "unresolved" and self.coefficients is None:
            raise ValueError("a resolved tensor component requires coefficients")
        if self.quality == "exact_rational" and any(not isinstance(v, Fraction) for v in (self.coefficients or ())):
            raise ValueError("exact tensor coefficients must be Fraction values")
        if self.quality == "printed_decimal" and not any(isinstance(v, Decimal) for v in (self.coefficients or ())):
            raise ValueError("printed-decimal tensor coefficients require a Decimal")

    @property
    def exact_coefficients(self) -> tuple[Fraction, ...] | None:
        return None if (self.quality != "exact_rational" or self.coefficients is None) else tuple(self.coefficients)  # type: ignore[return-value]

    def as_float_vector(self) -> np.ndarray | None:
        return None if self.coefficients is None else np.asarray([float(v) for v in self.coefficients], dtype=float)


@dataclass(frozen=True)
class MacroscopicTensorBlock:
    global_irrep: str
    components: tuple[SymbolicTensorComponent, ...]
    source_order: int
    copy_index: int | None = None

    def __post_init__(self) -> None:
        if not self.global_irrep or not self.components:
            raise ValueError("macroscopic tensor block requires an irrep label and at least one component")
        if len({c.coefficient_basis for c in self.components}) != 1:
            raise ValueError("macroscopic tensor components use inconsistent bases")


@dataclass(frozen=True)
class MacroscopicTensorBasis:
    rank_signature: str
    coefficient_basis: tuple[str, ...]
    blocks: tuple[MacroscopicTensorBlock, ...]
    status: MacroscopicTensorStatus
    reason: str | None = None
    invariant_directions: tuple[InvariantDirection, ...] = ()

    def __post_init__(self) -> None:
        if self.status == "unresolved" and self.blocks:
            raise ValueError("an unresolved tensor basis cannot expose trusted blocks")
        if self.status != "unresolved" and not self.blocks:
            raise ValueError("a resolved tensor basis requires blocks")
        if any(c.coefficient_basis != self.coefficient_basis for b in self.blocks for c in b.components):
            raise ValueError("tensor basis metadata does not match its components")

    @classmethod
    def unresolved(
        cls, *, rank_signature: str, coefficient_basis: tuple[str, ...], reason: str,
        invariant_directions: tuple[InvariantDirection, ...] = (),
    ) -> MacroscopicTensorBasis:
        return cls(rank_signature, coefficient_basis, (), "unresolved", reason, invariant_directions)


@dataclass(frozen=True)
class MicroscopicVectorRow:
    point_raw: tuple[str, str, str]
    displacements: tuple[ExactVector, ...]
    displacement_half_steps: tuple[ExactVector, ...] = ()

    def __post_init__(self) -> None:
        _check_half_steps(self.displacement_half_steps, len(self.displacements), "microscopic displacement")


@dataclass(frozen=True)
class MicroscopicVectorBlock:
    global_irrep: str
    wyckoff_letter: str
    site_irrep: str
    rows: tuple[MicroscopicVectorRow, ...]
    source_order: int
    direction_symbol: str = ""

    @property
    def column_count(self) -> int:
        return len(self.rows[0].displacements) if self.rows else 0

    def __post_init__(self) -> None:
        if not self.rows or self.column_count <= 0:
            raise ValueError("a microscopic-vector block must contain at least one row and column")
        if any(len(r.displacements) != self.column_count for r in self.rows):
            raise ValueError("microscopic-vector continuation rows have inconsistent widths")


def microscopic_atom_order_id(atom_ids: Sequence[str]) -> str:
    ids = tuple(str(v).strip() for v in atom_ids)
    if not ids or any(not v for v in ids):
        raise ValueError("microscopic atom IDs must be nonempty")
    if len(set(ids)) != len(ids):
        raise ValueError("microscopic atom IDs must be unique")
    return f"microscopic-atom-order-{_payload_digest(ids)[:20]}"


def microscopic_float_column_digest(rows: Sequence[tuple[Sequence[str], Sequence[object]]]) -> str:
    payload: list[dict[str, object]] = []
    for pt_raw, disp in rows:
        pt, vec = tuple(str(v) for v in pt_raw), tuple(float(v) for v in disp)
        if len(pt) != 3 or len(vec) != 3 or any(not np.isfinite(v) for v in vec):
            raise ValueError("microscopic float-column rows must be finite 3-vectors")
        payload.append({"point_raw": pt, "displacement_float_hex": tuple(v.hex() for v in vec)})
    if not payload:
        raise ValueError("microscopic float-column digest requires at least one row")
    return _payload_digest(payload)


def _unresolved_facts(query_order: int | None, k_coords: Sequence[str], frame_id: str | None, atom_order_id: str | None) -> tuple[tuple[str, ...], tuple[str, ...]]:
    pairs = [
        (query_order is None, "query_order", "query_assignment_unresolved"),
        (not k_coords, "source_k_coordinates", "source_k_coordinates_unresolved"),
        (frame_id is None, "source_frame_id", "source_frame_unresolved"),
        (atom_order_id is None, "source_atom_order_id", "source_atom_order_unresolved"),
    ]
    return tuple(f for cond, f, _ in pairs if cond), tuple(d for cond, _, d in pairs if cond)


@dataclass(frozen=True)
class MicroscopicColumnProvenance:
    """Immutable source evidence for one ISO microscopic displacement column."""

    query_digest: str
    query_order: int | None
    query_irrep_label: str | None
    source_parent_sg: int
    source_k_coordinates: tuple[str, ...]
    source_active_k_coordinates: tuple[tuple[str, ...], ...]
    source_subgroup_space_group_number: int
    source_subgroup_basis: tuple[tuple[str, ...], ...]
    source_subgroup_origin: tuple[str, ...]
    source_subgroup_irrep_label: str | None
    source_subgroup_opd_symbol: str | None
    source_subgroup_primary_direction_selector: str | None
    source_block_order: int
    source_global_irrep: str
    source_wyckoff_letter: str
    source_site_irrep: str
    source_direction_symbol: str
    source_column_index: int
    source_block_column_count: int
    source_row_count: int
    exact_row_digest: str
    exact_vector_digest: str
    source_float_column_digest: str
    source_frame_id: str | None
    source_atom_order_id: str | None
    unresolved_fields: tuple[str, ...]
    unresolved_diagnostics: tuple[str, ...]
    source_subgroup_context_kind: str = "single_irrep"
    source_active_k_resolution_kind: str | None = None
    source_component_half_steps: tuple[ExactVector, ...] = ()

    def __post_init__(self) -> None:
        for name, val in (("query_digest", self.query_digest), ("exact_row_digest", self.exact_row_digest),
                          ("exact_vector_digest", self.exact_vector_digest), ("source_float_column_digest", self.source_float_column_digest)):
            if _PROVENANCE_DIGEST_RE.fullmatch(str(val)) is None:
                raise ValueError(f"{name} must be one lowercase SHA-256 digest")
        if self.query_order is not None and self.query_order < 0:
            raise ValueError("microscopic query order must be non-negative")
        if self.query_irrep_label is not None and not self.query_irrep_label.strip():
            raise ValueError("resolved microscopic query irrep cannot be empty")
        if (self.query_order is None) != (self.query_irrep_label is None):
            raise ValueError("microscopic query order and irrep label must resolve together")
        if self.source_parent_sg <= 0:
            raise ValueError("microscopic source context requires a parent space group")
        if self.source_k_coordinates:
            _canonical_rat_vec3(self.source_k_coordinates, "microscopic source k coordinates")
        norm_active = [_canonical_rat_vec3(arm, "microscopic active k-star arms") for arm in self.source_active_k_coordinates]
        if len(norm_active) != len(set(norm_active)):
            raise ValueError("microscopic active k-star arms must be unique")
        if norm_active and not self.source_k_coordinates:
            raise ValueError("microscopic active k-star arms require a resolved source k point")
        if norm_active and self.source_active_k_resolution_kind not in {"exact_column_support", "compatible_envelope"}:
            raise ValueError("microscopic active k-star arms require a recognized resolution kind")
        if not norm_active and self.source_active_k_resolution_kind is not None:
            raise ValueError("microscopic active k-star resolution kind requires resolved arms")
        if not 1 <= self.source_subgroup_space_group_number <= 230:
            raise ValueError("microscopic source context requires a child space-group number")
        if len(self.source_subgroup_basis) != 3 or any(len(r) != 3 for r in self.source_subgroup_basis):
            raise ValueError("microscopic source subgroup basis must be 3x3")
        for r in self.source_subgroup_basis:
            _canonical_rat_vec3(r, "microscopic source subgroup basis")
        _canonical_rat_vec3(self.source_subgroup_origin, "microscopic source subgroup origin")
        exact_basis: ExactMatrix3 = tuple(tuple(Fraction(v) for v in r) for r in self.source_subgroup_basis)  # type: ignore[assignment]
        if _determinant3(exact_basis) == 0:
            raise ValueError("microscopic source subgroup basis must be nonsingular")
        if self.source_subgroup_context_kind not in {"single_irrep", "exact_fixed_space"}:
            raise ValueError("unknown microscopic subgroup context kind")
        if self.source_subgroup_context_kind == "single_irrep":
            if not (str(self.source_subgroup_irrep_label or "").strip() and str(self.source_subgroup_opd_symbol or "").strip()):
                raise ValueError("single-irrep microscopic context requires a subgroup irrep and OPD")
            if not str(self.source_subgroup_primary_direction_selector or "").startswith("VECTOR,"):
                raise ValueError("single-irrep microscopic context requires the primary VECTOR selector")
        elif any((self.source_subgroup_irrep_label is not None, self.source_subgroup_opd_symbol is not None, self.source_subgroup_primary_direction_selector is not None)):
            raise ValueError("exact-fixed-space microscopic context cannot claim one primary irrep, OPD, or VECTOR selector")
        if not self.source_direction_symbol.startswith("VECTOR,"):
            raise ValueError("microscopic source direction must retain its exact VECTOR selector")
        if self.source_block_order < 0 or self.source_column_index < 0:
            raise ValueError("microscopic source block and column must be non-negative")
        if not (self.source_global_irrep.strip() and self.source_wyckoff_letter.strip() and self.source_site_irrep.strip()):
            raise ValueError("microscopic source block identity is incomplete")
        if self.source_block_column_count <= 0 or self.source_column_index >= self.source_block_column_count or self.source_row_count <= 0:
            raise ValueError("microscopic source column or row count is invalid")
        _check_half_steps(self.source_component_half_steps, self.source_row_count, "microscopic source")
        if self.source_frame_id is not None and not self.source_frame_id.strip():
            raise ValueError("resolved microscopic source frame cannot be empty")
        if self.source_atom_order_id is not None and not self.source_atom_order_id.strip():
            raise ValueError("resolved microscopic source atom order cannot be empty")
        exp_fields, exp_diags = _unresolved_facts(self.query_order, self.source_k_coordinates, self.source_frame_id, self.source_atom_order_id)
        if self.unresolved_fields != exp_fields or self.unresolved_diagnostics != exp_diags:
            raise ValueError("microscopic unresolved fields/diagnostics do not match the absent source facts")

    @classmethod
    def from_exact_column(
        cls, *, query_digest: str, query_order: int | None, query_irrep_label: str | None,
        source_parent_sg: int, source_k_coordinates: Sequence[str], source_subgroup_space_group_number: int,
        source_subgroup_basis: Sequence[Sequence[object]], source_subgroup_origin: Sequence[object],
        source_subgroup_irrep_label: str | None, source_subgroup_opd_symbol: str | None,
        source_subgroup_primary_direction_selector: str | None, block: MicroscopicVectorBlock,
        column_index: int, source_active_k_coordinates: Sequence[Sequence[str]] = (),
        source_active_k_resolution_kind: str | None = None, source_frame_id: str | None = None,
        source_atom_order_id: str | None = None, source_subgroup_context_kind: str = "single_irrep",
    ) -> MicroscopicColumnProvenance:
        col = int(column_index)
        if not (0 <= col < block.column_count):
            raise ValueError("microscopic source column is outside its source block")
        zero_hs: ExactVector = (Fraction(0), Fraction(0), Fraction(0))
        exact_k = tuple(str(v).strip() for v in source_k_coordinates)
        u_fields, u_diags = _unresolved_facts(query_order, exact_k, source_frame_id, source_atom_order_id)
        return cls(
            query_digest=str(query_digest), query_order=query_order, query_irrep_label=query_irrep_label,
            source_parent_sg=int(source_parent_sg), source_k_coordinates=exact_k,
            source_active_k_coordinates=tuple(tuple(str(v).strip() for v in arm) for arm in source_active_k_coordinates),
            source_active_k_resolution_kind=source_active_k_resolution_kind if source_active_k_resolution_kind is not None else ("exact_column_support" if source_active_k_coordinates else None),
            source_subgroup_space_group_number=int(source_subgroup_space_group_number),
            source_subgroup_basis=tuple(tuple(str(Fraction(str(v).strip())) for v in row) for row in source_subgroup_basis),
            source_subgroup_origin=tuple(str(Fraction(str(v).strip())) for v in source_subgroup_origin),
            source_subgroup_irrep_label=None if source_subgroup_irrep_label is None else str(source_subgroup_irrep_label),
            source_subgroup_opd_symbol=None if source_subgroup_opd_symbol is None else str(source_subgroup_opd_symbol),
            source_subgroup_primary_direction_selector=None if source_subgroup_primary_direction_selector is None else str(source_subgroup_primary_direction_selector),
            source_block_order=int(block.source_order), source_global_irrep=str(block.global_irrep),
            source_wyckoff_letter=str(block.wyckoff_letter), source_site_irrep=str(block.site_irrep),
            source_direction_symbol=str(block.direction_symbol), source_column_index=col,
            source_block_column_count=block.column_count, source_row_count=len(block.rows),
            exact_row_digest=_payload_digest([list(r.point_raw) for r in block.rows]),
            exact_vector_digest=_payload_digest([[[v.numerator, v.denominator] for v in r.displacements[col]] for r in block.rows]),
            source_float_column_digest=microscopic_float_column_digest([(r.point_raw, r.displacements[col]) for r in block.rows]),
            source_frame_id=source_frame_id, source_atom_order_id=source_atom_order_id,
            unresolved_fields=u_fields, unresolved_diagnostics=u_diags,
            source_subgroup_context_kind=str(source_subgroup_context_kind),
            source_component_half_steps=tuple(r.displacement_half_steps[col] if r.displacement_half_steps else zero_hs for r in block.rows),
        )

    @property
    def exact_source_token(self) -> str:
        payload = {
            "query_digest": self.query_digest, "query_order": self.query_order, "query_irrep_label": self.query_irrep_label,
            "source_parent_sg": self.source_parent_sg, "source_k_coordinates": self.source_k_coordinates,
            "source_active_k_coordinates": self.source_active_k_coordinates, "source_active_k_resolution_kind": self.source_active_k_resolution_kind,
            "source_subgroup_space_group_number": self.source_subgroup_space_group_number, "source_subgroup_basis": self.source_subgroup_basis,
            "source_subgroup_origin": self.source_subgroup_origin, "source_subgroup_irrep_label": self.source_subgroup_irrep_label,
            "source_subgroup_primary_direction_selector": self.source_subgroup_primary_direction_selector,
            "source_subgroup_context_kind": self.source_subgroup_context_kind, "source_block_order": self.source_block_order,
            "source_global_irrep": self.source_global_irrep, "source_wyckoff_letter": self.source_wyckoff_letter,
            "source_site_irrep": self.source_site_irrep, "source_direction_symbol": self.source_direction_symbol,
            "source_column_index": self.source_column_index, "source_block_column_count": self.source_block_column_count,
            "source_row_count": self.source_row_count, "exact_row_digest": self.exact_row_digest,
            "exact_vector_digest": self.exact_vector_digest, "source_float_column_digest": self.source_float_column_digest,
            "source_component_half_steps": [[str(v) for v in vec] for vec in self.source_component_half_steps],
        }
        return f"microscopic-source-{_payload_digest(payload)[:20]}"

    @property
    def stable_token(self) -> str:
        return f"microscopic-column-{_payload_digest({'exact_source_token': self.exact_source_token, 'source_frame_id': self.source_frame_id, 'source_atom_order_id': self.source_atom_order_id})[:20]}"

    @property
    def source_order_key(self) -> tuple[int, int, int]:
        if self.query_order is None:
            raise ValueError("microscopic query assignment is unresolved")
        return (self.query_order, self.source_block_order, self.source_column_index)

    def bind_mapping(self, *, frame_id: str, atom_ids: Sequence[str]) -> MicroscopicColumnProvenance:
        resolved = str(frame_id).strip()
        if not resolved:
            raise ValueError("microscopic mapped frame ID cannot be empty")
        aoid = microscopic_atom_order_id(atom_ids)
        u_fields, u_diags = _unresolved_facts(self.query_order, self.source_k_coordinates, resolved, aoid)
        return replace(self, source_frame_id=resolved, source_atom_order_id=aoid, unresolved_fields=u_fields, unresolved_diagnostics=u_diags)


@dataclass(frozen=True)
class SiteOperation:
    point_operation: str
    translation: ExactVector


@dataclass(frozen=True)
class SiteIrrepCharacter:
    label: str
    characters: tuple[Fraction, ...]


@dataclass(frozen=True)
class OrientedSiteCharacterTable:
    wyckoff_letter: str
    point_group: str
    operations: tuple[SiteOperation, ...]
    irreps: tuple[SiteIrrepCharacter, ...]

    def __post_init__(self) -> None:
        if not self.operations or not self.irreps:
            raise ValueError("site character table requires operations and irreps")
        if any(len(ir.characters) != len(self.operations) for ir in self.irreps):
            raise ValueError("site character row length does not match operation count")


@dataclass(frozen=True)
class ModeIdentity:
    parent_sg: int
    global_irrep: str
    k_coordinates: tuple[str, ...]
    wyckoff_letter: str
    orbit_id: str = ""
    site_irrep: str | None = None
    copy_index: int | None = None
    component_index: int | None = None
    component_label: str | None = None
    source: ModeIdentitySource = "unresolved"
    status: ModeIdentityStatus = "unresolved"
    reason: str | None = None

    @property
    def display_site_irrep(self) -> str | None:
        return None if self.site_irrep is None else (self.site_irrep if self.copy_index is None else f"{self.site_irrep}_{self.copy_index}")

    @property
    def stable_token(self) -> str:
        payload = {
            "parent_sg": self.parent_sg, "global_irrep": self.global_irrep, "k_coordinates": self.k_coordinates,
            "wyckoff_letter": self.wyckoff_letter, "orbit_id": self.orbit_id, "site_irrep": self.site_irrep,
            "copy_index": self.copy_index, "component_index": self.component_index,
        }
        return f"mode-{_payload_digest(payload)[:20]}"

    @classmethod
    def unresolved(cls, *, parent_sg: int, global_irrep: str, k_coordinates: tuple[str, ...], wyckoff_letter: str, orbit_id: str = "", reason: str) -> ModeIdentity:
        return cls(parent_sg, global_irrep, k_coordinates, wyckoff_letter, orbit_id=orbit_id, source="unresolved", status="unresolved", reason=reason)


def validate_microscopic_mode_source(
    identity: ModeIdentity, provenance: MicroscopicColumnProvenance, *, mode_id: str | None = None, require_resolved_provenance: bool = False,
) -> None:
    if not isinstance(identity, ModeIdentity) or not isinstance(provenance, MicroscopicColumnProvenance):
        raise ValueError("microscopic column requires ModeIdentity and MicroscopicColumnProvenance")
    if identity.source != "iso_microscopic" or identity.status != "verified" or identity.reason is not None:
        raise ValueError("microscopic mode identity is not verified")
    if identity.parent_sg <= 0 or len(identity.k_coordinates) != 3 or any(not str(v).strip() for v in identity.k_coordinates):
        raise ValueError("verified microscopic mode identity requires parent space group and exact 3-component k point")
    try:
        tuple(Fraction(str(v).strip()) for v in identity.k_coordinates)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError("verified microscopic mode identity requires exact rational k coordinates") from exc
    for val, what in (
        (identity.global_irrep, "a global irrep"), (identity.wyckoff_letter, "a Wyckoff letter"),
        (identity.orbit_id, "a physical orbit ID"), (identity.site_irrep, "a site irrep"),
        (identity.component_label, "a component label"),
    ):
        if not str(val or "").strip():
            raise ValueError(f"verified microscopic mode identity requires {what}")
    if identity.component_index is None or identity.component_index < 0:
        raise ValueError("verified microscopic mode identity requires a component index")
    if mode_id is not None and str(mode_id) != identity.stable_token:
        raise ValueError("microscopic mode ID does not match its scientific identity")
    if (identity.parent_sg != provenance.source_parent_sg or identity.k_coordinates != provenance.source_k_coordinates
            or identity.component_index != provenance.source_column_index or identity.global_irrep != provenance.query_irrep_label
            or identity.global_irrep != provenance.source_global_irrep or identity.wyckoff_letter != provenance.source_wyckoff_letter
            or identity.site_irrep != provenance.source_site_irrep):
        raise ValueError("microscopic mode identity and source provenance disagree")
    if require_resolved_provenance and provenance.unresolved_fields:
        raise ValueError("microscopic source provenance remains unresolved: " + ", ".join(provenance.unresolved_fields))


@dataclass(frozen=True)
class ModeSubspaceValidation:
    matched: bool
    reference_rank: int
    candidate_rank: int
    minimum_principal_cosine: float
    reason: str = ""


@dataclass(frozen=True)
class SignedColumnAlignment:
    matched: bool
    canonical_rank: int
    current_rank: int
    canonical_to_current: tuple[int, ...] = ()
    current_over_canonical_scales: tuple[float, ...] = ()
    cartesian_residuals: tuple[float, ...] = ()
    maximum_cartesian_residual: float = 0.0
    reason: str = ""


@dataclass(frozen=True)
class SiteIrrepProjector:
    label: str
    matrix: ExactMatrix3
    rank: int
    character_norm: Fraction


@dataclass(frozen=True)
class IsoPointOperationCatalog:
    """The 72 ISO point-operation labels and exact matrices in ``data_space``."""

    labels: tuple[str, ...]
    matrices: tuple[ExactMatrix3, ...]
    source_sha256: str

    @classmethod
    def from_data_space(cls, path: str | Path) -> IsoPointOperationCatalog:
        raw = Path(path).read_bytes()
        text = raw.decode("utf-8")

        def _section(start: str, end: str) -> str:
            m = re.search(rf"(?ms)^{re.escape(start)}\s*$\n(.*?)^{re.escape(end)}\s*$", text)
            if m is None:
                raise ValueError(f"missing data_space section {start!r}")
            return m.group(1)

        labels = tuple(v.strip() for v in re.findall(r'"([^"]*)"', _section("point_op_label", "point_op_label_stokes")))
        values = tuple(int(v) for v in re.findall(r"[-+]?\d+", _section("ipoint_op", "ipoint_op_mlt")))
        if len(labels) != 72 or len(values) != 72 * 9:
            raise ValueError(f"expected 72 point-operation labels and 648 entries, found {len(labels)} and {len(values)}")
        matrices: list[ExactMatrix3] = []
        for off in range(0, len(values), 9):
            c = values[off:off + 9]
            mat: ExactMatrix3 = tuple(tuple(Fraction(v) for v in c[r:r + 3]) for r in (0, 3, 6))  # type: ignore[assignment]
            if abs(_determinant3(mat)) != 1:
                raise ValueError("data_space point operation is not unimodular")
            matrices.append(mat)
        return cls(labels, tuple(matrices), hashlib.sha256(raw).hexdigest())

    def matrix_for_label(self, label: str) -> ExactMatrix3:
        matches = [m for c, m in zip(self.labels, self.matrices, strict=True) if c == label]
        if not matches:
            raise KeyError(f"unknown ISO point-operation label {label!r}")
        if any(m != matches[0] for m in matches[1:]):
            raise ValueError(f"ambiguous ISO point-operation label {label!r}")
        return matches[0]


def _rank(matrix: ExactMatrix3) -> int:
    _, pivots = rational_rref(matrix)
    return len(pivots)


def build_site_irrep_projectors(table: OrientedSiteCharacterTable, catalog: IsoPointOperationCatalog) -> tuple[SiteIrrepProjector, ...]:
    """Build exact polar-vector projectors for ISO physically irreducible real irreps."""
    matrices = tuple(catalog.matrix_for_label(op.point_operation) for op in table.operations)
    m2i = {m: i for i, m in enumerate(matrices)}
    if len(m2i) != len(matrices):
        raise ValueError("site point group contains duplicate rotation matrices")
    ident = _identity3()
    zero_mat: ExactMatrix3 = ((Fraction(0),) * 3,) * 3
    if ident not in m2i:
        raise ValueError("site point group is missing the identity")
    products = []
    inverses = []
    for left in matrices:
        try:
            row = tuple(m2i[_matmul(left, right)] for right in matrices)
        except KeyError as error:
            raise ValueError("site point group is not closed under multiplication") from error
        if m2i[ident] not in row:
            raise ValueError("site point group is not closed under inverses")
        inverses.append(row.index(m2i[ident]))
        products.append(row)

    order = Fraction(len(matrices))
    projectors: list[SiteIrrepProjector] = []
    for index, ir in enumerate(table.irreps):
        # Necessary checks on the characters themselves (main proof, sec:realcount).
        # A malformed irrep may have zero overlap with every polar vector.
        chi = ir.characters
        dim = chi[m2i[ident]]
        if dim <= 0 or any(x.denominator != 1 or abs(x) > dim for x in chi):
            raise ValueError(f"site irrep {ir.label!r} has an invalid rational character")
        if any(chi[i] != chi[j] for i, j in enumerate(inverses)) or any(
            chi[k] != chi[products[j][i]]
            for i, row in enumerate(products) for j, k in enumerate(row)
        ):
            raise ValueError(f"site irrep {ir.label!r} is not a real class function")
        cnorm = sum(v * v for v in chi) / order
        indicator = sum(chi[row[i]] for i, row in enumerate(products)) / order
        if (cnorm, indicator) not in {(1, 1), (2, 0), (4, -2)} or dim % cnorm:
            raise ValueError(f"site irrep {ir.label!r} has inconsistent real character invariants")
        for previous in table.irreps[:index]:
            if ir.label == previous.label or sum(a * b for a, b in zip(chi, previous.characters, strict=True)):
                raise ValueError(f"site irrep {ir.label!r} has a duplicate label or nonorthogonal characters")
        coeff = dim / (cnorm * order)
        proj: ExactMatrix3 = tuple(
            tuple(sum((coeff * ir.characters[inverses[i]] * m[r][c] for i, m in enumerate(matrices)), Fraction(0)) for c in range(3))
            for r in range(3)
        )  # type: ignore[assignment]
        if _matmul(proj, proj) != proj:
            raise ValueError(f"site-irrep projector {ir.label!r} is not idempotent")
        projectors.append(SiteIrrepProjector(ir.label, proj, _rank(proj), cnorm))

    nonzero = [p for p in projectors if p.rank]
    for i, left in enumerate(nonzero):
        if any(_matmul(left.matrix, right.matrix) != zero_mat for right in nonzero[i + 1:]):
            raise ValueError("site-irrep projectors are not pairwise disjoint")
    total: ExactMatrix3 = tuple(
        tuple(sum((p.matrix[r][c] for p in nonzero), Fraction(0)) for c in range(3)) for r in range(3)
    )  # type: ignore[assignment]
    if total != ident:
        raise ValueError("polar-vector site-irrep projectors do not resolve the identity")
    return tuple(projectors)


def _flatten_cart_columns(items: Sequence[np.ndarray], lattice: np.ndarray) -> list[np.ndarray]:
    atom_count: int | None = None
    out: list[np.ndarray] = []
    for item in items:
        arr = np.asarray(item, dtype=float)
        if arr.ndim != 2 or arr.shape[1] != 3 or not np.all(np.isfinite(arr)):
            raise ValueError("each mode column must be one finite (n_atoms, 3) array")
        if atom_count is None:
            atom_count = arr.shape[0]
        elif arr.shape[0] != atom_count:
            raise ValueError("all mode columns must use one atom ordering")
        out.append((arr @ lattice).reshape(-1))
    return out


def validate_signed_cartesian_columns(
    canonical: Sequence[np.ndarray], current: Sequence[np.ndarray], lattice: np.ndarray, *, rtol: float = 1e-8, atol: float = 1e-10,
) -> SignedColumnAlignment:
    lat = np.asarray(lattice, dtype=float)
    if lat.shape != (3, 3) or not np.all(np.isfinite(lat)) or abs(float(np.linalg.det(lat))) <= np.finfo(float).eps:
        raise ValueError("lattice must be one finite nonsingular 3x3 matrix")
    if not (np.isfinite(rtol) and rtol > 0 and np.isfinite(atol) and atol > 0):
        raise ValueError("column-alignment tolerances must be finite and positive")
    if not canonical or not current:
        return SignedColumnAlignment(False, 0, 0, reason="empty_column_set")
    if len(canonical) != len(current):
        return SignedColumnAlignment(False, 0, 0, reason="column_count_mismatch")

    c_vecs, cur_vecs = _flatten_cart_columns(canonical, lat), _flatten_cart_columns(current, lat)
    if c_vecs[0].shape != cur_vecs[0].shape:
        raise ValueError("all mode columns must use one atom ordering")

    def _svd_rank(mat: np.ndarray) -> int:
        sv = np.linalg.svd(mat, compute_uv=False)
        return int(np.count_nonzero(sv > max(atol, rtol * (float(sv[0]) if sv.size else 0.0))))

    c_rank, cur_rank = _svd_rank(np.column_stack(c_vecs)), _svd_rank(np.column_stack(cur_vecs))
    if c_rank != len(c_vecs):
        return SignedColumnAlignment(False, c_rank, cur_rank, reason="canonical_columns_not_independent")
    if cur_rank != len(cur_vecs):
        return SignedColumnAlignment(False, c_rank, cur_rank, reason="current_columns_not_independent")

    matches: list[list[tuple[int, float, float]]] = []
    for cv in c_vecs:
        n2 = float(cv @ cv)
        if n2 <= atol * atol:
            return SignedColumnAlignment(False, c_rank, cur_rank, reason="canonical_zero_column")
        cn = math.sqrt(n2)
        cands = []
        for idx, xv in enumerate(cur_vecs):
            sc = float((cv @ xv) / n2)
            if not np.isfinite(sc) or abs(sc) * cn <= atol:
                continue
            res = float(np.linalg.norm(xv - sc * cv))
            if res <= atol + rtol * max(float(np.linalg.norm(xv)), abs(sc) * cn):
                cands.append((idx, sc, res))
        matches.append(cands)
    if any(not c for c in matches):
        return SignedColumnAlignment(False, c_rank, cur_rank, reason="non_diagonal_column_mixing")
    if any(len(c) != 1 for c in matches):
        return SignedColumnAlignment(False, c_rank, cur_rank, reason="non_unique_scalar_column_mapping")
    mapping = tuple(c[0][0] for c in matches)
    if len(set(mapping)) != len(mapping):
        return SignedColumnAlignment(False, c_rank, cur_rank, reason="non_bijective_scalar_column_mapping")
    scales, resids = tuple(c[0][1] for c in matches), tuple(c[0][2] for c in matches)
    return SignedColumnAlignment(True, c_rank, cur_rank, mapping, scales, resids, max(resids, default=0.0))


def validate_cartesian_subspaces(
    reference: list[np.ndarray] | tuple[np.ndarray, ...], candidate: list[np.ndarray] | tuple[np.ndarray, ...],
    lattice: np.ndarray, *, rtol: float = 1e-8, atol: float = 1e-10,
) -> ModeSubspaceValidation:
    lat = np.asarray(lattice, dtype=float)
    if lat.shape != (3, 3) or not np.all(np.isfinite(lat)):
        raise ValueError("lattice must be a finite 3x3 matrix")
    lvecs, rvecs = _flatten_cart_columns(reference, lat), _flatten_cart_columns(candidate, lat)
    left = np.column_stack(lvecs) if lvecs else np.zeros((0, 0), dtype=float)
    right = np.column_stack(rvecs) if rvecs else np.zeros((0, 0), dtype=float)
    if left.size == 0 and right.size == 0:
        return ModeSubspaceValidation(True, 0, 0, 1.0)
    if left.shape[0] != right.shape[0]:
        return ModeSubspaceValidation(False, 0, 0, 0.0, "atom_dimension_mismatch")

    def _basis(mat: np.ndarray) -> tuple[np.ndarray, int]:
        if mat.size == 0:
            return np.zeros((mat.shape[0], 0)), 0
        u, sv, _ = np.linalg.svd(mat, full_matrices=False)
        rk = int(np.count_nonzero(sv > max(atol, rtol * (float(sv[0]) if sv.size else 0.0))))
        return u[:, :rk], rk

    ql, rl = _basis(left)
    qr, rr = _basis(right)
    if rl != rr:
        return ModeSubspaceValidation(False, rl, rr, 0.0, "rank_mismatch")
    if rl == 0:
        return ModeSubspaceValidation(True, 0, 0, 1.0)
    cos = np.linalg.svd(ql.T @ qr, compute_uv=False)
    minimum = float(np.min(cos)) if cos.size else 0.0
    matched = minimum >= 1.0 - max(rtol * 10.0, 1e-10)
    return ModeSubspaceValidation(matched, rl, rr, minimum, "" if matched else "principal_angle_mismatch")


__all__ = [
    "ExactMatrix3", "ExactVector", "InvariantDirection", "IsoPointOperationCatalog",
    "MacroscopicTensorBasis", "MacroscopicTensorBlock", "MicroscopicColumnProvenance",
    "MicroscopicVectorBlock", "MicroscopicVectorRow", "ModeIdentity", "ModeIdentityFailure",
    "ModeSubspaceValidation", "OrientedSiteCharacterTable", "SignedColumnAlignment",
    "SiteIrrepCharacter", "SiteIrrepProjector", "SiteOperation", "SymbolicTensorComponent",
    "build_site_irrep_projectors", "microscopic_atom_order_id", "microscopic_float_column_digest",
    "validate_cartesian_subspaces", "validate_microscopic_mode_source", "validate_signed_cartesian_columns",
]
