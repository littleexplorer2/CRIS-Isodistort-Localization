"""Validated, shared contract for all displacive-mode export writers."""

from __future__ import annotations

import math
from collections.abc import Mapping
from copy import deepcopy
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from numbers import Integral
from types import MappingProxyType

import numpy as np
import spglib
from pymatgen.core import IStructure, Lattice, Structure

from backend.utils.lattice import (
    RationalMatrix,
    as_fraction,
    centering_multiplicity,
    centering_primitive_matrix,
    chemical_signature as _chemical_signature,
    determinant,
    inverse,
    is_integral,
    matrix_key,
    multiply,
    rational_matrix,
)
from backend.utils.opd_format import _centering_letter

from .cif_displacive_model import (
    DisplaciveCifModel,
    DisplaciveModelError,
    ExactSeitzOperation,
)


def _fail(code: str, message: str) -> None:
    raise DisplaciveModelError(code, message)


def _check_int(value: object, *, lo: int | None = None, hi: int | None = None, code: str, msg: str) -> int:
    if isinstance(value, bool) or not isinstance(value, Integral):
        _fail(code, msg)
    parsed = int(value)
    if (lo is not None and parsed < lo) or (hi is not None and parsed > hi):
        _fail(code, msg)
    return parsed


def _periodic_cartesian_residual(first: np.ndarray, second: np.ndarray, lattice: np.ndarray) -> float:
    a, b = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
    if a.shape != b.shape:
        raise ValueError("periodic coordinate arrays must have matching shapes")
    if a.size == 0:
        return 0.0
    lat = np.asarray(lattice, dtype=float)
    delta = b - a
    delta -= np.rint(delta)
    max_naive = float(np.max(np.linalg.norm(delta @ lat, axis=-1)))
    try:
        inv_norm = float(np.linalg.norm(np.linalg.inv(lat), ord=2))
    except np.linalg.LinAlgError:
        inv_norm = float("inf")
    if max_naive * inv_norm < 0.45:
        return max_naive
    pl = Lattice(lat)
    return max(float(pl.get_distance_and_image(c1, c2)[0]) for c1, c2 in zip(a, b, strict=True))


def _snapshot_structure(structure: Structure | IStructure) -> IStructure:
    if not isinstance(structure, (Structure, IStructure)):
        _fail("invalid_structure_snapshot", "export structures must be pymatgen structures")
    return IStructure(
        lattice=structure.lattice,
        species=[s.species for s in structure],
        coords=np.asarray(structure.frac_coords, dtype=float),
        charge=structure.charge,
        coords_are_cartesian=False,
        site_properties=deepcopy(structure.site_properties),
        labels=[s.label for s in structure],
        properties=deepcopy(structure.properties),
    )


def _require_full_single_species(structure: IStructure, description: str) -> None:
    for i, site in enumerate(structure):
        items = tuple(site.species.items())
        if len(items) != 1 or Fraction(str(float(items[0][1]))) != 1:
            _fail("unsupported_site_occupancy", f"{description} site {i} must contain one fully occupied species")


def _exact_origin(values) -> tuple[Fraction, Fraction, Fraction]:
    if len(values) != 3:
        _fail("invalid_parent_child_origin", "parent-to-child origin must contain three values")
    try:
        return tuple(as_fraction(v) for v in values)  # type: ignore[return-value]
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        raise DisplaciveModelError("invalid_parent_child_origin", "parent-to-child origin must be an exact finite rational vector") from exc


def _exact_integer_translation(values) -> tuple[int, int, int]:
    if len(values) != 3:
        _fail("invalid_parent_child_atom_mapping", "parent-cell translation must contain three integer values")
    try:
        parsed = tuple(as_fraction(v) for v in values)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        raise DisplaciveModelError("invalid_parent_child_atom_mapping", "parent-cell translation must contain three exact integer values") from exc
    if any(v.denominator != 1 for v in parsed):
        _fail("invalid_parent_child_atom_mapping", "parent-cell translation must contain three exact integer values")
    return tuple(int(v) for v in parsed)  # type: ignore[return-value]


def _affine_embedding_id(parent_sg: int, basis: RationalMatrix, origin: tuple[Fraction, Fraction, Fraction]) -> str:
    payload = (int(parent_sg), matrix_key(basis), tuple((v.numerator, v.denominator) for v in origin))
    return f"parent-child-affine-v1:{sha256(repr(payload).encode('ascii')).hexdigest()}"


def _centering_multiplicity(space_group_number: int) -> int:
    return centering_multiplicity(_centering_letter(int(space_group_number)))


def _database_seitz_operations(hall_number: int) -> tuple[ExactSeitzOperation, ...]:
    db = spglib.get_symmetry_from_database(int(hall_number))
    if db is None:
        _fail("invalid_target_hall_setting", f"Hall number {hall_number} has no spglib symmetry database entry")
    return tuple(ExactSeitzOperation.from_values(r, t) for r, t in zip(db["rotations"], db["translations"], strict=True))


def _hall_centering_multiplicity(hall_number: int) -> int:
    ident = rational_matrix(((1, 0, 0), (0, 1, 0), (0, 0, 1)))
    return sum(op.rotation == ident for op in _database_seitz_operations(hall_number))


def _validate_emitted_space_group(
    operations: tuple[ExactSeitzOperation, ...],
    *,
    model_centering_index: int,
    target_space_group_number: int,
    target_hall_number: int | None,
) -> None:
    expected_centering = _centering_multiplicity(target_space_group_number) if target_hall_number is None else _hall_centering_multiplicity(target_hall_number)
    if int(model_centering_index) != expected_centering:
        _fail("target_centering_mismatch", f"emitted Seitz centering {model_centering_index} != expected {expected_centering}")
    rots = np.asarray([op.rotation for op in operations], dtype=np.intc)
    trs = np.asarray([op.translation for op in operations], dtype=float)
    identified = spglib.get_spacegroup_type_from_symmetry(rots, trs, symprec=1.0e-8)
    if identified is None:
        _fail("unrecognized_emitted_space_group", "spglib could not identify the complete emitted exact Seitz group")
    if int(identified.number) != int(target_space_group_number):
        _fail("target_space_group_type_mismatch", f"emitted Seitz group is SG {identified.number}, not {target_space_group_number}")
    if target_hall_number is not None:
        expected_keys = {op.key for op in _database_seitz_operations(target_hall_number)}
        if {op.key for op in operations} != expected_keys:
            _fail("target_space_group_setting_mismatch", f"emitted exact Seitz operations do not match Hall setting {target_hall_number}")


@dataclass(frozen=True)
class ParentChildSiteMapping:
    """Explicit parent-site image in the emitted reference child cell."""

    child_atom_id: str
    parent_site_index: int
    parent_orbit_id: str
    parent_cell_translation: tuple[int, int, int]

    def __post_init__(self) -> None:
        cid, oid = str(self.child_atom_id).strip(), str(self.parent_orbit_id).strip()
        if not cid or not oid:
            _fail("invalid_parent_child_atom_mapping", "parent-child mapping requires nonempty child-atom and parent-orbit IDs")
        pidx = _check_int(self.parent_site_index, lo=0, code="invalid_parent_child_atom_mapping", msg="parent-site index must be a nonnegative integer")
        tr = _exact_integer_translation(self.parent_cell_translation)
        object.__setattr__(self, "child_atom_id", cid)
        object.__setattr__(self, "parent_site_index", pidx)
        object.__setattr__(self, "parent_orbit_id", oid)
        object.__setattr__(self, "parent_cell_translation", tr)


@dataclass(frozen=True)
class ExactParentChildEmbedding:
    """Exact lattice, origin and atom-image embedding shared by every writer."""

    parent_structure: Structure | IStructure
    parent_space_group_number: int
    basis: RationalMatrix
    origin: tuple[Fraction, Fraction, Fraction]
    atom_mappings: tuple[ParentChildSiteMapping, ...]
    embedding_id: str = ""

    def __post_init__(self) -> None:
        parent = _snapshot_structure(self.parent_structure)
        _require_full_single_species(parent, "parent")
        number = _check_int(self.parent_space_group_number, lo=1, hi=230, code="invalid_parent_space_group", msg="parent SG must be 1..230")
        try:
            basis = rational_matrix(self.basis)
        except (TypeError, ValueError, ZeroDivisionError) as exc:
            raise DisplaciveModelError("invalid_parent_child_basis", "parent-to-child basis must be an exact nonsingular 3x3 matrix") from exc
        origin = _exact_origin(self.origin)
        try:
            mappings = tuple(self.atom_mappings)
        except TypeError as exc:
            raise DisplaciveModelError("invalid_parent_child_atom_mapping", "parent-child atom mappings must be a finite immutable sequence") from exc
        if not mappings or any(not isinstance(m, ParentChildSiteMapping) for m in mappings):
            _fail("invalid_parent_child_atom_mapping", "parent-child atom mappings must contain explicit mapping records")
        if len({m.child_atom_id for m in mappings}) != len(mappings):
            _fail("invalid_parent_child_atom_mapping", "every emitted child atom must occur in the parent-child mapping exactly once")
        if any(m.parent_site_index >= len(parent) for m in mappings):
            _fail("invalid_parent_child_atom_mapping", "parent-child mapping references a parent-site index outside the parent structure")
        parent_prim = centering_primitive_matrix(_centering_letter(number))
        relative = multiply(basis, inverse(parent_prim))
        if not is_integral(relative):
            _fail("invalid_parent_child_translation_lattice", "child conventional lattice is not a sublattice of parent primitive lattice")
        t_idx = abs(determinant(relative))
        if t_idx.denominator != 1 or t_idx < 1:
            _fail("invalid_parent_child_translation_lattice", "parent/child conventional translation quotient has no positive finite integer index")
        emb_id = str(self.embedding_id).strip() or _affine_embedding_id(number, basis, origin)
        object.__setattr__(self, "parent_structure", parent)
        object.__setattr__(self, "parent_space_group_number", number)
        object.__setattr__(self, "basis", basis)
        object.__setattr__(self, "origin", origin)
        object.__setattr__(self, "atom_mappings", mappings)
        object.__setattr__(self, "embedding_id", emb_id)
        object.__setattr__(self, "_conventional_translation_index", int(t_idx))
        object.__setattr__(self, "_parent_primitive_lattice", parent_prim)

    @property
    def conventional_translation_index(self) -> int:
        return int(self._conventional_translation_index)

    @property
    def parent_primitive_lattice(self) -> RationalMatrix:
        return self._parent_primitive_lattice

    def expected_reference_lattice(self) -> np.ndarray:
        return np.asarray(self.basis, dtype=float) @ np.asarray(self.parent_structure.lattice.matrix, dtype=float)

    def validate_reference_lattice(self, reference: Structure | IStructure, *, tolerance_angstrom: float) -> None:
        if not np.allclose(np.asarray(reference.lattice.matrix, dtype=float), self.expected_reference_lattice(), rtol=2.0e-12, atol=float(tolerance_angstrom)):
            _fail("parent_child_lattice_mismatch", "reference child lattice != basis @ parent lattice")

    def validate_subgroup(self, subgroup) -> None:
        try:
            sg_basis = rational_matrix(subgroup.basis_vectors)
            sg_origin = _exact_origin(subgroup.origin)
        except DisplaciveModelError:
            raise
        except (AttributeError, TypeError, ValueError, ZeroDivisionError) as exc:
            raise DisplaciveModelError("subgroup_embedding_mismatch", "subgroup lacks validated exact basis and origin") from exc
        if sg_basis != self.basis or sg_origin != self.origin:
            _fail("subgroup_embedding_mismatch", "subgroup basis/origin differs from the validated parent-to-child embedding")
        try:
            sg_parent = int(getattr(subgroup, "parent_sg", 0) or 0)
        except (TypeError, ValueError) as exc:
            raise DisplaciveModelError("subgroup_embedding_mismatch", "subgroup parent space group is not a valid integer") from exc
        if sg_parent != self.parent_space_group_number:
            _fail("subgroup_embedding_mismatch", "subgroup parent space group differs from the validated embedding")
        supplied = str(
            getattr(subgroup, "_displacive_embedding_id", "")
            or getattr(subgroup, "method3_embedding_id", "")
            or getattr(subgroup, "embedding_id", "")
            or ""
        ).strip() or _affine_embedding_id(sg_parent, sg_basis, sg_origin)
        if supplied != self.embedding_id:
            _fail("subgroup_embedding_mismatch", "subgroup embedding identity differs from the validated parent-child embedding")


@dataclass(frozen=True, init=False)
class DisplaciveSubgroupIdentity:
    """Complete immutable scientific identity bound to one export contract."""

    context_kind: str
    irrep_label: str | None
    opd_symbol: str | None
    primary_direction_selector: str | None
    size: int
    parent_space_group_number: int
    target_space_group_number: int
    target_hall_number: int | None
    basis: RationalMatrix
    origin: tuple[Fraction, Fraction, Fraction]
    embedding_id: str

    def __init__(
        self,
        embedding: ExactParentChildEmbedding,
        *,
        irrep_label: str | None,
        opd_symbol: str | None,
        primary_direction_selector: str | None,
        target_space_group_number: int,
        target_hall_number: int | None = None,
        context_kind: str = "single_irrep",
    ) -> None:
        if not isinstance(embedding, ExactParentChildEmbedding):
            _fail("invalid_subgroup_identity", "subgroup identity must be bound to an exact parent-child embedding")
        kind = str(context_kind).strip()
        irrep = None if irrep_label is None else str(irrep_label).strip()
        opd = None if opd_symbol is None else str(opd_symbol).strip()
        dsel = None if primary_direction_selector is None else str(primary_direction_selector).strip()
        if kind not in {"single_irrep", "exact_fixed_space"}:
            _fail("invalid_subgroup_identity", "subgroup identity has an unknown context kind")
        if kind == "single_irrep" and (not irrep or not opd or not str(dsel or "").startswith("VECTOR,")):
            _fail("invalid_subgroup_identity", "single-irrep subgroup identity requires explicit irrep, OPD and exact VECTOR direction")
        if kind == "exact_fixed_space" and any(v is not None for v in (irrep_label, opd_symbol, primary_direction_selector)):
            _fail("invalid_subgroup_identity", "exact-fixed-space subgroup identity cannot claim one primary irrep, OPD, or VECTOR direction")
        target = _check_int(target_space_group_number, lo=1, hi=230, code="invalid_subgroup_identity", msg="target SG must be 1..230")
        hall: int | None = None
        if target_hall_number is not None:
            hall = _check_int(target_hall_number, lo=1, hi=530, code="invalid_target_hall_setting", msg="target Hall number must be 1..530")
            ht = spglib.get_spacegroup_type(hall)
            if ht is None or int(ht.number) != target:
                _fail("invalid_target_hall_setting", f"Hall number {hall} does not belong to target space group {target}")
        child_centering = _centering_multiplicity(target) if hall is None else _hall_centering_multiplicity(hall)
        t_idx = embedding.conventional_translation_index
        if t_idx % child_centering or t_idx // child_centering < 1:
            _fail("invalid_subgroup_size", "parent/child translation index is incompatible with target-cell centering")
        for k, v in (
            ("context_kind", kind), ("irrep_label", irrep), ("opd_symbol", opd),
            ("primary_direction_selector", dsel), ("size", t_idx // child_centering),
            ("parent_space_group_number", embedding.parent_space_group_number),
            ("target_space_group_number", target), ("target_hall_number", hall),
            ("basis", embedding.basis), ("origin", embedding.origin), ("embedding_id", embedding.embedding_id),
        ):
            object.__setattr__(self, k, v)

    def validate_subgroup(self, subgroup, embedding: ExactParentChildEmbedding) -> None:
        embedding.validate_subgroup(subgroup)
        try:
            actual = (
                str(getattr(subgroup, "irrep_label", "") or "").strip(),
                str(getattr(subgroup, "opd_symbol", "") or "").strip(),
                int(getattr(subgroup, "size", 0) or 0),
                int(getattr(subgroup, "parent_sg", 0) or 0),
                int(getattr(subgroup, "space_group_number", 0) or 0),
            )
        except (TypeError, ValueError) as exc:
            raise DisplaciveModelError("subgroup_identity_mismatch", "subgroup scientific identity contains a non-integer SG or size field") from exc
        if actual[2:] != (self.size, self.parent_space_group_number, self.target_space_group_number):
            _fail("subgroup_identity_mismatch", "subgroup size/parent SG/target SG differs from the validated export identity")
        if self.context_kind == "single_irrep":
            if actual[:2] != (self.irrep_label, self.opd_symbol):
                _fail("subgroup_identity_mismatch", "subgroup primary irrep/OPD differs from the validated export identity")
            try:
                from backend.wrappers.iso_wrapper import IsoWrapper  # noqa: PLC0415
                actual_dir = IsoWrapper._direction_vector_selector(str(getattr(subgroup, "opd_dir_raw", "") or ""))
            except ValueError as exc:
                raise DisplaciveModelError("subgroup_identity_mismatch", "subgroup exact OPD direction is missing or invalid") from exc
            if actual_dir != self.primary_direction_selector:
                _fail("subgroup_identity_mismatch", "subgroup exact OPD direction differs from the validated primary VECTOR selector")
        elif (
            actual[:2] != ("", "")
            or any((
                str(getattr(subgroup, "k_point_label", "") or "").strip(),
                tuple(getattr(subgroup, "k_coordinates", ()) or ()),
                tuple(getattr(subgroup, "k_parameters", ()) or ()),
                str(getattr(subgroup, "k_active_raw", "") or "").strip(),
                str(getattr(subgroup, "opd_dir_raw", "") or "").strip(),
                tuple(getattr(subgroup, "opd_vector", ()) or ()),
            ))
            or str(getattr(subgroup, "method3_route_resolution", "")) != "exact_fixed_space"
        ):
            _fail("subgroup_identity_mismatch", "exact-fixed-space subgroup incorrectly claims a primary route")


def _translation_lattice_residual(vec: np.ndarray, t_lat: RationalMatrix, p_cart: np.ndarray) -> float:
    lat = np.asarray(t_lat, dtype=float)
    v = np.asarray(vec, dtype=float)
    rem = v - np.rint(v @ np.linalg.inv(lat)) @ lat
    return float(np.linalg.norm(rem @ p_cart))


def _parent_translation_classes(parent: IStructure, prim_lat: RationalMatrix, *, tolerance_angstrom: float) -> tuple[tuple[int, ...], ...]:
    coords = np.asarray(parent.frac_coords, dtype=float)
    p_cart = np.asarray(parent.lattice.matrix, dtype=float)
    sigs = [_chemical_signature(s) for s in parent]
    remaining = set(range(len(parent)))
    classes: list[tuple[int, ...]] = []
    while remaining:
        rep = min(remaining)
        members = tuple(
            i for i in sorted(remaining)
            if sigs[i] == sigs[rep] and _translation_lattice_residual(coords[i] - coords[rep], prim_lat, p_cart) <= tolerance_angstrom
        )
        remaining.difference_update(members)
        classes.append(members)
    return tuple(classes)


def _validate_parent_child_site_mapping(*, embedding: ExactParentChildEmbedding, atoms: tuple, atom_owner: Mapping[str, str], tolerance_angstrom: float) -> None:
    atom_by_id = {a.atom_id: a for a in atoms}
    mappings = embedding.atom_mappings
    if {m.child_atom_id for m in mappings} != set(atom_by_id):
        _fail("parent_child_atom_mapping_mismatch", "parent-child mapping must cover the validated child atom order exactly")
    parent = embedding.parent_structure
    p_coords = np.asarray(parent.frac_coords, dtype=float)
    p_lat = np.asarray(parent.lattice.matrix, dtype=float)
    basis = np.asarray(embedding.basis, dtype=float)
    origin = np.asarray(embedding.origin, dtype=float)
    by_parent: dict[int, list[ParentChildSiteMapping]] = {}
    for m in mappings:
        atom = atom_by_id[m.child_atom_id]
        if m.parent_orbit_id != atom_owner[m.child_atom_id]:
            _fail("parent_child_orbit_mapping_mismatch", f"child atom {m.child_atom_id!r} orbit mismatch")
        if atom.chemical_signature != _chemical_signature(parent[m.parent_site_index]):
            _fail("parent_child_chemistry_mismatch", f"child atom {m.child_atom_id!r} chemistry differs from mapped parent site")
        by_parent.setdefault(m.parent_site_index, []).append(m)

    expected_cosets = embedding.conventional_translation_index
    for p_class in _parent_translation_classes(parent, embedding.parent_primitive_lattice, tolerance_angstrom=tolerance_angstrom):
        c_maps = [m for pi in p_class for m in by_parent.get(pi, ())]
        if len(c_maps) != expected_cosets:
            _fail("incomplete_parent_child_translation_cosets", f"expected {expected_cosets} translation cosets, found {len(c_maps)}")
        if len({m.parent_orbit_id for m in c_maps}) != 1:
            _fail("parent_child_orbit_mapping_mismatch", "one primitive parent-site class cannot be split across physical parent orbits")
        rep = p_class[0]
        offsets: list[np.ndarray] = []
        for m in c_maps:
            off = p_coords[m.parent_site_index] + np.asarray(m.parent_cell_translation, dtype=float) - p_coords[rep]
            if _translation_lattice_residual(off, embedding.parent_primitive_lattice, p_lat) > tolerance_angstrom:
                _fail("invalid_parent_child_translation_cosets", "mapped parent images are not translations of one primitive parent site")
            if any(_translation_lattice_residual(off - prev, embedding.basis, p_lat) <= tolerance_angstrom for prev in offsets):
                _fail("duplicate_parent_child_translation_coset", "parent-child mapping repeats a translation coset in the emitted child cell")
            offsets.append(off)

    child_fracs = np.asarray([[float(v) for v in atom_by_id[m.child_atom_id].frac] for m in mappings], dtype=float)
    mapped_p = np.asarray([p_coords[m.parent_site_index] + np.asarray(m.parent_cell_translation, dtype=float) for m in mappings], dtype=float)
    residuals = np.linalg.norm(((child_fracs @ basis + origin) - mapped_p) @ p_lat, axis=1)
    if float(np.max(residuals)) > tolerance_angstrom:
        bad = mappings[int(np.argmax(residuals))].child_atom_id
        _fail("parent_child_coordinate_mismatch", f"child atom {bad!r} does not satisfy x_parent = x_child @ B + q")


@dataclass(frozen=True)
class ParentOrbitType:
    """Exact relation between one parent orbit and one IsoVIZ atom type."""

    type_index: int
    type_label: str
    child_atom_ids: tuple[str, ...]

    def __post_init__(self) -> None:
        idx = _check_int(self.type_index, lo=1, code="invalid_parent_orbit_type", msg="parent-orbit type index must be a positive integer")
        label = str(self.type_label).strip()
        ids = tuple(str(v).strip() for v in self.child_atom_ids)
        if not label or not ids or any(not v for v in ids) or len(set(ids)) != len(ids):
            _fail("invalid_parent_orbit_type", "parent-orbit type requires nonempty label and unique nonempty child atom IDs")
        object.__setattr__(self, "type_index", idx)
        object.__setattr__(self, "type_label", label)
        object.__setattr__(self, "child_atom_ids", ids)


@dataclass(frozen=True)
class DisplaciveExportMode:
    """One writer-ready mode in the shared atom order and child frame."""

    key: str
    label: str
    global_irrep_label: str
    mode_id: str
    column_index: int
    parent_orbit_id: str
    parent_type_index: int
    parent_type_label: str
    raw_fractional: np.ndarray
    normalized_fractional_per_angstrom: np.ndarray
    normfactor_per_angstrom: float
    amplitude_as_angstrom: float
    max_amplitude_angstrom: float

    def __post_init__(self) -> None:
        gir = str(self.global_irrep_label).strip()
        if not gir:
            _fail("mode_irrep_mismatch", "every displacive export mode requires an explicit global irrep label")
        poid, ptl = str(self.parent_orbit_id).strip(), str(self.parent_type_label).strip()
        if not poid or not ptl:
            _fail("mode_parent_orbit_type_mismatch", "every displacive export mode requires an explicit parent orbit and type label")
        pti = _check_int(self.parent_type_index, lo=1, code="mode_parent_orbit_type_mismatch", msg="parent type index must be positive")
        raw = np.asarray(self.raw_fractional, dtype=float)
        norm = np.asarray(self.normalized_fractional_per_angstrom, dtype=float)
        if raw.ndim != 2 or raw.shape[1] != 3 or norm.shape != raw.shape or not (np.all(np.isfinite(raw)) and np.all(np.isfinite(norm))):
            _fail("invalid_export_mode_shape", "displacive export modes must be matching finite Nx3 arrays")
        if not all(math.isfinite(float(v)) for v in (self.normfactor_per_angstrom, self.amplitude_as_angstrom, self.max_amplitude_angstrom)):
            _fail("invalid_export_mode_value", "mode scalar values must be finite")
        if self.normfactor_per_angstrom <= 0 or self.max_amplitude_angstrom <= 0:
            _fail("invalid_export_mode_value", "mode normalization and maximum amplitude must be positive")
        if not np.allclose(norm, raw * float(self.normfactor_per_angstrom), rtol=2.0e-12, atol=2.0e-12):
            _fail("mode_normalization_mismatch", "normalized mode is not normfactor times the raw mode")
        rc, nc = np.array(raw, dtype=float, copy=True), np.array(norm, dtype=float, copy=True)
        rc.setflags(write=False)
        nc.setflags(write=False)
        for k, v in (
            ("global_irrep_label", gir), ("parent_orbit_id", poid), ("parent_type_index", pti),
            ("parent_type_label", ptl), ("raw_fractional", rc), ("normalized_fractional_per_angstrom", nc),
        ):
            object.__setattr__(self, k, v)


@dataclass(frozen=True)
class DisplaciveExportData:
    """Single validated source for CIF, IsoVIZ, Complete and TOPAS writers."""

    model: DisplaciveCifModel
    embedding: ExactParentChildEmbedding
    subgroup_identity: DisplaciveSubgroupIdentity
    reference_structure: Structure | IStructure
    representative_labels: Mapping[str, str]
    parent_orbit_types: Mapping[str, ParentOrbitType]
    final_structure: Structure | IStructure | None = None
    coordinate_tolerance_angstrom: float = 1.0e-8

    def __post_init__(self) -> None:
        if not isinstance(self.model, DisplaciveCifModel) or self.model.diagnostics.status != "validated":
            _fail("unvalidated_displacive_model", "export data requires a validated displacive CIF model")
        tol = float(self.coordinate_tolerance_angstrom)
        if not math.isfinite(tol) or tol <= 0:
            _fail("invalid_export_tolerance", "coordinate tolerance must be finite and positive")
        if not isinstance(self.embedding, ExactParentChildEmbedding):
            _fail("missing_parent_child_embedding", "displacive export requires an exact parent-to-child embedding")
        if not isinstance(self.subgroup_identity, DisplaciveSubgroupIdentity):
            _fail("missing_subgroup_identity", "displacive export requires a complete immutable subgroup identity")
        ident = self.subgroup_identity
        if (ident.parent_space_group_number, ident.basis, ident.origin, ident.embedding_id) != (
            self.embedding.parent_space_group_number, self.embedding.basis, self.embedding.origin, self.embedding.embedding_id
        ):
            _fail("subgroup_identity_mismatch", "subgroup identity was not derived from the export parent-child embedding")

        model = self.model
        _validate_emitted_space_group(
            model.frame.operations,
            model_centering_index=model.centering.index,
            target_space_group_number=ident.target_space_group_number,
            target_hall_number=ident.target_hall_number,
        )
        atoms = tuple(model.atoms)
        atom_ids = tuple(a.atom_id for a in atoms)
        atom_by_id = {a.atom_id: a for a in atoms}
        if any(tuple(m.atom_ids) != atom_ids for m in model.canonical_modes):
            _fail("atom_order_mismatch", "canonical mode columns do not use the validated model atom order")

        try:
            raw_pots = dict(self.parent_orbit_types)
            pots = {str(k).strip(): v for k, v in raw_pots.items()}
        except (TypeError, ValueError) as exc:
            raise DisplaciveModelError("invalid_parent_orbit_type", "parent-orbit type mapping must be a finite mapping") from exc
        if not pots or "" in pots or len(pots) != len(raw_pots) or any(not isinstance(v, ParentOrbitType) for v in pots.values()):
            _fail("invalid_parent_orbit_type", "parent-orbit type mapping requires unique nonempty IDs and ParentOrbitType records")
        t_idxs = [v.type_index for v in pots.values()]
        t_lbls = [v.type_label for v in pots.values()]
        if len(set(t_idxs)) != len(t_idxs) or set(t_idxs) != set(range(1, len(t_idxs) + 1)) or len(set(t_lbls)) != len(t_lbls):
            _fail("invalid_parent_orbit_type", "parent-orbit type indices must be contiguous 1..N with unique labels")
        atom_owner: dict[str, str] = {}
        for oid, pt in pots.items():
            sigs = set()
            for aid in pt.child_atom_ids:
                if aid not in atom_by_id or aid in atom_owner:
                    _fail("parent_orbit_atom_mismatch", f"parent orbit {oid!r} references unknown or duplicated child atom {aid!r}")
                atom_owner[aid] = oid
                sigs.add(atom_by_id[aid].chemical_signature)
            if len(sigs) != 1:
                _fail("parent_orbit_atom_mismatch", f"parent orbit {oid!r} mixes distinct child-site chemistries")
        if set(atom_owner) != set(atom_ids):
            _fail("parent_orbit_atom_mismatch", "parent-orbit type mapping does not cover every child atom")
        for m in model.canonical_modes:
            oid = str(getattr(getattr(m, "mode_identity", None), "orbit_id", "") or "").strip()
            if oid and oid not in pots:
                _fail("missing_parent_orbit_type", f"canonical mode {m.mode_id!r} refers to unmapped parent orbit {oid!r}")

        ref = _snapshot_structure(self.reference_structure)
        _require_full_single_species(ref, "reference child")
        if len(ref) != len(atoms):
            _fail("atom_order_mismatch", "reference child atom count does not match the validated model")
        self.embedding.validate_reference_lattice(ref, tolerance_angstrom=tol)
        ref_lat = np.asarray(ref.lattice.matrix, dtype=float)
        if not np.allclose(np.asarray(model.frame.reference_lattice, dtype=float), ref_lat, rtol=2.0e-12, atol=tol):
            _fail("reference_frame_mismatch", "reference child lattice differs from the validated mode frame")
        exact_coords = np.asarray([[float(v) for v in a.frac] for a in atoms], dtype=float)
        if _periodic_cartesian_residual(np.asarray(ref.frac_coords, dtype=float), exact_coords, ref_lat) > tol:
            _fail("reference_atom_mapping_mismatch", "reference child coordinates do not match the exact atom order")
        if any(a.chemical_signature != _chemical_signature(s) for a, s in zip(atoms, ref, strict=True)):
            _fail("reference_atom_mapping_mismatch", "reference child chemistry differs from the exact atom order")
        _validate_parent_child_site_mapping(embedding=self.embedding, atoms=atoms, atom_owner=atom_owner, tolerance_angstrom=tol)

        disp = np.zeros((len(ref), 3), dtype=float)
        for amp, nf, m in zip(model.amplitudes, model.norms.normfactors, model.canonical_modes, strict=True):
            disp += float(amp) * float(nf) * np.asarray(m.displacements, dtype=float)
        expected_coords = np.mod(np.asarray(ref.frac_coords, dtype=float) + disp, 1.0)
        final = (
            IStructure(
                lattice=ref.lattice, species=[s.species for s in ref], coords=expected_coords,
                coords_are_cartesian=False, site_properties=deepcopy(ref.site_properties),
                labels=[s.label for s in ref], properties=deepcopy(ref.properties),
            )
            if self.final_structure is None else _snapshot_structure(self.final_structure)
        )
        _require_full_single_species(final, "final child")
        if len(final) != len(ref):
            _fail("final_atom_mapping_mismatch", "final child atom count differs from the reference child")
        if not np.allclose(np.asarray(final.lattice.matrix, dtype=float), ref_lat, rtol=2.0e-12, atol=tol):
            _fail("final_frame_mismatch", "pure displacive export requires final lattice to match validated reference frame")
        if any(b.species != a.species for b, a in zip(ref, final, strict=True)):
            _fail("final_atom_mapping_mismatch", "final child atom order or chemistry differs from the reference")
        if _periodic_cartesian_residual(np.asarray(final.frac_coords, dtype=float), expected_coords, ref_lat) > tol:
            _fail("final_displacement_mismatch", "final child coordinates != reference + declared normalized mode amplitudes")

        rep_ids = {o.representative_atom_id for o in model.orbits}
        rep_labels = {str(k): str(v).strip() for k, v in dict(self.representative_labels).items()}
        if set(rep_labels) != rep_ids or any(not v for v in rep_labels.values()) or len(set(rep_labels.values())) != len(rep_labels):
            _fail("representative_label_mismatch", "representative labels must uniquely cover every validated child orbit")

        object.__setattr__(self, "reference_structure", ref)
        object.__setattr__(self, "parent_orbit_types", MappingProxyType(pots))
        object.__setattr__(self, "representative_labels", MappingProxyType(rep_labels))
        object.__setattr__(self, "final_structure", final)
        object.__setattr__(self, "_cached_modes", None)
        built_modes = self._build_modes()
        object.__setattr__(self, "_cached_modes", built_modes)

        kinds: set[str] = set()
        dsels: set[str | None] = set()
        for m in model.canonical_modes:
            prov = m.microscopic_provenance
            if prov is None:
                _fail("microscopic_query_context_mismatch", "canonical mode lacks microscopic query provenance")
            sb = tuple(tuple(Fraction(v) for v in row) for row in prov.source_subgroup_basis)
            so = tuple(Fraction(v) for v in prov.source_subgroup_origin)
            if (
                prov.source_parent_sg != self.embedding.parent_space_group_number
                or prov.source_subgroup_space_group_number != ident.target_space_group_number
                or sb != self.embedding.basis
                or so != self.embedding.origin
                or prov.source_subgroup_context_kind != ident.context_kind
            ):
                _fail("microscopic_query_context_mismatch", "canonical mode query context differs from export embedding or subgroup identity")
            if ident.context_kind == "single_irrep" and (prov.source_subgroup_irrep_label != ident.irrep_label or prov.source_subgroup_opd_symbol != ident.opd_symbol):
                _fail("microscopic_query_context_mismatch", "canonical mode primary route differs from subgroup identity")
            if ident.context_kind == "exact_fixed_space" and any((prov.source_subgroup_irrep_label is not None, prov.source_subgroup_opd_symbol is not None, prov.source_subgroup_primary_direction_selector is not None)):
                _fail("microscopic_query_context_mismatch", "exact-fixed-space canonical mode claims a primary route")
            kinds.add(prov.source_subgroup_context_kind)
            dsels.add(prov.source_subgroup_primary_direction_selector)
        if kinds != {ident.context_kind} or dsels != {ident.primary_direction_selector}:
            _fail("microscopic_query_context_mismatch", "canonical modes disagree on subgroup context or primary-direction contract")

    @property
    def parent_structure(self) -> IStructure:
        return self.embedding.parent_structure

    @property
    def parent_space_group_number(self) -> int:
        return self.embedding.parent_space_group_number

    @property
    def atom_ids(self) -> tuple[str, ...]:
        return tuple(a.atom_id for a in self.model.atoms)

    @property
    def mode_keys(self) -> tuple[str, ...]:
        return tuple(r.key for r in self.modes())

    @property
    def mode_labels(self) -> tuple[str, ...]:
        return tuple(r.label for r in self.modes())

    @property
    def mode_global_irreps(self) -> tuple[str, ...]:
        return tuple(r.global_irrep_label for r in self.modes())

    def ordered_parent_orbit_types(self) -> tuple[tuple[str, ParentOrbitType], ...]:
        return tuple(sorted(self.parent_orbit_types.items(), key=lambda item: item[1].type_index))

    def parent_type_species(self, orbit_id: str) -> str:
        try:
            pt = self.parent_orbit_types[str(orbit_id)]
        except KeyError as exc:
            raise DisplaciveModelError("missing_parent_orbit_type", f"parent orbit {orbit_id!r} has no export type") from exc
        atom_by_id = {a.atom_id: a for a in self.model.atoms}
        sig = atom_by_id[pt.child_atom_ids[0]].chemical_signature
        if len(sig) != 1 or sig[0][1] != 1:
            _fail("unsupported_site_occupancy", f"parent orbit {orbit_id!r} is not a fully occupied single-species type")
        return sig[0][0]

    def validate_subgroup(self, subgroup) -> None:
        self.subgroup_identity.validate_subgroup(subgroup, self.embedding)

    def snapshot_parent(self) -> IStructure:
        return _snapshot_structure(self.parent_structure)

    def snapshot_reference(self) -> IStructure:
        return _snapshot_structure(self.reference_structure)

    def snapshot_final(self) -> IStructure:
        if self.final_structure is None:
            _fail("missing_final_structure", "validated export data has no final child")
        return _snapshot_structure(self.final_structure)

    def _build_modes(self) -> tuple[DisplaciveExportMode, ...]:
        lattice = np.asarray(self.reference_structure.lattice.matrix, dtype=float)
        atom_ids = self.atom_ids
        result: list[DisplaciveExportMode] = []
        for m, nf, amp in zip(self.model.canonical_modes, self.model.norms.normfactors, self.model.amplitudes, strict=True):
            if not bool(getattr(m, "has_resolved_source", False)):
                _fail("unresolved_mode_identity", f"mode {m.mode_id!r} has no verified canonical microscopic identity")
            key, label, gir = str(m.mode_id).strip(), str(getattr(m, "display_label", "")).strip(), str(getattr(m, "global_irrep", "")).strip()
            poid = str(m.mode_identity.orbit_id).strip()
            try:
                pt = self.parent_orbit_types[poid]
            except KeyError as exc:
                raise DisplaciveModelError("missing_parent_orbit_type", f"mode {m.mode_id!r} has no parent-orbit type") from exc
            if int(m.mode_identity.parent_sg) != self.parent_space_group_number:
                _fail("mode_parent_space_group_mismatch", f"mode {m.mode_id!r} parent SG mismatch")
            if not key or not label or not gir:
                _fail("unresolved_mode_identity", "canonical mode key, display label and global irrep must be explicit")
            raw = np.asarray(m.displacements, dtype=float)
            normalized = raw * float(nf)
            cnorms = np.linalg.norm(normalized @ lattice, axis=1)
            dmax = float(np.max(cnorms))
            if not math.isfinite(dmax) or dmax <= 0:
                _fail("invalid_mode_maximum", f"mode {m.mode_id!r} has no finite Cartesian displacement")
            act_tol = max(1.0e-12, 256.0 * np.finfo(float).eps * max(1.0, dmax))
            allowed = set(pt.child_atom_ids)
            unexpected = [aid for aid, nrm in zip(atom_ids, cnorms, strict=True) if float(nrm) > act_tol and aid not in allowed]
            if unexpected:
                _fail("mode_parent_orbit_type_mismatch", f"mode {m.mode_id!r} has nonzero rows outside parent orbit {poid!r}")
            result.append(
                DisplaciveExportMode(
                    key=key, label=label, global_irrep_label=gir, mode_id=m.mode_id, column_index=m.column_index,
                    parent_orbit_id=poid, parent_type_index=pt.type_index, parent_type_label=pt.type_label,
                    raw_fractional=raw, normalized_fractional_per_angstrom=normalized,
                    normfactor_per_angstrom=float(nf), amplitude_as_angstrom=float(amp), max_amplitude_angstrom=1.0 / dmax,
                )
            )
        return tuple(result)

    def modes(self) -> tuple[DisplaciveExportMode, ...]:
        cached = getattr(self, "_cached_modes", None)
        return cached if cached is not None else self._build_modes()

    def representative_label(self, atom_id: str) -> str:
        try:
            return self.representative_labels[str(atom_id)]
        except KeyError as exc:
            raise DisplaciveModelError("representative_label_mismatch", f"validated representative {atom_id!r} has no export label") from exc


__all__ = [
    "DisplaciveExportData",
    "DisplaciveExportMode",
    "DisplaciveSubgroupIdentity",
    "ExactParentChildEmbedding",
    "ParentChildSiteMapping",
    "ParentOrbitType",
]
