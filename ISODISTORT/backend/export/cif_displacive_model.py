"""Pure scientific model for displacive-mode CIF loops."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from numbers import Integral, Real

import numpy as np

from backend.models.iso_mode_models import (
    MicroscopicColumnProvenance,
    ModeIdentity,
    microscopic_atom_order_id,
    validate_microscopic_mode_source,
)
from backend.utils.lattice import (
    RationalMatrix,
    add_vec as _add,
    as_fraction,
    determinant,
    identity_matrix,
    inverse,
    mat_vec as _matrix_vector,
    multiply,
    rational_matrix,
    rational_rref,
    sub_vec as _subtract,
    transpose,
)
from backend.wrappers.iso_wrapper import (
    MicroscopicDomainExtensionEvidence,
    validate_microscopic_domain_extension_bindings,
)

RationalVector = tuple[Fraction, Fraction, Fraction]
FloatVector = tuple[float, float, float]
ChemicalSignature = tuple[tuple[str, Fraction], ...]

_AXIS_NAMES = ("x", "y", "z")
_PARAMETER_NAMES = ("Dx", "Dy", "Dz")
_AS_AMPLITUDE_CONVENTION = "As_unit_mode_angstrom"


class DisplaciveModelError(ValueError):
    """Fail-closed scientific-contract violation with a stable diagnostic code."""

    def __init__(self, code: str, message: str) -> None:
        self.code = str(code)
        super().__init__(f"{self.code}: {message}")


def _fail(code: str, message: str) -> None:
    raise DisplaciveModelError(code, message)


def _identifier(value: object, description: str, code: str) -> str:
    ident = str(value).strip()
    if not ident:
        _fail(code, f"{description} cannot be empty or whitespace")
    return ident


def _nonnegative_integer(value: object, description: str, code: str) -> int:
    if isinstance(value, bool) or not isinstance(value, Integral) or int(value) < 0:
        _fail(code, f"{description} must be a nonnegative integer")
    return int(value)


def _vector3(values: Sequence[object], description: str) -> RationalVector:
    if len(values) != 3:
        _fail("invalid_exact_vector", f"{description} must contain three values")
    try:
        return tuple(as_fraction(v) for v in values)  # type: ignore[return-value]
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        raise DisplaciveModelError("invalid_exact_vector", f"{description} is not an exact finite vector") from exc


def _float_vector3(values: Sequence[object], description: str) -> FloatVector:
    if len(values) != 3:
        _fail("invalid_float_vector", f"{description} must contain three values")
    try:
        res = tuple(float(v) for v in values)
    except (TypeError, ValueError, OverflowError) as exc:
        raise DisplaciveModelError("invalid_float_vector", f"{description} is not a finite vector") from exc
    if not all(math.isfinite(v) for v in res):
        _fail("invalid_float_vector", f"{description} is not a finite vector")
    return res  # type: ignore[return-value]


def _mod_one(vector: RationalVector) -> RationalVector:
    return tuple(v % 1 for v in vector)  # type: ignore[return-value]


def _rotation_key(rot: RationalMatrix) -> tuple[tuple[tuple[int, int], ...], ...]:
    return tuple(tuple((v.numerator, v.denominator) for v in row) for row in rot)


def _vector_key(vec: RationalVector) -> tuple[tuple[int, int], ...]:
    return tuple((v.numerator, v.denominator) for v in vec)


@dataclass(frozen=True)
class ExactSeitzOperation:
    """One exact emitted-setting Seitz operation modulo integer translations."""

    rotation: RationalMatrix
    translation: RationalVector
    label: str = ""

    @classmethod
    def from_values(cls, rotation: Sequence[Sequence[object]], translation: Sequence[object], label: str = "") -> ExactSeitzOperation:
        try:
            rot = rational_matrix(rotation)
        except (TypeError, ValueError, ZeroDivisionError) as exc:
            raise DisplaciveModelError("invalid_seitz_rotation", "Seitz rotation must be one exact nonsingular 3x3 matrix") from exc
        if any(v.denominator != 1 for row in rot for v in row):
            _fail("invalid_seitz_rotation", "emitted fractional rotation must be integral")
        if abs(determinant(rot)) != 1:
            _fail("invalid_seitz_rotation", "emitted fractional rotation must be unimodular")
        return cls(rot, _mod_one(_vector3(translation, "Seitz translation")), str(label))

    @property
    def key(self) -> tuple[tuple[tuple[tuple[int, int], ...], ...], tuple[tuple[int, int], ...]]:
        return _rotation_key(self.rotation), _vector_key(self.translation)

    def operate(self, coordinate: RationalVector) -> RationalVector:
        return _mod_one(_add(_matrix_vector(self.rotation, coordinate), self.translation))

    def transform_displacement(self, displacement: RationalVector) -> RationalVector:
        return _matrix_vector(self.rotation, displacement)


def _compose(left: ExactSeitzOperation, right: ExactSeitzOperation) -> ExactSeitzOperation:
    return ExactSeitzOperation(
        multiply(left.rotation, right.rotation),
        _mod_one(_add(_matrix_vector(left.rotation, right.translation), left.translation)),
    )


def canonicalize_emitted_seitz(
    operations: Sequence[ExactSeitzOperation], *, reject_duplicates: bool = True
) -> tuple[ExactSeitzOperation, ...]:
    """Canonicalize and validate a finite conventional-cell Seitz group in exact integer arithmetic."""
    if not operations:
        _fail("missing_seitz_operations", "the emitted child Seitz set is empty")
    by_key: dict[object, ExactSeitzOperation] = {}
    for op in operations:
        if not isinstance(op, ExactSeitzOperation):
            _fail("invalid_seitz_operation", "all operations must be ExactSeitzOperation values")
        canon = ExactSeitzOperation.from_values(op.rotation, op.translation, label=op.label)
        if canon.key in by_key and reject_duplicates:
            _fail("duplicate_seitz_operation", "the emitted Seitz set contains a duplicate modulo 1")
        by_key.setdefault(canon.key, canon)
    ordered = tuple(by_key[k] for k in sorted(by_key))
    keys = set(by_key)
    if ExactSeitzOperation.from_values(identity_matrix(), (0, 0, 0)).key not in keys:
        _fail("missing_seitz_identity", "the emitted Seitz set has no identity operation")
    den = 1
    for op in ordered:
        for v in op.translation:
            den = math.lcm(den, v.denominator)
    if den <= 10**6:
        rot_arr = np.asarray([[[int(v) for v in row] for row in op.rotation] for op in ordered], dtype=np.int64)
        tr_arr = np.asarray([[int(v * den) % den for v in op.translation] for op in ordered], dtype=np.int64)
        int_keys = {(tuple(rot_arr[i].ravel().tolist()), tuple(tr_arr[i].tolist())) for i in range(len(ordered))}
        r_prod = np.einsum("aij,bjk->abik", rot_arr, rot_arr)
        t_prod = (np.einsum("aij,bj->abi", rot_arr, tr_arr) + tr_arr[:, None, :]) % den
        n = len(ordered)
        for i in range(n):
            r_row, t_row = r_prod[i].reshape(n, 9).tolist(), t_prod[i].tolist()
            for j in range(n):
                if (tuple(r_row[j]), tuple(t_row[j])) not in int_keys:
                    _fail("seitz_group_not_closed", "the emitted Seitz set is not closed modulo 1")
    else:
        for left in ordered:
            for right in ordered:
                if _compose(left, right).key not in keys:
                    _fail("seitz_group_not_closed", "the emitted Seitz set is not closed modulo 1")
    return ordered


def conjugate_seitz_operations(
    operations: Sequence[ExactSeitzOperation],
    coordinate_transform: Sequence[Sequence[object]],
    origin_shift: Sequence[object],
) -> tuple[ExactSeitzOperation, ...]:
    """Conjugate operations under ``x_new = A x_old + q`` exactly."""
    source = canonicalize_emitted_seitz(operations)
    try:
        tfm = rational_matrix(coordinate_transform)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        raise DisplaciveModelError("invalid_setting_transform", "setting transform must be one exact nonsingular 3x3 matrix") from exc
    if abs(determinant(tfm)) != 1 or any(v.denominator != 1 for row in tfm for v in row):
        _fail("invalid_setting_transform", "setting transform must belong to GL(3,Z)")
    tfm_inv = inverse(tfm)
    shift = _vector3(origin_shift, "setting origin shift")
    out: list[ExactSeitzOperation] = []
    for op in source:
        rot = multiply(multiply(tfm, op.rotation), tfm_inv)
        tr = _add(_matrix_vector(tfm, op.translation), _subtract(shift, _matrix_vector(rot, shift)))
        out.append(ExactSeitzOperation.from_values(rot, tr))
    return canonicalize_emitted_seitz(out)


def transform_fractional_position(
    coordinate: Sequence[object],
    coordinate_transform: Sequence[Sequence[object]],
    origin_shift: Sequence[object],
) -> RationalVector:
    return _mod_one(_add(_matrix_vector(rational_matrix(coordinate_transform), _vector3(coordinate, "fractional position")), _vector3(origin_shift, "setting origin shift")))


def transform_fractional_displacement(
    displacement: Sequence[object], coordinate_transform: Sequence[Sequence[object]]
) -> RationalVector:
    return _matrix_vector(rational_matrix(coordinate_transform), _vector3(displacement, "fractional displacement"))


def transformed_reference_lattice(
    reference_lattice: Sequence[Sequence[object]],
    coordinate_transform: Sequence[Sequence[object]],
) -> tuple[FloatVector, FloatVector, FloatVector]:
    lat = np.asarray(_finite_lattice(reference_lattice), dtype=float)
    changed = np.asarray(transpose(inverse(rational_matrix(coordinate_transform))), dtype=float) @ lat
    return tuple(tuple(float(v) for v in row) for row in changed)  # type: ignore[return-value]


def _rref(rows: Sequence[Sequence[Fraction]], *, column_count: int) -> tuple[list[list[Fraction]], tuple[int, ...]]:
    if any(len(row) != column_count for row in rows):
        _fail("invalid_rational_matrix", "RREF rows have inconsistent lengths")
    reduced, pivots = rational_rref(rows)
    return [row for row in reduced if any(v != 0 for v in row)], tuple(pivots)


def _canonical_fixed_basis(constraint_rows: Sequence[Sequence[Fraction]]) -> tuple[tuple[tuple[Fraction, ...], ...], tuple[int, ...]]:
    reduced, pivots = _rref(constraint_rows, column_count=3)
    free_cols = [c for c in range(3) if c not in pivots]
    if not free_cols:
        return ((), (), ()), ()
    cols: list[list[Fraction]] = []
    for free in free_cols:
        vec = [Fraction(0), Fraction(0), Fraction(0)]
        vec[free] = Fraction(1)
        for ri, piv in enumerate(pivots):
            vec[piv] = -reduced[ri][free]
        cols.append(vec)
    red_rows, pivs = _rref([[cols[c][ax] for ax in range(3)] for c in range(len(cols))], column_count=3)
    if len(red_rows) != len(cols) or len(pivs) != len(cols):
        _fail("fixed_space_rank_failure", "could not canonicalize the exact site fixed space")
    return tuple(tuple(red_rows[c][ax] for c in range(len(cols))) for ax in range(3)), pivs


def _format_fraction(v: Fraction) -> str:
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"


def _format_linear_expression(coefficients: Sequence[Fraction], parameters: Sequence[str]) -> str:
    terms: list[str] = []
    for coeff, param in zip(coefficients, parameters, strict=True):
        if coeff == 0:
            continue
        sign = "-" if coeff < 0 else "+"
        mag = abs(coeff)
        body = param if mag == 1 else f"{_format_fraction(mag)}*{param}"
        terms.append((body if sign == "+" else f"-{body}") if not terms else f"{sign}{body}")
    return "".join(terms) or "0"


@dataclass(frozen=True)
class DeltaParameter:
    axis: int
    symbol: str
    suffix: str


@dataclass(frozen=True)
class SiteCoordinateModel:
    representative_id: str
    representative_frac: RationalVector
    stabilizer_indices: tuple[int, ...]
    fixed_basis: tuple[tuple[Fraction, ...], ...]
    pivot_axes: tuple[int, ...]
    parameters: tuple[DeltaParameter, ...]
    component_expressions: tuple[str, str, str]
    symmform: str

    @property
    def dimension(self) -> int:
        return len(self.pivot_axes)


def _site_fixed_model_canonical(
    representative_id: str,
    representative_frac: Sequence[object],
    emitted: tuple[ExactSeitzOperation, ...],
) -> SiteCoordinateModel:
    coord = _mod_one(_vector3(representative_frac, "site representative"))
    stab = tuple(i for i, op in enumerate(emitted) if op.operate(coord) == coord)
    if not stab:
        _fail("missing_site_stabilizer", f"site {representative_id!r} has no stabilizer identity")
    constraints = [
        [emitted[i].rotation[r][c] - (1 if r == c else 0) for c in range(3)]
        for i in stab for r in range(3)
    ]
    basis, pivots = _canonical_fixed_basis(constraints)
    params = tuple(DeltaParameter(ax, _PARAMETER_NAMES[ax], f"d{_AXIS_NAMES[ax]}") for ax in pivots)
    names = tuple(p.symbol for p in params)
    exprs = tuple(_format_linear_expression(basis[ax], names) for ax in range(3))
    return SiteCoordinateModel(str(representative_id), coord, stab, basis, pivots, params, exprs, ",".join(exprs))  # type: ignore[arg-type]


def site_fixed_coordinate_model(
    representative_id: str,
    representative_frac: Sequence[object],
    operations: Sequence[ExactSeitzOperation],
) -> SiteCoordinateModel:
    return _site_fixed_model_canonical(representative_id, representative_frac, canonicalize_emitted_seitz(operations))


def _chemical_signature(species: str | Mapping[str, object] | Sequence[tuple[str, object]]) -> ChemicalSignature:
    if isinstance(species, str):
        items = [(species, Fraction(1))]
    elif isinstance(species, Mapping):
        items = [(str(k), as_fraction(v)) for k, v in species.items()]
    else:
        try:
            items = [(str(k), as_fraction(v)) for k, v in species]
        except (TypeError, ValueError) as exc:
            raise DisplaciveModelError("invalid_chemical_signature", "chemical signature must contain species/occupancy pairs") from exc
    if not items or any(not k or v <= 0 or v > 1 for k, v in items):
        _fail("invalid_chemical_signature", "species occupancies must be in the interval (0, 1]")
    combined: dict[str, Fraction] = {}
    for k, v in items:
        combined[k] = combined.get(k, Fraction(0)) + v
    if sum(combined.values(), Fraction(0)) > 1:
        _fail("invalid_chemical_signature", "total site occupancy exceeds 1")
    return tuple(sorted(combined.items()))


@dataclass(frozen=True)
class ChildAtom:
    atom_id: str
    frac: RationalVector
    chemical_signature: ChemicalSignature

    @classmethod
    def from_values(cls, atom_id: str, frac: Sequence[object], species: str | Mapping[str, object] | Sequence[tuple[str, object]] = "X") -> ChildAtom:
        return cls(_identifier(atom_id, "child atom ID", "invalid_atom_id"), _mod_one(_vector3(frac, "child atom coordinate")), _chemical_signature(species))


@dataclass(frozen=True)
class AtomTransporter:
    member_atom_id: str
    candidate_operation_indices: tuple[int, ...]
    canonical_operation_index: int
    induced_fixed_map: tuple[tuple[Fraction, ...], ...]


@dataclass(frozen=True)
class ChildOrbitCoordinate:
    site: SiteCoordinateModel
    representative_atom_id: str
    member_atom_ids: tuple[str, ...]
    transporters: tuple[AtomTransporter, ...]


def _rotation_fixed_map(rot: RationalMatrix, basis: tuple[tuple[Fraction, ...], ...]) -> tuple[tuple[Fraction, ...], ...]:
    dim = len(basis[0]) if basis else 0
    return tuple(tuple(sum(rot[r][ax] * basis[ax][c] for ax in range(3)) for c in range(dim)) for r in range(3))


def _build_child_orbits_canonical(
    atoms: Sequence[ChildAtom],
    representative_atom_ids: Sequence[str],
    emitted: tuple[ExactSeitzOperation, ...],
) -> tuple[ChildOrbitCoordinate, ...]:
    atom_by_id: dict[str, ChildAtom] = {}
    for a in atoms:
        if a.atom_id in atom_by_id:
            _fail("duplicate_atom_id", f"child atom ID {a.atom_id!r} is duplicated")
        atom_by_id[a.atom_id] = a
    if not atom_by_id:
        _fail("missing_child_atoms", "the conventional child atom list is empty")
    rep_ids = tuple(str(v) for v in representative_atom_ids)
    if not rep_ids or len(set(rep_ids)) != len(rep_ids) or any(r not in atom_by_id for r in rep_ids):
        _fail("invalid_representatives", "representative atom IDs must be nonempty, unique, and present in child atoms")

    owners: dict[str, str] = {}
    orbits: list[ChildOrbitCoordinate] = []
    for rep_id in rep_ids:
        rep = atom_by_id[rep_id]
        site = _site_fixed_model_canonical(rep_id, rep.frac, emitted)
        by_pos: dict[RationalVector, list[int]] = {}
        for idx, op in enumerate(emitted):
            by_pos.setdefault(op.operate(rep.frac), []).append(idx)
        transports: list[AtomTransporter] = []
        for a in atoms:
            if a.chemical_signature != rep.chemical_signature:
                continue
            cand_list = by_pos.get(a.frac)
            if not cand_list:
                continue
            cands = tuple(cand_list)
            if a.atom_id in owners:
                _fail("overlapping_child_orbits", f"atom {a.atom_id!r} belongs to representatives {owners[a.atom_id]!r} and {rep_id!r}")
            induced = tuple(_rotation_fixed_map(emitted[i].rotation, site.fixed_basis) for i in cands)
            if any(v != induced[0] for v in induced[1:]):
                _fail("ambiguous_transporter_action", f"candidate transporters to atom {a.atom_id!r} disagree on the site fixed space")
            owners[a.atom_id] = rep_id
            transports.append(AtomTransporter(a.atom_id, cands, cands[0], induced[0]))
        if len(transports) != len(by_pos):
            _fail("incomplete_child_orbit", f"representative {rep_id!r} generates {len(by_pos)} positions but maps to {len(transports)} atoms")
        transports.sort(key=lambda item: item.member_atom_id)
        orbits.append(ChildOrbitCoordinate(site, rep_id, tuple(t.member_atom_id for t in transports), tuple(transports)))
    missing = sorted(set(atom_by_id).difference(owners))
    if missing:
        _fail("unassigned_child_atoms", f"child atoms have no asymmetric representative: {', '.join(missing)}")
    return tuple(orbits)


def build_child_orbits(
    atoms: Sequence[ChildAtom],
    representative_atom_ids: Sequence[str],
    operations: Sequence[ExactSeitzOperation],
) -> tuple[ChildOrbitCoordinate, ...]:
    return _build_child_orbits_canonical(atoms, representative_atom_ids, canonicalize_emitted_seitz(operations))


@dataclass(frozen=True)
class ModeScaleProvenance:
    source: str
    convention: str
    direction_resolved: bool
    sign_resolved: bool = True

    def __post_init__(self) -> None:
        if not isinstance(self.source, str) or not isinstance(self.convention, str) or not self.source.strip() or not self.convention.strip():
            _fail("missing_mode_scale_provenance", "mode source and scale convention are required")


@dataclass(frozen=True)
class RawModeColumn:
    mode_id: str
    column_index: int
    frame_id: str
    atom_ids: tuple[str, ...]
    displacements: tuple[FloatVector, ...]
    scale_provenance: ModeScaleProvenance
    label: str = ""
    mode_identity: ModeIdentity | None = None
    microscopic_provenance: MicroscopicColumnProvenance | None = None
    microscopic_domain_extension: MicroscopicDomainExtensionEvidence | None = None

    @classmethod
    def from_values(
        cls,
        mode_id: str,
        column_index: int,
        frame_id: str,
        atom_ids: Sequence[str],
        displacements: Sequence[Sequence[object]],
        scale_provenance: ModeScaleProvenance,
        *,
        mode_identity: ModeIdentity | None = None,
        microscopic_provenance: MicroscopicColumnProvenance | None = None,
        microscopic_domain_extension: MicroscopicDomainExtensionEvidence | None = None,
        label: str = "",
    ) -> RawModeColumn:
        ident = _identifier(mode_id, "mode ID", "invalid_mode_identity")
        col = _nonnegative_integer(column_index, "mode column index", "invalid_mode_identity")
        fid = _identifier(frame_id, "mode frame ID", "invalid_mode_frame")
        aids = tuple(_identifier(v, "mode atom ID", "invalid_mode_atom_order") for v in atom_ids)
        vecs = tuple(_float_vector3(r, f"mode {mode_id!r} displacement") for r in displacements)
        if len(aids) != len(vecs) or len(set(aids)) != len(aids):
            _fail("invalid_mode_atom_order", "mode atom IDs must be unique and match displacement rows")
        if not isinstance(scale_provenance, ModeScaleProvenance):
            _fail("missing_mode_scale_provenance", "mode scale provenance has the wrong type")
        return cls(ident, col, fid, aids, vecs, scale_provenance, str(label), mode_identity, microscopic_provenance, microscopic_domain_extension)

    @property
    def global_irrep(self) -> str:
        return "" if self.mode_identity is None else str(self.mode_identity.global_irrep).strip()

    @property
    def display_label(self) -> str:
        return str(self.label).strip()

    def source_binding_issue(self) -> str | None:
        if self.mode_identity is None:
            return "missing verified microscopic ModeIdentity"
        if self.microscopic_provenance is None:
            return "missing microscopic source-column provenance"
        ext = self.microscopic_domain_extension
        ext_src = "iso_microscopic_with_verified_bush_domain_extension"
        dir_src = "iso_microscopic_display_distortion"
        src = self.scale_provenance.source.strip()
        if ext is not None and src != ext_src:
            return "microscopic scale source omits verified domain extension"
        if ext is None and src != dir_src:
            return "microscopic scale source claims missing domain extension" if src == ext_src else "unknown direct microscopic scale source"
        if ext is not None and ext.canonical_source_column_token != self.microscopic_provenance.exact_source_token:
            return "microscopic domain extension is bound to another source column"
        if ext is not None and ext.canonical_source_order_key != self.microscopic_provenance.source_order_key:
            return "microscopic domain extension is bound to another source index"
        try:
            validate_microscopic_mode_source(self.mode_identity, self.microscopic_provenance, mode_id=self.mode_id, require_resolved_provenance=True)
        except ValueError as exc:
            return str(exc)
        if self.microscopic_provenance.source_frame_id != self.frame_id:
            return "microscopic source frame differs from the raw mode frame"
        if self.microscopic_provenance.source_atom_order_id != microscopic_atom_order_id(self.atom_ids):
            return "microscopic source atom order differs from the raw mode rows"
        return None

    def export_validation_issue(self) -> str | None:
        issue = self.source_binding_issue()
        if issue is not None:
            return issue
        if not self.scale_provenance.direction_resolved:
            return "mode direction is unresolved"
        if not self.scale_provenance.sign_resolved:
            return "mode sign is unresolved"
        return None if self.display_label else "canonical mode display label is empty"

    @property
    def has_resolved_source(self) -> bool:
        return self.export_validation_issue() is None


@dataclass(frozen=True)
class FreeCoordinateRow:
    representative_atom_id: str
    local_parameter_index: int
    axis: int
    symbol: str
    delta_label: str


@dataclass(frozen=True)
class ModeProjectionDiagnostics:
    free_coordinate_count: int
    mode_count: int
    matrix_rank: int
    minimum_singular_value: float
    max_transporter_residual_angstrom: float
    max_fixed_space_residual_angstrom: float
    max_reconstruction_residual_angstrom: float


@dataclass(frozen=True)
class ModeProjection:
    free_rows: tuple[FreeCoordinateRow, ...]
    mode_ids: tuple[str, ...]
    matrix: tuple[tuple[float, ...], ...]
    input_to_canonical_scale_factors: tuple[float, ...]
    diagnostics: ModeProjectionDiagnostics

    def matrix_array(self) -> np.ndarray:
        return np.asarray(self.matrix, dtype=float).reshape(self.diagnostics.free_coordinate_count, self.diagnostics.mode_count)


def _finite_lattice(rows: Sequence[Sequence[object]]) -> tuple[FloatVector, FloatVector, FloatVector]:
    if len(rows) != 3:
        _fail("invalid_reference_lattice", "reference lattice must be 3x3")
    lat = tuple(_float_vector3(r, "reference lattice row") for r in rows)
    if abs(float(np.linalg.det(np.asarray(lat, dtype=float)))) <= np.finfo(float).eps:
        _fail("invalid_reference_lattice", "reference lattice must be nonsingular")
    return lat  # type: ignore[return-value]


def _positive_finite(value: float, description: str) -> float:
    parsed = float(value)
    if not math.isfinite(parsed) or parsed <= 0:
        _fail("invalid_numeric_tolerance", f"{description} must be finite and positive")
    return parsed


def _cartesian_norm(vec: np.ndarray, lattice: np.ndarray) -> float:
    return float(np.linalg.norm(np.asarray(vec, dtype=float) @ lattice))


def _validate_metric_compatibility(operations: Sequence[ExactSeitzOperation], reference_lattice: Sequence[Sequence[object]], rel_tol: float) -> None:
    tol = _positive_finite(rel_tol, "reference metric relative tolerance")
    lat = np.asarray(_finite_lattice(reference_lattice), dtype=float)
    metric = lat @ lat.T
    scale = float(np.max(np.abs(metric)))
    if not math.isfinite(scale) or scale <= 0:
        _fail("invalid_reference_lattice", "reference lattice has an invalid Cartesian metric")
    thresh = tol * scale
    seen: set[object] = set()
    for op in operations:
        rk = _rotation_key(op.rotation)
        if rk in seen:
            continue
        seen.add(rk)
        rot = np.asarray(op.rotation, dtype=float)
        res = float(np.max(np.abs(rot.T @ metric @ rot - metric)))
        if not math.isfinite(res) or res > thresh:
            _fail("reference_metric_symmetry_mismatch", f"a child rotation does not preserve unstrained metric within {tol:.3g}")


def _project_modes_canonical(
    orbits: Sequence[ChildOrbitCoordinate],
    atoms: Sequence[ChildAtom],
    emitted: tuple[ExactSeitzOperation, ...],
    modes: Sequence[RawModeColumn],
    *,
    frame_id: str,
    reference_lattice: Sequence[Sequence[object]],
    cartesian_tolerance_angstrom: float = 1.0e-8,
    rank_relative_tolerance: float = 1.0e-10,
    require_resolved_provenance: bool = True,
    require_complete: bool = True,
) -> ModeProjection:
    lattice = np.asarray(_finite_lattice(reference_lattice), dtype=float)
    cart_tol = _positive_finite(cartesian_tolerance_angstrom, "Cartesian projection tolerance (Angstrom)")
    rank_tol = _positive_finite(rank_relative_tolerance, "relative rank tolerance")
    atom_ids = tuple(a.atom_id for a in atoms)
    if len(set(atom_ids)) != len(atom_ids):
        _fail("duplicate_atom_id", "child atom IDs must be unique")
    ordered = tuple(sorted(modes, key=lambda m: m.column_index))
    if tuple(m.column_index for m in ordered) != tuple(range(len(ordered))):
        _fail("noncontiguous_mode_columns", "mode columns must be contiguous and zero-based")
    if len({m.mode_id for m in ordered}) != len(ordered):
        _fail("duplicate_mode_identity", "mode IDs must be unique")

    atom_set = set(atom_ids)
    mode_maps: list[dict[str, np.ndarray]] = []
    for m in ordered:
        if m.frame_id != frame_id:
            _fail("mode_frame_mismatch", f"mode {m.mode_id!r} is not in frame {frame_id!r}")
        if len(m.atom_ids) != len(atom_ids) or set(m.atom_ids) != atom_set:
            _fail("mode_atom_order_mismatch", f"mode {m.mode_id!r} does not cover the child atom set")
        if require_resolved_provenance and (issue := m.export_validation_issue()) is not None:
            _fail("unresolved_mode_provenance", f"mode {m.mode_id!r} is not export-ready: {issue}")
        mode_maps.append({aid: np.asarray(vec, dtype=float) for aid, vec in zip(m.atom_ids, m.displacements, strict=True)})
    if require_resolved_provenance:
        try:
            validate_microscopic_domain_extension_bindings([(m.mode_identity, m.microscopic_provenance, m.microscopic_domain_extension) for m in ordered])  # type: ignore[arg-type]
        except ValueError as exc:
            _fail("invalid_domain_extension_evidence", str(exc))

    free_rows = tuple(
        FreeCoordinateRow(o.representative_atom_id, li, p.axis, p.symbol, f"{o.representative_atom_id}_{p.suffix}")
        for o in orbits for li, p in enumerate(o.site.parameters)
    )
    free_count, mode_count = len(free_rows), len(ordered)
    if require_complete and mode_count != free_count:
        _fail("incomplete_mode_basis", f"complete CIF matrix needs {free_count} modes, received {mode_count}")

    rot_mats = [np.asarray(op.rotation, dtype=float) for op in emitted]
    matrix = np.zeros((free_count, mode_count), dtype=float)
    scales: list[float] = []
    max_tr = max_fix = max_rec = 0.0
    row_offsets: list[int] = []
    off = 0
    for o in orbits:
        row_offsets.append(off)
        off += o.site.dimension

    for mi, (m, dmap) in enumerate(zip(ordered, mode_maps, strict=True)):
        fcoeffs = [
            dmap[o.representative_atom_id][np.asarray(o.site.pivot_axes, dtype=int)] if o.site.dimension else np.empty(0, dtype=float)
            for o in orbits
        ]
        maximum = max((float(np.max(np.abs(v))) for v in fcoeffs if v.size), default=0.0)
        if not math.isfinite(maximum) or maximum <= 0:
            _fail("zero_free_coordinate_mode", f"mode {m.mode_id!r} has no nonzero child free-coordinate component")
        sf = 1.0 / maximum
        scales.append(sf)
        canon_map = {aid: v * sf for aid, v in dmap.items()}

        for oi, o in enumerate(orbits):
            site = o.site
            basis = np.asarray(site.fixed_basis, dtype=float).reshape(3, site.dimension)
            rep = canon_map[o.representative_atom_id]
            coeffs = fcoeffs[oi] * sf
            if not o.transporters:
                _fail("missing_mode_transporter", f"mode {m.mode_id!r} has an empty child orbit")
            for tr in o.transporters:
                actual = canon_map[tr.member_atom_id]
                for op_i in tr.candidate_operation_indices:
                    res = _cartesian_norm(actual - rep @ rot_mats[op_i].T, lattice)
                    max_tr = max(max_tr, res)
                    if res > cart_tol:
                        _fail("conflicting_mode_transporters", f"mode {m.mode_id!r} gives conflicting symmetry arrows for orbit {o.representative_atom_id!r}")
            proj = basis @ coeffs
            fix_res = _cartesian_norm(rep - proj, lattice)
            max_fix = max(max_fix, fix_res)
            if fix_res > cart_tol:
                _fail("mode_outside_site_fixed_space", f"mode {m.mode_id!r} violates site constraints at {o.representative_atom_id!r}")
            start = row_offsets[oi]
            matrix[start : start + site.dimension, mi] = coeffs
            for tr in o.transporters:
                actual = canon_map[tr.member_atom_id]
                rec_res = _cartesian_norm(actual - proj @ rot_mats[tr.canonical_operation_index].T, lattice)
                max_rec = max(max_rec, rec_res)
                if rec_res > cart_tol:
                    _fail("mode_reconstruction_failure", f"mode {m.mode_id!r} does not reconstruct atom {tr.member_atom_id!r}")

    if matrix.size:
        svals = np.linalg.svd(matrix, compute_uv=False)
        rank = int(np.count_nonzero(svals > rank_tol * float(svals[0]))) if svals.size else 0
        min_sv = float(svals[-1]) if svals.size else 0.0
    else:
        rank, min_sv = 0, 0.0
    if require_complete and rank != free_count:
        _fail("rank_deficient_mode_matrix", f"complete {free_count}x{mode_count} mode matrix has rank {rank}")
    return ModeProjection(
        free_rows=free_rows,
        mode_ids=tuple(m.mode_id for m in ordered),
        matrix=tuple(tuple(float(v) for v in row) for row in matrix),
        input_to_canonical_scale_factors=tuple(scales),
        diagnostics=ModeProjectionDiagnostics(free_count, mode_count, rank, min_sv, max_tr, max_fix, max_rec),
    )


def project_modes_to_free_rows(
    orbits: Sequence[ChildOrbitCoordinate],
    atoms: Sequence[ChildAtom],
    operations: Sequence[ExactSeitzOperation],
    modes: Sequence[RawModeColumn],
    **kwargs,
) -> ModeProjection:
    return _project_modes_canonical(orbits, atoms, canonicalize_emitted_seitz(operations), modes, **kwargs)


@dataclass(frozen=True)
class CenteringInfo:
    translations: tuple[RationalVector, ...]
    index: int
    rotation_coset_count: int
    determinant_index: int | None


def _derive_centering_canonical(
    emitted: tuple[ExactSeitzOperation, ...],
    *,
    conventional_basis: Sequence[Sequence[object]] | None = None,
    primitive_translation_basis: Sequence[Sequence[object]] | None = None,
) -> CenteringInfo:
    ident = identity_matrix()
    trs = tuple(sorted((op.translation for op in emitted if op.rotation == ident), key=_vector_key))
    zero = (Fraction(0), Fraction(0), Fraction(0))
    if not trs or zero not in trs:
        _fail("invalid_centering_subgroup", "pure-translation subgroup has no identity")
    tr_set = set(trs)
    if any(_mod_one(_add(a, b)) not in tr_set for a in trs for b in trs):
        _fail("invalid_centering_subgroup", "pure translations are not closed modulo 1")
    idx = len(trs)
    counts: dict[object, int] = {}
    for op in emitted:
        rk = _rotation_key(op.rotation)
        counts[rk] = counts.get(rk, 0) + 1
    if any(c != idx for c in counts.values()):
        _fail("inconsistent_centering_cosets", "rotation cosets do not all contain C translations")
    det_idx: int | None = None
    if (conventional_basis is None) != (primitive_translation_basis is None):
        _fail("incomplete_centering_lattices", "conventional and primitive bases must be supplied together")
    if conventional_basis is not None and primitive_translation_basis is not None:
        ratio = abs(determinant(rational_matrix(conventional_basis)) / determinant(rational_matrix(primitive_translation_basis)))
        if ratio.denominator != 1 or ratio <= 0:
            _fail("invalid_centering_determinant", "conventional/primitive volume ratio is not a positive integer")
        det_idx = int(ratio)
        if det_idx != idx:
            _fail("centering_index_mismatch", f"Seitz translations give C={idx}, lattice determinants give C={det_idx}")
    return CenteringInfo(trs, idx, len(counts), det_idx)


def derive_centering_index(
    operations: Sequence[ExactSeitzOperation],
    *,
    conventional_basis: Sequence[Sequence[object]] | None = None,
    primitive_translation_basis: Sequence[Sequence[object]] | None = None,
) -> CenteringInfo:
    return _derive_centering_canonical(canonicalize_emitted_seitz(operations), conventional_basis=conventional_basis, primitive_translation_basis=primitive_translation_basis)


@dataclass(frozen=True)
class NormDiagnostics:
    conventional_rss: tuple[float, ...]
    primitive_rss: tuple[float, ...]
    max_unit_rss_error: float


@dataclass(frozen=True)
class DisplaciveNorms:
    mode_ids: tuple[str, ...]
    normfactors: tuple[float, ...]
    diagnostics: NormDiagnostics


def primitive_rss_normfactors(
    modes: Sequence[RawModeColumn],
    reference_lattice: Sequence[Sequence[object]],
    centering_index: int,
    *,
    rss_tolerance: float = 1.0e-12,
) -> DisplaciveNorms:
    lat = np.asarray(_finite_lattice(reference_lattice), dtype=float)
    if isinstance(centering_index, bool) or not isinstance(centering_index, Integral) or int(centering_index) <= 0:
        _fail("invalid_centering_index", "centering index must be a positive integer")
    tol = _positive_finite(rss_tolerance, "RSS normalization tolerance")
    ordered = tuple(sorted(modes, key=lambda m: m.column_index))
    c_vals, p_vals, nfs = [], [], []
    max_err = 0.0
    c_idx = int(centering_index)
    for m in ordered:
        arr = np.asarray(m.displacements, dtype=float)
        if arr.ndim != 2 or arr.shape[1] != 3 or not np.all(np.isfinite(arr)):
            _fail("invalid_mode_displacements", f"mode {m.mode_id!r} is not one finite Nx3 array")
        cart = arr @ lat
        conv = float(np.sum(cart * cart))
        prim = conv / c_idx
        if not math.isfinite(prim) or prim <= 0:
            _fail("zero_mode_norm", f"mode {m.mode_id!r} has zero or invalid primitive RSS")
        nf = 1.0 / math.sqrt(prim)
        err = abs(prim * nf * nf - 1.0)
        if err > tol:
            _fail("mode_norm_roundtrip_failure", f"mode {m.mode_id!r} failed primitive RSS normalization")
        c_vals.append(conv)
        p_vals.append(prim)
        nfs.append(nf)
        max_err = max(max_err, err)
    return DisplaciveNorms(tuple(m.mode_id for m in ordered), tuple(nfs), NormDiagnostics(tuple(c_vals), tuple(p_vals), max_err))


@dataclass(frozen=True)
class ExactChildFrame:
    frame_id: str
    operations: tuple[ExactSeitzOperation, ...]
    reference_lattice: tuple[FloatVector, FloatVector, FloatVector]
    conventional_basis: RationalMatrix | None
    primitive_translation_basis: RationalMatrix | None
    metric_relative_tolerance: float

    @classmethod
    def from_values(
        cls,
        frame_id: str,
        operations: Sequence[ExactSeitzOperation],
        reference_lattice: Sequence[Sequence[object]],
        *,
        conventional_basis: Sequence[Sequence[object]] | None = None,
        primitive_translation_basis: Sequence[Sequence[object]] | None = None,
        metric_relative_tolerance: float = 1.0e-8,
    ) -> ExactChildFrame:
        ident = _identifier(frame_id, "child frame ID", "invalid_frame_id")
        if (conventional_basis is None) != (primitive_translation_basis is None):
            _fail("incomplete_centering_lattices", "conventional and primitive bases must be supplied together")
        conv = None if conventional_basis is None else rational_matrix(conventional_basis)
        prim = None if primitive_translation_basis is None else rational_matrix(primitive_translation_basis)
        emitted = canonicalize_emitted_seitz(operations)
        lat = _finite_lattice(reference_lattice)
        mtol = _positive_finite(metric_relative_tolerance, "reference metric relative tolerance")
        _validate_metric_compatibility(emitted, lat, mtol)
        return cls(ident, emitted, lat, conv, prim, mtol)


@dataclass(frozen=True)
class DisplaciveModelDiagnostics:
    status: str
    operation_count: int
    atom_count: int
    orbit_count: int
    free_coordinate_count: int
    mode_count: int
    centering_index: int
    matrix_rank: int
    max_cartesian_residual_angstrom: float
    max_unit_rss_error: float
    validation_issues: tuple[str, ...] = ()


@dataclass(frozen=True)
class DisplaciveCifModel:
    frame: ExactChildFrame
    atoms: tuple[ChildAtom, ...]
    orbits: tuple[ChildOrbitCoordinate, ...]
    projection: ModeProjection
    canonical_modes: tuple[RawModeColumn, ...]
    centering: CenteringInfo
    norms: DisplaciveNorms
    amplitudes: tuple[float, ...]
    amplitude_convention: str
    diagnostics: DisplaciveModelDiagnostics


def build_displacive_cif_model(
    frame: ExactChildFrame,
    atoms: Sequence[ChildAtom],
    representative_atom_ids: Sequence[str],
    modes: Sequence[RawModeColumn],
    *,
    amplitudes: Sequence[Real] | None = None,
    amplitude_convention: str = _AS_AMPLITUDE_CONVENTION,
    cartesian_tolerance_angstrom: float = 1.0e-8,
    rank_relative_tolerance: float = 1.0e-10,
    require_resolved_provenance: bool = True,
    require_complete: bool = True,
) -> DisplaciveCifModel:
    emitted = canonicalize_emitted_seitz(frame.operations)
    conv_str = str(amplitude_convention).strip()
    if conv_str != _AS_AMPLITUDE_CONVENTION:
        _fail("unsupported_mode_amplitude_convention", "mode amplitudes must be As values in Angstrom on primitive-cell unit modes")
    atom_vals, in_modes = tuple(atoms), tuple(modes)
    if amplitudes is None:
        in_amps = (0.0,) * len(in_modes)
    else:
        try:
            in_amps = tuple(float(v) for v in amplitudes)
        except (TypeError, ValueError, OverflowError) as exc:
            raise DisplaciveModelError("invalid_mode_amplitudes", "mode amplitudes must be finite numbers") from exc
        if len(in_amps) != len(in_modes) or not all(math.isfinite(v) for v in in_amps):
            _fail("invalid_mode_amplitudes", "mode amplitudes must be finite and match the mode count")
    ordered_pairs = tuple(sorted(zip(in_modes, in_amps, strict=True), key=lambda p: p[0].column_index))
    mode_vals = tuple(p[0] for p in ordered_pairs)
    amp_vals = tuple(p[1] for p in ordered_pairs)

    orbits = _build_child_orbits_canonical(atom_vals, representative_atom_ids, emitted)
    centering = _derive_centering_canonical(emitted, conventional_basis=frame.conventional_basis, primitive_translation_basis=frame.primitive_translation_basis)
    if any(len(o.member_atom_ids) % centering.index != 0 for o in orbits):
        _fail("orbit_centering_mismatch", "a conventional-child orbit multiplicity is not divisible by C")
    projection = _project_modes_canonical(
        orbits, atom_vals, emitted, mode_vals,
        frame_id=frame.frame_id, reference_lattice=frame.reference_lattice,
        cartesian_tolerance_angstrom=cartesian_tolerance_angstrom,
        rank_relative_tolerance=rank_relative_tolerance,
        require_resolved_provenance=require_resolved_provenance,
        require_complete=require_complete,
    )
    canon_aids = tuple(a.atom_id for a in atom_vals)
    canon_modes_list: list[RawModeColumn] = []
    for m, sf in zip(mode_vals, projection.input_to_canonical_scale_factors, strict=True):
        dmap = dict(zip(m.atom_ids, m.displacements, strict=True))
        c_disp = np.asarray([dmap[aid] for aid in canon_aids], dtype=float) * sf
        c_prov = m.microscopic_provenance
        if c_prov is not None and m.source_binding_issue() is None:
            c_prov = c_prov.bind_mapping(frame_id=m.frame_id, atom_ids=canon_aids)
        canon_modes_list.append(
            RawModeColumn.from_values(
                m.mode_id, m.column_index, m.frame_id, canon_aids, c_disp,
                ModeScaleProvenance(m.scale_provenance.source, "free_coordinate_max_abs_one", m.scale_provenance.direction_resolved, m.scale_provenance.sign_resolved),
                mode_identity=m.mode_identity, microscopic_provenance=c_prov, microscopic_domain_extension=m.microscopic_domain_extension, label=m.label,
            )
        )
    canon_modes = tuple(canon_modes_list)
    norms = primitive_rss_normfactors(canon_modes, frame.reference_lattice, centering.index)
    if projection.mode_ids != norms.mode_ids:
        _fail("mode_order_mismatch", "projection and normalization use different mode orders")
    pd = projection.diagnostics
    max_res = max(pd.max_transporter_residual_angstrom, pd.max_fixed_space_residual_angstrom, pd.max_reconstruction_residual_angstrom)
    issues = tuple(
        [f"mode {m.mode_id!r}: {iss}" for m in canon_modes if (iss := m.export_validation_issue()) is not None]
        + ([] if pd.mode_count == pd.free_coordinate_count else [f"mode basis is incomplete: {pd.mode_count} columns for {pd.free_coordinate_count} free coordinates"])
        + ([] if pd.matrix_rank == pd.free_coordinate_count else [f"mode matrix is not full rank: rank {pd.matrix_rank} for {pd.free_coordinate_count} free coordinates"])
    )
    return DisplaciveCifModel(
        frame=ExactChildFrame(frame.frame_id, emitted, frame.reference_lattice, frame.conventional_basis, frame.primitive_translation_basis, frame.metric_relative_tolerance),
        atoms=atom_vals, orbits=orbits, projection=projection, canonical_modes=canon_modes,
        centering=centering, norms=norms, amplitudes=amp_vals, amplitude_convention=conv_str,
        diagnostics=DisplaciveModelDiagnostics("validated" if not issues else "diagnostic", len(emitted), len(atom_vals), len(orbits), pd.free_coordinate_count, pd.mode_count, centering.index, pd.matrix_rank, max_res, norms.diagnostics.max_unit_rss_error, issues),
    )


__all__ = [
    "AtomTransporter", "CenteringInfo", "ChildAtom", "ChildOrbitCoordinate", "DeltaParameter",
    "DisplaciveCifModel", "DisplaciveModelDiagnostics", "DisplaciveModelError", "DisplaciveNorms",
    "ExactChildFrame", "ExactSeitzOperation", "FreeCoordinateRow", "ModeProjection",
    "ModeProjectionDiagnostics", "ModeScaleProvenance", "NormDiagnostics", "RawModeColumn",
    "SiteCoordinateModel", "build_child_orbits", "build_displacive_cif_model",
    "canonicalize_emitted_seitz", "conjugate_seitz_operations", "derive_centering_index",
    "primitive_rss_normfactors", "project_modes_to_free_rows", "site_fixed_coordinate_model",
    "transform_fractional_displacement", "transform_fractional_position", "transformed_reference_lattice",
]
