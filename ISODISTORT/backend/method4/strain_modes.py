"""Homogeneous-strain modes in ISODISTORT parent-lattice coordinates."""
from __future__ import annotations

import re
from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction

import numpy as np

ENGINEERING_VOIGT_ORDER = ("11", "22", "33", "2*23", "2*13", "2*12")
ENGINEERING_VOIGT_METRIC = np.diag([1.0, 1.0, 1.0, 0.5, 0.5, 0.5])
PARENT_BASIS_COORDINATE_FRAME = "parent_lattice_basis"
COLUMN_LATTICE_ACTION = "C_deformed = C_parent @ M"
ROW_LATTICE_ACTION = "P_deformed = M @ P_parent"
CHILD_LATTICE_ACTION = "L_child = B @ M @ P_parent"
METRIC_EQUATION = "M @ G_parent @ M = H_parent_basis"
_SQRT_VOIGT_METRIC = np.diag([1.0, 1.0, 1.0, 1.0 / np.sqrt(2.0), 1.0 / np.sqrt(2.0), 1.0 / np.sqrt(2.0)])
_INV_SQRT_VOIGT_METRIC = np.diag([1.0, 1.0, 1.0, np.sqrt(2.0), np.sqrt(2.0), np.sqrt(2.0)])
_DIR_TERM_RE = re.compile(r"(?:(?P<numerator>(?:\d+(?:\.\d*)?|\.\d+)(?:/\d+)?)\*?)?(?P<parameter>[A-Za-z][A-Za-z0-9_]*)(?:/(?P<denominator>\d+))?")


@dataclass(frozen=True, slots=True)
class HomogeneousStrainMode:
    index: int
    q_unit: np.ndarray
    q_raw: np.ndarray
    normfactor: float
    irrep_label: str | None
    label_status: str
    invariance_max_relative_metric_error: float
    unit_norm_error: float
    raw_max_component_error: float
    canonical_label: str | None = None
    irrep_direction: str | None = None


@dataclass(frozen=True, slots=True)
class HomogeneousStrainModeDiagnostics:
    input_rotation_count: int
    point_group_order: int
    fixed_dimension: int
    rotation_metric_preservation_max_relative_error: float
    rotation_determinant_max_error: float
    group_identity_error: float
    group_closure_max_error: float
    representation_identity_error: float
    representation_closure_max_error: float
    fixed_projector_idempotence_max_error: float
    fixed_projector_constraint_max_error: float
    invariance_max_relative_metric_error: float
    orthonormality_max_abs_error: float


@dataclass(frozen=True, slots=True)
class HomogeneousStrainModeResult:
    modes: tuple[HomogeneousStrainMode, ...]
    diagnostics: HomogeneousStrainModeDiagnostics
    projector_engineering: np.ndarray
    projector_orthonormal: np.ndarray
    parent_metric: np.ndarray
    voigt_order: tuple[str, ...] = ENGINEERING_VOIGT_ORDER
    coordinate_frame: str = PARENT_BASIS_COORDINATE_FRAME
    column_lattice_action: str = COLUMN_LATTICE_ACTION
    row_lattice_action: str = ROW_LATTICE_ACTION
    child_lattice_action: str = CHILD_LATTICE_ACTION
    metric_equation: str = METRIC_EQUATION
    basis_source: str = "metric_fixed_space_fallback"
    export_ready: bool = False
    fixed_space_validation_max_error: float = 0.0
    irrep_labels_available: bool = False
    irrep_label_reason: str = "unresolved: canonical parent-Gamma macroscopic basis was not supplied"
    rotations_fractional: tuple[np.ndarray, ...] = ()


@dataclass(frozen=True, slots=True)
class CanonicalStrainModeDefinition:
    label: str
    q_raw: np.ndarray
    irrep_label: str
    irrep_direction: str = ""


def _invariant_direction_parameter_matrix(direction_raw: str, component_count: int) -> tuple[tuple[str, ...], np.ndarray]:
    raw = str(direction_raw).strip()
    if not (raw.startswith("(") and raw.endswith(")")):
        raise ValueError("ISO invariant direction must be parenthesized")
    body = raw[1:-1]
    if ";" in body:
        raise ValueError("Gamma strain direction unexpectedly contains star arms")
    coords = [v.strip() for v in body.split(",")]
    if len(coords) != component_count:
        raise ValueError("ISO invariant direction dimension does not match macroscopic irrep")
    params: list[str] = []
    rows: list[dict[str, Fraction]] = []
    for coord in coords:
        text = re.sub(r"\s+", "", coord)
        if text in {"", "0", "+0", "-0"}:
            rows.append({})
            continue
        signed = text if text[0] in "+-" else f"+{text}"
        terms = re.findall(r"[+-][^+-]+", signed)
        if not terms or "".join(terms) != signed:
            raise ValueError("unsupported nonlinear ISO invariant direction")
        coeffs: dict[str, Fraction] = {}
        for term in terms:
            sign = -1 if term[0] == "-" else 1
            m = _DIR_TERM_RE.fullmatch(term[1:])
            if m is None:
                raise ValueError("unsupported ISO invariant-direction term")
            p = m.group("parameter")
            coeffs[p] = coeffs.get(p, Fraction(0)) + sign * Fraction(m.group("numerator") or 1) / int(m.group("denominator") or 1)
            if p not in params:
                params.append(p)
        rows.append(coeffs)
    if not params:
        return (), np.zeros((component_count, 0), dtype=float)
    return tuple(params), np.array([[float(r.get(p, Fraction(0))) for p in params] for r in rows], dtype=float)


def canonical_strain_definitions_from_iso(macroscopic_basis: object) -> tuple[CanonicalStrainModeDefinition, ...]:
    if getattr(macroscopic_basis, "status", "unresolved") == "unresolved":
        raise ValueError(f"ISO macroscopic strain basis is unresolved: {getattr(macroscopic_basis, 'reason', None) or 'unknown reason'}")
    if str(getattr(macroscopic_basis, "rank_signature", "")) != "[12]":
        raise ValueError("ISO macroscopic strain basis must use rank [12]")
    if tuple(str(v) for v in getattr(macroscopic_basis, "coefficient_basis", ())) != ("xx", "yy", "zz", "yz", "xz", "xy"):
        raise ValueError("ISO macroscopic strain basis uses an unknown component order")

    dirs_by_ir: dict[str, list[object]] = {}
    for d in getattr(macroscopic_basis, "invariant_directions", ()):
        dirs_by_ir.setdefault(str(d.irrep_label), []).append(d)
    blocks = tuple(getattr(macroscopic_basis, "blocks", ()))
    mults: dict[str, int] = {}
    for b in blocks:
        mults[str(b.global_irrep)] = mults.get(str(b.global_irrep), 0) + 1

    defs: list[CanonicalStrainModeDefinition] = []
    for block in blocks:
        ir = str(block.global_irrep)
        matching = dirs_by_ir.get(ir, [])
        if not matching:
            continue
        udirs = {str(x.direction_raw) for x in matching}
        if len(udirs) != 1:
            raise ValueError(f"ISO returned multiple invariant directions for strain irrep {ir}")
        inv_dir = next(iter(udirs))
        comps = tuple(block.components)
        params, dmat = _invariant_direction_parameter_matrix(inv_dir, len(comps))
        cols = []
        for comp in comps:
            vec = comp.as_float_vector()
            if vec is None or np.asarray(vec).shape != (6,):
                raise ValueError(f"ISO strain component for {ir} is numerically unresolved")
            cols.append(np.asarray(vec, dtype=float))
        inv_vecs = np.column_stack(cols) @ dmat
        suffix = f"_{int(block.copy_index)}" if mults[ir] > 1 and block.copy_index is not None else ""
        for ci, p in enumerate(params):
            q_raw = np.array(inv_vecs[:, ci], copy=True)
            max_c = float(np.max(np.abs(q_raw), initial=0.0))
            thresh = max(1.0e-12, max_c * 1.0e-10)
            if next((v for v in q_raw if abs(float(v)) > thresh), 0.0) < 0.0:
                q_raw *= -1.0
            if max_c <= thresh:
                raise ValueError(f"ISO invariant direction for strain irrep {ir} is zero")
            q_raw /= max_c
            defs.append(CanonicalStrainModeDefinition(label=f"{ir}strain{suffix}({p})", q_raw=q_raw, irrep_label=ir, irrep_direction=inv_dir))
    return tuple(defs)


def _matrix3(values: object, description: str) -> np.ndarray:
    m = np.asarray(getattr(values, "rotation_matrix", values), dtype=float)
    if m.shape != (3, 3):
        raise ValueError(f"{description} must be a 3x3 matrix")
    if not bool(np.all(np.isfinite(m))):
        raise ValueError(f"{description} must contain only finite values")
    return m


def engineering_voigt_to_tensor(values: Sequence[float] | np.ndarray) -> np.ndarray:
    q = np.asarray(values, dtype=float)
    if q.shape != (6,):
        raise ValueError("engineering Voigt strain must contain six values")
    if not bool(np.all(np.isfinite(q))):
        raise ValueError("engineering Voigt strain must contain only finite values")
    return np.array([[q[0], q[5] / 2.0, q[4] / 2.0], [q[5] / 2.0, q[1], q[3] / 2.0], [q[4] / 2.0, q[3] / 2.0, q[2]]], dtype=float)


def tensor_to_engineering_voigt(values: object, *, symmetry_tolerance: float = 1.0e-10) -> np.ndarray:
    t = _matrix3(values, "strain tensor")
    if float(np.max(np.abs(t - t.T))) > symmetry_tolerance:
        raise ValueError("strain tensor must be symmetric")
    t = (t + t.T) / 2.0
    return np.array([t[0, 0], t[1, 1], t[2, 2], 2.0 * t[1, 2], 2.0 * t[0, 2], 2.0 * t[0, 1]], dtype=float)


def parent_basis_metric_perturbation(q: Sequence[float] | np.ndarray, parent_metric: object) -> np.ndarray:
    g = _matrix3(parent_metric, "parent metric")
    e = engineering_voigt_to_tensor(q)
    return e @ g + g @ e


def finite_metric_coordinates(parent_metric, multiplier, unit_modes, *, relative_tolerance: float, rotations=()):
    """Fit H-G to L_G(U) with L_G(E)=EG+GE, not M-I to U.

    U must be a complete, validated strain tangent basis. Whiten by H so
    a long unrelated axis cannot mask an error on a short one. When provided,
    the actual fractional rotations independently test finite symmetry.
    The returned coefficients are metric-chart coordinates, not ISO amplitudes.
    """
    g = _matrix3(parent_metric, "parent metric")
    m = _matrix3(multiplier, "finite strain multiplier")
    u = np.asarray(unit_modes, dtype=float)
    if u.ndim != 2 or u.shape[0] != 6 or not np.isfinite(u).all() or not u.shape[1]:
        raise ValueError("finite metric requires nonempty finite strain columns")
    if not np.isfinite(relative_tolerance) or relative_tolerance <= 0:
        raise ValueError("finite metric relative tolerance must be positive")
    if not np.allclose(m, m.T, atol=1.e-12, rtol=0) or np.linalg.eigvalsh(m).min() <= 0:
        raise ValueError("finite strain multiplier must be symmetric positive definite")
    h = m @ g @ m.T
    whiten = np.linalg.inv(np.linalg.cholesky(h))

    def relative(tensor):
        return (whiten @ tensor @ whiten.T).ravel()

    symmetry_error = 0.
    for rotation in rotations:
        r = _matrix3(rotation, "fractional rotation")
        residual = float(np.linalg.norm(relative(r.T @ h @ r - h)))
        if not np.isfinite(residual) or residual > relative_tolerance:
            raise ValueError(f"finite metric violates subgroup rotation (relative residual {residual:.6g})")
        symmetry_error = max(symmetry_error, residual)
    columns = np.column_stack([relative(parent_basis_metric_perturbation(col, g)) for col in u.T])
    delta = relative(h - g)
    coeffs, _, rank, _ = np.linalg.lstsq(columns, delta, rcond=None)
    if rank < u.shape[1]:
        raise ValueError("canonical strain basis is dependent in finite metric coordinates")
    error = float(np.linalg.norm(columns @ coeffs - delta))
    if not np.isfinite(error) or error > relative_tolerance:
        raise ValueError(f"finite metric is outside the selected subgroup's canonical strain fixed space (relative residual {error:.6g})")
    return coeffs, error, symmetry_error if len(rotations) else None


def _metric_congruence_action(rotation: np.ndarray) -> np.ndarray:
    cols = []
    for i in range(6):
        q = np.zeros(6, dtype=float)
        q[i] = 1.0
        cols.append(tensor_to_engineering_voigt(rotation.T @ engineering_voigt_to_tensor(q) @ rotation))
    return np.column_stack(cols)


def _metric_perturbation_map(parent_metric: np.ndarray) -> np.ndarray:
    cols = []
    for i in range(6):
        q = np.zeros(6, dtype=float)
        q[i] = 1.0
        cols.append(tensor_to_engineering_voigt(parent_basis_metric_perturbation(q, parent_metric)))
    return np.column_stack(cols)


def parent_basis_strain_action(rotation_fractional: object, parent_lattice: object) -> np.ndarray:
    rot = _matrix3(rotation_fractional, "fractional rotation")
    parent = _matrix3(parent_lattice, "parent lattice")
    if abs(float(np.linalg.det(parent))) <= np.finfo(float).eps:
        raise ValueError("parent lattice must be nonsingular")
    sylv = _metric_perturbation_map(parent @ parent.T)
    return np.linalg.solve(sylv, _metric_congruence_action(rot) @ sylv)


def _validated_fractional_rotations(rotations: Sequence[object], parent_metric: np.ndarray, metric_tolerance: float) -> tuple[tuple[np.ndarray, ...], float, float]:
    if not rotations:
        raise ValueError("at least one fractional rotation is required")
    valid: list[np.ndarray] = []
    max_m_err = max_d_err = 0.0
    scale = max(float(np.linalg.norm(parent_metric)), 1.0)
    for i, val in enumerate(rotations):
        rot = _matrix3(val, f"fractional rotation {i}")
        m_err = float(np.linalg.norm(rot.T @ parent_metric @ rot - parent_metric) / scale)
        d_err = abs(abs(float(np.linalg.det(rot))) - 1.0)
        max_m_err, max_d_err = max(max_m_err, m_err), max(max_d_err, d_err)
        if max(m_err, d_err) > metric_tolerance:
            raise ValueError(f"fractional rotation {i} does not preserve the supplied parent metric")
        if not any(np.allclose(rot, old, rtol=0.0, atol=metric_tolerance) for old in valid):
            valid.append(rot)
    valid.sort(key=lambda m: tuple(np.round(m, 12).reshape(-1)))
    return tuple(valid), max_m_err, max_d_err


def _set_identity_closure_errors(matrices: Sequence[np.ndarray]) -> tuple[float, float]:
    eye = np.eye(matrices[0].shape[0])
    id_err = min(float(np.max(np.abs(m - eye))) for m in matrices)
    cl_err = max(
        min(float(np.max(np.abs(a @ b - c))) for c in matrices)
        for a in matrices for b in matrices
    )
    return id_err, cl_err


def _deterministic_projector_basis(projector: np.ndarray, dimension: int, tolerance: float) -> np.ndarray:
    vecs: list[np.ndarray] = []
    for c in range(projector.shape[0]):
        v = np.array(projector[:, c], dtype=float, copy=True)
        for _ in range(2):
            for prev in vecs:
                v -= prev * float(prev @ v)
        norm = float(np.linalg.norm(v))
        if norm <= tolerance:
            continue
        v /= norm
        if next((x for x in v if abs(float(x)) > tolerance), 0.0) < 0.0:
            v *= -1.0
        vecs.append(v)
        if len(vecs) == dimension:
            break
    if len(vecs) != dimension:
        raise RuntimeError("could not construct a deterministic fixed-space basis")
    return np.column_stack(vecs)


def compute_homogeneous_strain_modes(
    rotations_fractional: Sequence[object], parent_lattice: object, *,
    metric_tolerance: float = 1.0e-7, group_tolerance: float = 1.0e-7,
    rank_relative_tolerance: float = 1.0e-10, rank_absolute_tolerance: float = 1.0e-12,
) -> HomogeneousStrainModeResult:
    if metric_tolerance <= 0.0 or group_tolerance <= 0.0:
        raise ValueError("metric and group tolerances must be positive")
    if rank_relative_tolerance <= 0.0 or rank_absolute_tolerance <= 0.0:
        raise ValueError("rank tolerances must be positive")
    parent = _matrix3(parent_lattice, "parent lattice")
    if abs(float(np.linalg.det(parent))) <= np.finfo(float).eps:
        raise ValueError("parent lattice must be nonsingular")
    g = parent @ parent.T
    rots, m_err, d_err = _validated_fractional_rotations(rotations_fractional, g, metric_tolerance)
    id_err, cl_err = _set_identity_closure_errors(rots)
    if id_err > group_tolerance:
        raise ValueError("fractional rotations do not contain the identity")
    if cl_err > group_tolerance:
        raise ValueError("fractional rotations are not closed under multiplication")

    sylv = _metric_perturbation_map(g)
    cong = tuple(_metric_congruence_action(r) for r in rots)
    rep_id, rep_cl = _set_identity_closure_errors(tuple(np.linalg.solve(sylv, a @ sylv) for a in cong))
    if rep_id > group_tolerance * 10.0:
        raise RuntimeError("parent-basis strain representation lacks an identity")
    if rep_cl > group_tolerance * 10.0:
        raise RuntimeError("parent-basis strain representation is not closed")

    constraints = np.vstack([(a @ sylv - sylv) @ _INV_SQRT_VOIGT_METRIC for a in cong])
    _, sing, vt = np.linalg.svd(constraints, full_matrices=True)
    r_tol = max(rank_absolute_tolerance, rank_relative_tolerance * (float(sing[0]) if len(sing) else 0.0))
    c_rank = int(np.sum(sing > r_tol))
    f_dim = 6 - c_rank
    null_b = vt[c_rank:].T
    p_orth = null_b @ null_b.T
    p_orth = (p_orth + p_orth.T) / 2.0
    b_orth = _deterministic_projector_basis(p_orth, f_dim, max(rank_absolute_tolerance, rank_relative_tolerance))
    q_u_mat = _INV_SQRT_VOIGT_METRIC @ b_orth
    orth_err = float(np.max(np.abs(q_u_mat.T @ ENGINEERING_VOIGT_METRIC @ q_u_mat - np.eye(f_dim)), initial=0.0))

    modes: list[HomogeneousStrainMode] = []
    global_inv_err = 0.0
    g_scale = max(float(np.linalg.norm(g)), 1.0)
    for col in range(f_dim):
        q_u = q_u_mat[:, col]
        nf = float(np.max(np.abs(q_u)))
        if nf <= rank_absolute_tolerance:
            raise RuntimeError("fixed-space basis contains a zero strain mode")
        q_r = q_u / nf
        dg = parent_basis_metric_perturbation(q_u, g)
        d_scale = max(float(np.linalg.norm(dg)), g_scale)
        inv_err = max(float(np.linalg.norm(r.T @ dg @ r - dg) / d_scale) for r in rots)
        global_inv_err = max(global_inv_err, inv_err)
        modes.append(HomogeneousStrainMode(
            index=col + 1, q_unit=np.array(q_u, copy=True), q_raw=np.array(q_r, copy=True),
            normfactor=nf, irrep_label=None, label_status="unlabeled",
            invariance_max_relative_metric_error=inv_err,
            unit_norm_error=abs(float(q_u.T @ ENGINEERING_VOIGT_METRIC @ q_u) - 1.0),
            raw_max_component_error=abs(float(np.max(np.abs(q_r))) - 1.0),
        ))

    diag = HomogeneousStrainModeDiagnostics(
        input_rotation_count=len(rotations_fractional), point_group_order=len(rots), fixed_dimension=f_dim,
        rotation_metric_preservation_max_relative_error=m_err, rotation_determinant_max_error=d_err,
        group_identity_error=id_err, group_closure_max_error=cl_err,
        representation_identity_error=rep_id, representation_closure_max_error=rep_cl,
        fixed_projector_idempotence_max_error=float(np.max(np.abs(p_orth @ p_orth - p_orth))),
        fixed_projector_constraint_max_error=float(np.max(np.abs(constraints @ p_orth), initial=0.0)),
        invariance_max_relative_metric_error=global_inv_err, orthonormality_max_abs_error=orth_err,
    )
    return HomogeneousStrainModeResult(
        modes=tuple(modes), diagnostics=diag,
        projector_engineering=_INV_SQRT_VOIGT_METRIC @ p_orth @ _SQRT_VOIGT_METRIC,
        projector_orthonormal=p_orth, parent_metric=np.array(g, copy=True),
        rotations_fractional=tuple(r.copy() for r in rots),
    )


def apply_canonical_strain_basis(
    fixed_space: HomogeneousStrainModeResult,
    definitions: Sequence[CanonicalStrainModeDefinition],
    *,
    validation_tolerance: float = 5.0e-4,
) -> HomogeneousStrainModeResult:
    expected = fixed_space.diagnostics.fixed_dimension
    if len(definitions) != expected:
        raise ValueError("canonical strain mode count does not equal metric fixed-space dimension")
    if validation_tolerance <= 0.0:
        raise ValueError("canonical strain validation tolerance must be positive")

    raw_cols, unit_cols, nfs = [], [], []
    for d in definitions:
        raw = np.asarray(d.q_raw, dtype=float)
        if raw.shape != (6,) or not np.all(np.isfinite(raw)):
            raise ValueError("canonical strain q_raw must contain six finite values")
        if abs(float(np.max(np.abs(raw), initial=0.0)) - 1.0) > 1.0e-10:
            raise ValueError("canonical strain q_raw must use max-component-one website coordinates")
        sq = float(raw @ ENGINEERING_VOIGT_METRIC @ raw)
        if sq <= np.finfo(float).eps:
            raise ValueError("canonical strain q_raw must be nonzero")
        nf = 1.0 / np.sqrt(sq)
        raw_cols.append(np.array(raw, copy=True))
        unit_cols.append(nf * raw)
        nfs.append(float(nf))

    u_mat = np.column_stack(unit_cols)
    y_mat = _SQRT_VOIGT_METRIC @ u_mat
    sing = np.linalg.svd(y_mat, compute_uv=False)
    if len(sing) != expected or float(np.min(sing, initial=1.0)) <= 1.0e-10:
        raise ValueError("canonical strain modes are linearly dependent")
    orth_y, _ = np.linalg.qr(y_mat)
    val_err = max(
        float(np.max(np.abs(orth_y @ orth_y.T - fixed_space.projector_orthonormal), initial=0.0)),
        float(np.max(np.abs(u_mat.T @ ENGINEERING_VOIGT_METRIC @ u_mat - np.eye(expected)), initial=0.0)),
    )
    if val_err > validation_tolerance:
        raise ValueError("canonical ISO strain basis does not match the metric fixed space")

    eye6 = np.eye(6)
    modes = tuple(
        HomogeneousStrainMode(
            index=i, q_unit=np.array(unit, copy=True), q_raw=np.array(raw, copy=True),
            normfactor=nf, irrep_label=d.irrep_label, label_status="canonical_iso_macro",
            invariance_max_relative_metric_error=float(np.linalg.norm((eye6 - fixed_space.projector_orthonormal) @ (_SQRT_VOIGT_METRIC @ unit))),
            unit_norm_error=abs(float(unit @ ENGINEERING_VOIGT_METRIC @ unit) - 1.0),
            raw_max_component_error=abs(float(np.max(np.abs(raw))) - 1.0),
            canonical_label=d.label, irrep_direction=d.irrep_direction,
        )
        for i, (d, raw, unit, nf) in enumerate(zip(definitions, raw_cols, unit_cols, nfs, strict=True), start=1)
    )
    return HomogeneousStrainModeResult(
        modes=modes, diagnostics=fixed_space.diagnostics,
        projector_engineering=fixed_space.projector_engineering,
        projector_orthonormal=fixed_space.projector_orthonormal,
        parent_metric=fixed_space.parent_metric, rotations_fractional=fixed_space.rotations_fractional,
        basis_source="iso_display_distortion_rank_12", export_ready=True,
        fixed_space_validation_max_error=val_err, irrep_labels_available=True,
        irrep_label_reason="canonical labels parsed from ISO rank-[12] macroscopic blocks",
    )


__all__ = [
    "CHILD_LATTICE_ACTION", "COLUMN_LATTICE_ACTION", "ENGINEERING_VOIGT_METRIC",
    "ENGINEERING_VOIGT_ORDER", "METRIC_EQUATION", "PARENT_BASIS_COORDINATE_FRAME",
    "ROW_LATTICE_ACTION", "CanonicalStrainModeDefinition", "HomogeneousStrainMode",
    "HomogeneousStrainModeDiagnostics", "HomogeneousStrainModeResult",
    "apply_canonical_strain_basis", "canonical_strain_definitions_from_iso",
    "compute_homogeneous_strain_modes", "engineering_voigt_to_tensor",
    "finite_metric_coordinates", "parent_basis_metric_perturbation", "parent_basis_strain_action",
    "tensor_to_engineering_voigt",
]
