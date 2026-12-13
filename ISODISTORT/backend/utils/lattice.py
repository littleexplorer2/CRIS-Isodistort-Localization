"""Exact rational lattice arithmetic and ITA cell reduction shared by ISODISTORT.

Rows are direct-lattice basis vectors in parent conventional coordinates.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from fractions import Fraction
from numbers import Integral, Real

import numpy as np

Rational = Fraction
RationalMatrix = tuple[tuple[Fraction, Fraction, Fraction], ...]
RationalVector = tuple[Fraction, Fraction, Fraction]

_CENTERING_TABLES: dict[str, RationalMatrix] = {
    "P": ((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1), Fraction(0)), (Fraction(0), Fraction(0), Fraction(1))),
    "I": ((Fraction(-1, 2), Fraction(1, 2), Fraction(1, 2)), (Fraction(1, 2), Fraction(-1, 2), Fraction(1, 2)), (Fraction(1, 2), Fraction(1, 2), Fraction(-1, 2))),
    "F": ((Fraction(0), Fraction(1, 2), Fraction(1, 2)), (Fraction(1, 2), Fraction(0), Fraction(1, 2)), (Fraction(1, 2), Fraction(1, 2), Fraction(0))),
    "A": ((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1, 2), Fraction(1, 2)), (Fraction(0), Fraction(-1, 2), Fraction(1, 2))),
    "B": ((Fraction(1, 2), Fraction(0), Fraction(1, 2)), (Fraction(0), Fraction(1), Fraction(0)), (Fraction(-1, 2), Fraction(0), Fraction(1, 2))),
    "C": ((Fraction(1, 2), Fraction(1, 2), Fraction(0)), (Fraction(-1, 2), Fraction(1, 2), Fraction(0)), (Fraction(0), Fraction(0), Fraction(1))),
    "R": ((Fraction(2, 3), Fraction(1, 3), Fraction(1, 3)), (Fraction(-1, 3), Fraction(1, 3), Fraction(1, 3)), (Fraction(-1, 3), Fraction(-2, 3), Fraction(1, 3))),
}


def as_fraction(value: str | int | float | Fraction) -> Fraction:
    """Parse one finite scalar without changing its stated exact value."""
    if isinstance(value, Fraction):
        return value
    if isinstance(value, Integral):
        return Fraction(int(value), 1)
    if isinstance(value, Real):
        num = float(value)
        if not math.isfinite(num):
            raise ValueError(f"Lattice value must be finite, got {value!r}")
        return Fraction(str(num)).limit_denominator(1_000_000_000_000)
    text = str(value).strip()
    if not text:
        raise ValueError("Lattice value cannot be empty")
    try:
        return Fraction(text)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError(f"Invalid rational lattice value: {value!r}") from exc


def rational_matrix(rows: Sequence[Sequence[str | int | float | Fraction]]) -> RationalMatrix:
    """Return a validated nonsingular 3x3 rational matrix."""
    if len(rows) != 3 or any(len(r) != 3 for r in rows):
        raise ValueError("Basis matrix must be 3x3")
    mat: RationalMatrix = tuple(tuple(as_fraction(v) for v in r) for r in rows)  # type: ignore[misc]
    if determinant(mat) == 0:
        raise ValueError("Basis vectors must be linearly independent")
    return mat


def rational_vector(values: Sequence[str | int | float | Fraction]) -> RationalVector:
    if len(values) != 3:
        raise ValueError("wavevector must contain exactly three components")
    return tuple(as_wavevector_fraction(v) for v in values)  # type: ignore[return-value]


def as_wavevector_fraction(value: str | int | float | Fraction) -> Fraction:
    recovered = as_fraction(value)
    if isinstance(value, Real) and not isinstance(value, Integral):
        stated = Fraction(str(float(value)))
        if (2 * recovered).denominator == 1 and stated != recovered:
            return stated
    return recovered


def crystallographic_fraction(value: object) -> Fraction:
    num = float(value)
    if not math.isfinite(num):
        raise ValueError(f"non-finite spglib symmetry value: {value!r}")
    cand = Fraction(num).limit_denominator(1_000_000)
    if abs(float(cand) - num) > 128 * math.ulp(1.0) * max(1.0, abs(num)):
        raise ValueError(f"spglib value {num!r} is not a verified crystallographic rational")
    return cand


def wavevector_translation_phases(
    wavevector: Sequence[str | int | float | Fraction],
    translations: Sequence[Sequence[str | int | float | Fraction]],
) -> tuple[Fraction, ...]:
    k = rational_vector(wavevector)
    return tuple(sum(c * v for c, v in zip(rational_vector(tr), k, strict=True)) for tr in translations)


def real_translation_character_sign(
    wavevector: Sequence[str | int | float | Fraction],
    translation: Sequence[str | int | float | Fraction],
) -> int:
    (phase,) = wavevector_translation_phases(wavevector, [translation])
    if (2 * phase).denominator != 1:
        raise ValueError("translation character requires paired real/complex modes")
    return 1 if phase.denominator == 1 else -1


def identity_matrix() -> RationalMatrix:
    return _CENTERING_TABLES["P"]


def transpose(matrix: RationalMatrix) -> RationalMatrix:
    return tuple(tuple(matrix[j][i] for j in range(3)) for i in range(3))  # type: ignore[return-value]


def multiply(left: RationalMatrix, right: RationalMatrix) -> RationalMatrix:
    return tuple(tuple(sum(left[i][k] * right[k][j] for k in range(3)) for j in range(3)) for i in range(3))  # type: ignore[return-value]


def determinant(matrix: RationalMatrix) -> Fraction:
    a, b, c = matrix
    return a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])


def inverse(matrix: RationalMatrix) -> RationalMatrix:
    det = determinant(matrix)
    if det == 0:
        raise ValueError("Basis vectors must be linearly independent")
    a, b, c = matrix
    cof = (
        (b[1] * c[2] - b[2] * c[1], -(b[0] * c[2] - b[2] * c[0]), b[0] * c[1] - b[1] * c[0]),
        (-(a[1] * c[2] - a[2] * c[1]), a[0] * c[2] - a[2] * c[0], -(a[0] * c[1] - a[1] * c[0])),
        (a[1] * b[2] - a[2] * b[1], -(a[0] * b[2] - a[2] * b[0]), a[0] * b[1] - a[1] * b[0]),
    )
    return tuple(tuple(v / det for v in row) for row in transpose(cof))  # type: ignore[return-value]


def is_integral(matrix: RationalMatrix) -> bool:
    return all(v.denominator == 1 for row in matrix for v in row)


def is_sublattice(child: RationalMatrix, parent: RationalMatrix) -> bool:
    return is_integral(multiply(child, inverse(parent)))


def integer_row_hnf(rows: Sequence[Sequence[int]]) -> tuple[tuple[int, int, int], ...]:
    """Exact upper-triangular row Hermite Normal Form for a rank-3 integer lattice."""
    work = [[int(v) for v in row] for row in rows if any(int(v) != 0 for v in row)]
    if len(work) < 3:
        raise ValueError("Integer lattice generator set must have rank 3")
    for col in range(3):
        while True:
            nz = [r for r in range(col, len(work)) if work[r][col] != 0]
            if not nz:
                raise ValueError("Integer lattice generator set is rank-deficient")
            piv_r = min(nz, key=lambda r: abs(work[r][col]))
            work[col], work[piv_r] = work[piv_r], work[col]
            if work[col][col] < 0:
                work[col] = [-v for v in work[col]]
            piv = work[col][col]
            changed = False
            for r in range(col + 1, len(work)):
                if work[r][col] != 0:
                    q = work[r][col] // piv
                    work[r] = [work[r][c] - q * work[col][c] for c in range(3)]
                    changed = changed or work[r][col] != 0
            if not changed:
                break
        piv = work[col][col]
        for r in range(col):
            if q := work[r][col] // piv:
                work[r] = [work[r][c] - q * work[col][c] for c in range(3)]
    return (
        (work[0][0], work[0][1], work[0][2]),
        (0, work[1][1], work[1][2]),
        (0, 0, work[2][2]),
    )


def canonical_lattice_hnf(matrix: RationalMatrix) -> RationalMatrix:
    denom = math.lcm(*(v.denominator for row in matrix for v in row))
    hnf = integer_row_hnf([[int(v * denom) for v in row] for row in matrix])
    return tuple(tuple(Fraction(v, denom) for v in row) for row in hnf)  # type: ignore[return-value]


def canonical_orbit_hnf(
    matrix: RationalMatrix,
    parent_rotations: Sequence[RationalMatrix] | None,
) -> tuple[tuple[tuple[int, int], ...], ...]:
    best = matrix_key(canonical_lattice_hnf(matrix))
    for rot in parent_rotations or ():
        cand = matrix_key(canonical_lattice_hnf(multiply(matrix, transpose(rot))))
        if cand < best:
            best = cand
    return best


def rational_rref(rows: Sequence[Sequence[Fraction]]) -> tuple[list[list[Fraction]], list[int]]:
    if not rows:
        return [], []
    width = len(rows[0])
    work = [[Fraction(v) for v in row] for row in rows]
    pivots: list[int] = []
    pr = 0
    for col in range(width):
        piv = next((r for r in range(pr, len(work)) if work[r][col] != 0), None)
        if piv is None:
            continue
        work[pr], work[piv] = work[piv], work[pr]
        scale = work[pr][col]
        work[pr] = [v / scale for v in work[pr]]
        for r in range(len(work)):
            if r != pr and work[r][col] != 0:
                fac = work[r][col]
                work[r] = [a - fac * b for a, b in zip(work[r], work[pr], strict=True)]
        pivots.append(col)
        pr += 1
        if pr == len(work):
            break
    return work, pivots


def rational_column_space_projector(matrix: Sequence[Sequence[Fraction]]) -> tuple[tuple[Fraction, ...], ...]:
    if not matrix or not matrix[0]:
        raise ValueError("matrix is empty")
    width = len(matrix[0])
    if any(len(row) != width for row in matrix):
        raise ValueError("matrix is ragged")
    _, pivot_cols = rational_rref(matrix)
    if not pivot_cols:
        raise ValueError("matrix has rank zero")
    basis = [[Fraction(row[c]) for c in pivot_cols] for row in matrix]
    rank = len(pivot_cols)
    gram = [[sum((basis[r][i] * basis[r][j] for r in range(len(basis))), Fraction(0)) for j in range(rank)] for i in range(rank)]
    aug = [[*gram[i], *(Fraction(int(i == j)) for j in range(rank))] for i in range(rank)]
    inv_rref, inv_pivs = rational_rref(aug)
    if inv_pivs != list(range(rank)):
        raise ValueError("Gram matrix is singular")
    g_inv = [row[rank:] for row in inv_rref]
    return tuple(
        tuple(
            sum((basis[i][a] * g_inv[a][b] * basis[j][b] for a in range(rank) for b in range(rank)), Fraction(0))
            for j in range(len(basis))
        )
        for i in range(len(basis))
    )


def translation_lattice_from_cosets(translations: Sequence[Sequence[str | int | float | Fraction]]) -> RationalMatrix:
    cosets: list[RationalVector] = [(Fraction(0), Fraction(0), Fraction(0))]
    for tr in translations:
        if len(tr) != 3:
            raise ValueError("translation cosets must contain three components")
        red = tuple(as_fraction(v) % 1 for v in tr)
        if red not in cosets:
            cosets.append(red)  # type: ignore[arg-type]
    gens = [*identity_matrix(), *cosets[1:]]
    denom = math.lcm(*(v.denominator for vec in gens for v in vec))
    hnf = integer_row_hnf([[int(v * denom) for v in vec] for vec in gens])
    mat: RationalMatrix = tuple(tuple(Fraction(v, denom) for v in row) for row in hnf)  # type: ignore[misc]
    if abs(determinant(mat)) != Fraction(1, len(cosets)):
        raise ValueError("failed to reconstruct the uploaded cell's translation lattice")
    return mat


def same_lattice(left: RationalMatrix, right: RationalMatrix) -> bool:
    t = multiply(left, inverse(right))
    return is_integral(t) and abs(determinant(t)) == 1


def same_lattice_in_point_group_orbit(
    candidate: RationalMatrix,
    selected: RationalMatrix,
    parent_rotations: Sequence[Sequence[Sequence[str | int | float | Fraction]]] | None,
) -> bool:
    orientations = [selected, *(multiply(selected, transpose(rational_matrix(r))) for r in (parent_rotations or ()))]
    return any(same_lattice(candidate, o) for o in orientations)


def centering_primitive_matrix(letter: str) -> RationalMatrix:
    key = (letter or "P").strip().upper()
    if key not in _CENTERING_TABLES:
        raise ValueError(f"Unknown centering symbol: {letter!r}")
    return _CENTERING_TABLES[key]


def centering_multiplicity(letter: str) -> int:
    idx = 1 / abs(determinant(centering_primitive_matrix(letter)))
    if idx.denominator != 1:
        raise ValueError("centering matrix does not define an integral cell index")
    return int(idx)


def to_float_rows(matrix: RationalMatrix) -> list[list[float]]:
    return [[float(v) for v in row] for row in matrix]


def matrix_key(matrix: RationalMatrix) -> tuple[tuple[tuple[int, int], ...], ...]:
    return tuple(tuple((v.numerator, v.denominator) for v in row) for row in matrix)


def add_vec(left: RationalVector, right: RationalVector) -> RationalVector:
    return (left[0] + right[0], left[1] + right[1], left[2] + right[2])


def sub_vec(left: RationalVector, right: RationalVector) -> RationalVector:
    return (left[0] - right[0], left[1] - right[1], left[2] - right[2])


def mat_vec(matrix: RationalMatrix, vector: RationalVector) -> RationalVector:
    return (
        matrix[0][0] * vector[0] + matrix[0][1] * vector[1] + matrix[0][2] * vector[2],
        matrix[1][0] * vector[0] + matrix[1][1] * vector[1] + matrix[1][2] * vector[2],
        matrix[2][0] * vector[0] + matrix[2][1] * vector[1] + matrix[2][2] * vector[2],
    )


def element_symbol(species: str) -> str:
    head = str(species).split(":")[0].strip()
    chars = []
    for ch in head:
        if ch.isalpha():
            chars.append(ch)
        else:
            break
    return "".join(chars) or head


def chemical_signature(site) -> tuple[tuple[str, Fraction], ...]:
    return tuple(sorted((str(sp), Fraction(str(float(occ)))) for sp, occ in site.species.items()))


def _lagrange_gauss_2d(v1: np.ndarray, v2: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Exact 2D Lagrange-Gauss reduction: ||u1|| <= ||u2|| and -||u1||^2/2 <= u1.u2 <= 0."""
    U = np.eye(2, dtype=int)
    a, b = np.array(v1, dtype=float), np.array(v2, dtype=float)
    if float(np.dot(b, b)) + 1e-12 < float(np.dot(a, a)):
        a, b, U = b, a, U[[1, 0]]
    for _ in range(128):
        aa = float(np.dot(a, a))
        if aa <= 1e-15:
            break
        if mu := int(round(float(np.dot(a, b)) / aa)):
            b, U[1] = b - mu * a, U[1] - mu * U[0]
        if float(np.dot(b, b)) + 1e-12 < float(np.dot(a, a)):
            a, b, U = b, a, U[[1, 0]]
        else:
            break
    if float(np.dot(a, b)) > 1e-12:
        b, U[1] = -b, -U[1]
    return U, np.vstack((a, b))


def _shortest_in_2d_parity_coset(parity: tuple[int, int], u_lg: np.ndarray, v_lg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Shortest nonzero vector in a nontrivial coset of Lambda / 2*Lambda (Voronoi theorem)."""
    p = (parity[0] % 2, parity[1] % 2)
    if p == (1, 0):
        return u_lg[0].copy(), v_lg[0].copy()
    if p == (0, 1):
        return u_lg[1].copy(), v_lg[1].copy()
    cp, cm = v_lg[0] + v_lg[1], v_lg[0] - v_lg[1]
    if float(np.dot(cp, cp)) <= float(np.dot(cm, cm)) + 1e-12:
        return (u_lg[0] + u_lg[1]).copy(), cp
    return (u_lg[0] - u_lg[1]).copy(), cm


def _complete_monoclinic_congruence(fixed_par: tuple[int, int], u_lg: np.ndarray, v_lg: np.ndarray, fixed_first: bool) -> np.ndarray:
    """Shortest vector in ``fixed_par`` coset + shortest obtuse complementary basis vector."""
    row_f, vec_f = _shortest_in_2d_parity_coset(fixed_par, u_lg, v_lg)
    other_par = (0, 1) if fixed_par == (1, 0) else (1, 0)
    row_o, vec_o = _shortest_in_2d_parity_coset(other_par, u_lg, v_lg)
    ff = float(np.dot(vec_f, vec_f))
    if ff > 1e-15:
        k = int(round(float(np.dot(vec_o, vec_f)) / ff))
        row_o, vec_o = row_o - k * row_f, vec_o - k * vec_f
    if float(np.dot(vec_f, vec_o)) > 1e-12:
        row_o = -row_o
    return np.vstack((row_f, row_o)) if fixed_first else np.vstack((row_o, row_f))


def reduce_monoclinic_triclinic_basis(
    space_group_number: int,
    basis_vectors: Sequence[Sequence[object]],
    parent_lattice_matrix: np.ndarray,
) -> tuple[RationalMatrix, str] | None:
    """Choose a reduced representative for SG 1..15.

    历史假设，未获证明：官网对等价胞选择同一代表。见
    docs/reference_library/notes/METHODS_EVIDENCE_20261213.md。

    Preserves exact ITA unique-axis-b Cell Choice 1 Hall setting and every
    Seitz operation modulo 1 via the exact congruence subgroup:
      - SG 1, 2: SL(3, Z) Niggli reduction (Krivy & Gruber 1976).
      - SG 3, 4, 6, 10, 11 (P, no c-glide): GL(2, Z) on (a, c), a <= c, beta >= 90.
      - SG 7, 13, 14 (P, c-glide): Gamma_0(2) preserving c mod 2*Lambda, beta >= 90.
      - SG 5, 8, 12 (C, no c-glide): Gamma^0(2) preserving a mod 2*Lambda, beta >= 90.
      - SG 9, 15 (C, c-glide): Gamma(2) preserving a, c mod 2*Lambda, beta >= 90.
    """
    sg = int(space_group_number or 0)
    if not (1 <= sg <= 15):
        return None
    try:
        basis_exact = rational_matrix(basis_vectors)
    except (TypeError, ValueError, ZeroDivisionError):
        return None
    parent_lat = np.asarray(parent_lattice_matrix, dtype=float)
    if parent_lat.shape != (3, 3) or abs(float(np.linalg.det(parent_lat))) < 1e-10:
        return None
    L = np.asarray([[float(v) for v in row] for row in basis_exact], dtype=float) @ parent_lat
    if abs(float(np.linalg.det(L))) < 1e-10:
        return None

    if sg in (1, 2):
        import spglib  # noqa: PLC0415

        l_red = spglib.niggli_reduce(L, eps=1e-5)
        if l_red is None:
            return None
        u_f = l_red @ np.linalg.inv(L)
        u_int = np.rint(u_f).astype(int)
        det_u = int(round(float(np.linalg.det(u_int))))
        if abs(det_u) != 1 or not np.allclose(u_int, u_f, atol=1e-4):
            return None
        if det_u < 0:
            u_int = -u_int
    else:
        la, lb, lc = L[0], L[1], L[2]
        nb = float(np.linalg.norm(lb))
        if abs(float(np.dot(la, lb))) > 1e-4 * float(np.linalg.norm(la)) * nb or abs(float(np.dot(lc, lb))) > 1e-4 * float(np.linalg.norm(lc)) * nb:
            return None
        u_lg, v_lg = _lagrange_gauss_2d(la, lc)
        det_lg = int(u_lg[0, 0] * u_lg[1, 1] - u_lg[0, 1] * u_lg[1, 0])
        if abs(det_lg) != 1:
            return None
        inv_u = det_lg * np.array([[u_lg[1, 1], -u_lg[0, 1]], [-u_lg[1, 0], u_lg[0, 0]]], dtype=int)
        par_a = (int(inv_u[0, 0]) % 2, int(inv_u[0, 1]) % 2)
        par_c = (int(inv_u[1, 0]) % 2, int(inv_u[1, 1]) % 2)

        if sg in (3, 4, 6, 10, 11):
            u2 = u_lg.copy()
        elif sg in (5, 8, 12):
            u2 = _complete_monoclinic_congruence(par_a, u_lg, v_lg, fixed_first=True)
        elif sg in (7, 13, 14):
            u2 = _complete_monoclinic_congruence(par_c, u_lg, v_lg, fixed_first=False)
        else:
            row_a, vec_a = _shortest_in_2d_parity_coset(par_a, u_lg, v_lg)
            row_c, vec_c = _shortest_in_2d_parity_coset(par_c, u_lg, v_lg)
            if float(np.dot(vec_a, vec_c)) > 1e-12:
                row_c = -row_c
            u2 = np.vstack((row_a, row_c))

        det2 = int(u2[0, 0] * u2[1, 1] - u2[0, 1] * u2[1, 0])
        if abs(det2) != 1:
            return None
        u_int = np.array([[u2[0, 0], 0, u2[0, 1]], [0, det2, 0], [u2[1, 0], 0, u2[1, 1]]], dtype=int)

    if np.array_equal(u_int, np.eye(3, dtype=int)):
        return None
    reduced = multiply(rational_matrix(u_int.tolist()), basis_exact)
    raw = ",".join("(" + ",".join(f"{v.numerator}/{v.denominator}" if v.denominator != 1 else str(v.numerator) for v in row) + ")" for row in reduced)
    return reduced, raw
