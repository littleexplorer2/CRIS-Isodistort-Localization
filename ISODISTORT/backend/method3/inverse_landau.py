"""Exact fixed-space tests for inverse-Landau subgroup feasibility.

Scientific basis: Reynolds projector / isotropy-subgroup criterion
(Hatch & Stokes, Phys. Rev. B 65, 014113 (2002); Stokes & Campbell, Acta Cryst. A73, 4-13 (2017)).
"""
from __future__ import annotations

from collections.abc import Callable, Hashable, Iterable, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import TypeAlias

from backend.utils.lattice import as_fraction, rational_rref

GroupElement: TypeAlias = Hashable
RationalVectorN: TypeAlias = tuple[Fraction, ...]
RationalMatrixN: TypeAlias = tuple[tuple[Fraction, ...], ...]
MatrixInput: TypeAlias = Sequence[Sequence[str | int | float | Fraction]]


def _rational_matrix(values: MatrixInput, *, rows: int | None = None, columns: int | None = None, description: str = "matrix") -> RationalMatrixN:
    mat = tuple(tuple(as_fraction(v) for v in r) for r in values)
    if not mat:
        raise ValueError(f"{description} must have at least one row")
    w = len(mat[0])
    if w == 0 or any(len(r) != w for r in mat):
        raise ValueError(f"{description} must be a non-empty rectangular matrix")
    if rows is not None and len(mat) != rows:
        raise ValueError(f"{description} must have {rows} rows, got {len(mat)}")
    if columns is not None and w != columns:
        raise ValueError(f"{description} must have {columns} columns, got {w}")
    return mat


def _zero_matrix(rows: int, columns: int) -> RationalMatrixN:
    return tuple(tuple(Fraction(0) for _ in range(columns)) for _ in range(rows))


def _identity_matrix(dimension: int) -> RationalMatrixN:
    return tuple(tuple(Fraction(r == c) for c in range(dimension)) for r in range(dimension))


def _transpose(matrix: RationalMatrixN) -> RationalMatrixN:
    return tuple(tuple(matrix[r][c] for r in range(len(matrix))) for c in range(len(matrix[0])))


def _matrix_multiply(left: RationalMatrixN, right: RationalMatrixN) -> RationalMatrixN:
    if len(left[0]) != len(right):
        raise ValueError("matrix dimensions are incompatible for multiplication")
    return tuple(
        tuple(sum(left[r][k] * right[k][c] for k in range(len(right))) for c in range(len(right[0])))
        for r in range(len(left))
    )


def _matrix_vector(matrix: RationalMatrixN, vector: RationalVectorN) -> RationalVectorN:
    if len(matrix[0]) != len(vector):
        raise ValueError("matrix and vector dimensions are incompatible")
    return tuple(sum(matrix[r][c] * vector[c] for c in range(len(vector))) for r in range(len(matrix)))


def _block_diagonal(matrices: Sequence[RationalMatrixN]) -> RationalMatrixN:
    dim = sum(len(m) for m in matrices)
    res = [list(r) for r in _zero_matrix(dim, dim)]
    off = 0
    for m in matrices:
        n = len(m)
        for r in range(n):
            for c in range(n):
                res[off + r][off + c] = m[r][c]
        off += n
    return tuple(tuple(r) for r in res)


def _column_space_basis(matrix: RationalMatrixN) -> tuple[RationalVectorN, ...]:
    _, pivs = rational_rref(matrix)
    return tuple(tuple(matrix[r][c] for r in range(len(matrix))) for c in pivs)


def _ordered_group_values(group: FiniteGroup, values: Mapping | Sequence, kind: str) -> list:
    if isinstance(values, Mapping):
        missing = [e for e in group.elements if e not in values]
        extras = [e for e in values if e not in group.elements]
        if missing or extras:
            raise ValueError(f"{kind} keys mismatch group; missing={missing!r}, extra={extras!r}")
        return [values[e] for e in group.elements]
    ordered = list(values)
    if len(ordered) != len(group.elements):
        raise ValueError(f"one {kind.replace('-', ' ')} is required per group element")
    return ordered


def _reachability_verdict(fixed_dim: int, canonical: tuple[GroupElement, ...], stabilizer: tuple[GroupElement, ...]) -> tuple[bool, str | None]:
    if fixed_dim == 0:
        return False, "Fix(H) is zero-dimensional; no non-zero order parameter exists"
    extras = tuple(e for e in stabilizer if e not in set(canonical))
    if extras:
        return False, f"elements outside H act identically on all of Fix(H): {extras!r}"
    return True, None


@dataclass(frozen=True)
class FiniteGroup:
    """A finite group stored as an exact multiplication table."""

    elements: tuple[GroupElement, ...]
    multiplication_table: tuple[tuple[int, ...], ...]
    identity_index: int
    name: str = ""

    def __post_init__(self) -> None:
        n = len(self.elements)
        if n == 0:
            raise ValueError("a finite group must contain at least one element")
        try:
            u = len(set(self.elements))
        except TypeError as exc:
            raise TypeError("finite-group elements must be hashable") from exc
        if u != n:
            raise ValueError("finite-group elements must be unique")
        if not 0 <= self.identity_index < n:
            raise ValueError("identity_index is outside the element table")
        t = self.multiplication_table
        if len(t) != n or any(len(r) != n for r in t):
            raise ValueError("multiplication table must be square and match elements")
        if any(not isinstance(v, int) or isinstance(v, bool) or not 0 <= v < n for r in t for v in r):
            raise ValueError("multiplication table entries must be valid integer indices")

        e = self.identity_index
        for i in range(n):
            if t[e][i] != i or t[i][e] != i:
                raise ValueError("declared identity does not act as a two-sided identity")
            if not any(t[i][c] == e and t[c][i] == e for c in range(n)):
                raise ValueError(f"group element {self.elements[i]!r} has no inverse")
        for a in range(n):
            for b in range(n):
                ab = t[a][b]
                for c in range(n):
                    if t[ab][c] != t[a][t[b][c]]:
                        raise ValueError("multiplication table is not associative")

    @classmethod
    def from_operation(cls, elements: Iterable[GroupElement], identity: GroupElement, multiply: Callable[[GroupElement, GroupElement], GroupElement], *, name: str = "") -> FiniteGroup:
        labels = tuple(elements)
        try:
            indices = {el: i for i, el in enumerate(labels)}
        except TypeError as exc:
            raise TypeError("finite-group elements must be hashable") from exc
        if len(indices) != len(labels):
            raise ValueError("finite-group elements must be unique")
        if identity not in indices:
            raise ValueError("declared identity is not in the element list")
        table: list[tuple[int, ...]] = []
        for left in labels:
            row = []
            for right in labels:
                prod = multiply(left, right)
                if prod not in indices:
                    raise ValueError(f"group is not closed: {left!r} * {right!r} = {prod!r}")
                row.append(indices[prod])
            table.append(tuple(row))
        return cls(labels, tuple(table), indices[identity], name=name)

    @property
    def identity(self) -> GroupElement:
        return self.elements[self.identity_index]

    def index(self, element: GroupElement) -> int:
        try:
            return self.elements.index(element)
        except ValueError as exc:
            raise KeyError(f"unknown group element {element!r}") from exc

    def multiply(self, left: GroupElement, right: GroupElement) -> GroupElement:
        return self.elements[self.multiplication_table[self.index(left)][self.index(right)]]

    def inverse(self, element: GroupElement) -> GroupElement:
        idx = self.index(element)
        t, e = self.multiplication_table, self.identity_index
        for c in range(len(self.elements)):
            if t[idx][c] == e and t[c][idx] == e:
                return self.elements[c]
        raise RuntimeError("validated finite group unexpectedly lacks an inverse")

    def subgroup(self, elements: Iterable[GroupElement]) -> tuple[GroupElement, ...]:
        supplied = tuple(elements)
        try:
            s = set(supplied)
        except TypeError as exc:
            raise TypeError("subgroup elements must be hashable") from exc
        if not supplied:
            raise ValueError("a subgroup cannot be empty")
        if len(s) != len(supplied):
            raise ValueError("subgroup elements must not be repeated")
        if unknown := s.difference(self.elements):
            raise ValueError(f"subgroup contains unknown elements: {unknown!r}")
        if self.identity not in s:
            raise ValueError("subgroup must contain the parent-group identity")
        for a in s:
            if self.inverse(a) not in s:
                raise ValueError("candidate subgroup is not closed under inverses")
            for b in s:
                if self.multiply(a, b) not in s:
                    raise ValueError("candidate subgroup is not closed under multiplication")
        return tuple(e for e in self.elements if e in s)


@dataclass(frozen=True)
class RationalRepresentation:
    """An exact finite-dimensional rational representation of a finite group."""

    group: FiniteGroup
    matrices: tuple[RationalMatrixN, ...]
    name: str = ""
    verification_method: str = "full_matrix_homomorphism"

    def __post_init__(self) -> None:
        self._validate_shape_and_identity()
        self._validate_homomorphism()

    def _validate_shape_and_identity(self) -> None:
        if len(self.matrices) != len(self.group.elements):
            raise ValueError("one representation matrix is required per group element")
        if not self.matrices:
            raise ValueError("a representation must contain matrices")
        dim = len(self.matrices[0])
        if dim == 0:
            raise ValueError("representation dimension must be positive")
        if any(len(m) != dim or any(len(r) != dim for r in m) for m in self.matrices):
            raise ValueError("all representation matrices must be square and equal-sized")
        if self.matrices[self.group.identity_index] != _identity_matrix(dim):
            raise ValueError("the group identity must map to the identity matrix")

    def _validate_homomorphism(self) -> None:
        n = len(self.group.elements)
        for a in range(n):
            for b in range(n):
                p = self.group.multiplication_table[a][b]
                if _matrix_multiply(self.matrices[a], self.matrices[b]) != self.matrices[p]:
                    raise ValueError(
                        "matrices do not form a representation: "
                        f"D({self.group.elements[a]!r}) D({self.group.elements[b]!r}) != D({self.group.elements[p]!r})"
                    )

    @classmethod
    def _from_exact_construction(cls, group: FiniteGroup, matrices: tuple[RationalMatrixN, ...], *, name: str, proof: str) -> RationalRepresentation:
        if not proof:
            raise ValueError("an exact-construction proof label is required")
        inst = object.__new__(cls)
        for k, v in (("group", group), ("matrices", matrices), ("name", name), ("verification_method", proof)):
            object.__setattr__(inst, k, v)
        inst._validate_shape_and_identity()
        return inst

    @classmethod
    def from_matrices(cls, group: FiniteGroup, matrices: Mapping[GroupElement, MatrixInput] | Sequence[MatrixInput], *, name: str = "") -> RationalRepresentation:
        ordered = _ordered_group_values(group, matrices, "representation matrix")
        return cls(group, tuple(_rational_matrix(m, description="representation matrix") for m in ordered), name=name)

    @property
    def dimension(self) -> int:
        return len(self.matrices[0])

    def matrix(self, element: GroupElement) -> RationalMatrixN:
        return self.matrices[self.group.index(element)]


@dataclass(frozen=True, init=False)
class ExactCharacterRepresentation:
    """Exact character of a representation with a construction proof."""

    group: FiniteGroup
    characters: tuple[Fraction, ...]
    dimension: int
    name: str
    verification_method: str

    @classmethod
    def _from_exact_construction(cls, group: FiniteGroup, characters: Sequence[Fraction], *, dimension: int, name: str, proof: str) -> ExactCharacterRepresentation:
        parsed = tuple(as_fraction(v) for v in characters)
        if len(parsed) != len(group.elements):
            raise ValueError("one character value is required per group element")
        if dimension < 1:
            raise ValueError("character representation dimension must be positive")
        if parsed[group.identity_index] != dimension:
            raise ValueError("identity character must equal representation dimension")
        if not proof:
            raise ValueError("an exact character-construction proof is required")
        inst = object.__new__(cls)
        for k, v in (("group", group), ("characters", parsed), ("dimension", dimension), ("name", name), ("verification_method", proof)):
            object.__setattr__(inst, k, v)
        return inst


def character_representation(representation: RationalRepresentation, *, name: str | None = None) -> ExactCharacterRepresentation:
    chars = tuple(sum(m[i][i] for i in range(representation.dimension)) for m in representation.matrices)
    return ExactCharacterRepresentation._from_exact_construction(
        representation.group, chars, dimension=representation.dimension,
        name=representation.name if name is None else name,
        proof=f"exact_trace_of:{representation.verification_method}",
    )


def direct_sum_character_representations(representations: Sequence[ExactCharacterRepresentation], *, name: str = "coupled character") -> ExactCharacterRepresentation:
    comps = tuple(representations)
    if not comps:
        raise ValueError("at least one character representation is required")
    group = comps[0].group
    if any(c.group != group for c in comps[1:]):
        raise ValueError("all character representations must use the same group")
    return ExactCharacterRepresentation._from_exact_construction(
        group, tuple(sum(c.characters[i] for c in comps) for i in range(len(group.elements))),
        dimension=sum(c.dimension for c in comps), name=name, proof="exact_direct_sum_of_verified_characters",
    )


@dataclass(frozen=True)
class FixedSpaceFeasibility:
    subgroup: tuple[GroupElement, ...]
    projector: RationalMatrixN
    fixed_basis: tuple[RationalVectorN, ...]
    pointwise_stabilizer: tuple[GroupElement, ...]
    is_reachable: bool
    obstruction: str | None

    @property
    def fixed_dimension(self) -> int:
        return len(self.fixed_basis)


@dataclass(frozen=True)
class FixedSpaceFeasibilitySummary:
    subgroup: tuple[GroupElement, ...]
    fixed_dimension: int
    pointwise_stabilizer: tuple[GroupElement, ...]
    is_reachable: bool
    obstruction: str | None
    verification_method: str = "exact_character_average_and_generated_subgroup_dimension"


class FixedSpaceFeasibilityAnalyzer:
    """Cache exact character/subgroup calculations for one representation."""

    def __init__(self, representation: RationalRepresentation | ExactCharacterRepresentation) -> None:
        self.representation = representation
        self._element_indices = {e: i for i, e in enumerate(representation.group.elements)}
        self._characters = (
            representation.characters
            if isinstance(representation, ExactCharacterRepresentation)
            else tuple(sum(m[i][i] for i in range(representation.dimension)) for m in representation.matrices)
        )
        self._dimension_cache: dict[frozenset[int], int] = {}
        self._closure_cache: dict[tuple[frozenset[int], int], frozenset[int]] = {}

    def _fixed_dimension(self, subgroup_indices: frozenset[int]) -> int:
        if (cached := self._dimension_cache.get(subgroup_indices)) is not None:
            return cached
        avg = sum((self._characters[i] for i in subgroup_indices), start=Fraction(0)) / len(subgroup_indices)
        if avg.denominator != 1:
            raise RuntimeError("exact subgroup character average is unexpectedly non-integral")
        dim = int(avg)
        if not 0 <= dim <= self.representation.dimension:
            raise RuntimeError("exact fixed-space dimension is outside valid bounds")
        self._dimension_cache[subgroup_indices] = dim
        return dim

    def _generated_subgroup(self, subgroup_indices: frozenset[int], generator_index: int) -> frozenset[int]:
        key = (subgroup_indices, generator_index)
        if (cached := self._closure_cache.get(key)) is not None:
            return cached
        closure = set(subgroup_indices)
        queue: list[int] = []
        if generator_index not in closure:
            closure.add(generator_index)
            queue.append(generator_index)
        table = self.representation.group.multiplication_table
        while queue:
            cur = queue.pop()
            for ex in tuple(closure):
                for prod in (table[cur][ex], table[ex][cur]):
                    if prod not in closure:
                        closure.add(prod)
                        queue.append(prod)
        res = frozenset(closure)
        self._closure_cache[key] = res
        return res

    def analyze(self, subgroup: Iterable[GroupElement]) -> FixedSpaceFeasibilitySummary:
        group = self.representation.group
        canonical = group.subgroup(subgroup)
        sg_idx = frozenset(self._element_indices[e] for e in canonical)
        dim = self._fixed_dimension(sg_idx)
        stab = tuple(group.elements[i] for i in range(len(group.elements)) if self._fixed_dimension(self._generated_subgroup(sg_idx, i)) == dim)
        reachable, obstruction = _reachability_verdict(dim, canonical, stab)
        return FixedSpaceFeasibilitySummary(subgroup=canonical, fixed_dimension=dim, pointwise_stabilizer=stab, is_reachable=reachable, obstruction=obstruction)


def fixed_space_projector(representation: RationalRepresentation, subgroup: Iterable[GroupElement]) -> RationalMatrixN:
    canonical = representation.group.subgroup(subgroup)
    dim = representation.dimension
    total = [list(r) for r in _zero_matrix(dim, dim)]
    for el in canonical:
        m = representation.matrix(el)
        for r in range(dim):
            for c in range(dim):
                total[r][c] += m[r][c]
    den = Fraction(len(canonical))
    proj = tuple(tuple(v / den for v in r) for r in total)
    if _matrix_multiply(proj, proj) != proj:
        raise RuntimeError("validated subgroup average is unexpectedly not idempotent")
    return proj


def fixed_space_basis(representation: RationalRepresentation, subgroup: Iterable[GroupElement]) -> tuple[RationalVectorN, ...]:
    return _column_space_basis(fixed_space_projector(representation, subgroup))


def pointwise_stabilizer(representation: RationalRepresentation, basis: Iterable[Sequence[str | int | float | Fraction]]) -> tuple[GroupElement, ...]:
    vecs = tuple(tuple(as_fraction(v) for v in vec) for vec in basis)
    if any(len(v) != representation.dimension for v in vecs):
        raise ValueError("fixed-space basis vector has the wrong dimension")
    return tuple(el for el in representation.group.elements if all(_matrix_vector(representation.matrix(el), v) == v for v in vecs))


def analyze_fixed_space(representation: RationalRepresentation, subgroup: Iterable[GroupElement]) -> FixedSpaceFeasibility:
    canonical = representation.group.subgroup(subgroup)
    proj = fixed_space_projector(representation, canonical)
    basis = _column_space_basis(proj)
    stab = pointwise_stabilizer(representation, basis)
    reachable, obstruction = _reachability_verdict(len(basis), canonical, stab)
    return FixedSpaceFeasibility(subgroup=canonical, projector=proj, fixed_basis=basis, pointwise_stabilizer=stab, is_reachable=reachable, obstruction=obstruction)


@dataclass(frozen=True)
class ConstrainedStabilizer:
    """Generic stabilizer on the span of the listed independent vectors."""
    subgroup: tuple[GroupElement, ...]
    basis: tuple[RationalVectorN, ...]


def enumerate_constrained_stabilizers(
    representation: RationalRepresentation, constraints: MatrixInput = (), *, max_spaces: int,
) -> tuple[ConstrainedStabilizer, ...]:
    """All nonzero order-parameter stabilizers in ker(C), without conjugacy folding.

    Intersect the constraint row space with each additional fixed-space
    equation by stacking rows. Canonical RREF identifies duplicates. See
    crystal_distortion_completeness.tex, sec:closure. The cap aborts the
    entire request, so an incomplete traversal cannot look exhaustive.
    """
    if type(max_spaces) is not int or max_spaces < 1:
        raise ValueError("max_spaces must be a positive integer")
    n = representation.dimension
    if any(len(row) != n for row in constraints):
        raise ValueError("each constraint row must match the representation dimension")
    # Read exact decimal or rational coefficients without tolerance snapping.
    initial = tuple(tuple(Fraction(str(v)) for v in row) for row in constraints)
    equations = tuple(tuple(tuple(v - int(i == j) for j, v in enumerate(row))
                            for i, row in enumerate(m)) for m in representation.matrices)
    spaces: list[tuple[RationalMatrixN, list[int]]] = []
    seen: set[RationalMatrixN] = set()

    def add(rows):
        work, pivots = rational_rref(rows)
        if len(pivots) == n:
            return
        key = tuple(map(tuple, work[:len(pivots)]))
        if key in seen:
            return
        if len(seen) >= max_spaces:
            raise RuntimeError("constrained stabilizer space limit reached, no partial result returned")
        seen.add(key)
        spaces.append((key, pivots))

    add(initial)
    results = []
    # The list grows only when an intersection strictly drops in dimension.
    for rows, pivots in spaces:
        vectors = []
        for free in range(n):
            if free in pivots:
                continue
            v = [Fraction(0)] * n
            v[free] = Fraction(1)
            for row, pivot in zip(rows, pivots, strict=True):
                v[pivot] = -row[free]
            vectors.append(tuple(v))
        basis = tuple(vectors)
        subgroup = pointwise_stabilizer(representation, basis)
        results.append(ConstrainedStabilizer(subgroup, basis))
        for g, extra in zip(representation.group.elements, equations, strict=True):
            if g not in subgroup:
                add(rows + extra)
    return tuple(results)


def direct_sum_representations(representations: Sequence[RationalRepresentation], *, name: str = "coupled") -> RationalRepresentation:
    comps = tuple(representations)
    if not comps:
        raise ValueError("at least one representation is required")
    group = comps[0].group
    if any(c.group != group for c in comps[1:]):
        raise ValueError("all coupled representations must use the same finite group")
    mats = tuple(_block_diagonal(tuple(c.matrices[i] for c in comps)) for i in range(len(group.elements)))
    return RationalRepresentation._from_exact_construction(group, mats, name=name, proof="exact_direct_sum_of_verified_representations")


def _cartesian_rotations(group: FiniteGroup, rotations: Mapping[GroupElement, MatrixInput] | Sequence[MatrixInput]) -> RationalRepresentation:
    rep = RationalRepresentation.from_matrices(group, rotations, name="Cartesian vector")
    if rep.dimension != 3:
        raise ValueError("Cartesian rotations must be 3x3")
    eye = _identity_matrix(3)
    for el, rot in zip(group.elements, rep.matrices, strict=True):
        if _matrix_multiply(rot, _transpose(rot)) != eye:
            raise ValueError(f"Cartesian rotation for {el!r} is not exactly orthogonal")
    return rep


def polar_vector_representation(group: FiniteGroup, rotations: Mapping[GroupElement, MatrixInput] | Sequence[MatrixInput], *, name: str = "polar vector") -> RationalRepresentation:
    return RationalRepresentation(group, _cartesian_rotations(group, rotations).matrices, name=name)


def symmetric_square_representation(vector_representation: RationalRepresentation, *, name: str = "symmetric square") -> RationalRepresentation:
    if vector_representation.dimension != 3:
        raise ValueError("a symmetric second-rank tensor requires a 3D vector action")
    comps = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))
    basis_tensors: list[RationalMatrixN] = []
    for a, b in comps:
        t = [list(r) for r in _zero_matrix(3, 3)]
        t[a][b] = t[b][a] = Fraction(1)
        basis_tensors.append(tuple(tuple(r) for r in t))
    mats: list[RationalMatrixN] = []
    for act in vector_representation.matrices:
        cols: list[RationalVectorN] = []
        for t in basis_tensors:
            tr = _matrix_multiply(_matrix_multiply(act, t), _transpose(act))
            if tr != _transpose(tr):
                raise RuntimeError("transformed symmetric tensor lost symmetry")
            cols.append(tuple(tr[r][c] for r, c in comps))
        mats.append(tuple(tuple(cols[c][r] for c in range(6)) for r in range(6)))
    return RationalRepresentation._from_exact_construction(
        vector_representation.group, tuple(mats), name=name, proof="exact_symmetric_square_of_verified_vector_representation",
    )


def homogeneous_strain_representation(group: FiniteGroup, rotations: Mapping[GroupElement, MatrixInput] | Sequence[MatrixInput], *, name: str = "homogeneous strain") -> RationalRepresentation:
    return symmetric_square_representation(_cartesian_rotations(group, rotations), name=name)


def _site_permutations(group: FiniteGroup, permutations: Mapping[GroupElement, Sequence[int]] | Sequence[Sequence[int]]) -> tuple[tuple[int, ...], ...]:
    ordered = _ordered_group_values(group, permutations, "site-permutation")
    if any(not isinstance(v, int) or isinstance(v, bool) for p in ordered for v in p):
        raise ValueError("site indices must be integers")
    parsed = tuple(tuple(p) for p in ordered)
    if not parsed or not parsed[0]:
        raise ValueError("a site orbit must contain at least one site")
    n_sites = len(parsed[0])
    expected = set(range(n_sites))
    if any(len(p) != n_sites or set(p) != expected for p in parsed):
        raise ValueError("each site action must be a permutation of 0..N-1")
    if parsed[group.identity_index] != tuple(range(n_sites)):
        raise ValueError("the group identity must fix every site index")
    n = len(group.elements)
    for a in range(n):
        for b in range(n):
            p = group.multiplication_table[a][b]
            if tuple(parsed[a][parsed[b][s]] for s in range(n_sites)) != parsed[p]:
                raise ValueError("site permutations do not respect group multiplication")
    return parsed


def site_vector_character_representation(
    group: FiniteGroup,
    permutations: Mapping[GroupElement, Sequence[int]] | Sequence[Sequence[int]],
    vector_representation: RationalRepresentation,
    *,
    remove_uniform_vectors: bool = False,
    name: str = "site-vector character",
) -> ExactCharacterRepresentation:
    if vector_representation.group != group:
        raise ValueError("site and vector actions must use the same finite group")
    parsed = _site_permutations(group, permutations)
    n_sites = len(parsed[0])
    if remove_uniform_vectors and n_sites < 2:
        raise ValueError("at least two sites are required for internal displacements")
    v_chars = tuple(sum(m[i][i] for i in range(vector_representation.dimension)) for m in vector_representation.matrices)
    off = int(remove_uniform_vectors)
    chars = tuple((sum(s == t for s, t in enumerate(p)) - off) * vc for p, vc in zip(parsed, v_chars, strict=True))
    return ExactCharacterRepresentation._from_exact_construction(
        group, chars, dimension=(n_sites - off) * vector_representation.dimension, name=name,
        proof="exact_verified_site_permutation_tensor_vector_character" + ("_mod_uniform_vector_subrepresentation" if off else ""),
    )


def site_scalar_representation(group: FiniteGroup, permutations: Mapping[GroupElement, Sequence[int]] | Sequence[Sequence[int]], *, name: str = "site scalar") -> RationalRepresentation:
    parsed = _site_permutations(group, permutations)
    n = len(parsed[0])
    mats: list[RationalMatrixN] = []
    for perm in parsed:
        m = [list(r) for r in _zero_matrix(n, n)]
        for s, t in enumerate(perm):
            m[t][s] = Fraction(1)
        mats.append(tuple(tuple(r) for r in m))
    return RationalRepresentation._from_exact_construction(group, tuple(mats), name=name, proof="exact_verified_site_permutation")


def site_vector_representation(group: FiniteGroup, permutations: Mapping[GroupElement, Sequence[int]] | Sequence[Sequence[int]], vector_representation: RationalRepresentation, *, name: str = "site vector") -> RationalRepresentation:
    if vector_representation.group != group:
        raise ValueError("site and vector actions must use the same finite group")
    parsed = _site_permutations(group, permutations)
    n_sites, vdim = len(parsed[0]), vector_representation.dimension
    dim = vdim * n_sites
    mats: list[RationalMatrixN] = []
    for perm, vact in zip(parsed, vector_representation.matrices, strict=True):
        m = [list(r) for r in _zero_matrix(dim, dim)]
        for s, t in enumerate(perm):
            for oc in range(vdim):
                for ic in range(vdim):
                    m[vdim * t + oc][vdim * s + ic] = vact[oc][ic]
        mats.append(tuple(tuple(r) for r in m))
    return RationalRepresentation._from_exact_construction(group, tuple(mats), name=name, proof="exact_tensor_product_of_verified_site_and_vector_actions")


def remove_uniform_site_vectors(representation: RationalRepresentation, *, site_count: int, vector_dimension: int = 3, name: str = "internal site vectors") -> RationalRepresentation:
    if site_count < 2:
        raise ValueError("at least two sites are required for internal displacements")
    if vector_dimension < 1 or representation.dimension != site_count * vector_dimension:
        raise ValueError("site/vector dimensions do not match the representation")
    rel_dim, full_dim = (site_count - 1) * vector_dimension, site_count * vector_dimension
    proj = [[Fraction(0)] * full_dim for _ in range(rel_dim)]
    sec = [[Fraction(0)] * rel_dim for _ in range(full_dim)]
    for site in range(1, site_count):
        for comp in range(vector_dimension):
            rel = (site - 1) * vector_dimension + comp
            proj[rel][site * vector_dimension + comp] = Fraction(1)
            proj[rel][comp] = Fraction(-1)
            sec[site * vector_dimension + comp][rel] = Fraction(1)
    pm, sm = tuple(tuple(r) for r in proj), tuple(tuple(r) for r in sec)
    rel_mats: list[RationalMatrixN] = []
    for m in representation.matrices:
        rel_m = _matrix_multiply(_matrix_multiply(pm, m), sm)
        if _matrix_multiply(pm, m) != _matrix_multiply(rel_m, pm):
            raise ValueError("uniform site-vector subspace is not invariant")
        rel_mats.append(rel_m)
    return RationalRepresentation._from_exact_construction(representation.group, tuple(rel_mats), name=name, proof="exact_invariant_quotient_intertwiner")


def site_displacement_representation(group: FiniteGroup, permutations: Mapping[GroupElement, Sequence[int]] | Sequence[Sequence[int]], rotations: Mapping[GroupElement, MatrixInput] | Sequence[MatrixInput], *, name: str = "commensurate site displacement") -> RationalRepresentation:
    return site_vector_representation(group, permutations, _cartesian_rotations(group, rotations), name=name)


__all__ = [
    "ExactCharacterRepresentation", "FiniteGroup", "FixedSpaceFeasibility",
    "FixedSpaceFeasibilityAnalyzer", "FixedSpaceFeasibilitySummary", "GroupElement",
    "MatrixInput", "RationalMatrixN", "RationalRepresentation", "RationalVectorN",
    "ConstrainedStabilizer", "enumerate_constrained_stabilizers",
    "analyze_fixed_space", "character_representation", "direct_sum_character_representations",
    "direct_sum_representations", "fixed_space_basis", "fixed_space_projector",
    "homogeneous_strain_representation", "pointwise_stabilizer", "polar_vector_representation",
    "remove_uniform_site_vectors", "site_displacement_representation", "site_scalar_representation",
    "site_vector_character_representation", "site_vector_representation", "symmetric_square_representation",
]
