"""Exact affine-group primitives for the first stage of Method 3."""

from __future__ import annotations

import math
import re
import warnings
from collections import deque
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from functools import cache, cached_property, lru_cache
from itertools import permutations, product
from typing import Any

import numpy as np
import spglib
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from backend.tables.spacegroup_meta import hall_for_number
from backend.utils.config_loader import get_config
from backend.utils.lattice import (
    RationalMatrix,
    add_vec as _add,
    as_fraction,
    centering_primitive_matrix,
    crystallographic_fraction,
    determinant,
    identity_matrix,
    inverse,
    is_integral,
    mat_vec as _matrix_vector,
    multiply,
    rational_matrix,
    same_lattice,
    sub_vec as _subtract,
    translation_lattice_from_cosets,
    transpose,
)

RationalVector = tuple[Fraction, Fraction, Fraction]


def _positive_tolerance(value: float, description: str) -> float:
    parsed = float(value)
    if not math.isfinite(parsed) or parsed <= 0.0:
        raise ValueError(f"{description} must be a finite positive number")
    return parsed


def _effective_exact_cartesian_tolerance(lattice: Sequence[Sequence[float]], configured_floor_angstrom: float) -> float:
    floor = _positive_tolerance(configured_floor_angstrom, "exact affine Cartesian tolerance (Å)")
    mat = np.asarray(lattice, dtype=float)
    if mat.shape != (3, 3) or not np.all(np.isfinite(mat)):
        raise ValueError("Cartesian lattice must be a finite 3x3 matrix")
    return max(floor, 256.0 * np.finfo(float).eps * max(1.0, float(np.linalg.norm(mat, ord=2))))


@dataclass(frozen=True)
class AffineOperation:
    rotation: RationalMatrix
    translation: RationalVector


@dataclass(frozen=True)
class AffineEmbedding:
    lattice: RationalMatrix
    operations: tuple[AffineOperation, ...]
    hall_number: int | None = None


@dataclass(frozen=True)
class ParentAffineGroup:
    lattice: RationalMatrix
    operations: tuple[AffineOperation, ...]
    space_group_number: int
    hall_number: int
    symbol: str
    standard_basis: RationalMatrix | None = None
    standard_origin: RationalVector = (Fraction(0), Fraction(0), Fraction(0))


@dataclass(frozen=True)
class AffineQuotient:
    lattice: RationalMatrix
    operations: tuple[AffineOperation, ...]
    multiplication_table: tuple[tuple[int, ...], ...]
    identity_index: int
    translation_index: int

    def __post_init__(self) -> None:
        n = len(self.operations)
        if n == 0 or determinant(self.lattice) == 0:
            raise ValueError("an affine quotient must contain operations and a nonsingular lattice")
        if len(self.multiplication_table) != n or any(len(r) != n for r in self.multiplication_table):
            raise ValueError("affine quotient multiplication table has the wrong shape")
        if any(not isinstance(v, int) or isinstance(v, bool) or not 0 <= v < n for r in self.multiplication_table for v in r):
            raise ValueError("affine quotient table contains an invalid index")
        if not 0 <= self.identity_index < n or self.translation_index < 1:
            raise ValueError("affine quotient identity or translation index is invalid")

    @property
    def identity(self) -> AffineOperation:
        return self.operations[self.identity_index]

    @cached_property
    def _coset_index(self):
        linv = inverse(self.lattice)
        return linv, {_operation_coset_key(op, linv): i for i, op in enumerate(self.operations)}

    def locate(self, operation: AffineOperation) -> int:
        linv, index = self._coset_index
        try:
            return index[_operation_coset_key(operation, linv)]
        except KeyError as exc:
            raise ValueError("operation is not contained in the affine quotient") from exc


@dataclass(frozen=True)
class _AffineQuotientPreflight:
    lattice: RationalMatrix
    normalizer_operations: tuple[AffineOperation, ...]
    translation_index: int
    quotient_order: int


def _field(identity: object, *names: str) -> Any:
    for name in names:
        if isinstance(identity, Mapping) and name in identity:
            return identity[name]
        if hasattr(identity, name):
            return getattr(identity, name)
    raise KeyError(names[0])


def _optional_field(identity: object, *names: str) -> Any | None:
    for name in names:
        if isinstance(identity, Mapping) and name in identity:
            return identity[name]
        if hasattr(identity, name):
            return getattr(identity, name)
    return None


def _database_fraction(value: object) -> Fraction:
    return crystallographic_fraction(value)


def _centering(symbol: object) -> str:
    m = re.search(r"[PABCIFR]", str(symbol or ""), flags=re.IGNORECASE)
    if m is None:
        raise ValueError(f"cannot determine Bravais centering from {symbol!r}")
    return m.group(0).upper()


def _row_matrix(vector: RationalVector, matrix: RationalMatrix) -> RationalVector:
    return tuple(sum(vector[r] * matrix[r][c] for r in range(3)) for c in range(3))  # type: ignore[return-value]


def vector_in_lattice(vector: RationalVector, lattice: RationalMatrix) -> bool:
    return all(v.denominator == 1 for v in _row_matrix(vector, inverse(lattice)))


def operations_equivalent(left: AffineOperation, right: AffineOperation, lattice: RationalMatrix) -> bool:
    return left.rotation == right.rotation and vector_in_lattice(_subtract(left.translation, right.translation), lattice)


def _operation_coset_key(operation: AffineOperation, lattice_inverse: RationalMatrix) -> tuple[RationalMatrix, RationalVector]:
    return operation.rotation, tuple(v % 1 for v in _row_matrix(operation.translation, lattice_inverse))  # type: ignore[return-value]


def _deduplicate_operations(operations: Sequence[AffineOperation], lattice: RationalMatrix) -> tuple[AffineOperation, ...]:
    linv, out, seen = inverse(lattice), [], set()
    for op in operations:
        k = _operation_coset_key(op, linv)
        if k not in seen:
            seen.add(k)
            out.append(op)
    return tuple(out)


def _operation_sets_equal(left: Sequence[AffineOperation], right: Sequence[AffineOperation], lattice: RationalMatrix) -> bool:
    if len(left) != len(right):
        return False
    linv = inverse(lattice)
    lkeys = {_operation_coset_key(op, linv) for op in left}
    return len(lkeys) == len(left) and lkeys == {_operation_coset_key(op, linv) for op in right}


@cache
def _hall_numbers_for_space_group(space_group_number: int) -> tuple[int, ...]:
    out = []
    for hn in range(1, 531):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            ht = spglib.get_spacegroup_type(hn)
        if ht is not None and int(ht.number) == int(space_group_number):
            out.append(hn)
    return tuple(out)


@cache
def _hall_database_operations(hall_number: int) -> tuple[AffineOperation, ...]:
    db = spglib.get_symmetry_from_database(int(hall_number))
    if db is None:
        raise ValueError(f"unknown Hall number {hall_number}")
    ops = tuple(AffineOperation(rational_matrix(r.tolist()), tuple(_database_fraction(v) for v in t)) for r, t in zip(db["rotations"], db["translations"], strict=True))  # type: ignore[arg-type]
    return _deduplicate_operations(ops, identity_matrix())


@lru_cache(maxsize=1)
def _signed_permutation_matrices() -> tuple[RationalMatrix, ...]:
    mats = {
        tuple(tuple(Fraction(signs[r] if c == perm[r] else 0) for c in range(3)) for r in range(3))
        for perm in permutations(range(3)) for signs in product((-1, 1), repeat=3)
    }
    ident = identity_matrix()
    return tuple(sorted(mats, key=lambda m: (m != ident, tuple(v for r in m for v in r))))  # type: ignore[return-value]


def _transform_hall_operations(operations: Sequence[AffineOperation], source_from_target: RationalMatrix, source_origin_of_target: RationalVector) -> tuple[AffineOperation, ...]:
    tfs, ident = inverse(source_from_target), identity_matrix()
    out = []
    for op in operations:
        rot = multiply(multiply(tfs, op.rotation), source_from_target)
        rmi: RationalMatrix = tuple(tuple(op.rotation[r][c] - ident[r][c] for c in range(3)) for r in range(3))  # type: ignore[assignment]
        tr = _matrix_vector(tfs, _add(op.translation, _matrix_vector(rmi, source_origin_of_target)))
        out.append(AffineOperation(rot, tr))
    return _deduplicate_operations(out, ident)


@cache
def _hall_setting_transforms(source_hall_number: int, target_hall_number: int) -> tuple[tuple[RationalMatrix, RationalVector], ...]:
    st, tt = spglib.get_spacegroup_type(int(source_hall_number)), spglib.get_spacegroup_type(int(target_hall_number))
    if st is None or tt is None or int(st.number) != int(tt.number):
        return ()
    src, dst = _hall_database_operations(int(source_hall_number)), _hall_database_operations(int(target_hall_number))
    dst_rots, ident, zero = {op.rotation for op in dst}, identity_matrix(), (Fraction(0), Fraction(0), Fraction(0))
    results: list[tuple[RationalMatrix, RationalVector]] = []
    for sft in _signed_permutation_matrices():
        tfs = inverse(sft)
        if {multiply(multiply(tfs, op.rotation), sft) for op in src} != dst_rots:
            continue
        shifts: list[RationalVector] = [zero]
        for sop in src:
            rmi: RationalMatrix = tuple(tuple(sop.rotation[r][c] - ident[r][c] for c in range(3)) for r in range(3))  # type: ignore[assignment]
            dv = abs(determinant(rmi))
            if dv == 0:
                continue
            if dv.denominator != 1:
                raise ValueError("Hall rotation has a non-integral determinant")
            trot = multiply(multiply(tfs, sop.rotation), sft)
            inv_eq = inverse(rmi)
            for top in (o for o in dst if o.rotation == trot):
                rhs = _subtract(_matrix_vector(sft, top.translation), sop.translation)
                for ish in product(range(int(dv)), repeat=3):
                    cand: RationalVector = tuple(v % 1 for v in _matrix_vector(inv_eq, tuple(rhs[i] + ish[i] for i in range(3))))  # type: ignore[assignment,arg-type]
                    if cand not in shifts:
                        shifts.append(cand)
            break
        valid = [(sft, sh) for sh in shifts if _operation_sets_equal(_transform_hall_operations(src, sft, sh), dst, ident)]
        if valid:
            results.extend(valid)
            if sft == ident:
                break
    return tuple(results)


def _translation_lattice_from_operations(operations: Sequence[AffineOperation]) -> RationalMatrix:
    ident = identity_matrix()
    return translation_lattice_from_cosets([op.translation for op in operations if op.rotation == ident])


def parent_affine_group(structure: Structure, symprec: float | None = None, angle_tolerance_degrees: float | None = None) -> ParentAffineGroup:
    cfg = get_config()
    sp = _positive_tolerance(cfg.symmetry_cartesian_tolerance_angstrom if symprec is None else symprec, "parent symmetry Cartesian tolerance (Å)")
    ang = _positive_tolerance(cfg.symmetry_angle_tolerance_degrees if angle_tolerance_degrees is None else angle_tolerance_degrees, "parent symmetry angle tolerance (degrees)")
    ds = SpacegroupAnalyzer(structure, symprec=sp, angle_tolerance=ang).get_symmetry_dataset()
    if ds is None:
        raise ValueError("spglib could not determine the parent space group")
    # A number alone does not fix the parent origin (e.g. Pnnn).
    # ISO routes are in the preferred Hall setting. Retain the uploaded axes
    # for the raw operations and recover *both* transforms in that setting.
    preferred = hall_for_number(int(ds.number))[0]
    if int(ds.hall_number) != preferred:
        labels = {}
        types = [labels.setdefault(frozenset(s.species.items()), len(labels) + 1) for s in structure]
        ds = spglib.get_symmetry_dataset(
            (structure.lattice.matrix, structure.frac_coords, types), symprec=sp,
            angle_tolerance=ang, hall_number=preferred,
        )
        if ds is None or int(ds.hall_number) != preferred:
            raise ValueError("spglib could not resolve the preferred parent Hall setting")
    sym = str(ds.international)
    raw_ops = [AffineOperation(rational_matrix(r.tolist()), tuple(_database_fraction(v) for v in t)) for r, t in zip(ds.rotations, ds.translations, strict=True)]  # type: ignore[arg-type]
    lat = _translation_lattice_from_operations(raw_ops)
    tf = rational_matrix([[_database_fraction(v) for v in row] for row in ds.transformation_matrix])
    std_basis = inverse(transpose(tf))
    oshift: RationalVector = tuple(_database_fraction(v) for v in ds.origin_shift)  # type: ignore[assignment]
    std_orig = _matrix_vector(inverse(tf), tuple(-v for v in oshift))  # type: ignore[arg-type]
    if not same_lattice(multiply(centering_primitive_matrix(_centering(sym)), std_basis), lat):
        raise ValueError("spglib standard-setting transform is inconsistent with the uploaded cell's exact translation lattice")
    return ParentAffineGroup(lat, _deduplicate_operations(raw_ops, lat), int(ds.number), int(ds.hall_number), sym, std_basis, std_orig)


def embedding_from_identity(identity: object, parent: ParentAffineGroup) -> AffineEmbedding:
    basis = rational_matrix(_field(identity, "basis", "basis_vectors"))
    ovals = tuple(as_fraction(v) for v in (_field(identity, "origin") or (0, 0, 0)))
    if len(ovals) != 3:
        raise ValueError("embedding origin must contain three coordinates")
    origin: RationalVector = ovals  # type: ignore[assignment]
    num = int(_field(identity, "space_group_number"))
    req_h = _optional_field(identity, "hall_number")
    hn = hall_for_number(num)[0] if req_h is None else int(req_h)
    ht = spglib.get_spacegroup_type(hn)
    if hn <= 0 or ht is None:
        raise ValueError(f"no valid Hall setting for space group {num}")
    if int(ht.number) != num:
        raise ValueError(f"Hall number {hn} belongs to SG {ht.number}, not SG {num}")
    child_lat = multiply(centering_primitive_matrix(_centering(ht.hall_symbol)), basis)
    if not is_integral(multiply(child_lat, inverse(parent.lattice))):
        raise ValueError("embedding translation lattice is not a parent sublattice")
    db = spglib.get_symmetry_from_database(hn)
    pfc = transpose(basis)
    cfp = inverse(pfc)
    transformed: list[AffineOperation] = []
    for rr, rt in zip(db["rotations"], db["translations"], strict=True):
        prot = multiply(multiply(pfc, rational_matrix(rr.tolist())), cfp)
        if not is_integral(prot):
            raise ValueError("preferred Hall rotation does not become integral in parent coordinates")
        ctr: RationalVector = tuple(_database_fraction(v) for v in rt)  # type: ignore[assignment]
        ptr = _add(_matrix_vector(pfc, ctr), _subtract(origin, _matrix_vector(prot, origin)))
        op = AffineOperation(prot, ptr)
        if not any(operations_equivalent(op, c, parent.lattice) for c in parent.operations):
            raise ValueError("reconstructed child operation is not contained in the parent space group")
        transformed.append(op)
    ops = _deduplicate_operations(transformed, child_lat)
    if not ops:
        raise ValueError("embedding produced no affine operations")
    return AffineEmbedding(child_lat, ops, hn)


def translation_cosets(parent_lattice: RationalMatrix, child_lattice: RationalMatrix) -> tuple[RationalVector, ...]:
    rel = multiply(child_lattice, inverse(parent_lattice))
    if not is_integral(rel):
        raise ValueError("child lattice is not a sublattice of the parent")
    iv = abs(determinant(rel))
    if iv.denominator != 1 or iv < 1:
        raise ValueError("parent/child translation quotient has invalid index")
    idx = int(iv)
    zero: RationalVector = (Fraction(0), Fraction(0), Fraction(0))
    gens: tuple[RationalVector, ...] = ((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1), Fraction(0)), (Fraction(0), Fraction(0), Fraction(1)))
    reps, q = [zero], deque([zero])
    while q and len(reps) < idx:
        cur = q.popleft()
        for g in gens:
            cand = _add(cur, g)
            if not any(vector_in_lattice(_subtract(cand, ex), rel) for ex in reps):
                reps.append(cand)
                q.append(cand)
                if len(reps) == idx:
                    break
    if len(reps) != idx:
        raise ValueError("failed to enumerate the complete translation quotient")
    return tuple(_row_matrix(it, parent_lattice) for it in reps)


def conjugate_embedding(source: AffineEmbedding, rotation: RationalMatrix, translation: RationalVector, target_lattice: RationalMatrix) -> AffineEmbedding:
    irot = inverse(rotation)
    ops = []
    for op in source.operations:
        trot = multiply(multiply(rotation, op.rotation), irot)
        ttr = _add(_matrix_vector(rotation, op.translation), _subtract(translation, _matrix_vector(trot, translation)))
        ops.append(AffineOperation(trot, ttr))
    if not same_lattice(multiply(source.lattice, transpose(rotation)), target_lattice):
        raise ValueError("conjugating operation does not map onto target lattice")
    return AffineEmbedding(target_lattice, _deduplicate_operations(ops, target_lattice), source.hall_number)


def affine_equivalence(source: AffineEmbedding, target: AffineEmbedding, parent: ParentAffineGroup, *, allow_parent_conjugacy: bool = True) -> str | None:
    if same_lattice(source.lattice, target.lattice) and _operation_sets_equal(source.operations, target.operations, target.lattice):
        return "equal"
    if not allow_parent_conjugacy:
        return None
    cosets = translation_cosets(parent.lattice, target.lattice)
    for pop in parent.operations:
        if not same_lattice(multiply(source.lattice, transpose(pop.rotation)), target.lattice):
            continue
        for c in cosets:
            if _operation_sets_equal(conjugate_embedding(source, pop.rotation, _add(pop.translation, c), target.lattice).operations, target.operations, target.lattice):
                return "parent_conjugate"
    return None


def _compose(left: AffineOperation, right: AffineOperation) -> AffineOperation:
    return AffineOperation(multiply(left.rotation, right.rotation), _add(left.translation, _matrix_vector(left.rotation, right.translation)))


def _prepare_affine_quotient(parent: ParentAffineGroup, child_lattice: RationalMatrix, *, max_quotient_order: int) -> _AffineQuotientPreflight:
    lat = rational_matrix(child_lattice)
    rel = multiply(lat, inverse(parent.lattice))
    if not is_integral(rel):
        raise ValueError("child lattice is not a parent translation sublattice")
    iv = abs(determinant(rel))
    if iv.denominator != 1 or iv < 1:
        raise ValueError("parent/child translation quotient has invalid index")
    t_idx = int(iv)
    norm_ops = _deduplicate_operations(tuple(op for op in parent.operations if same_lattice(multiply(lat, transpose(op.rotation)), lat)), parent.lattice)
    q_ord = len(norm_ops) * t_idx
    if max_quotient_order < 1:
        raise ValueError("max_quotient_order must be positive")
    if q_ord > max_quotient_order:
        raise RuntimeError(f"Method 3 affine quotient order {q_ord} exceeds the exact diagnostic boundary {max_quotient_order}; no translation cosets or multiplication table were built and the result was not truncated")
    return _AffineQuotientPreflight(lat, norm_ops, t_idx, q_ord)


def _materialize_affine_quotient(parent: ParentAffineGroup, prepared: _AffineQuotientPreflight) -> AffineQuotient:
    cosets, linv = translation_cosets(parent.lattice, prepared.lattice), inverse(prepared.lattice)
    ops: list[AffineOperation] = []
    op_idx: dict[tuple[RationalMatrix, RationalVector], int] = {}
    for op in prepared.normalizer_operations:
        for c in cosets:
            cand = AffineOperation(op.rotation, _add(op.translation, c))
            k = _operation_coset_key(cand, linv)
            if k not in op_idx:
                op_idx[k] = len(ops)
                ops.append(cand)
    if len(ops) != prepared.quotient_order:
        raise ValueError("finite affine quotient order disagrees with its exact lattice index")

    def locate(op: AffineOperation) -> int:
        try:
            return op_idx[_operation_coset_key(op, linv)]
        except KeyError as err:
            raise ValueError("finite quotient is not closed under Seitz multiplication") from err

    prods = tuple(tuple(locate(_compose(l, r)) for r in ops) for l in ops)
    ident = locate(AffineOperation(identity_matrix(), (Fraction(0), Fraction(0), Fraction(0))))
    return AffineQuotient(prepared.lattice, tuple(ops), prods, ident, prepared.translation_index)


def build_affine_quotient(parent: ParentAffineGroup, child_lattice: RationalMatrix, *, max_quotient_order: int = 512) -> AffineQuotient:
    return _materialize_affine_quotient(parent, _prepare_affine_quotient(parent, child_lattice, max_quotient_order=max_quotient_order))


def locate_embedding_subgroup(embedding: AffineEmbedding, quotient: AffineQuotient) -> tuple[int, ...]:
    if not same_lattice(embedding.lattice, quotient.lattice):
        raise ValueError("embedding and affine quotient use different lattices")
    indices = tuple(quotient.locate(op) for op in embedding.operations)
    sub = frozenset(indices)
    if len(sub) != len(indices):
        raise ValueError("embedding repeats an affine-operation coset")
    if len({op.rotation for op in embedding.operations}) != len(indices):
        raise ValueError("embedding contains multiple operation cosets for one rotation; its declared translation lattice is incomplete")
    if quotient.identity_index not in sub:
        raise ValueError("embedding subgroup does not contain the quotient identity")
    for l in sub:
        has_inv = False
        for r in sub:
            p = quotient.multiplication_table[l][r]
            if p not in sub:
                raise ValueError("embedding operation cosets are not closed")
            if p == quotient.identity_index and quotient.multiplication_table[r][l] == quotient.identity_index:
                has_inv = True
        if not has_inv:
            raise ValueError("embedding operation coset has no subgroup inverse")
    return tuple(i for i in range(len(quotient.operations)) if i in sub)


def _rotation_subgroup_generated(generators: Sequence[RationalMatrix]) -> frozenset[RationalMatrix]:
    ident = identity_matrix()
    res, q, gens = {ident}, deque([ident]), tuple(generators)
    while q:
        cur = q.popleft()
        for g in gens:
            if (cand := multiply(cur, g)) not in res:
                res.add(cand)
                q.append(cand)
    return frozenset(res)


def _point_group_generators(rotations: frozenset[RationalMatrix]) -> tuple[RationalMatrix, ...]:
    ident = identity_matrix()
    if ident not in rotations:
        raise ValueError("point subgroup must contain the identity rotation")
    if any(multiply(l, r) not in rotations for l in rotations for r in rotations):
        raise ValueError("point subgroup rotations are not closed under multiplication")
    mkey = lambda m: tuple((v.numerator, v.denominator) for r in m for v in r)
    gens: list[RationalMatrix] = []
    gen_set = frozenset({ident})
    while gen_set != rotations:
        best = max(sorted(rotations - gen_set, key=mkey), key=lambda c: len(_rotation_subgroup_generated((*gens, c))))
        gens.append(best)
        gen_set = _rotation_subgroup_generated(gens)
        if not gen_set.issubset(rotations):
            raise ValueError("point subgroup generator escaped the supplied rotations")
    return tuple(gens)


def enumerate_lifted_point_subgroups(
    parent: ParentAffineGroup, child_lattice: RationalMatrix, point_subgroups: Sequence[Sequence[RationalMatrix]], *,
    max_quotient_order: int = 512, max_lift_assignments: int = 1_000_000, max_intermediate_subgroups: int = 16384,
) -> tuple[AffineEmbedding, ...]:
    pre = _prepare_affine_quotient(parent, child_lattice, max_quotient_order=max_quotient_order)
    ident_rot = identity_matrix()
    ops_per_rot: dict[RationalMatrix, int] = {}
    for op in pre.normalizer_operations:
        ops_per_rot[op.rotation] = ops_per_rot.get(op.rotation, 0) + 1
    prepared, seen_ps, total_assign = [], set(), 0
    for raw in point_subgroups:
        rots = frozenset(rational_matrix(r) for r in raw)
        if not rots.issubset(ops_per_rot):
            raise ValueError("point subgroup contains a rotation outside the parent group")
        gens = _point_group_generators(rots)
        if rots in seen_ps:
            continue
        seen_ps.add(rots)
        cnt = 1
        for r in gens:
            cnt *= ops_per_rot[r] * pre.translation_index
        total_assign += cnt
        if total_assign > max_lift_assignments:
            raise RuntimeError(f"Method 3 affine-lift search requires {total_assign} generator-lift assignments, exceeding the exact diagnostic boundary {max_lift_assignments}; no translation cosets or lifts were built and the result was not truncated")
        prepared.append((rots, gens))

    aq = _materialize_affine_quotient(parent, pre)
    quot, prods, ident = aq.operations, aq.multiplication_table, aq.identity_index
    lifts_by_rot = {r: tuple(i for i, op in enumerate(quot) if op.rotation == r) for r in ops_per_rot}

    def extend_section(sub: frozenset[int], lift: int, allowed: frozenset[RationalMatrix]) -> frozenset[int] | None:
        gens, res, by_rot, q = (*sorted(sub), lift), {ident}, {ident_rot: ident}, deque([ident])
        while q:
            cur = q.popleft()
            for g in gens:
                cand = prods[cur][g]
                if cand in res:
                    continue
                rot = quot[cand].rotation
                if rot not in allowed or (by_rot.get(rot) not in (None, cand)):
                    return None
                by_rot[rot] = cand
                res.add(cand)
                q.append(cand)
        return frozenset(res)

    embeddings, seen_subs, inter = [], set(), 0
    for rots, gens in prepared:
        frontier, gen_rots = {frozenset({ident})}, ()
        for grot in gens:
            gen_rots = (*gen_rots, grot)
            exp_rots = _rotation_subgroup_generated(gen_rots)
            nxt: set[frozenset[int]] = set()
            for sub in frontier:
                for lift in lifts_by_rot[grot]:
                    if (cand := extend_section(sub, lift, rots)) is None:
                        continue
                    if {quot[i].rotation for i in cand} != exp_rots:
                        raise ValueError("affine quotient projection disagrees with point-group generator closure")
                    if cand not in nxt:
                        nxt.add(cand)
                        inter += 1
                        if inter > max_intermediate_subgroups:
                            raise RuntimeError(f"Method 3 affine-lift search exceeded its exact intermediate-subgroup boundary ({max_intermediate_subgroups}); the result was not truncated")
            frontier = nxt
            if not frontier:
                break
        for sub in frontier:
            if len(sub) == len(rots) and {quot[i].rotation for i in sub} == rots and sub not in seen_subs:
                seen_subs.add(sub)
                embeddings.append(AffineEmbedding(child_lattice, tuple(quot[i] for i in sorted(sub))))
    return tuple(embeddings)


def normalizer_point_subgroups(
    parent: ParentAffineGroup, child_lattice: RationalMatrix, target_space_group_number: int,
    parent_cartesian_lattice: Sequence[Sequence[float]], *, max_subgroups: int = 4096, symprec: float | None = None,
) -> tuple[tuple[RationalMatrix, ...], ...]:
    cfg_sp = _positive_tolerance(get_config().affine_exact_cartesian_tolerance_angstrom if symprec is None else symprec, "exact affine Cartesian tolerance (Å)")
    sp = _effective_exact_cartesian_tolerance(parent_cartesian_lattice, cfg_sp)
    thall = hall_for_number(target_space_group_number)[0]
    ttype = spglib.get_spacegroup_type(thall)
    if ttype is None:
        raise ValueError(f"cannot determine target point group for SG {target_space_group_number}")
    tsym = str(ttype.pointgroup_international).replace(" ", "")
    tord = len({rational_matrix(r.tolist()) for r in spglib.get_symmetry_from_database(thall)["rotations"]})

    rots: list[RationalMatrix] = []
    for op in parent.operations:
        if same_lattice(multiply(child_lattice, transpose(op.rotation)), child_lattice) and op.rotation not in rots:
            rots.append(op.rotation)
    ident = identity_matrix()
    if ident not in rots:
        raise ValueError("lattice normalizer does not contain the identity")
    r_idx = {r: i for i, r in enumerate(rots)}
    try:
        prods = [[r_idx[multiply(l, r)] for r in rots] for l in rots]
    except KeyError as exc:
        raise ValueError("normalizer rotations are not closed") from exc
    i_idx = r_idx[ident]

    def closure(seed: frozenset[int]) -> frozenset[int]:
        res = set(seed) | {i_idx}
        changed = True
        while changed:
            changed = False
            cur = tuple(res)
            for l in cur:
                for r in cur:
                    if (p := prods[l][r]) not in res:
                        res.add(p)
                        changed = True
        return frozenset(res)

    frontier = [frozenset({i_idx})]
    visited, complete = set(frontier), []
    while frontier:
        sub = frontier.pop()
        if len(sub) == tord:
            complete.append(sub)
            continue
        for el in range(len(rots)):
            if el in sub:
                continue
            cand = closure(sub | {el})
            if len(cand) <= tord and cand not in visited:
                visited.add(cand)
                if len(visited) > max_subgroups:
                    raise RuntimeError(f"Method 3 point-subgroup enumeration exceeded its exact cost boundary ({max_subgroups} intermediate subgroups); the result was not truncated")
                frontier.append(cand)

    lat = np.asarray(parent_cartesian_lattice, dtype=float)
    out = []
    for sub in complete:
        srots = tuple(rots[i] for i in sorted(sub))
        ident_sg = spglib.get_spacegroup_type_from_symmetry(np.asarray([[[int(v) for v in r] for r in m] for m in srots], dtype=int), np.zeros((len(srots), 3), dtype=float), lattice=lat, symprec=sp)
        if ident_sg is not None and str(ident_sg.pointgroup_international).replace(" ", "") == tsym:
            out.append(srots)
    return tuple(out)


def _oriented_child_axes(embedding: AffineEmbedding, parent_cartesian_lattice):
    """Use a right-handed primitive frame for type and setting, keeping the subgroup fixed."""
    basis = embedding.lattice
    cart = np.asarray(basis, dtype=float) @ np.asarray(parent_cartesian_lattice, dtype=float)
    if not np.isfinite(cart).all() or np.linalg.slogdet(cart)[0] == 0:
        raise ValueError("child Cartesian basis must be finite and nonsingular")
    if np.linalg.slogdet(cart)[0] < 0:
        basis = (tuple(-v for v in basis[0]), basis[1], basis[2])
        cart[0] *= -1
    return basis, cart


def identify_embedding_space_group(embedding: AffineEmbedding, parent_cartesian_lattice: Sequence[Sequence[float]], *, symprec: float | None = None) -> int | None:
    cfg_sp = _positive_tolerance(get_config().affine_exact_cartesian_tolerance_angstrom if symprec is None else symprec, "exact affine Cartesian tolerance (Å)")
    basis, ccart = _oriented_child_axes(embedding, parent_cartesian_lattice)
    pfc = transpose(basis)
    cfp = inverse(pfc)
    rots, trs = [], []
    for op in embedding.operations:
        cr = multiply(multiply(cfp, op.rotation), pfc)
        if not is_integral(cr):
            raise ValueError("embedding rotation is not integral in child primitive axes")
        rots.append([[int(v) for v in r] for r in cr])
        trs.append([float(v % 1) for v in _matrix_vector(cfp, op.translation)])
    ident = spglib.get_spacegroup_type_from_symmetry(np.asarray(rots, dtype=int), np.asarray(trs, dtype=float), lattice=ccart, symprec=_effective_exact_cartesian_tolerance(ccart, cfg_sp))
    return None if ident is None else int(ident.number)


def enumerate_target_affine_embeddings(
    parent: ParentAffineGroup, child_lattice: RationalMatrix, target_space_group_number: int,
    parent_cartesian_lattice: Sequence[Sequence[float]], *, max_point_subgroups: int = 4096,
    max_lifts: int = 16384, max_lift_assignments: int = 1_000_000, symprec: float | None = None,
) -> tuple[AffineEmbedding, ...]:
    ps = normalizer_point_subgroups(parent, child_lattice, target_space_group_number, parent_cartesian_lattice, max_subgroups=max_point_subgroups, symprec=symprec)
    lifts = enumerate_lifted_point_subgroups(parent, child_lattice, ps, max_lift_assignments=max_lift_assignments)
    if len(lifts) > max_lifts:
        raise RuntimeError(f"Method 3 affine-lift enumeration exceeded its exact cost boundary ({max_lifts} lifts); the result was not truncated")
    reps: list[AffineEmbedding] = []
    for emb in lifts:
        if identify_embedding_space_group(emb, parent_cartesian_lattice, symprec=symprec) == int(target_space_group_number):
            if not any(affine_equivalence(emb, ex, parent, allow_parent_conjugacy=False) == "equal" for ex in reps):
                reps.append(emb)
    return tuple(reps)


def _verified_float_fraction(value: object, tolerance: float | None = None) -> Fraction:
    num = float(value)
    tol = _positive_tolerance(get_config().fractional_coordinate_tolerance if tolerance is None else tolerance, "fractional-coordinate rational-recovery tolerance")
    cand = Fraction(num).limit_denominator(1_000_000)
    if abs(float(cand) - num) > tol:
        raise ValueError(f"standardization value {num!r} is not rationally stable")
    return cand


def standardized_embedding_identity(
    embedding: AffineEmbedding, parent: ParentAffineGroup, parent_cartesian_lattice: Sequence[Sequence[float]],
    target_space_group_number: int, *, symprec: float | None = None, fractional_tolerance: float | None = None,
) -> dict[str, object] | None:
    cfg_sp = _positive_tolerance(get_config().affine_exact_cartesian_tolerance_angstrom if symprec is None else symprec, "exact affine Cartesian tolerance (Å)")
    ftol = _positive_tolerance(get_config().fractional_coordinate_tolerance if fractional_tolerance is None else fractional_tolerance, "fractional-coordinate rational-recovery tolerance")
    oriented, ccart = _oriented_child_axes(embedding, parent_cartesian_lattice)
    pfp = transpose(oriented)
    pfp_inv = inverse(pfp)
    exact_ops: list[tuple[RationalMatrix, RationalVector]] = []
    for op in embedding.operations:
        cr = multiply(multiply(pfp_inv, op.rotation), pfp)
        if not is_integral(cr):
            return None
        exact_ops.append((cr, _matrix_vector(pfp_inv, op.translation)))

    positions, numbers = [], []
    for sv, sp_id in (((0.1234567, 0.2345678, 0.3456789), 1), ((0.1732051, 0.2718281, 0.4142136), 2)):
        seed: RationalVector = tuple(Fraction(str(v)) for v in sv)  # type: ignore[assignment]
        orbit: list[RationalVector] = []
        for rot, tr in exact_ops:
            pt: RationalVector = tuple(v % 1 for v in _add(_matrix_vector(rot, seed), tr))  # type: ignore[assignment]
            if pt not in orbit:
                orbit.append(pt)
        positions.extend([[float(v) for v in pt] for pt in orbit])
        numbers.extend([sp_id] * len(orbit))

    ds = spglib.get_symmetry_dataset((ccart, np.asarray(positions), numbers), symprec=_effective_exact_cartesian_tolerance(ccart, cfg_sp))
    if ds is None or int(ds.number) != int(target_space_group_number):
        return None
    try:
        tf = rational_matrix([[_verified_float_fraction(v, ftol) for v in row] for row in ds.transformation_matrix])
        osh: RationalVector = tuple(_verified_float_fraction(v, ftol) for v in ds.origin_shift)  # type: ignore[assignment]
        basis = multiply(inverse(transpose(tf)), oriented)
        p_orig = _matrix_vector(pfp, _matrix_vector(inverse(tf), tuple(-v for v in osh)))  # type: ignore[arg-type]
    except (ArithmeticError, KeyError, TypeError, ValueError):
        return None

    sg_num, rep_h = int(ds.number), int(ds.hall_number)
    hnums = _hall_numbers_for_space_group(sg_num)
    if rep_h not in hnums:
        return None
    src_ids: list[dict[str, object]] = []
    for hn in (rep_h, *(h for h in hnums if h != rep_h)):
        if (ht := spglib.get_spacegroup_type(hn)) is None:
            continue
        sid: dict[str, object] = {"space_group_number": sg_num, "symbol": str(ht.international_short), "basis": basis, "origin": p_orig, "hall_number": hn}
        try:
            if affine_equivalence(embedding_from_identity(sid, parent), embedding, parent, allow_parent_conjugacy=False) == "equal":
                src_ids.append(sid)
        except (ArithmeticError, KeyError, TypeError, ValueError):
            continue

    pref_h = hall_for_number(sg_num)[0]
    pref_t = spglib.get_spacegroup_type(pref_h) if pref_h > 0 else None
    if pref_t is None:
        return None
    for sid in src_ids:
        shn, sb = int(sid["hall_number"]), rational_matrix(sid["basis"])  # type: ignore[arg-type]
        so = tuple(as_fraction(v) for v in sid["origin"])  # type: ignore[union-attr]
        if len(so) != 3:
            continue
        tfs = ((identity_matrix(), (Fraction(0),) * 3),) if shn == pref_h else _hall_setting_transforms(shn, pref_h)
        for sfp, sop in tfs:
            pid: dict[str, object] = {
                "space_group_number": sg_num, "symbol": str(pref_t.international_short),
                "basis": multiply(transpose(sfp), sb), "origin": _add(so, _matrix_vector(transpose(sb), sop)), "hall_number": pref_h,  # type: ignore[arg-type]
            }
            try:
                if affine_equivalence(embedding_from_identity(pid, parent), embedding, parent, allow_parent_conjugacy=False) == "equal":
                    pid.pop("hall_number")
                    return pid
            except (ArithmeticError, KeyError, TypeError, ValueError):
                continue
    return None
