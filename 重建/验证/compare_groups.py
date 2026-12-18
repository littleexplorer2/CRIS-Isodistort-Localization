"""Compare affine subgroups up to exact conjugacy in the common primitive parent."""

from argparse import ArgumentParser
from collections import deque
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cached_property
from itertools import permutations, product
import json
from math import lcm
from pathlib import Path
import re

from run_cases import require, sha, verify_manifest, write_json


ZERO = (0, 0, 0)
I = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
INV = ((-1, 0, 0), (0, -1, 0), (0, 0, -1))
CENTRING = {
    "P": (ZERO,),
    "A": (ZERO, (0, F(1, 2), F(1, 2))),
    "B": (ZERO, (F(1, 2), 0, F(1, 2))),
    "C": (ZERO, (F(1, 2), F(1, 2), 0)),
    "I": (ZERO, (F(1, 2), F(1, 2), F(1, 2))),
    "F": (ZERO, (0, F(1, 2), F(1, 2)), (F(1, 2), 0, F(1, 2)), (F(1, 2), F(1, 2), 0)),
    "R": (ZERO, (F(2, 3), F(1, 3), F(1, 3)), (F(1, 3), F(2, 3), F(2, 3))),
}
NATIVE_ROW = re.compile(r"^\s*\**\s*(\d+)\s+(\S+)\s+(\d+)\s+(\S+)\s+(\(.*)$")
TUPLE = re.compile(r"\(([^()]*)\)")
XYZ_TERM = re.compile(r"([+-]?)([xyz]|[0-9]+(?:/[0-9]+)?)")


def transpose(a):
    return tuple(zip(*a))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def transform(a, v):
    return tuple(dot(row, v) for row in a)


def multiply(a, b):
    return tuple(tuple(dot(row, column) for column in transpose(b)) for row in a)


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def determinant(matrix):
    a, b, c = transpose(matrix)
    return dot(a, cross(b, c))


def inverse(matrix):
    a, b, c = transpose(matrix)
    cofactors = (cross(b, c), cross(c, a), cross(a, b))
    det = dot(a, cofactors[0])
    require(det != 0, "singular basis")
    return tuple(tuple(F(value, det) for value in row) for row in cofactors)


def mod_one(vector):
    return tuple(x % 1 for x in vector)


def integer_vector(vector):
    return all(F(x).denominator == 1 for x in vector)


@dataclass(frozen=True)
class Lattice:
    basis: tuple
    centring: tuple = (ZERO,)

    @cached_property
    def inverse_basis(self):
        return inverse(self.basis)

    @cached_property
    def generators(self):
        return transpose(self.basis) + tuple(transform(self.basis, c) for c in self.centring if c != ZERO)

    @cached_property
    def index(self):
        return F(abs(determinant(self.basis)), len(self.centring))

    def contains(self, vector):
        return mod_one(transform(self.inverse_basis, vector)) in self.centring

    def coset(self, vector):
        coords = transform(self.inverse_basis, vector)
        return min(mod_one(add(coords, c)) for c in self.centring)

    @cached_property
    def parent_cosets(self):
        require(self.index.denominator == 1, "noninteger parent-lattice index")
        seen = {self.coset(ZERO)}
        representative = [ZERO]
        queue = deque(representative)
        while queue:
            t = queue.popleft()
            for step in I:
                shift = add(t, step)
                residue = self.coset(shift)
                if residue not in seen:
                    seen.add(residue)
                    require(len(seen) <= self.index, "translation quotient exceeds certified index")
                    representative.append(shift)
                    queue.append(shift)
        require(len(seen) == self.index, "translation quotient does not attain certified index")
        return representative


@dataclass(frozen=True)
class StandardSetting:
    number: int
    hall_number: int
    symbol: str
    hall_symbol: str
    choice: str
    basis: tuple
    origin: tuple


@dataclass(frozen=True)
class Subgroup:
    label: str
    lattice: Lattice
    operators: tuple
    original_origin: tuple = ZERO
    fixed_dimension: int | None = None
    group_index: int | None = None
    international_number: int | None = None
    standard: StandardSetting | None = None


def triple(text):
    fields = tuple(x.strip() for x in text.split(","))
    require(len(fields) == 3, f"expected three coordinates in {text!r}")
    return fields


def affine_component(text):
    compact = "".join(text.split())
    cursor = 0
    coefficients = [0, 0, 0]
    offset = F(0)
    for m in XYZ_TERM.finditer(compact):
        sign, token = m.groups()
        require(m.start() == cursor and (cursor == 0 or sign), f"cannot parse affine expression {text!r}")
        cursor = m.end()
        factor = -1 if sign == "-" else 1
        if token in "xyz":
            coefficients["xyz".index(token)] += factor
        else:
            offset += factor * F(token)
    require(cursor > 0 and cursor == len(compact), f"unparsed affine expression {text!r}")
    return tuple(coefficients), offset


def affine_operator(text):
    components = tuple(affine_component(x) for x in triple(text))
    return tuple(row for row, _ in components), tuple(value for _, value in components)


def read_native(text):
    lines = text.splitlines()
    require(any("Isotropy, Version 9.6.1" in line for line in lines), "expected frozen native banner")
    require(not any("Syntax error" in line for line in lines), "native query emitted a syntax error")
    header = next((i for i, line in enumerate(lines)
                   if all(token in line for token in ("Subgroup", "Size", "Basis Vectors", "Origin", "Elements"))), None)
    if header is None:
        return []
    grouped = []
    record = None
    for line in lines[header+1:]:
        match = NATIVE_ROW.fullmatch(line)
        if match:
            if record:
                grouped.append(record)
            number, symbol, index, direction, content = match.groups()
            record = [number, symbol, int(index), direction, content]
        elif line.strip().startswith("(") and record:
            record[-1] += " " + line.strip()
        elif not line.strip(" *"):
            continue
        else:
            raise ValueError(f"unexpected line in native isotropy table: {line}")
    if record:
        grouped.append(record)

    result = []
    for number, symbol, index, direction, content in grouped:
        remainder = TUPLE.sub("", content).strip(" ,\t")
        require(not remainder, f"unparsed bytes in native result: {remainder!r}")
        parts = TUPLE.findall(content)
        require(len(parts) >= 5, "native subgroup row has no affine operators")
        basis = transpose(tuple(tuple(F(x) for x in triple(p)) for p in parts[:3]))
        origin = tuple(F(x) for x in triple(parts[3]))
        require(symbol[0] in CENTRING, f"unsupported native centring {symbol}")
        lattice = Lattice(basis, CENTRING[symbol[0]])
        require(lattice.index == index, f"basis/centring disagrees with SHOW SIZE for {number} {symbol}")
        ops = tuple(affine_operator(p) for p in parts[4:])
        result.append(Subgroup(f"{number} {symbol} {direction}", lattice, ops,
                               original_origin=origin, international_number=int(number)))
    return result


def read_setting(lines):
    require(len(lines) == 5, "incomplete candidate setting")
    key, number, serial, symbol = lines[0].split()
    require(key == "STD" and 1 <= int(number) <= 230 and 1 <= int(serial) <= 530,
            "invalid candidate standard number")
    key, hall_symbol = lines[1].split(maxsplit=1)
    require(key == "STD_HALL", "missing candidate Hall symbol")
    key, choice = lines[2].split()
    require(key == "STD_CHOICE", "missing candidate Hall choice")
    key, *columns = lines[3].split()
    require(key == "STD_BASIS" and len(columns) == 9, "candidate standard basis shape")
    basis = transpose(tuple(tuple(map(int, columns[i:i+3])) for i in range(0, 9, 3)))
    key, *values = lines[4].split()
    require(key == "STD_ORIGIN" and len(values) == 4, "candidate standard origin shape")
    origin = tuple(map(int, values))
    require(origin[-1] > 0, "candidate standard origin needs a positive denominator")
    return StandardSetting(int(number), int(serial), symbol, hall_symbol, "" if choice == "-" else choice,
                           basis, tuple(F(x, origin[-1]) for x in origin[:3]))


def read_candidate(text, parent, irrep):
    lines = text.splitlines()
    require(len(lines) >= 6 and lines[0] in {"ISO-SUBGROUP 1", "ISO-SUBGROUP 2"}
            and lines[1:3] == [f"PARENT {parent}", f"IRREP {irrep}"], "unexpected candidate header")
    has_setting = lines[0] == "ISO-SUBGROUP 2"
    key, value = lines[3].split()
    require(key == "TRANSLATION_INDEX", "missing candidate translation index")
    key, *values = lines[4].split()
    require(key == "BASIS" and len(values) == 9, "candidate basis shape")
    basis = transpose(tuple(tuple(map(int, values[i:i+3])) for i in range(0, 9, 3)))
    lattice = Lattice(basis)
    require(lattice.index == int(value), "candidate basis disagrees with translation index")
    groups = []
    cursor = 5
    while lines[cursor] != "END_QUERY":
        key, dim, count, index = lines[cursor].split()
        require(key == "GROUP" and int(count) > 0, "invalid candidate subgroup record")
        cursor += 1
        standard = None
        if has_setting:
            standard = read_setting(lines[cursor:cursor+5])
            cursor += 5
        operators = []
        for line in lines[cursor:cursor+int(count)]:
            key, *values = line.split()
            require(key == "OP" and len(values) == 12, "invalid candidate operator record")
            v = tuple(map(int, values))
            r = transpose(tuple(v[i:i+3] for i in range(0, 9, 3)))
            operators.append((r, v[9:]))
        cursor += int(count)
        require(len(operators) == int(count) and cursor < len(lines) and lines[cursor] == "END_GROUP",
                "missing candidate operators or end marker")
        cursor += 1
        groups.append(Subgroup(f"class {len(groups)+1}", lattice, tuple(operators),
                               fixed_dimension=int(dim), group_index=int(index), standard=standard))
        require(cursor < len(lines), "missing candidate query end marker")
    require(cursor+1 == len(lines) and groups, "missing classes or multiple candidate records")
    return groups


def parent_operations(group):
    if group == 1:
        return (I,)
    if group == 2:
        return (I, INV)
    require(group == 221, "parent is outside the comparison contract")
    return tuple(tuple(tuple(signs[row] if column == indices[row] else 0
                             for column in range(3)) for row in range(3))
                 for indices in permutations(range(3)) for signs in product((-1, 1), repeat=3))


def matrix_rank(rows, columns):
    work = [list(map(F, row)) for row in rows]
    rank = 0
    for column in range(columns):
        pivot = next((i for i in range(rank, len(work)) if work[i][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        divider = work[rank][column]
        work[rank] = [x / divider for x in work[rank]]
        for i in range(rank+1, len(work)):
            coefficient = work[i][column]
            work[i] = [a - coefficient*b for a,b in zip(work[i], work[rank])]
        rank += 1
    return rank


def fixed_dimension(operators, irrep):
    rotations = [rotation for rotation, _ in operators]
    if irrep in {"GP1", "GP1GQ1"}:
        return 1 if INV in rotations else 2
    if irrep in {"GM1", "GM1+", "GM1-"}:
        return 0 if irrep == "GM1-" and INV in rotations else 1
    require(irrep in {"GM4-", "GM4+"}, f"unsupported validation irrep {irrep}")
    constraints = []
    for r in rotations:
        factor = determinant(r) if irrep == "GM4+" else 1
        constraints.extend(tuple(factor*r[i][j] - I[i][j] for j in range(3)) for i in range(3))
    return 3 - matrix_rank(constraints, 3)


def signature(operators, lattice):
    return {(r, lattice.coset(t)) for r, t in operators}


def validate_group(group, allowed, irrep, wave):
    lattice = group.lattice
    require(all(integer_vector(v) for v in lattice.generators), f"{group.label}: non-parent translation")
    expected_index = lcm(*(x.denominator for x in wave))
    if irrep.startswith("GM"):
        require(expected_index == 1, "Gamma requires a trivial translation character")
        require((len(allowed), irrep) in {(1, "GM1"), (2, "GM1+"), (2, "GM1-"),
                (48, "GM1+"), (48, "GM4+"), (48, "GM4-")}, "unsupported Gamma parent or label")
    elif irrep in {"GP1", "GP1GQ1"}:
        require(expected_index >= 3, "generic character must have order at least three")
        require((irrep == "GP1" and set(allowed) == {I, INV}) or
                (irrep == "GP1GQ1" and set(allowed) == {I}), "invalid generic parent or label")
    require(lattice.index == expected_index, f"{group.label}: incorrect phase-kernel index")
    require(all(dot(wave, v).denominator == 1 for v in lattice.generators),
            f"{group.label}: translation vector fails k·t∈Z")
    ops = group.operators
    flat = signature(ops, lattice)
    require(len(flat) == len(ops) and len({r for r, _ in ops}) == len(ops), f"{group.label}: duplicate coset or point part")
    require((I, lattice.coset(ZERO)) in flat, f"{group.label}: missing identity")
    for r, t in ops:
        require(r in allowed and integer_vector(t), f"{group.label}: affine op is outside mother group")
        require(all(lattice.contains(transform(r, v)) for v in lattice.generators), f"{group.label}: lattice not invariant")
        for s, u in ops:
            image = (multiply(r, s), lattice.coset(add(t, transform(r, u))))
            require(image in flat, f"{group.label}: subgroup cosets do not close")
        inverse_r = transpose(r)
        inverse_t = transform(inverse_r, tuple(-x for x in t))
        require((inverse_r, lattice.coset(inverse_t)) in flat, f"{group.label}: no inverse")
    if irrep in {"LOCAL_ORDER2", "LOCAL_ORDER2+", "LOCAL_ORDER2-"}:
        require(expected_index == 2, "order-two character required")
        require((irrep == "LOCAL_ORDER2" and set(allowed) == {I}) or
                (irrep != "LOCAL_ORDER2" and set(allowed) == {I, INV}), "invalid order-two parity")
        require(len(ops) == len(allowed), "incomplete order-two stabilizer")
        for r, t in ops:
            sign = -1 if r == INV and irrep.endswith("-") else 1
            require(sign * (-1)**int(2 * dot(wave, t)) == 1, "wrong affine character")
        dimension = 1
    else:
        dimension = fixed_dimension(ops, irrep)
    require(dimension > 0, f"{group.label}: zero fixed dimension")
    if irrep.startswith("GM"):
        # At Gamma all translations act trivially. An omitted element fixing
        # Fix(H) pointwise prevents every vector there from having stabilizer H.
        present = {r for r, _ in ops}
        for r in set(allowed) - present:
            require(fixed_dimension((*ops, (r, ZERO)), irrep) < dimension,
                    f"{group.label}: missing pointwise stabilizer element at Gamma")
    if group.fixed_dimension is not None:
        require(group.fixed_dimension == dimension, f"{group.label}: reported fixed space dimension is incorrect")
    if group.group_index is not None:
        require(group.group_index * len(ops) == expected_index * len(allowed), f"{group.label}: wrong subgroup index")
    return dimension


def conjugacy(a, b, parent):
    lab = b.lattice
    if a.lattice.index != lab.index or len(a.operators) != len(b.operators):
        return None
    expected = signature(b.operators, lab)
    target_point = {r for r, _ in expected}
    for s in parent:
        st = transpose(s)
        transformed = tuple((multiply(multiply(s, r), st), transform(s, t)) for r, t in a.operators)
        if {r for r, _ in transformed} != target_point:
            continue
        if not all(lab.contains(transform(s, v)) for v in a.lattice.generators):
            continue
        for shift in lab.parent_cosets:
            shifted = tuple((r, add(t, subtract(shift, transform(r, shift)))) for r, t in transformed)
            if signature(shifted, lab) == expected:
                return {"parent_rotation": s, "parent_translation": shift}
    return None


def read_commands(path):
    state = {}
    values = None
    for raw in path.read_text(encoding="ascii").splitlines():
        line = " ".join(raw.upper().split())
        if line == "QUIT":
            break
        if line == "DISPLAY ISOTROPY":
            require(values is None, "comparison expects exactly one DISPLAY ISOTROPY")
            values = state.copy()
        elif line.startswith("VALUE "):
            _, field, value = line.split(maxsplit=2)
            require(field in {"PARENT", "IRREP", "FIELD", "KVALUE"}, "unsupported VALUE command for IR comparison")
            if field == "PARENT":
                state.clear()
            elif field in {"IRREP", "FIELD"}:
                state.pop("FIELD" if field == "IRREP" else "IRREP", None)
                state.pop("KVALUE", None)
            state[field] = value
    require(values is not None and {"PARENT", "IRREP"} <= values.keys(), "missing complete DISPLAY query")
    k = (F(0),)*3
    if "KVALUE" in values:
        require(not values["IRREP"].startswith("GM"), "Gamma input must omit KVALUE")
        fields = [v.strip() for v in values["KVALUE"].split(",")]
        require(len(fields) == 4 and re.fullmatch(r"[+]?0*3", fields[0]), "unexpected k format")
        k = tuple(map(F, fields[1:]))
    return int(values["PARENT"]), values["IRREP"], k


def controls():
    # Both false bases are easy to confuse with the exact index-15 kernel.
    k = (F(1,3), F(1,3), F(1,5))
    correct = Lattice(transpose(((1,-1,0),(0,3,0),(0,0,5))))
    too_large = Lattice(((3,0,0),(0,3,0),(0,0,5)))
    wrong_column = Lattice(((1,0,0),(0,3,0),(0,0,5)))
    g = ((I, ZERO),)
    allowed = parent_operations(1)
    validate_group(Subgroup("correct", correct, g), allowed, "GP1GQ1", k)
    negative = {}
    for name, lattice in (("proper_sub_lattice", too_large), ("right_index_wrong_phase", wrong_column)):
        try:
            validate_group(Subgroup(name, lattice, g), allowed, "GP1GQ1", k)
        except ValueError as error:
            negative[name] = str(error)
        else:
            raise AssertionError(f"{name} was accepted")
    even = Lattice(((4,0,0),(0,1,0),(0,0,1)))
    zero = Subgroup("zero", even, ((I, ZERO), (INV, ZERO)))
    odd = Subgroup("odd", even, ((I, ZERO), (INV, (1,0,0))))
    shift = Subgroup("even shift", even, ((I, ZERO), (INV, (2,0,0))))
    require(conjugacy(zero, odd, parent_operations(2)) is None, "odd inversion class was merged")
    require(conjugacy(zero, shift, parent_operations(2)) is not None, "even inversion shift was not matched")
    return negative | {"odd_reflection_shift_distinct": True, "even_reflection_shift_equivalent": True}


def compare_reference(run, name, item, own, candidate_dims, allowed, irrep, k):
    answer = {"status": "reference_missing", "candidate_classes": len(own), "native_classes": None,
              "candidate_dimensions": candidate_dims, "native_exit": None,
              "translation_index": int(own[0].lattice.index)}
    if item is None:
        return answer
    answer["native_exit"] = item["exit"]
    if item["exit"] != 0:
        answer["status"] = "reference_error"
        return answer
    try:
        observed = read_native((run / f"reference/{name}.stdout").read_text())
    except (ValueError, ZeroDivisionError) as error:
        answer.update(status="reference_unparseable", detail=str(error))
        return answer
    answer["native_classes"] = len(observed)
    if not observed:
        answer["status"] = "reference_empty"
        return answer
    try:
        dimensions = [validate_group(g, allowed, irrep, k) for g in observed]
    except ValueError as error:
        answer.update(status="reference_inconsistent", detail=str(error))
        return answer

    matches = []
    for i, group in enumerate(own):
        for j, reference in enumerate(observed):
            if candidate_dims[i] != dimensions[j]:
                continue
            transform_record = conjugacy(group, reference, allowed)
            if transform_record:
                matches.append({"candidate": group.label, "native": reference.label,
                                "primitive_index": int(group.lattice.index),
                                "native_conventional_det": str(determinant(reference.lattice.basis)),
                                "native_centring_multiplicity": len(reference.lattice.centring),
                                "native_origin": list(map(str, reference.original_origin)),
                                "coset_count": len(group.operators), "fixed_dimension": candidate_dims[i],
                                **transform_record})
    answer["matches"] = matches
    exact = (len(matches) == len(own) == len(observed)
             and len({x["native"] for x in matches}) == len(observed)
             and len({x["candidate"] for x in matches}) == len(own))
    answer["status"] = "match" if exact else "different"
    return answer


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("verification", type=Path)
    parser.add_argument("run", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    local_seal = args.run / "candidate-freeze.json"
    local = json.loads(local_seal.read_text())
    native = json.loads((args.run / "reference-freeze.json").read_text())
    require(sha(local_seal) == native["candidate_freeze_sha256"] and native["source_unchanged"],
            "candidate was not bound to this reference run")
    verify_manifest(args.verification, local["inputs"])
    verify_manifest(args.run, local["files"])
    verify_manifest(args.run, native["files"])
    report = {"negative_controls": controls(), "cases": {}}
    for name, candidate in local["cases"].items():
        if not candidate["positive"]:
            continue
        relative = candidate["input"]
        item = native["cases"].get(name)
        if item is not None:
            require(item["input"] == relative and item["input_sha256"] == local["inputs"][relative],
                    f"{name}: oracle and candidate inputs differ")
        p, irrep, k = read_commands(args.verification / relative)
        allowed = parent_operations(p)
        own = read_candidate((args.run / f"candidate/{name}.stdout").read_text(), p, irrep)
        candidate_dims = [validate_group(g, allowed, irrep, k) for g in own]
        require(all(conjugacy(a, b, allowed) is None for i, a in enumerate(own) for b in own[i+1:]),
                f"{name}: duplicate candidate conjugacy class")
        answer = compare_reference(args.run, name, item, own, candidate_dims, allowed, irrep, k)
        report["cases"][name] = answer
        print(f"{name}: {answer['status']}  ({answer['candidate_classes']} local, {answer['native_classes']} native)")
    report["exact_matches"] = sum(case["status"] == "match" for case in report["cases"].values())
    report["matched_affine_classes"] = sum(len(case["matches"]) for case in report["cases"].values()
                                           if case["status"] == "match")
    report["inconclusive"] = [name for name, case in report["cases"].items() if case["status"].startswith("reference_")]
    report["different"] = [name for name, case in report["cases"].items() if case["status"] == "different"]
    write_json(args.out, report)
    if report["different"]:
        raise SystemExit(1)
    if report["inconclusive"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
