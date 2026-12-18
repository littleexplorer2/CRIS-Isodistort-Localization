"""Independent exhaustive 1D/3D Gamma checks, no vendor executable or case outputs."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from math import gcd
import hashlib
import json
import subprocess
import sys

folder = Path(__file__).resolve().parent
sys.path.insert(0, str(folder.parent))
import compare_groups as g


def normalize(v):
    d = gcd(*v)
    if not d:
        return ()
    if next(x for x in v if x) < 0:
        d = -d
    return tuple(x // d for x in v)


def cross(a, b):
    return normalize((a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]))


@lru_cache(None)
def expected(rotations, kind):
    # Independent from the Fortran BFS. Every proper nonzero fixed subspace
    # in dimension three is a plane from one row or a line from two rows.
    if kind.endswith("SCALAR"):
        return {frozenset(r for r in rotations if kind == "SCALAR" or g.determinant(r) == 1): 1}
    rows = {}
    for r in rotations:
        sign = g.determinant(r) if kind == "AXIAL" else 1
        rows[r] = {normalize(tuple(sign*a-b for a, b in zip(row, eye))) for row, eye in zip(r, g.I)} - {()}
    normals = set.union(*rows.values())
    lines = {cross(a, b) for a, b in combinations(normals, 2)} - {()}
    candidates = {frozenset(r for r in rotations if not rows[r])}
    candidates.update(frozenset(r for r in rotations if rows[r] <= {n}) for n in normals)
    candidates.update(frozenset(r for r in rotations if all(not g.dot(v, n) for n in rows[r])) for v in lines)
    return {h: 3 - g.matrix_rank(set.union(*(rows[r] for r in h)), 3) for h in candidates}


@lru_cache(None)
def orbit(h, rotations):
    return {frozenset(g.multiply(g.multiply(r, s), inv) for s in h)
            for r in rotations for inv in (g.inverse(r),)}


def check(text, record, kind, *, domains=False):
    number = record["number"]
    data = {(tuple(map(tuple, v["rotation"])), tuple(v["translation_numerator"])) for v in record["operations"]}
    rotations = frozenset(r for r, t in data)
    remaining = dict(expected(rotations, kind))
    lines = iter(text.splitlines())
    assert next(lines) == ("ISO-DOMAINS 1" if domains else "ISO-FIELD 1")
    assert next(lines) == f"PARENT_HALL {number} {record['hall']}"
    assert next(lines) == "FIELD " + kind
    assert next(lines) == "TRANSLATION_DENOMINATOR 12"
    count = 0
    for header in lines:
        flag, dim, size, index = header.split()
        assert flag == "GROUP" and int(size)*int(index) == len(data)
        if domains:
            label, states, subgroups, per_group = next(lines).split()
            assert label == "DOMAIN_COUNTS" and int(states) == int(index)
        ops = set()
        for _ in range(int(size)):
            tag, *vals = next(lines).split()
            a = tuple(map(int, vals))
            assert tag == "OP" and len(a) == 12
            ops.add((tuple(a[i:9:3] for i in range(3)), a[9:]))
        assert len(ops) == int(size) and next(lines) == "END_GROUP"
        h = frozenset(r for r, t in ops)
        assert ops == {(r, t) for r, t in data if r in h}
        assert h in remaining and int(dim) == remaining[h] > 0, (number, kind, dim)
        conjugates = orbit(h, rotations)
        if domains:
            # Count distinct left cosets directly, independently of the
            # normalizer mask in the Fortran implementation.
            cosets = {frozenset(g.multiply(r, s) for s in h) for r in rotations}
            assert len(cosets) == int(states) and len(conjugates) == int(subgroups)
            assert int(per_group) * len(conjugates) == len(cosets)
        for equivalent in conjugates:
            assert remaining.pop(equivalent) == int(dim)
        count += 1
    assert not remaining, (number, kind, len(remaining))
    return count


def run(checked, release, mode="ISOTROPY"):
    if mode not in {"ISOTROPY", "DOMAINS"}:
        raise ValueError("unsupported test mode")
    if not __debug__:
        raise RuntimeError("assertions required")
    catalogue = folder.parent / "标准群型/hall-catalogue.json"
    records = json.loads(catalogue.read_text(encoding="utf-8"))["space_groups"]
    assert sorted(x["number"] for x in records) == list(range(1, 231))
    kinds = ("SCALAR", "PSEUDOSCALAR", "POLAR", "AXIAL")
    queries = [(r, k) for r in records for k in kinds]
    inputs = "".join("VALUE PARENT %d\nVALUE FIELD %s\nDISPLAY %s\n" % (r["number"], k, mode)
                     for r, k in queries) + "QUIT\n"
    def execute(binary, data):
        return subprocess.run([binary], input=data, text=True, capture_output=True, timeout=90)
    a, b = [execute(exe, inputs) for exe in (checked, release)]
    assert a.returncode == b.returncode == 0 and a.stdout == b.stdout and not a.stderr and not b.stderr, (a.stderr, b.stderr)
    parts = a.stdout.split("END_QUERY\n")
    assert not parts.pop() and len(parts) == len(queries)
    totals = dict.fromkeys(kinds, 0)
    for block, (record, kind) in zip(parts, queries, strict=True):
        totals[kind] += check(block, record, kind, domains=mode == "DOMAINS")
    invalid = ["VALUE PARENT 231\nVALUE FIELD AXIAL", "VALUE PARENT 3\nVALUE IRREP POLAR",
                  "VALUE PARENT 146\nVALUE FIELD POLAR\nVALUE KVALUE 3,1/3,0,0", "VALUE PARENT 2\nVALUE FIELD GM1+"]
    if mode == "DOMAINS":
        invalid += ["VALUE PARENT 2\nVALUE IRREP GM1+", "VALUE PARENT 2\nVALUE FIELD POLAR\nVALUE PARENT 1"]
    for query in invalid:
        for exe in (checked, release):
            wrong = execute(exe, query + f"\nDISPLAY {mode}\nQUIT\n")
            assert wrong.returncode != 0 and not wrong.stdout
    digest = lambda data: hashlib.sha256(data).hexdigest()
    print(json.dumps(dict(queries=len(parts), classes=totals, negative=len(invalid), mode=mode, inputs=digest(inputs.encode()),
                          outputs=digest(a.stdout.encode()), catalogue=digest(catalogue.read_bytes()),
                          checked=digest(Path(checked).read_bytes()), release=digest(Path(release).read_bytes())), indent=2))


if __name__ == "__main__":
    run(*sys.argv[1:])
