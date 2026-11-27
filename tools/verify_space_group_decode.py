"""Audit the narrow iso COMMON/space-operation decode contract, without execution.

This is an evidence tool, not a production crystallographic implementation.
Only the pinned shipped table and retained disassembly are inputs. No website
answers, external case outputs, native execution, or tolerance are involved.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re
import sys


ISO_SHA = "242b2c6ef93b00007d580eef27a4540018d94467e52e9a0cb81c4c835b37ddc8"
TABLE_SHA = "47d8de79c643ad2f6c8e57424e179cd5702ddad669f02032296c0e3f8c2e594a"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def matrix(flat):
    require(len(flat) == 9, "3x3 matrix requires nine entries")
    return [[flat[r + 3*c] for c in range(3)] for r in range(3)]


def product(a, b):
    return [[sum(a[r][k]*b[k][c] for k in range(3))
             for c in range(3)] for r in range(3)]


def homogeneous(record):
    require(len(record) == 4 and record[3] != 0, "zero/invalid denominator")
    return tuple(Fraction(x, record[3]) for x in record[:3])


def select_records(pg, orders, pointers, records, space):
    require(1 <= space <= len(pg), "space index outside table")
    group = pg[space-1]
    require(1 <= group <= len(orders), "point-group index outside table")
    count, start = orders[group-1], pointers[space-1]
    require(count > 0 and 1 <= start <= start+count-1 <= len(records),
            "selected record range outside table")
    return start, records[start-1:start-1+count]


def self_test():
    # Non-symmetric sentinel detects transposition; no native table used here.
    require(matrix(list(range(1, 10))) == [[1,4,7],[2,5,8],[3,6,9]],
            "column-major orientation")
    # Gaps in pointer ranges are valid: they can hold generator/setting data.
    require(select_records([1,1], [1], [1,3], [[1],[99],[3]], 2)
            == (3, [[3]]), "one-based pointer or legal gap mishandled")
    for bad in (0, 3):
        try:
            select_records([1,1], [1], [1,3], [[1],[99],[3]], bad)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid index accepted")
    try:
        homogeneous([1,0,0,0])
    except ValueError:
        pass
    else:
        raise AssertionError("zero denominator accepted")
    require(homogeneous([1,-2,0,-3]) ==
            (Fraction(-1,3), Fraction(2,3), Fraction(0)), "signed fraction")
    a, b = [1,0,0,2], [1,0,0,3]
    cross = [b[3]*a[i]+a[3]*b[i] for i in range(3)] + [a[3]*b[3]]
    require(homogeneous(cross)[0] == Fraction(5,6), "cross denominator")
    return {"status": "passed", "scope": "orientation, one-based gaps, invalid indices, denominator, fraction addition"}


def verify(root):
    paths = {
        "iso": root / "vendor/isobyu/iso",
        "data_space": root / "vendor/isobyu/data_space.txt",
        "inventory": root / "evidence/database/data_space.txt.inventory.json",
        "main_asm": root / "evidence/native/static/MAIN__.asm.txt",
        "generator_asm": root / "evidence/native/static/generate_space_group_.asm.txt",
        "full_asm": root / "evidence/native/coverage-20261023-initial/iso.asm.txt",
        "generator_rea": root / "evidence/phase2/rea-kernels/04-generate-space-group.json",
        "wyckoff_rea": root / "evidence/phase2/rea-kernels/06-get-new-wyckoff.json",
        "verifier": Path(__file__).resolve(),
    }
    before = {k: digest(p) for k,p in paths.items()}
    require(before["iso"] == ISO_SHA, "unreviewed iso version")
    require(before["data_space"] == TABLE_SHA, "unreviewed data_space version")
    binary = paths["iso"].read_bytes()
    raw = paths["data_space"].read_bytes()
    inv = json.loads(paths["inventory"].read_text(encoding="utf-8"))
    require(inv["sha256"] == TABLE_SHA, "inventory identity mismatch")
    fields = {}
    for h in inv["candidate_headers"]:
        if h["name"] in {"ipoint_op", "ipoint_group_order", "ispace_point_group",
                         "ispace_elements", "ispace_elements_pointer", "lattice_ml",
                         "lattice_ml_denom", "ispace_lattice"}:
            data = raw[h["payload_offset"]:h["payload_end_exclusive"]]
            require(hashlib.sha256(data).hexdigest() == h["payload_sha256"],
                    "payload identity mismatch: " + h["name"])
            fields[h["name"]] = list(map(int, data.split()))
    # Code address-to-file mapping is pinned to iso's retained .text layout:
    # VA 0x401140, offset 0x1140, size 0x1a2574. No BSS file offset is invented.
    ranges = [(0x403c8f,0x406817), (0x482056,0x482116), (0x48530e,0x485395),
              (0x4a1fae,0x4a1fef), (0x4a81c1,0x4a8207), (0x4a82ee,0x4a8401)]
    pattern = re.compile(r"^\s*([0-9a-f]+):\s*((?:[0-9a-f]{2}(?:\s+|$))+)")
    covered = set()
    for line in paths["full_asm"].read_text(encoding="utf-8").splitlines():
        match = pattern.match(line)
        if not match:
            continue
        address = int(match[1],16)
        if any(lo <= address < hi for lo,hi in ranges):
            data = bytes.fromhex(match[2])
            require(binary[address-0x400000:address-0x400000+len(data)] == data,
                    "assembly byte mismatch at " + hex(address))
            covered.update(range(address,address+len(data)))
    require(all(address in covered for lo,hi in ranges for address in range(lo,hi)),
            "assembly range has missing bytes")
    require(binary[0x1a5094:0x1a5094+14] == b"data_space.txt", "loader filename changed")
    require(int.from_bytes(binary[0x1afd10:0x1afd14],"little") == 4,
            "reduc2 factor length is not four")
    arr = fields["ispace_elements"]
    require(len(arr) == 35000 and all(-128 <= x <= 127 for x in arr),
            "record capacity or signed byte range")
    records = [arr[i:i+5] for i in range(0,len(arr),5)]
    pg, orders, pointers = (fields[x] for x in
                           ["ispace_point_group", "ipoint_group_order", "ispace_elements_pointer"])
    require(len(pg) == len(pointers) == 230 and len(orders) == 32, "shape mismatch")
    require(len(fields["ipoint_op"]) == 648, "matrix table shape")
    selected, samples = [], []
    for space in range(1,231):
        start, rows = select_records(pg, orders, pointers, records, space)
        selected.extend(range(start,start+len(rows)))
        for row in rows:
            homogeneous(row[:4])
            require(1 <= row[4] <= 72, "selected point-operation index")
        if space in (1,2,4,5,146,225,230):
            samples.append({"space":space,"pointer":start,"count":len(rows),"first_records":rows[:3]})
    ml, den = fields["lattice_ml"], fields["lattice_ml_denom"]
    require(len(ml) == 504 and len(den) == 28, "lattice table shape")
    basis_checks = []
    for lattice in range(14):
        a = matrix(ml[36*lattice:36*lattice+9])
        b = matrix(ml[36*lattice+9:36*lattice+18])
        d = den[2*lattice]
        expected = [[d*int(r==c) for c in range(3)] for r in range(3)]
        require(d > 0 and product(a,b) == product(b,a) == expected,
                "A B = B A = delta I failed")
        basis_checks.append({"lattice_index":lattice+1,"delta":d,"status":"passed"})
    after = {k: digest(p) for k,p in paths.items()}
    require(before == after, "source/evidence modified during verification")
    return {
        "at_utc":datetime.now(timezone.utc).isoformat(),
        "python_version":sys.version,"python_executable":sys.executable,
        "status":"passed", "kind":"targeted static decode audit, not native or full scientific validation",
        "sources":{k:{"path":str(p),"sha256_before":before[k],"sha256_after":after[k]} for k,p in paths.items()},
        "assembly_bytes_checked":len(covered),
        "assembly_ranges":[[hex(lo),hex(hi)] for lo,hi in ranges],
        "selected_space_indices":230,"capacity_records":len(records),
        "selected_records":len(selected),"distinct_selected_record_indices":len(set(selected)),
        "max_selected_record_index":max(selected),"sample_records":samples,
        "lattice_inverse_scaling_checks":basis_checks,
        "self_test":self_test(),
        "limits":["No native execution or malformed-input probing", "No full group closure or website comparison",
                  "No magnetic/superspace/schema completeness claim", "No assumed semantics for unselected storage records",
                  "Python exact arithmetic does not establish native int32 overflow safety"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    root, out = args.root.resolve(), args.output.resolve()
    require(out.is_relative_to(root / "evidence"), "output must be inside project evidence")
    require(not out.exists(), "refusing to overwrite existing evidence")
    result = verify(root)
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open("x",encoding="utf-8") as stream:
        json.dump(result,stream,indent=2,ensure_ascii=False)
        stream.write("\n")
    print(json.dumps({"status":result["status"],"output":str(out),
                      "selected_records":result["selected_records"],
                      "assembly_bytes_checked":result["assembly_bytes_checked"]}))


if __name__ == "__main__":
    main()
