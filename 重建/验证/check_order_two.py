"""Independent direct character-kernel tests for P1 and P-1. Run inside WSL."""
from argparse import ArgumentParser
from dataclasses import replace
from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib
import json
import subprocess

from compare_groups import (INV, Lattice, determinant, dot, parent_operations,
                            read_candidate, require, sha, signature, validate_group)


def run(binary, parent, irrep, coordinates, valid=True):
    command = (f"VALUE PARENT {parent}\nVALUE IRREP {irrep}\n"
               f"VALUE KVALUE 3,{coordinates}\nDISPLAY ISOTROPY\nQUIT\n")
    proc = subprocess.run([binary], input=command, text=True, capture_output=True, timeout=20)
    if not valid:
        require(proc.returncode == 2 and "ERROR:" in proc.stderr and not proc.stdout, command)
        return ""
    require(proc.returncode == 0, command + proc.stderr)
    return proc.stdout


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("checked", type=Path)
    parser.add_argument("release", type=Path)
    args = parser.parse_args()
    binaries = (args.checked.resolve(), args.release.resolve())
    receipt = hashlib.sha256()
    total = 0
    for bits in product(range(2), repeat=3):
        if not any(bits):
            continue
        for parent, symbol in ((1, "LOCAL_ORDER2"), (2, "LOCAL_ORDER2+"), (2, "LOCAL_ORDER2-")):
            previous = None
            allowed = parent_operations(parent)
            for offset, scale in (((0, 0, 0), 1), ((1, -2, 3), 6)):
                coords = ",".join(f"{(b+2*r)*scale}/{2*scale}" for b, r in zip(bits, offset))
                wave = tuple(map(Fraction, coords.split(",")))
                a, b = (run(binary, parent, symbol, coords) for binary in binaries)
                require(a == b, "checked/release mismatch")
                receipt.update(a.encode())
                group, = read_candidate(a, parent, symbol)
                validate_group(group, allowed, symbol, wave)
                for wrong_symbol in (("GM1", "GP1GQ1") if parent == 1 else ("GM1+", "GP1")):
                    try:
                        validate_group(replace(group, group_index=None, fixed_dimension=None),
                                       allowed, wrong_symbol, wave)
                    except ValueError:
                        pass
                    else:
                        raise ValueError("accepted a relabelled translation character")
                lattice = group.lattice
                opclasses = signature(group.operators, lattice)
                for t in product(range(2), repeat=3):
                    for rot in allowed:
                        odd = rot == INV and symbol.endswith("-")
                        fixed = dot(bits, t) % 2 == int(odd)
                        require(((rot, lattice.coset(t)) in opclasses) == fixed, "kernel mismatch")
                require(previous is None or previous == opclasses, "reciprocal shift changed the stabilizer")
                previous = opclasses
                std = group.standard
                require(std.number == parent and determinant(std.basis) == 2 and
                        all(lattice.contains(v) for v in Lattice(std.basis).generators), "standard basis")
                if parent == 2:
                    lift = tuple(2*x for x in std.origin)
                    require((INV, lattice.coset(lift)) in opclasses, "incorrect standard origin")
                    wrong = replace(group, operators=group.operators[:1])
                    try:
                        validate_group(wrong, allowed, symbol, wave)
                    except ValueError:
                        pass
                    else:
                        raise ValueError("accepted omitted inversion")
                total += 1
    bad = [(1, "LOCAL_ORDER2+", "1/2,0,0"), (2, "LOCAL_ORDER2", "0,0,1/2"),
           (221, "LOCAL_ORDER2-", "0,1/2,0"), (1, "LOCAL_ORDER2", "2,0,0"),
           (2, "LOCAL_ORDER2-", "1/3,0,0"), (2, "GP1", "0,1/2,0"),
           (1, "GP1GQ1", "1/2,1/2,1/2")]
    for binary in binaries:
        for parent, symbol, coords in bad:
            run(binary, parent, symbol, coords, False)
    print(json.dumps(dict(valid=total, rejected=len(bad), binaries=[sha(p) for p in binaries],
                          outputs=receipt.hexdigest(), script=sha(Path(__file__)))))


if __name__ == "__main__":
    main()
