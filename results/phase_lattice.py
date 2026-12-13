"""Exact audit of a proposed translation basis for one rational k vector."""

from argparse import ArgumentParser
from fractions import Fraction
from math import gcd, lcm
import json


def audit_basis(k, columns):
    """Return the character kernel index, basis index and congruence residues."""
    if len(k) != 3 or len(columns) != 3 or any(len(v) != 3 for v in columns):
        raise ValueError("expected one 3D k vector and three 3D basis columns")
    if any(type(x) is not int for v in columns for x in v):
        raise ValueError("basis coordinates must be integers")
    k = tuple(Fraction(x) for x in k)
    denominator = lcm(*(x.denominator for x in k))
    numerators = tuple(int(x * denominator) for x in k)
    residues = tuple(sum(x * y for x, y in zip(numerators, v)) % denominator for v in columns)
    a, b, c = columns
    determinant = (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        + a[1] * (b[2] * c[0] - b[0] * c[2])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )
    kernel_index = denominator // gcd(denominator, *numerators)
    return {
        "k": [str(x) for x in k],
        "columns": columns,
        "numerators": numerators,
        "denominator": denominator,
        "residues": residues,
        "determinant": determinant,
        "kernel_index": kernel_index,
        "spans_kernel": abs(determinant) == kernel_index and not any(residues),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("k", help="three reciprocal-lattice fractions, comma separated")
    parser.add_argument("columns", nargs=3, help="three integer columns, each comma separated")
    args = parser.parse_args()
    try:
        result = audit_basis(
            [Fraction(x) for x in args.k.split(",")],
            [[int(x) for x in column.split(",")] for column in args.columns],
        )
    except (ValueError, ZeroDivisionError) as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2))
    return 0 if result["spans_kernel"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
