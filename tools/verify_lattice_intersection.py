"""Exact finite-residue audit of frozen native lattice-intersection outputs."""
import argparse
import itertools
import json
import math
from pathlib import Path
from verify_iso_probes import ROOT, det3, mat3, require, sha, verify_run


def verify_record(record):
    inputs = record['inputs']
    a, b = mat3(inputs['a']), mat3(inputs['b'])
    da, db = inputs['da'], inputs['db']
    require(da != 0 and db != 0, 'Zero denominator')
    period = math.lcm(abs(da), abs(db))
    require(period <= 24, 'Residue audit outside declared bounded inputs')

    def belongs(v):
        return all(sum(matrix[r][c]*v[c] for c in range(3)) % denominator == 0
                   for matrix, denominator in ((a, da), (b, db)) for r in range(3))

    columns = record['output_basis_column_major']
    determinant = det3(columns)
    require(determinant > 0, 'Native intersection basis is not positively oriented')
    require(all(belongs(columns[3*c:3*c+3]) for c in range(3)), 'Output generator violates integrality')
    count = sum(belongs(v) for v in itertools.product(range(period), repeat=3))
    require(count > 0 and period**3 % count == 0, 'Invalid finite kernel count')
    index = period**3 // count
    # Containment plus equal index proves equality of the two full-rank
    # integer lattices on this exact input. A strict sublattice fails here.
    require(determinant == index, 'Output is a strict sublattice of the integer-congruence kernel')
    return dict(inputs=inputs, output_basis_column_major=columns, determinant=determinant,
                residue_period=period, enumerated_residues=period**3, kernel_residues=count, exact_index=index)


def verify(observed):
    rows = observed['records']
    require(len(rows) == 8 and len({json.dumps(r['inputs'], sort_keys=True) for r in rows}) == 8,
            'Missing or duplicate declared lattice-intersection cases')
    return [verify_record(row) for row in rows]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report', required=True, type=Path)
    args = parser.parse_args()
    report = args.report.resolve()
    require(report.is_relative_to(ROOT) and not report.is_relative_to(ROOT/'vendor'), 'Output outside research scope')
    observed, provenance = verify_run('lattice-intersection-v1')
    results = verify(observed)
    with report.open('x', encoding='utf8') as stream:
        json.dump(dict(status='passed', scope='Exact eight bounded native input lattices; not int32 overflow proof',
                       verifier_sha256=sha(Path(__file__)), provenance=provenance, records=results), stream, indent=2)
    print(json.dumps(dict(status='passed', cases=len(results), residues=sum(r['enumerated_residues'] for r in results))))


if __name__ == '__main__':
    main()
