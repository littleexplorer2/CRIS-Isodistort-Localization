"""Audit frozen native domain labels by exact affine subgroup conjugation."""
import argparse
import json
from pathlib import Path
from verify_iso_probes import ROOT, det3, mat3, mul3, homogeneous, require, sha, space_fields, verify_run
from verify_nongamma_subduction import inverse3


def conjugate_key(representative, subgroup, fields, lattice):
    offset = 36*(lattice-1)
    left = mat3(fields['lattice_ml'][offset:offset+9])
    right = mat3(fields['lattice_ml'][offset+9:offset+18])
    scale = fields['lattice_ml_denom'][2*(lattice-1)]

    rotations = fields['ipoint_op']

    def rotation(operation):
        require(len(operation) == 5, 'Invalid affine operation record')
        q = operation[4]
        require(type(q) is int and 1 <= q <= len(rotations) // 9, 'Invalid point-operation number')
        raw = mul3(mul3(left, mat3(rotations[9*(q-1):9*q])), right)
        require(all(x % scale == 0 for row in raw for x in row), 'Nonintegral rotation in unit-lattice audit')
        return [[x // scale for x in row] for row in raw]

    r = rotation(representative)
    inverse = inverse3(r)
    origin = homogeneous(representative[:4])
    result = []
    for operation in subgroup:
        s = mul3(mul3(r, rotation(operation)), inverse)
        t = homogeneous(operation[:4])
        translated = tuple((origin[i] + sum(r[i][j]*t[j] - s[i][j]*origin[j] for j in range(3))) % 1
                           for i in range(3))
        result.append((tuple(x for row in s for x in row), translated))
    return frozenset(result)


def verify(data):
    require([(r['parent'], r['child']) for r in data['domain_records']] == [(2, 1), (221, 99), (4, 1)],
            'Missing, duplicate or wrong declared domain cases')
    require(len(data['same_subgroup_records']) == 5 and
            len({json.dumps(r['inputs'], sort_keys=True) for r in data['same_subgroup_records']}) == 5,
            'Missing or duplicate declared subgroup equality cases')
    fields = space_fields()
    results = []
    unit = [1, 0, 0, 0, 1, 0, 0, 0, 1]
    for record in data['domain_records']:
        require(record['lattice'] == unit,
                'This exact diagnostic covers primitive unit sublattices')
        lattice = fields['ispace_lattice'][record['parent']-1]
        parent_order = fields['ipoint_group_order'][fields['ispace_point_group'][record['parent']-1]-1]
        child_order = fields['ipoint_group_order'][fields['ispace_point_group'][record['child']-1]-1]
        require(len(record['representatives']) == parent_order//child_order and
                len({tuple(op) for op in record['representatives']}) == len(record['representatives']) and
                len(record['subgroup_operations']) == child_order, 'Incomplete or duplicate domain representatives')
        classes = []
        unique = []
        for operation in record['representatives']:
            key = conjugate_key(operation, record['subgroup_operations'], fields, lattice)
            if key not in unique:
                unique.append(key)
            classes.append(unique.index(key)+1)
        require(record['classification'] == classes, 'Native labels differ from exact conjugate subgroups')
        for improper in record['improper_domain_outputs']:
            require(improper['operation'] in record['representatives'], 'Unobserved domain operation')
            require(improper['subgroup_number'] == record['child'] == 1 and det3(improper['basis']) == 1,
                    'Unexpected achiral P1 reidentification')
        results.append(dict(parent=record['parent'], child=record['child'], domain_count=len(classes),
                            conjugate_subgroup_classes=len(unique), labels=classes,
                            improper_reidentifications=len(record['improper_domain_outputs'])))
    same = []
    for record in data['same_subgroup_records']:
        inp = record['inputs']
        determinant = det3(inp['basis'])
        # For these P1 / P-1 cases the common translation lattice is Z^3.
        # An inversion center shifts its translational part by 2*origin.
        equivalent = abs(determinant) == 1
        if inp['child'] == 2:
            equivalent = equivalent and all((2*x).denominator == 1 for x in homogeneous(inp['origin']))
        else:
            require(inp['child'] == 1, 'Unreviewed origin comparison')
        require(record['result'] == int(equivalent), 'Native subgroup equality disagrees with exact origin congruence')
        same.append(dict(inputs=inp, equivalent=equivalent))
    return dict(domain_cases=results, equality_cases=same)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report', type=Path, required=True)
    args = parser.parse_args()
    report = args.report.resolve()
    require(report.is_relative_to(ROOT) and not report.is_relative_to(ROOT/'vendor'), 'Output outside research scope')
    observed, provenance = verify_run('domain-classes-v1')
    result = verify(observed)
    with report.open('x', encoding='utf8') as stream:
        json.dump(dict(status='passed', scope='Three unit-lattice domain cases and five exact origin/basis comparisons',
                       verifier_sha256=sha(Path(__file__)), provenance=provenance, result=result), stream, indent=2)
    print(json.dumps(dict(status='passed', domain_cases=len(result['domain_cases']), equality_cases=len(result['equality_cases']))))


if __name__ == '__main__':
    main()
