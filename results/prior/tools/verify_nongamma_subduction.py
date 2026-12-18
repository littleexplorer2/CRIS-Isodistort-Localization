"""Audit frozen non-Gamma subduction observations, never calculate new IR data."""
import argparse
from dataclasses import dataclass
from fractions import Fraction
import json
import math
from pathlib import Path

from verify_iso_probes import (ROOT, CASE, det3, distribution_fields, load,
                               mat3, mul3, homogeneous, require, sha,
                               select_records, space_fields, verify_run)


def multiply(a, b):
    return [[math.fsum(a[i][k]*b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]


def identity(n):
    return [[float(i == j) for j in range(n)] for i in range(n)]


def residual(a, b):
    require(len(a) == len(b) and all(len(x) == len(y) for x, y in zip(a, b)), 'Matrix shape mismatch')
    require(all(math.isfinite(x) for m in (a, b) for r in m for x in r), 'Nonfinite matrix')
    return max((abs(x-y) for ar, br in zip(a, b) for x, y in zip(ar, br)), default=0.)


def mean(matrices):
    n = len(matrices[0])
    return [[math.fsum(m[i][j] for m in matrices)/len(matrices) for j in range(n)] for i in range(n)]


def inverse3(a):
    # Cofactor inverse solely checks frozen integer-lattice congruences.
    determinant = det3([a[r][c] for c in range(3) for r in range(3)])
    require(determinant != 0, 'Singular lattice in evidence')
    return [[Fraction((
        a[(c+1) % 3][(r+1) % 3]*a[(c+2) % 3][(r+2) % 3]
        - a[(c+1) % 3][(r+2) % 3]*a[(c+2) % 3][(r+1) % 3]), determinant)
        for c in range(3)] for r in range(3)]


@dataclass(frozen=True)
class AffineRelations:
    actions: tuple       # B^-1 R_i B, in column convention
    products: tuple      # (i, j, k, n) with g_i g_j = (I|Bn) g_k
    identity_lift: tuple # (i, n) with g_i = (I|Bn)
    determinant: int

    def summary(self):
        return dict(point_representatives=len(self.actions), affine_products=len(self.products),
                    lattice_determinant=self.determinant)


def affine_relations(case, fields):
    """Certify spatial closure once, keeping the lattice offsets of every lift."""
    sg = case['inputs']['source_irrep']['space_group']
    lattice = fields['ispace_lattice'][sg-1]
    offset = 36*(lattice-1)
    left = mat3(fields['lattice_ml'][offset:offset+9])
    right = mat3(fields['lattice_ml'][offset+9:offset+18])
    scale = fields['lattice_ml_denom'][2*(lattice-1)]
    basis = mat3(case['subgroup_lattice'])
    inv = inverse3(basis)
    require(mul3(inv, basis) == identity(3), 'Lattice inverse failed')
    operations = case['subgroup_operations']
    require(operations, 'Missing subgroup operations')
    actions = []
    rotations = []
    translations = []
    for operation in operations:
        q = operation[4]
        require(1 <= q <= 72, 'Invalid point operation')
        raw = mul3(mul3(left, mat3(fields['ipoint_op'][9*(q-1):9*q])), right)
        rot = [[Fraction(x, scale) for x in row] for row in raw]
        rotations.append(rot)
        translations.append(homogeneous(operation[:4]))
        action = mul3(mul3(inv, rot), basis)
        require(all(x.denominator == 1 for row in action for x in row)
                and abs(det3([x for row in action for x in row])) == 1,
                'Operation does not normalize subgroup lattice')
        actions.append(tuple(tuple(map(int, col)) for col in zip(*action)))
    keys = [tuple(x for row in r for x in row) for r in rotations]
    require(len(keys) == len(set(keys)), 'Duplicate rotation representative')
    def coefficients(delta):
        shift = tuple(sum(row[c]*delta[c] for c in range(3)) for row in inv)
        require(all(x.denominator == 1 for x in shift),
                'Subgroup affine product not closed modulo its lattice')
        return tuple(map(int, shift))

    require(identity(3) in rotations, 'Missing identity point operation')
    e = rotations.index(identity(3))
    lift = (e, coefficients(translations[e]))
    products = []
    for i, a in enumerate(rotations):
        for j, b in enumerate(rotations):
            key = tuple(x for row in mul3(a, b) for x in row)
            require(key in keys, 'Subgroup point product missing')
            k = keys.index(key)
            delta = [translations[i][r] + sum(a[r][c]*translations[j][c] for c in range(3))
                     - translations[k][r] for r in range(3)]
            products.append((i, j, k, coefficients(delta)))
    return AffineRelations(tuple(actions), tuple(products), lift, det3(case['subgroup_lattice']))


def affine_residual(relations, spatial, tables):
    """Check a representation of the lifted group, not just its point quotient."""
    period = len(tables[0])
    cache = {(0, 0, 0): tables[0][0]}

    def translation(n):
        key = tuple(x % period for x in n)
        if key not in cache:
            value = cache[(0, 0, 0)]
            for table, exponent in zip(tables, key):
                if exponent:
                    value = multiply(value, table[exponent])
            cache[key] = value
        return cache[key]

    e, lift = relations.identity_lift
    worst = residual(spatial[e], translation(lift))
    for matrix, columns in zip(spatial, relations.actions, strict=True):
        for axis, shift in enumerate(columns):
            worst = max(worst, residual(multiply(matrix, tables[axis][1]),
                                        multiply(translation(shift), matrix)))
    for i, j, k, n in relations.products:
        rhs = multiply(translation(n), spatial[k]) if any(n) else spatial[k]
        worst = max(worst, residual(multiply(spatial[i], spatial[j]), rhs))
    return worst


def old_map_contract(fields):
    little = distribution_fields('data_little.txt', (
        'little_irr_old_map', 'little_irr_space_group', 'little_irr_k', 'little_k_dim'))
    old_map = little['little_irr_old_map']
    require(len(old_map) == 4777, 'Old IR map capacity changed')
    for pointer in old_map:
        sg = little['little_irr_space_group'][pointer-1]
        lattice = fields['ispace_lattice'][sg-1]
        k = little['little_irr_k'][pointer-1]
        require(little['little_k_dim'][k-1 + 27*(lattice-1)] == 0, 'Variable k in old IR map')
    return old_map


def identity_point_number(space_group, fields):
    """Resolve the pure-translation point label from the pinned space-group table."""
    raw = fields['ispace_elements']
    require(len(raw) % 5 == 0, 'Incomplete formal space operations')
    records = [raw[i:i+5] for i in range(0, len(raw), 5)]
    _, selected = select_records(
        fields['ispace_point_group'], fields['ipoint_group_order'],
        fields['ispace_elements_pointer'], records, space_group,
    )
    points = {record[4] for record in selected}
    rotations = fields['ipoint_op']
    require(all(1 <= point <= len(rotations) // 9 for point in points), 'Invalid formal point-operation number')
    unit = [[int(i == j) for j in range(3)] for i in range(3)]
    identities = [point for point in points if mat3(rotations[9*(point-1):9*point]) == unit]
    require(len(identities) == 1, 'Expected one formal identity point-operation number')
    return identities[0]


def check_projection(row, case, *, identity_point=None, relations=None):
    """Projection-only for isolated tests. The evidence verifier also supplies relations."""
    if identity_point is None:
        space_group = case['inputs']['source_irrep']['space_group']
        identity_point = identity_point_number(space_group, space_fields())
    n = row['dimension']
    period = case['proposed_translation_period']
    require(period == 12, 'Unreviewed translation averaging period')
    spatial = row['operation_matrices']
    require(len(spatial) == len(case['subgroup_operations']) and spatial, 'Missing subgroup matrix')
    translations = row['lattice_translation_matrices']
    require(len(translations) == 3, 'Missing lattice translation')
    matrices = spatial + [entry['matrix'] for column in translations for entry in column]
    require(all(len(m) == n and all(len(r) == n for r in m) for m in matrices), 'Bad representation shape')
    require(all(math.isfinite(x) for m in matrices for r in m for x in r), 'Nonfinite matrix')
    norm = max(math.fsum(abs(x) for x in r) for m in matrices for r in m)
    # A conservative a-priori rounding allowance for <=12 repeated products,
    # three generator averages and a <=48-term spatial average at this scale.
    # It is fixed independently of observed residuals and is not a global bound
    # on libm or the target's threshold-dependent algorithms.
    tolerance = 256*math.ulp(1.)*period*len(spatial)*n*n*max(1., norm*norm)
    unit = identity(n)
    total = unit
    tables = []
    generators = []
    errors = []
    for axis, column in enumerate(translations):
        require([e['power'] for e in column] == [1, 2, period], 'Missing power observation')
        for entry in column:
            operation = entry['operation']
            shift = [entry['power'] * x for x in case['subgroup_lattice'][3*axis:3*axis+3]]
            require(operation == [*shift, 1, identity_point]
                    and all(type(value) is int for value in operation), 'Wrong translation input')
        generator = column[0]['matrix']
        generators.append(generator)
        powers = [unit]
        for power in range(1, period+1):
            powers.append(multiply(powers[-1], generator))
        errors.extend((residual(powers[2], column[1]['matrix']),
                       residual(powers[period], column[2]['matrix']),
                       residual(column[2]['matrix'], unit)))
        tables.append(powers[:-1])
        total = multiply(total, mean(tables[-1]))
    for a in generators:
        for b in generators:
            errors.append(residual(multiply(a, b), multiply(b, a)))
    # Only reduce integer lattice offsets modulo the tested common period
    # after validating the translation observations and commutators.
    require(max(errors) <= tolerance, 'Invalid translation representation')
    if relations is not None:
        error = affine_residual(relations, spatial, tables)
        require(error <= tolerance, 'Affine representation failed at '+str(row['pointer']))
        errors.append(error)
    for operation in spatial:
        errors.append(residual(multiply(total, operation), multiply(operation, total)))
    projector = multiply(mean(spatial), total)
    errors.append(residual(multiply(projector, projector), projector))
    for generator in generators+spatial:
        errors.append(residual(multiply(generator, projector), projector))
    dimension = row['fixed_space_dimension']
    basis = row['fixed_space_basis_columns']
    require(0 <= dimension <= n and len(basis) == dimension, 'Invalid fixed-space output')
    # Linear independence of observed columns by ordinary Gram-Schmidt, used
    # only as a diagnostic on frozen native output (never to produce a mode).
    orthogonal = []
    for vector in basis:
        require(len(vector) == n and all(math.isfinite(x) for x in vector), 'Invalid basis vector')
        residual_vector = list(vector)
        for previous in orthogonal:
            factor = math.fsum(a*b for a, b in zip(previous, residual_vector))
            residual_vector = [a-factor*b for a, b in zip(residual_vector, previous)]
        length = math.sqrt(math.fsum(x*x for x in residual_vector))
        require(length > tolerance, 'Dependent fixed-space basis')
        orthogonal.append([x/length for x in residual_vector])
        column = [[x] for x in vector]
        for generator in generators+spatial:
            errors.append(residual(multiply(generator, column), column))
    trace = math.fsum(projector[i][i] for i in range(n))
    errors.append(abs(trace-dimension))
    worst = max(errors)
    require(worst <= tolerance, 'Translation/projector invariant failed at '+str(row['pointer']))
    return dict(pointer=row['pointer'], old_index=row['old_index'], fixed_dimension=dimension,
                projector_trace=trace, max_residual=worst, tolerance=tolerance)


def verify(data, metadata, require_equal=True):
    declared = metadata.get('probe_cases')
    if declared is None:
        declared = [dict(pointer=p, vector=v) for p, v in [
            (2, [1.]), (12, [1.]), (13, [1.]), (308, [1., 0.]),
            (2796, [1., 0.]), (6864, [1., 0.]),
            (9812, [1., 0., 0.]), (9823, [1., 0., 0., 0., 0., 0.])]]
    expected_cases = [(c['pointer'], c['vector'], c.get('basis_variant', 'unchanged')) for c in declared]
    actual_cases = [(c['inputs']['source_irrep']['pointer'], c['inputs']['orderparam'],
                     c['inputs'].get('basis_variant', 'unchanged')) for c in data['records']]
    require(expected_cases and actual_cases == expected_cases, 'Missing, duplicate or wrong declared subduction cases')
    fields = space_fields()
    old_map = old_map_contract(fields)
    by_pointer = {r['pointer']: r for r in metadata['records']}
    results = []
    for case in data['records']:
        source = case['inputs']['source_irrep']
        require(source == by_pointer[source['pointer']], 'Source IR identity mismatch')
        sg = source['space_group']
        expected = {pointer: old for old, pointer in enumerate(old_map, 1) if by_pointer[pointer]['space_group'] == sg}
        identity_point = identity_point_number(sg, fields)
        rows = case['comparisons']
        require(len(rows) == len(expected) and {r['pointer'] for r in rows} == set(expected), 'Incomplete old IR comparisons')
        output = case['subduction_output']
        require(len(output) == len({r['full_pointer'] for r in output}), 'Duplicate subduction output')
        for entry in output:
            require(expected.get(entry['full_pointer']) == entry['old_index'] and entry['multiplicity'] > 0,
                    'Invalid old/full subduction mapping')
        relations = affine_relations(case, fields)
        checked = []
        for row in rows:
            require(row['old_index'] == expected[row['pointer']] and
                    all(row[k] == v for k, v in by_pointer[row['pointer']].items()), 'Comparison identity changed')
            checked.append(check_projection(row, case, identity_point=identity_point, relations=relations))
        nonzero = {r['pointer']: r['fixed_dimension'] for r in checked if r['fixed_dimension']}
        returned = {r['full_pointer']: r['multiplicity'] for r in output}
        if require_equal:
            require(nonzero == returned, 'Native subduction differs from fixed space')
        equivalent = None
        if 'generated_subgroup_lattice' in case:
            change = mul3(inverse3(mat3(case['generated_subgroup_lattice'])), mat3(case['subgroup_lattice']))
            determinant = det3([change[r][c] for c in range(3) for r in range(3)])
            equivalent = all(x.denominator == 1 for r in change for x in r) and abs(determinant) == 1
            require(equivalent, 'Diagnostic basis does not generate the same lattice')
        results.append(dict(inputs=case['inputs'], subgroup=relations.summary(), comparisons=checked,
                            nonzero_subductions=len(nonzero), returned_subductions=len(returned),
                            returned_equals_fixed_space=nonzero == returned,
                            same_lattice_as_generated=equivalent,
                            missing_or_different={str(p): dict(fixed_dimension=d, returned=returned.get(p))
                                                  for p, d in nonzero.items() if returned.get(p) != d}))
    return dict(old_ir_fixed_k_records=len(old_map), cases=results, comparisons=sum(len(r['comparisons']) for r in results))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report', required=True, type=Path)
    parser.add_argument('--handedness', action='store_true', help='Audit the explicitly contradictory basis-direction experiment')
    args = parser.parse_args()
    report = args.report.resolve()
    require(report.is_relative_to(ROOT) and not report.is_relative_to(ROOT/'vendor'), 'Output outside research scope')
    name = 'subduction-handedness-v1' if args.handedness else 'subduction-nongamma-v1'
    observations, provenance = verify_run(name)
    result = verify(observations, load(CASE/name/'probe-input.json'), require_equal=not args.handedness)
    status = 'observed_subduction_mismatch' if any(not c['returned_equals_fixed_space'] for c in result['cases']) else 'passed'
    with report.open('x', encoding='utf8') as stream:
        json.dump(dict(status=status, semantic_status='finite_nongamma_contracts_only',
                       verifier_sha256=sha(Path(__file__)), provenance=provenance, result=result), stream, indent=2)
    print(json.dumps(dict(status=status, cases=len(result['cases']), comparisons=result['comparisons'])))


if __name__ == '__main__':
    main()
