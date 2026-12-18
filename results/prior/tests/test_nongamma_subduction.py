"""Synthetic checks for the declared non-Gamma fixed-space contract."""

import math
from pathlib import Path
import sys
import unittest


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
from verify_nongamma_subduction import affine_relations, check_projection, identity_point_number


class FixedSpaceChecks(unittest.TestCase):
    def setUp(self):
        identity = [[1.0, 0.0], [0.0, 1.0]]
        reflection = [[1.0, 0.0], [0.0, -1.0]]
        powers = [1, 2, 12]
        lattice_axes = ([1, 0, 0], [0, 1, 0], [0, 0, 1])
        self.case = {
            'proposed_translation_period': 12,
            'subgroup_lattice': [value for axis in lattice_axes for value in axis],
            'subgroup_operations': [[0, 0, 0, 1, 7]],
        }
        self.row = {
            'dimension': 2,
            'pointer': 1,
            'old_index': 1,
            'operation_matrices': [identity],
            'lattice_translation_matrices': [
                [
                    {
                        'power': power,
                        'operation': [power * entry for entry in axis] + [1, 7],
                        'matrix': reflection if axis_index == 0 and power == 1 else identity,
                    }
                    for power in powers
                ]
                for axis_index, axis in enumerate(lattice_axes)
            ],
            'fixed_space_dimension': 1,
            'fixed_space_basis_columns': [[1.0, 0.0]],
        }

    def verify(self):
        return check_projection(self.row, self.case, identity_point=7)

    def test_translation_average_keeps_exactly_the_first_axis(self):
        report = self.verify()
        self.assertEqual(report['fixed_dimension'], 1)
        self.assertEqual(report['projector_trace'], 1.0)
        self.assertEqual(report['max_residual'], 0.0)

    def test_same_rank_but_nonfixed_basis_is_rejected(self):
        self.row['fixed_space_basis_columns'] = [[0.0, 1.0]]
        with self.assertRaisesRegex(ValueError, 'Translation/projector invariant failed'):
            self.verify()

    def test_missing_fixed_space_is_rejected(self):
        self.row['fixed_space_dimension'] = 0
        self.row['fixed_space_basis_columns'] = []
        with self.assertRaisesRegex(ValueError, 'Translation/projector invariant failed'):
            self.verify()

    def test_nonfinite_power_observation_is_rejected(self):
        self.row['lattice_translation_matrices'][0][1]['matrix'] = [[math.nan, 0.0], [0.0, 1.0]]
        with self.assertRaisesRegex(ValueError, 'Nonfinite matrix'):
            self.verify()

    def test_wrong_translation_cannot_be_relabelled_as_a_power(self):
        self.row['lattice_translation_matrices'][0][1]['operation'] = [0, 2, 0, 1, 7]
        with self.assertRaisesRegex(ValueError, 'Wrong translation input'):
            self.verify()

    def test_correct_translation_with_a_nonidentity_point_label_is_rejected(self):
        self.row['lattice_translation_matrices'][0][1]['operation'][-1] = 1
        with self.assertRaisesRegex(ValueError, 'Wrong translation input'):
            self.verify()

    def test_translation_without_point_label_is_rejected(self):
        self.row['lattice_translation_matrices'][0][1]['operation'].pop()
        with self.assertRaisesRegex(ValueError, 'Wrong translation input'):
            self.verify()

    def test_identity_label_comes_from_formal_records(self):
        unit = [1, 0, 0, 0, 1, 0, 0, 0, 1]
        fields = {
            'ipoint_op': [-value for value in unit] + unit,
            'ipoint_group_order': [2],
            'ispace_point_group': [1],
            'ispace_elements_pointer': [1],
            'ispace_elements': [0, 0, 0, 1, 1, 0, 0, 0, 1, 2],
        }
        self.assertEqual(identity_point_number(1, fields), 2)


class AffineRepresentationChecks(unittest.TestCase):
    # Formal table entries in Fortran column order. R is a quarter-turn.
    unit = [1, 0, 0, 0, 1, 0, 0, 0, 1]
    r = [0, 1, 0, -1, 0, 0, 0, 0, 1]
    r2 = [-1, 0, 0, 0, -1, 0, 0, 0, 1]
    r3 = [0, -1, 0, 1, 0, 0, 0, 0, 1]
    fields = dict(ispace_lattice=[1], lattice_ml=unit * 2, lattice_ml_denom=[1],
                  ipoint_op=unit + r + r2 + r3)

    def sample(self, operations, matrices, signs=(1, 1, 1)):
        n = len(matrices[0])
        case = dict(inputs=dict(source_irrep=dict(space_group=1)), subgroup_lattice=self.unit,
                    subgroup_operations=operations, proposed_translation_period=12)
        translations = [[dict(power=p, operation=[p*int(i == j) for i in range(3)] + [1, 1],
                              matrix=[[s**p * int(i == k) for i in range(n)] for k in range(n)])
                         for p in (1, 2, 12)] for j, s in enumerate(signs)]
        row = dict(pointer=1, old_index=1, dimension=n, operation_matrices=matrices,
                   lattice_translation_matrices=translations, fixed_space_dimension=0,
                   fixed_space_basis_columns=[])
        return case, row

    def verify(self, case, row):
        return check_projection(row, case, identity_point=1, relations=affine_relations(case, self.fields))

    def test_wrong_cyclic_signs_can_have_a_perfect_zero_projector(self):
        case, row = self.sample([[0, 0, 0, 1, k] for k in range(1, 5)],
                                [[[x]] for x in [1, 1, -1, -1]])
        self.assertEqual(check_projection(row, case, identity_point=1)['max_residual'], 0.)
        with self.assertRaisesRegex(ValueError, 'Affine representation'):
            self.verify(case, row)
        row['operation_matrices'] = [[[x]] for x in [1, -1, 1, -1]]
        self.assertEqual(self.verify(case, row)['max_residual'], 0.)

    def test_screw_square_includes_one_lattice_translation(self):
        case, row = self.sample([[0, 0, 0, 1, 1], [0, 0, -1, 2, 3]],
                                [[[1, 0], [0, 1]], [[0, -1], [1, 0]]], (1, 1, -1))
        self.assertEqual(self.verify(case, row)['max_residual'], 0.)
        row['operation_matrices'][1] = [[-1, 0], [0, -1]]
        with self.assertRaisesRegex(ValueError, 'Affine representation'):
            self.verify(case, row)

    def test_translation_must_transform_with_the_rotation(self):
        case, row = self.sample([[0, 0, 0, 1, k] for k in range(1, 5)],
                                [[[1]]] * 4, (-1, 1, 1))
        with self.assertRaisesRegex(ValueError, 'Affine representation'):
            self.verify(case, row)

    def test_identity_lift_is_not_the_zero_map(self):
        case, row = self.sample([[1, 0, 0, 1, 1]], [[[0]]], (-1, 1, 1))
        with self.assertRaisesRegex(ValueError, 'Affine representation'):
            self.verify(case, row)
        row['operation_matrices'] = [[[-1]]]
        self.assertEqual(self.verify(case, row)['max_residual'], 0.)


if __name__ == '__main__':
    unittest.main()
