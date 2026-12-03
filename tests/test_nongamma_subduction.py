"""Synthetic checks for the declared non-Gamma fixed-space contract."""

import math
from pathlib import Path
import sys
import unittest


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
from verify_nongamma_subduction import check_projection, identity_point_number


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

if __name__ == '__main__':
    unittest.main()
