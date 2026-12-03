"""Synthetic checks for exact affine conjugation on the unit translation lattice."""

from fractions import Fraction
from pathlib import Path
import sys
import unittest


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
from verify_domain_classes import conjugate_key


class ExactConjugationChecks(unittest.TestCase):
    def setUp(self):
        unit = [1, 0, 0, 0, 1, 0, 0, 0, 1]
        self.inversion = [-value for value in unit]
        self.fields = {
            'lattice_ml': unit + unit,
            'lattice_ml_denom': [1, 1],
            'ipoint_op': unit + self.inversion,
        }
        self.representative = [1, 0, 0, 4, 1]
        self.inversion_at_origin = [0, 0, 0, 1, 2]

    def test_quarter_cell_shift_moves_inversion_center_by_half_translation(self):
        conjugated = conjugate_key(self.representative, [self.inversion_at_origin], self.fields, lattice=1)
        self.assertEqual(conjugated, frozenset({(tuple(self.inversion), (Fraction(1, 2), 0, 0))}))

    def test_invalid_point_number_cannot_index_the_rotation_table(self):
        for number in (-1, 0, 3, True):
            with self.subTest(number=number), self.assertRaisesRegex(ValueError, 'Invalid point-operation number'):
                conjugate_key(self.representative, [[0, 0, 0, 1, number]], self.fields, lattice=1)
        with self.assertRaisesRegex(ValueError, 'Invalid affine operation record'):
            conjugate_key(self.representative[:-1], [self.inversion_at_origin], self.fields, lattice=1)


if __name__ == '__main__':
    unittest.main()
