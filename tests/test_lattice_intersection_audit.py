"""Reject contained-but-incomplete lattice evidence without running targets."""
from pathlib import Path
import sys
import unittest
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'tools'))
from verify_lattice_intersection import verify_record, verify


class LatticeIntersectionAuditTests(unittest.TestCase):
    def example(self):
        unit = [1, 0, 0, 0, 1, 0, 0, 0, 1]
        return dict(inputs=dict(a=unit, da=2, b=unit, db=3), output_basis_column_major=[6*x for x in unit])

    def test_index_distinguishes_subset_from_complete_kernel(self):
        record = self.example()
        self.assertEqual(verify_record(record)['exact_index'], 216)
        record['output_basis_column_major'][0] *= 2
        with self.assertRaisesRegex(ValueError, 'strict sublattice'):
            verify_record(record)

    def test_generator_must_satisfy_both_congruences(self):
        record = self.example()
        record['output_basis_column_major'][0] = 3
        with self.assertRaisesRegex(ValueError, 'violates integrality'):
            verify_record(record)

    def test_negative_denominator_keeps_same_kernel(self):
        record = self.example()
        record['inputs']['da'] = -2
        self.assertEqual(verify_record(record)['exact_index'], 216)

    def test_empty_or_duplicate_batch_rejected(self):
        for rows in ([], [self.example()]*8):
            with self.assertRaisesRegex(ValueError, 'declared lattice-intersection cases'):
                verify({'records': rows})


if __name__ == '__main__':
    unittest.main()
