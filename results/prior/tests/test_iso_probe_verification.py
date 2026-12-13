"""Reject misleading frozen native-probe evidence without executing binaries."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from verify_iso_probes import identity_digest, verify_identity, verify_product_rows


class ProbeEvidenceTests(unittest.TestCase):
    def identity(self):
        metadata={'records':[{'pointer':1,'space_group':1,'dimension':2,'label':'test'}]}
        row=dict(**metadata['records'][0],operation=[0,0,0,1,1],error_matrix=0,error_trace=0,trace=2.,matrix_48x48_sha256=identity_digest(2))
        return metadata,{'records':[row]}

    def test_identity_rejects_hash_tampering_despite_pass_flag(self):
        meta,data=self.identity();verify_identity(meta,data)
        data['records'][0].update(matrix_48x48_sha256='0'*64,passed=True,identity_max_residual=0)
        with self.assertRaises(ValueError):verify_identity(meta,data)

    def test_identity_rejects_duplicate_or_wrong_record(self):
        meta,data=self.identity();data['records']*=2
        with self.assertRaises(ValueError):verify_identity(meta,data)
        meta,data=self.identity();data['records'][0]['space_group']=2
        with self.assertRaises(ValueError):verify_identity(meta,data)

    def product(self):
        item={'pointer':1,'space_group':1,'dimension':2,'label':'noncommuting-test'}
        a=[[1.,2.],[0.,1.]];b=[[2.,0.],[0.,0.5]];c=[[2.,1.],[0.,0.5]]
        row=dict(**item,matrices=[a,b,c],traces=[2.,2.5,2.5],native_errors=[0]*6)
        return {'records':[item]},{'records':[row]}

    def test_product_rejects_reversed_order(self):
        meta,data=self.product();verify_product_rows(meta,data)
        data['records'][0]['matrices'][2]=[[2.,4.],[0.,0.5]]
        with self.assertRaises(ValueError):verify_product_rows(meta,data)

    def test_product_rejects_nonfinite_even_if_passed(self):
        meta,data=self.product();data['records'][0]['matrices'][2][0][1]=math.nan
        data['records'][0]['passed']=True
        with self.assertRaises(ValueError):verify_product_rows(meta,data)

    def test_product_rejects_native_error(self):
        meta,data=self.product();data['records'][0]['native_errors'][0]=1
        with self.assertRaises(ValueError):verify_product_rows(meta,data)


if __name__ == '__main__':
    unittest.main()
