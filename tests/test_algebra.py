from fractions import Fraction as F
import unittest

class AlgebraTests(unittest.TestCase):
    def test_self_loop_includes_final_detection_step(self):
        from dptr.algebra import conditional_time
        result=conditional_time([[F(1,2)]],[F(1,4)],[F(1,5)])
        self.assertEqual(result['m'],[F(2)])
        self.assertEqual(result['B_inverse_u'],[F(5)])

    def test_zero_response_rejected(self):
        from dptr.algebra import conditional_time
        with self.assertRaises(ValueError):
            conditional_time([[F(0)]],[F(0)],[F(1)])

    def test_exact_suite_covers_fixed_cases(self):
        from dptr.algebra import run_checks
        result=run_checks()
        self.assertEqual(result['checks']['simple_cases'],4)
        self.assertEqual(result['checks']['fixed_cases'],12)
        self.assertEqual(result['checks']['conditional_time_identities'],16)

    def test_modified_packaged_inputs_rejected_before_calculation(self):
        import tempfile
        from pathlib import Path
        from unittest.mock import patch
        from dptr.algebra import reproduce
        with tempfile.TemporaryDirectory(prefix='dptr algebra input ') as tmp:
            with patch('dptr.paths.read_json',return_value={'changed':True}):
                with self.assertRaises(ValueError):
                    reproduce(Path(tmp))
            self.assertEqual(list(Path(tmp).iterdir()),[])

if __name__=='__main__': unittest.main()
