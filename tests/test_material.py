"""Scientific and failure-boundary checks for the material certificates."""
import importlib
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import mpmath as mp


class MaterialTests(unittest.TestCase):
    def setUp(self):
        try:
            spec = importlib.util.find_spec('dptr.material')
        except ModuleNotFoundError:
            spec = None
        self.assertIsNotNone(spec,
                             'The reusable material kernel must exist')
        self.material = importlib.import_module('dptr.material')

    def test_matrix_inverse_and_singular_boundary(self):
        a = mp.matrix([[2, 1], [1, 1]])
        self.assertEqual(self.material.inverse2(mp, a), mp.matrix([[1, -1], [-1, 2]]))
        with self.assertRaises((ValueError, ZeroDivisionError)):
            self.material.inverse2(mp, mp.matrix([[1, 1], [1, 1]]))

    def test_finite_input_failures_and_known_certified_layout(self):
        with self.assertRaises(TypeError):
            self.material.finite_layout_certificate(True, 20, 4, '.05')
        with self.assertRaises(ValueError):
            self.material.finite_layout_certificate(192, 20, 4, 'NaN')
        invalid = self.material.finite_layout_certificate(192, 20, 5, '.05')
        self.assertFalse(invalid['certified'])
        self.assertFalse(invalid['status']['layout_budget'])
        good = self.material.finite_layout_certificate(192, 20, 4, '.05')
        self.assertTrue(good['certified'])
        self.assertEqual(good['layout']['M'], 8)

    def test_core_retains_native_bounds_and_global_precision(self):
        previous = mp.iv.dps
        raw = self.material.interval_certificate_data()
        self.assertEqual(mp.iv.dps, previous)
        self.assertEqual(len(raw['metrics']), 20)
        self.assertGreater(raw['metrics']['r'].a, mp.iv.mpf('.31').b)
        self.assertLess(raw['metrics']['r'].b, mp.iv.mpf('.62').a)
        self.assertEqual(len(self.material.interval_certificate()), 20)

    def test_reproduction_readonly_check_corruption_and_overwrite(self):
        self.assertIsNotNone(importlib.util.find_spec('dptr.material_box'))
        box = importlib.import_module('dptr.material_box')
        root = Path(__file__).resolve().parents[1] / 'outputs'
        root.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='material-test-', dir=root) as temp:
            out = Path(temp)
            report = box.reproduce(out)
            self.assertEqual((report['metrics'], report['checks'], report['threshold_cells']), (20,153,18))
            before = {p.name: p.read_bytes() for p in out.iterdir() if p.is_file()}
            self.assertEqual(box.check(out)['status'], 'PASS')
            self.assertEqual(before, {p.name: p.read_bytes() for p in out.iterdir() if p.is_file()})
            with self.assertRaises((ValueError, RuntimeError)):
                box.reproduce(out)
            payload = json.loads((out/'core_certificate.json').read_text(encoding='utf-8'))
            payload['checks'][0]['threshold'] = '100'
            (out/'core_certificate.json').write_text(json.dumps(payload), encoding='utf-8')
            with self.assertRaises((ValueError, RuntimeError)):
                box.check(out)

    def test_missing_saved_results_rejected(self):
        box = importlib.import_module('dptr.material_box')
        with self.assertRaises((OSError, ValueError, RuntimeError)):
            box.check(Path(__file__).resolve().parent/'missing-material-results')

    def test_native_endpoint_rejects_noncanonical_bit_count(self):
        box = importlib.import_module('dptr.material_box')
        with self.assertRaises((ValueError, RuntimeError)):
            box.fraction((0, 3, -2, 999))

    def test_validity_guard_is_strict_at_equality(self):
        from mpmath.ctx_iv import MPIntervalContext
        iv = MPIntervalContext()
        with self.assertRaises(ValueError):
            self.material.assert_interval(iv.mpf([1,2]), lower='1', ctx=iv)
        with self.assertRaises(ValueError):
            self.material.assert_interval(iv.mpf([1,2]), upper='2', ctx=iv)


if __name__ == '__main__':
    unittest.main()
