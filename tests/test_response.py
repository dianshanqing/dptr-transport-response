"""Scientific and failure-path regression checks for response postprocessing."""
import copy
import tempfile
import unittest
from unittest.mock import patch
from pathlib import Path

from dptr import response, precision, center, figures
from dptr.paths import PACKAGE_ROOT


class ResponseTests(unittest.TestCase):
    def test_invalid_profiles_and_precision_failure(self):
        for length, sites in [(0, []), (4, [4]), (4, [-1]), (4, [1, 1])]:
            with self.assertRaises(ValueError):
                response.certify_log_response(length, sites)
        with self.assertRaises(ArithmeticError):
            response.certify_log_response(4, [1], start_dps=15, max_dps=15,
                                          target_width='1e-100')

    def test_original_dense_equations(self):
        self.assertEqual(response.run_checks()['exact_fraction_profiles'], 30)

    def test_grid_definition(self):
        points = precision.scan_points()
        self.assertEqual(len(points), 4818)
        self.assertEqual(len(set(points)), 4818)

    def test_precision_check_rejects_nested_parameters_and_metadata(self):
        original_loads = precision.json.loads
        for field in ('length', 'dps', 'metadata_dps'):
            with self.subTest(field=field):
                def altered_loads(text, *args, **kwargs):
                    data = original_loads(text, *args, **kwargs)
                    if isinstance(data, dict) and 'certificate' in data and field != 'metadata_dps':
                        data['certificate']['parameters'][field] = 1
                    elif isinstance(data, dict) and 'rows' in data and field == 'metadata_dps':
                        data['interval_dps'] = 1
                    return data
                with patch.object(precision.json, 'loads', side_effect=altered_loads):
                    with self.assertRaises(ValueError):
                        precision.check(response.data_path('precision_windows'))

    def test_native_precision_records_require_endpoints(self):
        with self.assertRaises(ValueError):
            precision._check_native({'lower': '0', 'upper': '1'})
        record = {'lower': '0', 'upper': '1',
                  'native_lower': {'sign': 0, 'mantissa': '0', 'exponent': 0, 'bit_count': 0},
                  'native_upper': {'sign': 0, 'mantissa': '1', 'exponent': 1, 'bit_count': 1}}
        with self.assertRaises(ValueError):
            precision._check_native(record)

    def test_changed_fixed_inputs_rejected(self):
        temporary_root = PACKAGE_ROOT / 'outputs'
        temporary_root.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=temporary_root) as folder:
            path = Path(folder)
            for module in (response, precision):
                inputs = module.default_input()
                if module is response:
                    inputs['base_seed'] += 1
                else:
                    inputs['points'][0]['L'] += 1
                import json
                (path / 'input.json').write_text(json.dumps(inputs), encoding='utf-8')
                with self.assertRaises(ValueError):
                    module.check(path)

    def test_center_arithmetic_boundaries(self):
        self.assertIn('PASS', center.self_test())

    def test_missing_data_and_existing_output(self):
        temporary_root = PACKAGE_ROOT / 'outputs'
        temporary_root.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=temporary_root) as folder:
            path = Path(folder)
            for module in (response, precision, center, figures):
                with self.assertRaises(FileNotFoundError):
                    module.check(path)
            (path / 'keep').write_text('unchanged')
            for module in (response, precision, center):
                with self.assertRaises((FileExistsError, ValueError)):
                    module.reproduce(path)
            with self.assertRaises((FileExistsError, ValueError)):
                figures.export(path)
            self.assertEqual((path / 'keep').read_text(), 'unchanged')

    def test_saved_response_coverage_and_corruption(self):
        data = response.read_json(response.data_path('response_arrangements') / 'arrangements.json')
        self.assertEqual(response.validate_data(data)['samples'], 242)
        bad = copy.deepcopy(data)
        bad['configs'][0]['weights'][1]['samples'][0]['defect_sites'] = [-1]
        with self.assertRaises((ValueError, ArithmeticError)):
            response.validate_data(bad)

    def test_response_native_evidence_is_mandatory(self):
        data = response.read_json(response.data_path('response_arrangements') / 'arrangements.json')
        def missing(record):
            del record['binary_endpoints']
        def noncanonical(record):
            raw = record['binary_endpoints'][0]
            raw[1], raw[2], raw[3] = str(2 * int(raw[1])), raw[2] - 1, raw[3] + 1
        corruptions = {
            'missing endpoints': missing,
            'invalid solver precision': lambda r: r.update(working_dps=1),
            'understated width': lambda r: r.update(width_upper='0'),
            'width exceeds solver target': lambda r: r.update(width_upper='1e-20'),
            'nonfinite width': lambda r: r.update(width_upper='Infinity'),
            'noncanonical equivalent dyadic': noncanonical,
        }
        for label, change in corruptions.items():
            with self.subTest(label=label):
                bad = copy.deepcopy(data)
                change(bad['configs'][0]['weights'][1]['samples'][0]['lnp'])
                with self.assertRaises((ValueError, ArithmeticError)):
                    response.validate_data(bad)
        bad = copy.deepcopy(data)
        bad['configs'][0]['weights'][1]['samples'][0]['lnp']['binary_endpoints'][0][1] = '1'
        with self.assertRaises((ValueError, ArithmeticError)):
            response.validate_data(bad)


if __name__ == '__main__':
    unittest.main()
