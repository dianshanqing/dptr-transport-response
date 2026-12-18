"""Behavior tests for exact residuals, missing records, and interval classification."""
import importlib
from fractions import Fraction as F
from pathlib import Path
import tempfile
import json
import shutil
import unittest
from unittest.mock import patch

class ShortGapTests(unittest.TestCase):
    def module(self, name):
        return importlib.import_module('dptr.' + name)

    def test_source_identity_uses_canonical_paths(self):
        pair = self.module('short_gap_pair')
        expected = pair.source_hashes(True)
        source = Path(pair.__file__).resolve()
        alias = source.parent / '..' / source.parent.name / source.name
        with patch.object(pair, '__file__', str(alias)):
            self.assertEqual(pair.source_hashes(True), expected)

    def test_exact_solver_checks_physical_equations_and_bad_profile(self):
        pair = self.module('short_gap_pair')
        h, dets, residuals = pair.exact_solution(1, [])
        self.assertEqual(h, [[F(0), F(0)], [F(3, 8), F(2499, 10000)], [F(1), F(1)]])
        self.assertEqual(residuals, [F(0), F(0)])
        with self.assertRaises(ValueError):
            pair.exact_solution(1, [1])

    def test_native_endpoint_corruption_is_rejected(self):
        pair = self.module('short_gap_pair')
        good={'lower':'1','upper':'2','midpoint':'1.5','width_upper':'1','binary_endpoints':[[0,'1',0,1],[0,'1',1,1]]}
        self.assertTrue(callable(getattr(pair, 'validate_interval', None)), 'native endpoint guard required')
        pair.validate_interval(good)
        bad={**good,'lower':'1.5'}
        with self.assertRaises(ValueError):
            pair.validate_interval(bad)

    def test_missing_pair_records_fail_closed(self):
        pair = self.module('short_gap_pair')
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises((FileNotFoundError, ValueError)):
                pair.check(Path(tmp))

    def test_missing_family_records_fail_closed(self):
        family = self.module('short_gap_family')
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises((FileNotFoundError, ValueError)):
                family.check(Path(tmp))

    def test_overlapping_extrema_keep_all_candidates(self):
        family = self.module('short_gap_family')
        rows = [{'input': {'layers_one_based': p}, 'response': {'lower': l, 'upper': u}}
                for p,l,u in [([2,3],'1','2'),([3,4],'1.5','3')]]
        result = family.response_extrema(rows)
        self.assertEqual(result['min_candidates'], [[2,3],[3,4]])
        self.assertEqual(result['max_candidates'], [[2,3],[3,4]])
        self.assertEqual(result['decision'], 'unresolved')

    def test_singleton_zero_error_and_empty_extrema_failure(self):
        family = self.module('short_gap_family')
        result = family.response_extrema([{'input': {'layers_one_based': [2,3]}, 'response': {'lower':'1','upper':'2'}}])
        self.assertEqual(result['eps'], (F(0), F(0)))
        self.assertEqual(result['decision'], 'sufficient')
        with self.assertRaises(ValueError):
            family.response_extrema([])

    def test_exact_interior_solution_corruption_fails_even_with_refreshed_file_hash(self):
        pair = self.module('short_gap_pair')
        source = Path(__file__).resolve().parents[1] / 'data' / 'short_gap_pair'
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp)
            for item in source.iterdir():
                if item.is_file(): shutil.copyfile(item, target / item.name)
            file = target / 'short_gap_pair.json'
            data = json.loads(file.read_text(encoding='utf-8'))
            value = data['profiles']['A']['full_solution_exact'][30][0]
            value['numerator'] = str(int(value['numerator']) + 1)
            file.write_text(json.dumps(data), encoding='utf-8')
            manifest = json.loads((target/'output_hashes.json').read_text(encoding='utf-8'))
            manifest['short_gap_pair.json'] = pair.sha(file)
            (target/'output_hashes.json').write_text(json.dumps(manifest), encoding='utf-8')
            with self.assertRaisesRegex(ValueError, 'physical residual'):
                pair.check(target)

    def test_family_chain_and_truncated_record_set_fail_closed(self):
        pair = self.module('short_gap_pair'); family = self.module('short_gap_family')
        source = Path(__file__).resolve().parents[1] / 'data' / 'short_gap_family'
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp)
            shutil.copyfile(source/'input.json', target/'input.json')
            with (source/'responses.jsonl').open(encoding='utf-8') as stream:
                original = stream.readline()
            (target/'responses.jsonl').write_text(original, encoding='utf-8')
            with self.assertRaisesRegex(ValueError, 'incomplete'):
                family.load_records(target)
            record = json.loads(original); record.pop('record_sha256')
            record['previous_record_sha256'] = '0'*64
            record['record_sha256'] = pair.digest(record)
            (target/'responses.jsonl').write_text(json.dumps(record)+'\n', encoding='utf-8')
            with self.assertRaisesRegex(ValueError, 'broken record chain'):
                family.load_records(target)

    def test_modified_package_input_rejected_before_scientific_output(self):
        for name in ['short_gap_pair', 'short_gap_family']:
            module = self.module(name)
            self.assertTrue(callable(getattr(module, 'load_input', None)), 'validated package input loader required')
            with tempfile.TemporaryDirectory() as tmp:
                temporary = Path(tmp)
                input_dir = temporary / 'inputs'; input_dir.mkdir()
                output_dir = temporary / 'output'; output_dir.mkdir()
                definition = module.input_definition()
                definition['L'] = 63
                (input_dir/'input.json').write_text(json.dumps(definition), encoding='utf-8')
                with patch.object(module, 'data_path', return_value=input_dir):
                    with self.assertRaisesRegex(ValueError, 'scientific input mismatch'):
                        module.reproduce(output_dir)
                self.assertEqual(list(output_dir.iterdir()), [])

    def test_reproduce_refuses_nonempty_output_before_solving(self):
        for name in ['short_gap_pair','short_gap_family']:
            module = self.module(name)
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp); (path/'keep.txt').write_text('preserve')
                with self.assertRaises((FileExistsError, ValueError)):
                    module.reproduce(path)
                self.assertEqual((path/'keep.txt').read_text(), 'preserve')

if __name__ == '__main__': unittest.main()



