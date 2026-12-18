"""Check enumeration, integer transfer, exact decisions and data integrity."""

import csv
from decimal import Decimal
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from dptr import controls, paired_layouts as pairs


def _decode(x):
    return F(int(x["numerator_hex"], 16), int(x["denominator_hex"], 16))


class PairedLayoutTests(unittest.TestCase):
    def test_sites_and_gap_outside_groups(self):
        original = list(range(36, 457, 35))
        for b in range(5):
            sites = pairs._layout(512, 34, b, [0, 1, 9])
            self.assertEqual(sites[3*b:], original[3*b:])
            for t in range(b):
                a = 36 + 105*t
                self.assertEqual(sites[3*t:3*t+3], [a, a+1, a+9])
            for i, j in combinations(range(13), 2):
                if i//3 != j//3 or i >= 3*b:
                    self.assertGreaterEqual(sites[j]-sites[i]-1, 34)
        with self.assertRaisesRegex(ValueError, "group count"):
            pairs._layout(512, 34, 5, [0, 1, 9])

    def test_integer_map_against_backward_block_solve(self):
        config = pairs._load()
        matrices = [tuple(F(x) for row in config[k] for x in row) for k in ("G0", "G1")]
        kernels = [pairs._kernel(g) for g in matrices]
        for length, selected in [(4, (2, 3)), (30, (2, 11)), (64, (28, 37)), (64, (32, 33))]:
            layers = [matrices[int(i in selected)] for i in range(1, length+1)]
            self.assertEqual(pairs._response(length, kernels, selected), controls._eliminate(layers))
        for bad in [(1, 3), (2, 4), (2, 2), (3, 2)]:
            with self.assertRaisesRegex(ValueError, "interior layers"):
                pairs._response(4, kernels, bad)

    def test_changed_inputs_rejected(self):
        config = pairs._load()
        config["offsets"][-1] = 8
        with patch.object(pairs, "read_json", return_value=config):
            with self.assertRaisesRegex(ValueError, "paired-layout inputs"):
                pairs._load()

    def test_exact_outputs_and_corruption(self):
        with tempfile.TemporaryDirectory(prefix="paired layouts ") as temp:
            path = Path(temp)
            stats = pairs.reproduce(path)
            self.assertEqual(stats, {"layouts": 5, "profiles_per_layout": 78, "profiles": 390,
                                     "distinct_pairs": 170, "separated_layouts": 4})
            data = pairs.read_json(path / "exact.json")
            prob = {(r["i"], r["j"]): _decode(r["p"]) for r in data["responses"]}
            self.assertEqual(len(prob), 170)
            with (path / "profiles.csv").open(encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 390)
            with (path / "summary.csv").open(encoding="utf-8", newline="") as stream:
                summary = list(csv.DictReader(stream))
            self.assertEqual(len(summary), 5)
            self.assertEqual([s["common_at_2_percent"] for s in summary], ["true"] + 4*["false"])
            self.assertAlmostEqual(float(summary[0]["error_percent"]), 2.22451328945e-10, delta=1e-20)
            for layout in data["layouts"]:
                b = layout["b"]
                expected = list(combinations(layout["candidates_one_based"], 2))
                actual = [(int(row["i"]), int(row["j"])) for row in rows if int(row["b"]) == b]
                self.assertEqual(expected, actual)
                lo, hi = min(map(prob.get, actual)), max(map(prob.get, actual))
                optimum = _decode(layout["common_representative"])
                error = _decode(layout["common_relative_error"])
                self.assertEqual(optimum/lo-1, error)
                self.assertEqual(1-optimum/hi, error)
                cross = layout["distance_classes"]
                if b:
                    self.assertAlmostEqual(float(100*error), 2.1525097875, delta=1e-9)
                    ratio = _decode(cross["min_near_over_max_far"])
                    self.assertGreater(ratio, F(51, 49))
                    self.assertGreater(_decode(cross["margin_relative_to_max_far"]), 0)
                    self.assertGreater(Decimal(summary[b]["min_near_over_max_far"]), Decimal("1.043"))
                else:
                    self.assertIsNone(cross)
                    self.assertEqual(summary[b]["min_near_over_max_far"], "")
            # The smallest response among all pairs can have distance eight.
            self.assertEqual(data["layouts"][-1]["min_pair"], [247, 255])
            far = data["layouts"][-1]["distance_classes"]["max_far_pair"]
            self.assertEqual(far[1]-far[0], 9)
            with self.assertRaisesRegex(ValueError, "empty"):
                pairs.reproduce(path)
            with (path / "profiles.csv").open("ab") as stream:
                stream.write(b"0")
            with self.assertRaisesRegex(ValueError, "profiles.csv"):
                pairs.check(path)
