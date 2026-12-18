"""Exact path contributions, endpoint decisions and evidence integrity."""

import csv
from fractions import Fraction as F
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from dptr import controls, short_gap_pair


class TransportControlsTests(unittest.TestCase):
    def test_direct_and_full_one_layer(self):
        g = (F(3, 5), F(3, 20), F(1, 20), F(9, 20))
        for method in (controls._direct, controls._transfer, controls._eliminate):
            self.assertEqual(method([g]), F(3, 8))

    def test_closed_relative_error_intervals(self):
        error, separated = controls._compare(F(49, 100), F(51, 100), F(1, 50))
        self.assertEqual(error, F(1, 50))
        self.assertFalse(separated)
        self.assertTrue(controls._compare(F(51, 100), F(48, 100), F(1, 50))[1])

    def test_reject_altered_geometry_before_solving(self):
        config = controls.read_json(controls.data_path("transport_controls/input.json"))
        config["unequal_counts"]["extra_layer_B_one_based"] = 779
        with patch.object(controls, "read_json", return_value=config), \
                patch.object(controls, "_transfer") as solver:
            with self.assertRaisesRegex(ValueError, "geometry"):
                controls._results()
            solver.assert_not_called()

    def test_reproduction_and_independent_response(self):
        with tempfile.TemporaryDirectory(prefix="transport controls ") as tmp:
            output = Path(tmp)
            controls.reproduce(output)
            rows = list(csv.DictReader((output / "comparisons.csv").read_text().splitlines()))
            self.assertEqual(len(rows), 7)
            self.assertEqual([row["separated_at_2_percent"] for row in rows],
                             ["false", "true"] * 3 + ["false"])
            evidence = controls.read_json(output / "exact.json")
            cases = evidence["comparisons"]
            case = next(row for row in cases if row["materials"] == "noncommuting"
                        and row["transport"] == "full")
            for label in ("A", "B"):
                layers = case[label + "_one_based"]
                h, _, _ = short_gap_pair.exact_solution(64, [i-1 for i in layers])
                pair = case["p_" + label]
                response = F(int(pair["numerator_hex"], 16), int(pair["denominator_hex"], 16))
                self.assertEqual(response, h[1][0])
            cases[-1]["separated_at_2_percent"] = True
            (output / "exact.json").write_text(json.dumps(evidence, indent=2) + "\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "exact.json"):
                controls.check(output)
            with self.assertRaisesRegex(ValueError, "empty"):
                controls.reproduce(output)
