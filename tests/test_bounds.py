"""Tests for the scope and strict margins of layout certificates."""
import json
import tempfile
import unittest
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from unittest.mock import patch

from dptr import bounds
from dptr.precision import _check_native


class LayoutBoundsTests(unittest.TestCase):
    def test_window_and_gap(self):
        c = bounds.compute()
        _check_native(c)
        self.assertEqual(Fraction(c["single_site"]["strict_margin_at_max_tolerance"]), Fraction(8,49))
        window = c["logarithmic_spacing"]
        self.assertLess(Decimal(window["budget_majorant_at_min_layers"]["upper"]), Decimal("0.008541"))
        self.assertGreater(Decimal(window["full_profile_majorant_at_min_layers"]["lower"]), Decimal("0.017"))
        self.assertLess(Decimal(window["max_decoder_ratio_bound"]["upper"]), 1)
        limit = c["pair_limit"]
        self.assertGreater(Fraction(limit["near_over_far"]["lower"]), Fraction(51, 49))
        self.assertGreater(Fraction(limit["common_relative_error"]["lower"]), Fraction(1,50))

    def test_reject_changed_offsets(self):
        x = bounds._load()
        x["gap_offsets"] = [1, 2]
        with patch.object(bounds, "read_json", return_value=x):
            with self.assertRaises(ValueError):
                bounds.compute()

    def test_reject_changed_result(self):
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            bounds.reproduce(folder)
            p = folder / "bounds.json"
            x = json.loads(p.read_text(encoding="utf-8"))
            x["pair_limit"]["log_margin"]["lower"] = "0"
            p.write_text(json.dumps(x), encoding="utf-8")
            with self.assertRaises(ValueError):
                bounds.check(folder)
