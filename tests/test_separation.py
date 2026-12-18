"""Checks on fixed-gap pair separation, including both finite boundaries."""

from fractions import Fraction
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from dptr import bounds, material, material_box, separation
from dptr.paired_layouts import _kernel, _layout, _response


class PairSeparationTests(unittest.TestCase):
    def test_native_margins(self):
        r = separation.compute()
        self.assertEqual(r["scope"]["minimum_layers_at_minimum_gap"], 176)
        b = r["bounds"]
        for section in [b, r["modes"], *r["blocks"].values(), *r["endpoints"].values()]:
            for item in section.values():
                material_box.validate_interval(item)
        lower, _ = material_box.validate_interval(b["inverse_separation_margin"])
        self.assertGreater(lower, Fraction("0.0059"))
        self.assertLess(Fraction(b["inverse_factor_shift"]["upper"]), Fraction("0.00026"))
        self.assertLess(Fraction(b["separated_log_halfwidth"]["upper"]), Fraction("0.0000143"))

    def test_modal_formula_matches_direct_projection(self):
        iv = material.MPIntervalContext()
        iv.dps = 80
        g0 = iv.matrix(material.BASE)
        modes = separation._modes(iv, material.BASE, iv.mpf(0))
        for j in (1, 9):
            estimate = 1 / separation._block(iv, modes, j)["S"]
            direct = bounds._block_factor(iv, g0, g0/2, j)
            self.assertLessEqual(estimate.a, direct.b)
            self.assertLessEqual(direct.a, estimate.b)

    def test_finite_pairs_at_closed_box_boundary(self):
        # Opposite entrywise perturbations, including the smallest allowed depth.
        g = tuple(Fraction(x) for row in material.BASE for x in row)
        for sign in (-1, 1):
            delta = [Fraction(sign*s, 1000) for s in (1, -1, 1, -1)]
            kernels = (_kernel(tuple(a+d for a, d in zip(g, delta))),
                       _kernel(tuple(a/2-d for a, d in zip(g, delta))))
            for length in (176, 246):
                count = (length-36)//35//3
                sites = _layout(length, 34, count, [0, 1, 9])
                anchors = sites[:3*count:3]
                near = min(_response(length, kernels, (a, a+1)) for a in anchors)
                far = max(_response(length, kernels, (a, a+9)) for a in anchors)
                self.assertGreater(49*near, 51*far)

    def test_input_scope(self):
        for key, value in (("minimum_gap", 33), ("minimum_candidates", 3),
                           ("distances", [1, 8]), ("relative_tolerance", ["0.01", "0.03"])):
            config = separation._load()
            config[key] = value
            with patch.object(separation, "read_json", return_value=config):
                with self.assertRaises(ValueError):
                    separation.compute()

    def test_modified_endpoint_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            separation.reproduce(out)
            path = out/"separation.json"
            record = json.loads(path.read_text(encoding="utf-8"))
            record["bounds"]["inverse_separation_margin"]["native_lower"]["sign"] = 1
            path.write_text(json.dumps(record), encoding="utf-8")
            with self.assertRaises(ValueError):
                separation.check(out)
