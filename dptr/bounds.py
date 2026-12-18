"""Interval certificates for layer substitutions, spacing and paired layouts."""
from fractions import Fraction
import json
from pathlib import Path

from . import material as mat
from .paths import data_path, read_json, require, require_empty_output


def _load():
    x = read_json(data_path("layout_bounds/input.json"))
    expected = {
        "reference_matrix": [list(row) for row in mat.BASE],
        "substitution_scale": "0.5", "box_radius": "0.001",
        "gap_offsets": [1, 9], "pair_tolerance": "0.02",
        "min_layers": 100000, "budget_fraction": "0.5",
        "min_tolerance": "0.01", "max_tolerance": "0.20", "interval_digits": 80,
    }
    require(x == expected, "layout certificate parameter mismatch")
    return x


def _block_factor(iv, g0, g1, distance):
    """Project a two-substitution block in both transfer representations."""
    roots, projections, _ = mat.spectral_data(iv, g0)
    p, u = projections[0], projections[2]
    t0, t1 = (mat.transfer(iv, g) for g in (g0, g1))
    # The group has two substitutions and distance - 1 intervening layers.
    coeff = []
    for proj, baseline, replacement, scale in (
        (p, t0, t1, roots[0]),
        (mat.exterior2(iv, p + u), mat.exterior2(iv, t0),
         mat.exterior2(iv, t1), roots[0] * roots[2]),
    ):
        b, d = baseline / scale, replacement / scale
        block = d * (b ** (distance - 1)) * d
        v = mat.trace(proj * block)
        require(v.a > 0, "nonpositive paired projection")
        coeff.append(v)
    return coeff[0] / coeff[1]


def compute():
    x = _load()
    iv = mat.MPIntervalContext()
    iv.dps = x["interval_digits"]
    number = iv.mpf
    low, high = (number(x[key]) for key in ("min_tolerance", "max_tolerance"))
    r = Fraction(x["box_radius"])
    c = Fraction(x["substitution_scale"])
    ratios = [(c * Fraction(a) + r) / (Fraction(a) - r)
              for row in x["reference_matrix"] for a in row]
    worst = max(ratios)
    eps = Fraction(x["max_tolerance"])
    margin = (1 - eps) - (1 + eps) * worst
    require(margin > 0 and worst == Fraction(26, 49), "edge separation failed")
    box = mat.interval_certificate_data()
    full = box["metrics"]
    require(full["r"].b < number("0.62").a, "material ratio bound")
    length = number(x["min_layers"])
    # Apply the budget fraction to the weight terms only.
    count = number(x["budget_fraction"]) * number("1.018") * length / (3 * iv.ln(length))
    f = ((103 * count + 78) * length ** (-number("1.45"))
         + (200 * count + 156) * length ** (-number("5.79"))
         + 12 * number("0.61") ** length + 24 * number("0.14") ** length)
    rep_margin = low - mat._finite_tanh(iv, f)
    ratio = (1 + high) / (1 - high) * number("0.62") * iv.exp(2 * f)
    require(f.b < low.a and rep_margin.a > 0 and ratio.b < 1,
            "insufficient uniform budget or decoding margin")

    g0 = iv.matrix(x["reference_matrix"])
    g1 = g0 * number(x["substitution_scale"])
    beta = (21 + iv.sqrt(21)) / 40
    alpha = 1 / iv.sqrt(1 - beta ** 2)
    z = (beta / (1 + iv.sqrt(1 - beta ** 2))) ** 2
    # Each factor is the limiting response divided by the baseline response.
    factors = {}
    for d in x["gap_offsets"]:
        projected = _block_factor(iv, g0, g1, d)
        scalar = 1 / ((1 + alpha) ** 2 - alpha ** 2 * z ** d)
        require(projected.a <= scalar.b and scalar.a <= projected.b, "pair modes disagree")
        factors[d] = projected
    gain = factors[1] / factors[9]
    threshold = (1 + number(x["pair_tolerance"])) / (1 - number(x["pair_tolerance"]))
    log_gap = iv.ln(gain / threshold)
    require(log_gap.a > 0, "paired limit is not strictly separated")
    def record(value):
        return mat._finite_interval_record(iv, value)
    return {
        "single_site": {"max_entry_ratio": str(worst), "strict_margin_at_max_tolerance": str(margin)},
        "logarithmic_spacing": {
            "scope": "Closed material box, L >= 100000, at most half of candidate layers replaced",
            "full_profile_majorant_at_min_layers": mat._finite_interval_record(box["iv"], full["envelope_L0_monotone_upper"]),
            "budget_majorant_at_min_layers": record(f),
            "min_representative_margin": record(rep_margin),
            "max_decoder_ratio_bound": record(ratio),
        },
        "pair_limit": {
            "scope": "Reference matrices only, two substitutions far from both boundaries",
            "factors": {str(d): record(v) for d, v in factors.items()},
            "near_over_far": record(gain),
            "common_relative_error": record((gain - 1) / (gain + 1)),
            "required_ratio": record(threshold), "log_margin": record(log_gap),
        },
    }


def reproduce(output_dir: Path):
    out = require_empty_output(output_dir)
    with (out / "bounds.json").open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(compute(), stream, indent=2)
        stream.write("\n")
    return check(out)


def check(data_dir: Path):
    require(read_json(data_dir / "bounds.json") == compute(), "layout bounds mismatch")
    return {"passed": True, "edge_separation": True, "budget_window": ["0.01", "0.20"],
            "reference_pair_limit_verified": True}
