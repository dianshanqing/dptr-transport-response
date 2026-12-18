"""Exact two-group transport contrasts with one-based material locations.

Matrices are stored as row-major tuples. Right-only transport retains the
probability of each right step; it does not condition on a successful path.
"""

import csv
import io
import json
from decimal import Decimal, ROUND_HALF_EVEN, localcontext
from fractions import Fraction as F
from pathlib import Path

from .paths import data_path, read_json, require, require_empty_output

ZERO = (0, 0, 0, 0)
IDENTITY = (1, 0, 0, 1)


def _mul(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def _inverse(matrix):
    a, b, c, d = matrix
    det = a*d - b*c
    require(det > 0, "nonpositive determinant")
    return tuple(F(z, det) for z in (d, -b, -c, a))


def _direct(layers):
    """Propagate the source row vector, retaining only right-moving steps."""
    f, t = F(1), F(0)
    for a, b, c, d in layers:
        f, t = (f*a+t*c)/2, (f*b+t*d)/2
    return f + t


def _transfer(layers):
    """Use h_i = K_i h_1. After layer i, current is K_{i+1}. The exit value is (1, 1)."""
    prev, current = ZERO, IDENTITY
    for matrix in layers:
        tmp = _mul(_inverse(matrix), current)
        prev, current = current, tuple(2*x-y for x, y in zip(tmp, prev))
    return sum(_inverse(current)[:2])


def _eliminate(layers):
    """Eliminate from the detector side via h_i = A_i h_{i-1} + b_i."""
    matrix, vector = ZERO, (1, 1)
    for g in reversed(layers):
        a, b, c, d = _mul(g, matrix)
        matrix = _mul(_inverse((2-a, -b, -c, 2-d)), g)
        p, q, r, s = matrix
        x, y = vector
        vector = (p*x + q*y, r*x + s*y)
    return vector[0]


def _profiles(config):
    small, large = config["equal_count"], config["unequal_counts"]
    require(small == {"length": 64, "A_one_based": [28, 37], "B_one_based": [32, 33]},
            "unexpected equal-count geometry")
    require(large == {"length": 1060, "groups": 26, "first_layer_one_based": 20,
                      "group_stride": 40, "offsets": [0, 1, 9], "populated_pairs": 19,
                      "extra_layer_B_one_based": 780, "budget": 39},
            "unexpected unequal-count geometry")
    groups = [tuple(large["first_layer_one_based"] + large["group_stride"]*j + d
                    for d in large["offsets"]) for j in range(large["groups"])]
    candidates = {i for group in groups for i in group}
    active = groups[:large["populated_pairs"]]
    wide = [x for i, _, k in active for x in (i, k)]
    close = [x for i, j, _ in active for x in (i, j)] + [large["extra_layer_B_one_based"]]
    require(set(wide + close) <= candidates and len(candidates) == 2*large["budget"]
            and len(set(wide)) == 38 and len(set(close)) == 39, "invalid candidate layout")
    return ((small["length"], small["A_one_based"], small["B_one_based"]),
            (large["length"], wide, close))


def _materials(config):
    def matrix(key):
        rows = config[key]
        require(len(rows) == 2 and all(len(row) == 2 for row in rows), "expected a 2x2 matrix")
        return tuple(F(x) for row in rows for x in row)

    base = matrix("reference_G0")
    g, h = matrix("perturbed_G0"), matrix("perturbed_G1")
    c = F(config["proportional_factor"])
    require(c == F(1, 2) and tuple(100*x for x in base) == (60, 15, 5, 45)
            and tuple(10000*x for x in g+h) == (6007, 1493, 504, 4494, 2992, 756, 245, 2258),
            "unexpected material coefficients")
    require(_mul(g, h) != _mul(h, g), "expected noncommuting matrices")
    return {"reference": (base, tuple(c*x for x in base)),
            "proportional_control": (g, tuple(c*x for x in g)),
            "noncommuting": (g, h)}


def _format(x):
    with localcontext() as context:
        context.prec = 18
        context.rounding = ROUND_HALF_EVEN
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def _fraction(x):
    return {"numerator_hex": hex(x.numerator), "denominator_hex": hex(x.denominator)}


def _compare(pa, pb, tolerance):
    error = abs(pa-pb)/(pa+pb)
    separated = (1-tolerance)*max(pa, pb) > (1+tolerance)*min(pa, pb)
    require(separated == (error > tolerance), "inconsistent relative-accuracy test")
    return error, separated


def _results():
    config = read_json(data_path("transport_controls/input.json"))
    equal, unequal = _profiles(config)
    materials = _materials(config)
    tolerance = F(config["tolerance"])
    require(tolerance == F(1, 50), "expected a relative tolerance of 0.02")

    rows = []
    cases = []
    for geometry, (length, a, b) in (("equal_count", equal), ("unequal_counts", unequal)):
        names = materials if geometry == "equal_count" else ("reference",)
        for name in names:
            g0, g1 = materials[name]
            responses = {"right_only": [], "full": []}
            for sites in (a, b):
                selected = set(sites)
                layers = [g1 if i in selected else g0 for i in range(1, length+1)]
                full = _transfer(layers)
                require(0 < full < 1 and full == _eliminate(layers),
                        "transfer and block elimination disagree")
                if geometry == "equal_count":
                    direct = _direct(layers)
                    require(0 < direct < full, "invalid direct-path contribution")
                    responses["right_only"].append(direct)
                responses["full"].append(full)
            for mode, values in responses.items():
                if not values:
                    continue
                pa, pb = values
                error, separated = _compare(pa, pb, tolerance)
                require(separated == (geometry == "equal_count" and mode == "full"),
                        "unexpected separation at 2 percent")
                if mode == "right_only" and name != "noncommuting":
                    require(pa == pb, "direct response depends on order for proportional materials")
                label = {"geometry": geometry, "materials": name, "transport": mode}
                numbers = {"p_A": pa, "p_B": pb, "ratio_B_to_A": pb/pa,
                           "common_relative_error": error}
                rows.append({**label, "length": length, "w_A": len(a), "w_B": len(b),
                             **{key: _format(x) for key, x in numbers.items()},
                             "error_percent": _format(100*error),
                             "separated_at_2_percent": str(separated).lower()})
                cases.append({**label, "A_one_based": a, "B_one_based": b,
                              **{key: _fraction(x) for key, x in numbers.items()},
                              "separated_at_2_percent": separated})

    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    evidence = {"relative_tolerance": _fraction(tolerance),
                "full_response_crosscheck": "exact transfer and reverse block elimination",
                "comparisons": cases}
    return {"comparisons.csv": stream.getvalue(),
            "exact.json": json.dumps(evidence, indent=2) + "\n"}


def reproduce(output_dir: Path) -> dict:
    directory = require_empty_output(output_dir)
    for filename, content in _results().items():
        with (directory / filename).open("x", encoding="utf-8", newline="\n") as stream:
            stream.write(content)
    return {"comparisons": 7, "full_responses_crosschecked": 8, "right_only_responses": 6}


def check(data_dir: Path) -> dict:
    for filename, content in _results().items():
        require((data_dir / filename).read_bytes() == content.encode("utf-8"),
                "inconsistent transport controls: " + filename)
    return {"comparisons": 7, "full_responses_crosschecked": 8, "right_only_responses": 6}
