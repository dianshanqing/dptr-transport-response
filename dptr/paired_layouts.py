"""Enumerate all two-substitution profiles in a family of paired layouts.

Layer numbers and candidate addresses start at one. An exact rational response
depends only on the two physical layers, even if several layouts contain them.
"""

import csv
from fractions import Fraction as F
from io import StringIO
from itertools import combinations
import json
from math import lcm
from pathlib import Path

from .controls import IDENTITY, ZERO, _format, _fraction, _inverse, _mul
from .paths import data_path, read_json, require, require_empty_output


def _load():
    config = read_json(data_path("paired_layouts/input.json"))
    expected = {
        "length": 512, "baseline_gap": 34, "substitutions": 2,
        "group_counts": [0, 1, 2, 3, 4], "offsets": [0, 1, 9], "tolerance": "0.02",
        "G0": [["0.6007", "0.1493"], ["0.0504", "0.4494"]],
        "G1": [["0.2992", "0.0756"], ["0.0245", "0.2258"]],
    }
    require(config == expected, "unexpected paired-layout inputs")
    return config


def _layout(length, gap, count, offsets):
    size = (length-gap-2) // (gap+1)
    require(0 <= count <= size//3, "invalid group count")
    sites = [1 + j*(gap+1) for j in range(1, size+1)]
    for t in range(count):
        start = 3*t
        anchor = sites[start]
        sites[start:start+3] = [anchor + d for d in offsets]
    require(len(sites) == size and sites == sorted(set(sites))
            and sites[0] >= gap+2 and sites[-1] <= length-gap-1, "invalid candidate layers")
    return sites


def _kernel(matrix):
    """Write twice the inverse material matrix as the integer ratio N/t."""
    values = [2*x for x in _inverse(matrix)]
    t = lcm(*(x.denominator for x in values))
    return tuple(int(x*t) for x in values), t


def _response(length, kernels, pair):
    """Propagate the first-layer to exit map with integer matrix entries."""
    require(1 < pair[0] < pair[1] < length, "expected two distinct interior layers")
    prev, curr = ZERO, IDENTITY
    scale = prev_t = 1
    for layer in range(1, length+1):
        kernel, t = kernels[int(layer in pair)]
        # curr = (t_1 ... t_{layer-1}) K_layer with h_layer = K_layer h_1.
        product = _mul(kernel, curr)
        factor = t * prev_t
        prev, curr = curr, tuple(x-factor*y for x, y in zip(product, prev))
        scale *= t
        prev_t = t
    a, b, c, d = curr
    determinant = a*d - b*c
    numerator = scale*(d-b)
    require(0 < numerator < determinant, "invalid source response")
    return F(numerator, determinant)


def _summarize(count, sites, probabilities, eps):
    """Keep global extrema separate from the two within-group distance classes."""
    low = min(probabilities, key=probabilities.get)
    high = max(probabilities, key=probabilities.get)
    lo, hi = probabilities[low], probabilities[high]
    representative = 2*lo*hi/(lo+hi)
    error = (hi-lo)/(hi+lo)
    require(representative == (1+error)*lo == (1-error)*hi, "minimax identity failed")
    require((error <= eps) == (count == 0), "unexpected common representative decision")

    cross = None
    if count:
        near = min(((sites[j], sites[j+1]) for j in range(0, 3*count, 3)),
                   key=probabilities.get)
        far = max(((sites[j], sites[j+2]) for j in range(0, 3*count, 3)),
                  key=probabilities.get)
        ratio = probabilities[near] / probabilities[far]
        margin = (1-eps)*ratio - (1+eps)
        require(near[1]-near[0] == 1 and far[1]-far[0] == 9 and margin > 0,
                "distance classes are not strictly separated")
        cross = {"min_near_pair": near, "max_far_pair": far,
                 "min_near_over_max_far": _fraction(ratio),
                 "margin_relative_to_max_far": _fraction(margin)}

    summary = {
        "b": count, "profiles": len(probabilities),
        "min_i": low[0], "min_j": low[1], "max_i": high[0], "max_j": high[1],
        "p_min": _format(lo), "p_max": _format(hi), "representative": _format(representative),
        "error_percent": _format(100*error), "common_at_2_percent": str(error <= eps).lower(),
        "min_near_over_max_far": _format(ratio) if count else "",
        "cross_separated_at_2_percent": str(margin > 0).lower() if count else "",
    }
    exact = {
        "b": count, "candidates_one_based": sites, "min_pair": low, "max_pair": high,
        "common_representative": _fraction(representative),
        "common_relative_error": _fraction(error), "distance_classes": cross,
    }
    return summary, exact


def _csv(rows):
    stream = StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def _results():
    config = _load()
    length = config["length"]
    eps = F(config["tolerance"])
    kernels = [_kernel(tuple(F(x) for row in config[name] for x in row))
               for name in ("G0", "G1")]
    responses = {}
    profiles, summaries, layouts = [], [], []
    for count in config["group_counts"]:
        sites = _layout(length, config["baseline_gap"], count, config["offsets"])
        probabilities = {}
        for i, j in combinations(sites, config["substitutions"]):
            pair = (i, j)
            if pair not in responses:
                responses[pair] = _response(length, kernels, pair)
            p = responses[pair]
            probabilities[pair] = p
            profiles.append({"b": count, "i": i, "j": j, "distance": j-i, "p": _format(p),
                             "output_lower": _format((1-eps)*p), "output_upper": _format((1+eps)*p)})
        require(len(sites) == 13 and len(probabilities) == 78, "incomplete layout enumeration")
        summary, layout = _summarize(count, sites, probabilities, eps)
        summaries.append(summary)
        layouts.append(layout)
    require(len(responses) == 170, "unexpected number of distinct pairs")
    evidence = {
        "relative_tolerance": _fraction(eps), "layouts": layouts,
        "responses": [{"i": i, "j": j, "p": _fraction(p)}
                      for (i, j), p in sorted(responses.items())],
    }
    files = {"profiles.csv": _csv(profiles), "summary.csv": _csv(summaries),
             "exact.json": json.dumps(evidence, indent=2) + "\n"}
    stats = {"layouts": len(layouts), "profiles_per_layout": 78,
             "profiles": len(profiles), "distinct_pairs": len(responses),
             "separated_layouts": sum(row["distance_classes"] is not None for row in layouts)}
    return files, stats


def reproduce(output_dir: Path) -> dict:
    directory = require_empty_output(output_dir)
    files, stats = _results()
    for name, content in files.items():
        with (directory / name).open("x", encoding="utf-8", newline="\n") as stream:
            stream.write(content)
    return stats


def check(data_dir: Path) -> dict:
    files, stats = _results()
    for name, content in files.items():
        require((data_dir / name).read_bytes() == content.encode("utf-8"),
                "inconsistent paired-layout data: " + name)
    return stats
