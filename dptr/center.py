"""Interval analysis of 163 arrangements at fixed material parameters."""
from __future__ import annotations
import csv
import io
import json
import math
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from itertools import combinations
from pathlib import Path
from mpmath.ctx_iv import MPIntervalContext
from .paths import data_path, read_json, require, require_empty_output


def _prepare(response_data=None, figure_data=None):
    response_dir = data_path("response_arrangements") if response_data is None else Path(response_data)
    figure_dir = data_path("figure_sources") if figure_data is None else Path(figure_data)
    data = read_json(response_dir / "arrangements.json")
    with (figure_dir / "representative_errors.csv").open(encoding="utf-8-sig", newline="") as stream:
        references = list(csv.DictReader(stream))
    summaries, details, report, _ = postprocess(data, references)
    return {SUMMARY: csv_text(summaries), DETAIL: csv_text(details)}, report


def reproduce(output_dir: Path, *, response_data=None, figure_data=None) -> dict:
    """Recalculate the 5 summaries and 163 detail rows from saved enclosures."""
    output_dir = require_empty_output(output_dir)
    texts, report = _prepare(response_data, figure_data)
    for name, text in texts.items():
        with (output_dir / name).open("x", encoding="utf-8", newline="") as stream:
            stream.write(text)
    with (output_dir / "validation.json").open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
    return {"passed": True, "summary_rows": 5, "detail_rows": report["total_arrangements"],
            "postprocess_dps": DPS, "transport_solves": 0}


def check(data_dir: Path, *, response_data=None, figure_data=None) -> dict:
    """Recheck saved postprocessing without writing or solving transport."""
    data_dir = Path(data_dir)
    saved = {name: (data_dir / name).read_bytes() for name in (SUMMARY, DETAIL)}
    report = read_json(data_dir / "validation.json")
    texts, current = _prepare(response_data, figure_data)
    require(saved == {name: text.encode("utf-8") for name, text in texts.items()}, "center table content mismatch")
    require(report == current, "center validation report mismatch")
    return {"passed": True, "summary_rows": 5, "detail_rows": 163, "transport_solves": 0}

DPS = 100
BOUND_DIGITS = 64
DISPLAY_DIGITS = 32
MATERIALS = [[["0.6007", "0.1493"], ["0.0504", "0.4494"]],
             [["0.2992", "0.0756"], ["0.0245", "0.2258"]]]
SITES = [21, 42, 63, 84, 105, 126, 147, 168]
SUMMARY = "center_errors.csv"
DETAIL = "center_by_arrangement.csv"
def exact_decimal(raw):
    """Convert a dyadic interval endpoint to an exact decimal."""
    sign, mantissa, exponent, bit_count = map(int, raw)
    require(sign in (0, 1) and mantissa >= 0 and bit_count >= 0, "nonfinite/invalid endpoint")
    if not mantissa:
        return Decimal(0)
    if exponent >= 0:
        digits, exponent = str(mantissa << exponent), 0
    else:
        digits = str(mantissa * 5 ** (-exponent))
    return Decimal((sign, tuple(map(int, digits)), exponent))


def bounds(value):
    return tuple(map(exact_decimal, value._mpi_))


def load_interval(ctx, record, label):
    lo, hi = (Decimal(record[k]) for k in ("lower", "upper"))
    require(lo.is_finite() and hi.is_finite() and lo <= hi, f"{label}: invalid bounds")
    require(tuple(map(exact_decimal, record["binary_endpoints"])) == (lo, hi),
            f"{label}: decimal/binary endpoint mismatch")
    result = ctx.mpf([str(lo), str(hi)])
    restored_lo, restored_hi = bounds(result)
    require(restored_lo <= lo <= hi <= restored_hi, f"{label}: lost source uncertainty")
    return result


def compatible(first, second):
    a, b = bounds(first)
    c, d = bounds(second)
    return max(a, c) <= min(b, d)


def contains(outer, inner):
    a, b = bounds(outer)
    c, d = bounds(inner)
    return a <= c <= d <= b


def rounded(value, digits, direction=ROUND_HALF_EVEN):
    with localcontext() as ctx:
        ctx.prec, ctx.rounding = digits, direction
        return +value


def stable_display(lo, hi, requested=DISPLAY_DIGITS):
    if lo == hi == 0:
        return "0", requested
    for digits in range(requested, 0, -1):
        left, right = rounded(lo, digits), rounded(hi, digits)
        if left == right:
            return str(left), digits
    return "", 0


def interval_columns(name, value):
    lo, hi = bounds(value)
    lower = rounded(lo, BOUND_DIGITS, ROUND_FLOOR)
    upper = rounded(hi, BOUND_DIGITS, ROUND_CEILING)
    display, digits = stable_display(lower, upper)
    require(lower <= lo <= hi <= upper, f"{name}: outward rounding")
    zero = int(lo == hi == 0)
    return {name + "_lower": "0" if lower == 0 else str(lower),
            name + "_upper": "0" if upper == 0 else str(upper),
            name + "_display": display, name + "_display_digits": digits,
            name + "_zero": zero,
            name + "_log_plot": display if lower > 0 else ""}


def extremum(ctx, intervals, kind):
    require(kind in ("min", "max") and bool(intervals), "nonempty min/max required")
    ends = list(map(bounds, intervals))
    operation = min if kind == "min" else max
    lo, hi = operation(p[0] for p in ends), operation(p[1] for p in ends)
    candidates = [i for i, (a, b) in enumerate(ends)
                  if (a <= hi if kind == "min" else b >= lo)]
    return ctx.mpf([str(lo), str(hi)]), candidates


def validate_combinations(patterns, count, weight):
    require(len(patterns) == len(set(patterns)) == math.comb(count, weight), "duplicate/missing combinations")
    require(set(patterns) == set(combinations(range(count), weight)), "incorrect selected_slots coverage")


def expect_error(action, label):
    try:
        action()
    except (ValueError, FileExistsError):
        return
    raise ValueError(f"failure path was accepted: {label}")


def compare_reference(value, row, prefix):
    """Compare rounded midpoints with values certified by both endpoints."""
    lo, hi = bounds(value)
    reference_lo, reference_hi = (Decimal(row[prefix + suffix]) for suffix in ("_lower", "_upper"))
    reference_display = Decimal(row[prefix + "_display"])
    require(max(lo, reference_lo) <= min(hi, reference_hi), "public representative/reference interval contradiction")
    with localcontext() as ctx:
        ctx.prec = 80
        midpoint = (reference_lo + reference_hi) / 2
    require(rounded(midpoint, DISPLAY_DIGITS) == reference_display,
            "reference display does not match its documented midpoint rule")
    endpoint_display, digits = stable_display(lo, hi)
    require(digits == DISPLAY_DIGITS, "new public error lacks 32 certified display digits")
    common_digits = next((n for n in range(DISPLAY_DIGITS, 0, -1)
                          if rounded(lo, n) == rounded(hi, n) == rounded(reference_display, n)), 0)
    require(common_digits > 0, "no supported reference display agreement")
    return {"intervals_intersect": True, "reference_bounds_contain_interval": reference_lo <= lo <= hi <= reference_hi,
            "reference_midpoint_rule_reproduced": True, "reference_display": str(reference_display),
            "endpoint_certified_display": endpoint_display, "common_significant_digits": common_digits,
            "exact_32_digit_agreement": Decimal(endpoint_display) == reference_display,
            "interpretation": "reference display rounds the outward-bound midpoint; certified display requires both exact endpoints to round identically"}


def self_test():
    """Small arithmetic/coverage edge cases; no model solves or file writes."""
    ctx = MPIntervalContext()
    ctx.dps = 100
    half = abs(ctx.expm1(-ctx.ln(ctx.mpf(2))))
    require(contains(half, ctx.mpf("0.5")), "actual-response denominator/sign")
    intervals = [ctx.mpf([1, 2]), ctx.mpf([3, 4])]
    maximum, candidates = extremum(ctx, intervals, "max")
    require(bounds(maximum) == (Decimal(3), Decimal(4)) and candidates == [1],
            "strictly separated maximum")
    minimum, candidates = extremum(ctx, intervals, "min")
    require(bounds(minimum) == (Decimal(1), Decimal(2)) and candidates == [0],
            "strictly separated minimum")
    _, candidates = extremum(ctx, [ctx.mpf([1, 3]), ctx.mpf([2, 4])], "max")
    require(candidates == [0, 1], "overlapping candidates must not be guessed")
    _, candidates = extremum(ctx, [ctx.mpf([1, 2]), ctx.mpf([2, 3])], "max")
    require(candidates == [0, 1], "touching endpoints do not prove uniqueness")
    zero = interval_columns("e", ctx.mpf(0))
    require(zero["e_lower"] == zero["e_upper"] == zero["e_display"] == "0"
            and zero["e_zero"] == 1 and zero["e_log_plot"] == "", "exact zero")
    require(stable_display(Decimal("1.2344"), Decimal("1.2346"), 4)[1] == 3,
            "display precision must decrease at a rounding boundary")
    signed = interval_columns("eta", ctx.mpf(["-0.1234567890123456789", "0.000000001"]))
    require(Decimal(signed["eta_lower"]) <= Decimal("-0.1234567890123456789")
            and Decimal(signed["eta_upper"]) >= Decimal("0.000000001"), "outward signed bounds")
    validate_combinations([(0,), (1,)], 2, 1)
    for invalid in [[(0,), (0,)], [(0,)], [(1,), (2,)]]:
        expect_error(lambda: validate_combinations(invalid, 2, 1), "bad combination coverage")
    expect_error(lambda: load_interval(ctx, {"lower": "0", "upper": "1",
                 "binary_endpoints": [[0, "0", 0, 0], [0, "1", -1, 1]]}, "bad"),
                 "mismatched exact endpoints")
    # A midpoint tie in the last exported digit may differ from the certified value.
    previous = {"v_lower": "1.2345678901234567890123456789012",
                "v_upper": "1.2345678901234567890123456789013",
                "v_display": "1.2345678901234567890123456789012"}
    agreement = compare_reference(ctx.mpf("1.23456789012345678901234567890129"), previous, "v")
    require(not agreement["exact_32_digit_agreement"] and agreement["common_significant_digits"] == 31,
            "last-digit midpoint difference must be reported, not suppressed")
    return "PASS: sign/denominator, extrema/ties, zero, outward bounds, display reduction, coverage failures"


def select_config(data, references):
    require(data["materials_exact_decimal"] == MATERIALS, "exact decimal material pair mismatch")
    require(data["response_definition"] == "h*=(I-P)^(-1)d; d is the one-step detection vector. p is the entry of h* at zero-based layer 0, group 0.",
            "saved response/source definition mismatch")
    require(data["eta_definition"] == "ln(p_x)-ln(p_0)-w ln(r)", "eta definition mismatch")
    matches = [c for c in data["configs"] if tuple(c[key] for key in ("L", "g", "M", "k")) == (192, 20, 8, 4)]
    require(len(matches) == 1, "configuration must be unique")
    config = matches[0]
    require(config["epsilon"] == "0.05" and config["defect_slot_sites_zero_based"] == SITES,
            "epsilon/layout mismatch")
    require((192 - 20 - 2) // (20 + 1) == config["M"] and config["k"] <= config["M"] // 2,
            "candidate count/budget mismatch")
    require([group["w"] for group in config["weights"]] == list(range(5)), "weight groups mismatch")
    require(len(references) == 5 and {int(row["w"]) for row in references} == set(range(5)),
            "reference rows mismatch")
    for row in references:
        require(all(row[key] == str(config[key]) for key in ("L", "g", "M", "k", "epsilon")),
                "reference configuration mismatch")
    for group in config["weights"]:
        w, samples = group["w"], group["samples"]
        patterns = [tuple(s["selected_slots"]) for s in samples]
        validate_combinations(patterns, config["M"], w)
        require(group["enumerated_exactly"] is True and group["band_certified"] is True,
                f"w={w}: missing full enumeration/certified envelope")
        require(group["sample_count"] == group["total_comb"] == len(samples), f"w={w}: count mismatch")
        for sample in samples:
            require(sample["defect_sites"] == [SITES[i] for i in sample["selected_slots"]],
                    f"w={w}: zero-based site mismatch")
    return config


def json_cell(value):
    return json.dumps(value, separators=(",", ":"), ensure_ascii=True)


def candidates_columns(name, indices, samples):
    candidates = [{"selected_slots_zero_based": samples[i]["selected_slots"],
                   "defect_sites_zero_based": samples[i]["defect_sites"],
                   "defect_sites_one_based": [v + 1 for v in samples[i]["defect_sites"]]}
                  for i in indices]
    return {name + "_unique": int(len(indices) == 1), name + "_candidates": json_cell(candidates)}


def postprocess(data, references):
    """Compute only arithmetic on saved enclosures in an isolated context."""
    config = select_config(data, references)
    ctx = MPIntervalContext()
    ctx.dps = DPS
    p0 = load_interval(ctx, config["lnp0"], "config.lnp0")
    logr = load_interval(ctx, config["lnr"], "config.lnr")
    refs = {int(row["w"]): row for row in references}
    common = {key: config[key] for key in ("L", "g", "M", "k", "epsilon")}
    common.update(materials_exact_decimal=json_cell(MATERIALS),
                  candidate_sites_zero_based=json_cell(SITES),
                  candidate_sites_one_based=json_cell([v + 1 for v in SITES]),
                  scope="All 163 profiles at one fixed material pair",
                  relative_error_denominator="actual response p_x (dimensionless ratio)",
                  source_layer_one_based=1, source_group_one_based=1,
                  left_boundary="(0,0)", right_detector_boundary="(1,1)")
    summaries, details, checks, values = [], [], [], {}
    response_dps, ratio_dps = set(), set()
    max_eta_width = Decimal(0)
    for group in config["weights"]:
        w, samples = group["w"], group["samples"]
        envelope = load_interval(ctx, group["E_w"], f"w={w}.E_w")
        require(bounds(envelope)[0] >= 0, f"w={w}: negative envelope")
        sech = 2 / (ctx.exp(envelope) + ctx.exp(-envelope))
        bias = 1 - sech
        residuals, center_errors, public_errors = [], [], []
        for sample in samples:
            label = f"w={w}, slots={sample['selected_slots']}"
            px = load_interval(ctx, sample["lnp"], label + ".lnp")
            sample_p0 = load_interval(ctx, sample["lnp0"], label + ".lnp0")
            sample_r = load_interval(ctx, sample["lnr"], label + ".lnr")
            eta = load_interval(ctx, sample["eta"], label + ".eta")
            require(bounds(sample_p0) == bounds(p0) and bounds(sample_r) == bounds(logr),
                    label + ": reused baseline/point lnr mismatch")
            response_dps.update((sample["lnp"]["working_dps"], sample["lnp0"]["working_dps"]))
            ratio_dps.add(sample["lnr"]["working_dps"])
            recomposed_eta = px - p0 - w * logr
            direct_error = abs(ctx.expm1(p0 + w * logr - px))
            require(compatible(eta, recomposed_eta), label + ": saved/recomposed eta contradiction")
            eta_error = abs(ctx.expm1(-eta))
            require(compatible(eta_error, direct_error), label + ": error sign/denominator contradiction")
            if w == 0:
                require(bounds(px) == bounds(p0) and bounds(eta) == bounds(envelope) == (0, 0),
                        "zero-weight shared-baseline identity failed")
                require(sample["error_contributions"]["zero_identity_cancellation"] is True,
                        "zero identity flag missing")
                eta_error = bias = ctx.mpf(0)
            else:
                require(sample["error_contributions"]["zero_identity_cancellation"] is False,
                        label + ": unexpected identity cancellation")
                # Three saved widths are retained, including the w multiplier.
                for field, interval in (("log_px_width", px.b - px.a),
                                        ("log_p0_width", p0.b - p0.a),
                                        ("weighted_log_r_width", w * (logr.b - logr.a))):
                    recorded = Decimal(sample["error_contributions"][field])
                    require(recorded >= bounds(interval)[1], label + ": width budget " + field)
            public_error = ctx.mpf(0) if w == 0 else abs(ctx.exp(-eta) * sech - 1)
            require(bounds(eta)[0] >= -bounds(envelope)[1] and bounds(eta)[1] <= bounds(envelope)[1],
                    label + ": residual outside saved analytic envelope")
            residuals.append(eta)
            center_errors.append(eta_error)
            public_errors.append(public_error)
            max_eta_width = max(max_eta_width, bounds(eta.b - eta.a)[1])
            row = dict(common, w=w, enumerated_exactly=1,
                       selected_slots=json_cell(sample["selected_slots"]),
                       defect_sites_zero_based=json_cell(sample["defect_sites"]),
                       defect_sites_one_based=json_cell([v + 1 for v in sample["defect_sites"]]))
            row.update(interval_columns("eta", eta))
            row.update(interval_columns("center_error", eta_error))
            details.append(row)
        center, center_candidates = extremum(ctx, center_errors, "max")
        eta_min, min_candidates = extremum(ctx, residuals, "min")
        eta_max, max_candidates = extremum(ctx, residuals, "max")
        public, public_candidates = extremum(ctx, public_errors, "max")
        ref = refs[w]
        prefix = "public_representative_worst_error"
        reference_check = compare_reference(public, ref, prefix)
        metrics = {"center_error": center, "eta_min": eta_min, "eta_max": eta_max,
                   "representative_bias": bias, "public_representative_error": public, "E_w": envelope}
        row = dict(common, w=w, enumerated_exactly=1, sample_count=len(samples), total_arrangements=group["total_comb"],
                   envelope_scope="saved sufficient analytic envelope for the whole material box")
        for name, value in metrics.items():
            row.update(interval_columns(name, value))
        for name, indices in (("center_error", center_candidates), ("eta_min", min_candidates),
                              ("eta_max", max_candidates), ("public_representative_error", public_candidates)):
            row.update(candidates_columns(name, indices, samples))
        summaries.append(row)
        values[w] = metrics
        checks.append({"w": w, "count": len(samples), "full_combinations": True,
                       "indices": True, "saved_eta_vs_recomposed": "all intersect",
                       "center_error_vs_direct_formula": "all intersect",
                       "reference_public_error": reference_check,
                       "source_width_budget_retained": True})
    all_rows = summaries + details
    display_fields = [(r, key) for r in all_rows for key in r if key.endswith("_display")]
    for row, key in display_fields:
        prefix = key.removesuffix("_display")
        digits = row[prefix + "_display_digits"]
        require(digits > 0 and row[key] == stable_display(Decimal(row[prefix + "_lower"]),
                Decimal(row[prefix + "_upper"]), digits)[0], "exported display is not endpoint-certified")
    report = {"weights": checks, "total_arrangements": len(details),
              "original_response_working_dps": sorted(response_dps), "original_lnr_working_dps": sorted(ratio_dps),
              "postprocess_dps": DPS, "outward_bound_significant_digits": BOUND_DIGITS,
              "display_fields_verified": len(display_fields),
              "minimum_display_significant_digits": min(r[k.removesuffix("_display") + "_display_digits"]
                                                         for r, k in display_fields),
              "max_saved_eta_width": str(max_eta_width),
              "input_uncertainty": "all saved intervals retained; no intersection used to narrow inputs; w=0 uses exact identity",
              "increased_precision": "100-digit postprocessing does not improve the original solve enclosures"}
    return summaries, details, report, values


def csv_text(rows):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()
