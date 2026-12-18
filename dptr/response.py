"""Certified fixed-material response enclosures and reproducible arrangement selection."""
from __future__ import annotations
import json
import math
import random
from decimal import Decimal
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import mpmath as mp
from . import material as robust
from .paths import data_path, read_json, require, require_empty_output

MATERIALS = (
    (("0.6007", "0.1493"), ("0.0504", "0.4494")),
    (("0.2992", "0.0756"), ("0.0245", "0.2258")),
)
DEFAULT_CONFIGS = (
    {"L": 96, "g": 12, "k": 3, "epsilon": "0.05", "enumeration_limit": 200},
    {"L": 192, "g": 20, "k": 4, "epsilon": "0.05", "enumeration_limit": 200},
    {"L": 512, "g": 24, "k": 9, "epsilon": "0.05",
     "weights": [0, 1, 3, 9], "enumeration_limit": 12, "max_samples": 12},
)


def default_input() -> dict:
    """Fixed materials, layout and sampling policy."""
    return json.loads(json.dumps({
        "materials_exact_decimal": MATERIALS,
        "response_definition": "h*=(I-P)^(-1)d; d is the one-step detection vector. p is the entry of h* at zero-based layer 0, group 0.",
        "configs": DEFAULT_CONFIGS,
        "base_seed": 20261019,
        "seed_formula": "base_seed + 1009*L + 9176*g + 37*w",
        "selection": {"default_enumeration_limit": 200, "default_max_samples": 12,
                      "default_weights": "all integer w from 0 through k",
                      "policy": "enumerate if total <= enumeration_limit or max_samples; otherwise near-left, near-right, evenly-spaced, then distinct seeded-random samples"},
        "solver_precision": {"start_dps": 60, "max_dps": 240, "target_width": "1e-30"},
        "postprocess_min_dps": 80,
    }))


def read_input(data_dir: Path) -> dict:
    inputs = read_json(Path(data_dir) / "input.json")
    require(inputs == default_input(), "response scientific inputs differ from the prescribed task")
    return inputs


def reproduce(output_dir: Path) -> dict:
    """Recompute all 242 prescribed arrangements into an empty directory."""
    output_dir = require_empty_output(output_dir)
    inputs = read_input(data_path("response_arrangements"))
    log_r = certify_log_r(**inputs["solver_precision"])
    rows = [_config_data({**config, "seed": inputs["base_seed"]}, log_r) for config in inputs["configs"]]
    data = {
        "schema_version": 2,
        "purpose": "Response enclosures by weight for fixed materials",
        "materials_exact_decimal": MATERIALS,
        "material_scope": "One fixed pair of noncommuting material matrices with exact decimal entries.",
        "response_definition": "h*=(I-P)^(-1)d; d is the one-step detection vector. p is the entry of h* at zero-based layer 0, group 0.",
        "eta_definition": "ln(p_x)-ln(p_0)-w ln(r)",
        "envelope_provenance": "Uniform spectral bounds and finite-layout gap criteria",
        "interval_output": "Exact decimal and native binary endpoints; midpoint is display only",
        "sampling_policy": "Enumerate up to and including the limit. Larger classes use boundary, evenly spaced and seeded random selections.",
        "generation_configs": inputs["configs"],
        "precision": {"start_dps": 60, "max_dps": 240, "target_log_width": "1e-30",
                      "rescaling": "exact positive dyadic point at each back-substitution step"},
        "mpmath_version": mp.__version__,
        "configs": rows,
        "max_enclosure_width": str(max(Decimal(row["max_enclosure_width"]) for row in rows)),
    }
    # Validate the JSON representation, where tuple matrices are stored as lists.
    data = json.loads(json.dumps(data))
    result = validate_data(data)
    with (output_dir / "arrangements.json").open("x", encoding="utf-8") as stream:
        json.dump(data, stream, ensure_ascii=False, indent=2)
        stream.write("\n")
    with (output_dir / "input.json").open("x", encoding="utf-8") as stream:
        json.dump(inputs, stream, ensure_ascii=False, indent=2)
        stream.write("\n")
    return result


def _native_fraction(raw):
    """Read only canonical finite mpmath dyadics, without lossy coercions."""
    require(isinstance(raw, (list, tuple)) and len(raw) == 4, "invalid native endpoint shape")
    sign, mantissa, exponent, bits = raw
    require(type(sign) is int and sign in (0, 1) and type(exponent) is int and type(bits) is int,
            "invalid native endpoint types")
    require(isinstance(mantissa, str) and mantissa.isascii() and mantissa.isdigit()
            and str(int(mantissa)) == mantissa, "invalid native mantissa")
    integer = int(mantissa)
    require(bits >= 0 and bits == integer.bit_length(), "nonfinite or incorrect native bit count")
    require((integer == 0 and (sign, exponent, bits) == (0, 0, 0))
            or (integer > 0 and integer % 2 == 1), "noncanonical native endpoint")
    return Fraction((-1 if sign else 1) * integer) * Fraction(2) ** exponent


def _validate_intervals(value, *, material_record=False):
    if isinstance(value, dict):
        if any(key in value for key in ("lower", "upper", "binary_endpoints", "width_upper", "midpoint")):
            required = {"lower", "upper", "native_lower", "native_upper"} if material_record else {
                "lower", "upper", "midpoint", "width_upper", "binary_endpoints"}
            require(required <= value.keys(), "missing mandatory native interval evidence")
            decimal = [Decimal(value[key]) for key in ("lower", "upper")]
            require(all(endpoint.is_finite() for endpoint in decimal), "nonfinite decimal endpoint")
            bounds = list(map(Fraction, decimal))
            if material_record:
                native = [_native_fraction([value['native_' + side][key] for key in
                                            ('sign', 'mantissa', 'exponent', 'bit_count')])
                          for side in ('lower', 'upper')]
                require(bounds[0] <= native[0] <= native[1] <= bounds[1], "material native enclosure mismatch")
            else:
                endpoints = value["binary_endpoints"]
                require(isinstance(endpoints, list) and len(endpoints) == 2, "two binary endpoints required")
                native = [_native_fraction(raw) for raw in endpoints]
                require(bounds == native and native[0] <= native[1], "decimal/native interval endpoint mismatch")
                width = Decimal(value["width_upper"])
                require(width.is_finite() and Fraction(width) >= native[1] - native[0],
                        "interval width does not cover its exact endpoints")
                require(Decimal(value["midpoint"]).is_finite(), "nonfinite display midpoint")
        for key, item in value.items():
            _validate_intervals(item, material_record=material_record or key == 'finite_certificate')
    elif isinstance(value, list):
        for item in value:
            _validate_intervals(item, material_record=material_record)


def _validate_solver_record(record, kind):
    require({'lower', 'upper', 'midpoint', 'width_upper', 'binary_endpoints', 'working_dps'} <= record.keys(),
            "missing mandatory solver interval evidence")
    policy = default_input()['solver_precision']
    schedule = tuple(_precision_schedule(policy['start_dps'], policy['max_dps']))
    require(type(record.get('working_dps')) is int and record['working_dps'] in schedule,
            "solver precision is outside the declared adaptive schedule")
    width = Decimal(record['width_upper'])
    require(width.is_finite() and 0 <= width <= Decimal(policy['target_width']),
            "solver enclosure exceeds the declared target width")
    require(Decimal(record['upper']) < 0, "physical logarithmic response or ratio must be negative")
    if kind == 'lnp':
        require(record.get('method') == 'interval block Thomas with positive point log scaling',
                "response solver method mismatch")
    else:
        require(record.get('material_scope') == 'fixed material pair with exact decimal entries', "ratio material scope mismatch")


def validate_data(data: dict) -> dict:
    """Verify exact interval endpoints, prescribed coverage and derived summaries."""
    require(data["materials_exact_decimal"] == json.loads(json.dumps(MATERIALS)), "material pair mismatch")
    require(len(data["configs"]) == len(DEFAULT_CONFIGS), "configuration count mismatch")
    require(data['precision'] == {"start_dps": 60, "max_dps": 240, "target_log_width": "1e-30",
                                 "rescaling": "exact positive dyadic point at each back-substitution step"},
            "saved solver precision policy mismatch")
    _validate_intervals(data)
    previous = mp.iv.dps
    total = 0
    try:
        for config, specification in zip(data["configs"], DEFAULT_CONFIGS):
            require(all(config[key] == specification[key] for key in ("L", "g", "k", "epsilon")),
                    "configuration mismatch")
            sites = list(range(config["g"] + 1, config["L"] - config["g"] - 1, config["g"] + 1))
            require(config["M"] == len(sites) and config["defect_slot_sites_zero_based"] == sites,
                    "candidate sites mismatch")
            expected_weights = list(specification.get("weights", range(specification["k"] + 1)))
            require([group["w"] for group in config["weights"]] == expected_weights, "weights mismatch")
            _validate_solver_record(config['lnp0'], 'lnp')
            _validate_solver_record(config['lnr'], 'lnr')
            max_width = max(Decimal(config['lnp0']['width_upper']), Decimal(config['lnr']['width_upper']))
            mp.iv.dps = max(80, config["lnp0"]["working_dps"], config["lnr"]["working_dps"])
            for group in config["weights"]:
                weight = group["w"]
                seed = int(specification.get("seed", 20261019)) + 1009 * config["L"] + 9176 * config["g"] + 37 * weight
                patterns = _select_patterns(len(sites), weight, specification.get("enumeration_limit", 200),
                                            specification.get("max_samples", 12), seed)
                require(group["seed"] == seed, "random seed mismatch")
                require([(tuple(s["selected_slots"]), s["pattern"]) for s in group["samples"]] == patterns,
                        "prescribed sample selection mismatch")
                count = len(patterns)
                require(group["sample_count"] == count and group["total_comb"] == math.comb(len(sites), weight),
                        "sample counts mismatch")
                require(group["enumerated_exactly"] == (count == math.comb(len(sites), weight)),
                        "coverage label mismatch")
                for sample in group["samples"]:
                    _validate_solver_record(sample['lnp'], 'lnp')
                    require(sample["defect_sites"] == [sites[i] for i in sample["selected_slots"]],
                            "defect sites mismatch")
                    require(sample["lnp0"] == config["lnp0"] and sample["lnr"] == config["lnr"],
                            "baseline or ratio mismatch")
                    residual = _residual_data(_as_interval(sample["lnp"]), _as_interval(config["lnp0"]),
                                              _as_interval(config["lnr"]), weight)
                    require(all(sample[key] == value for key, value in residual.items()), "residual mismatch")
                    max_width = max(max_width, Decimal(sample['eta']['width_upper']))
                require(group["E_w"] == _interval_dict(_public_envelope(config["L"], config["g"], weight)),
                        "analytic envelope mismatch")
                require(group["response_minimax"] == _sample_minimax([s["lnp"] for s in group["samples"]],
                                                                     group["enumerated_exactly"]),
                        "response extrema mismatch")
                total += count
            require(Decimal(config['max_enclosure_width']) == max_width, "configuration maximum width mismatch")
    finally:
        mp.iv.dps = previous
    require(total == 242, "expected 242 arrangements")
    require(Decimal(data['max_enclosure_width']) == max(Decimal(c['max_enclosure_width']) for c in data['configs']),
            "dataset maximum width mismatch")
    return {"passed": True, "configs": 3, "samples": total, "coverage": [42, 163, 37],
            "validation": "saved native endpoints, prescribed samples, residual and extrema arithmetic"}


def check(data_dir: Path) -> dict:
    """Validate saved records without recomputing the physical transport solves."""
    inputs = read_input(data_dir)
    data = read_json(Path(data_dir) / "arrangements.json")
    require(data["generation_configs"] == inputs["configs"], "saved response input/output mismatch")
    return validate_data(data)

def _raw_decimal(raw):
    """Exact decimal value of an mpmath binary endpoint, without rounding."""
    sign, mantissa, exponent, bit_count = raw
    if bit_count < 0:
        raise ArithmeticError("nonfinite interval endpoint")
    if not mantissa:
        return "0"
    prefix = "-" if sign else ""
    if exponent >= 0:
        return prefix + str(int(mantissa) << exponent)
    # m * 2**(-q) = (m * 5**q) * 10**(-q), exactly.
    return prefix + str(int(mantissa) * 5 ** (-exponent)) + "e" + str(exponent)


def _width_upper(value):
    return _raw_decimal((value.b - value.a)._mpi_[1])


def _interval_dict(value):
    lower, upper = (_raw_decimal(raw) for raw in value._mpi_)
    with mp.workdps(35):
        midpoint = mp.nstr((mp.mpf(lower) + mp.mpf(upper)) / 2, 25)
    return {"lower": lower, "upper": upper, "midpoint": midpoint,
            "width_upper": _width_upper(value),
            "binary_endpoints": [[int(s), str(m), int(e), int(b)]
                                 for s, m, e, b in value._mpi_]}


def _as_interval(value):
    return mp.iv.mpf([value["lower"], value["upper"]])


def _validate_profile(length, defect_sites):
    if isinstance(length, bool) or not isinstance(length, int) or length < 1:
        raise ValueError("length must be a positive integer")
    sites = tuple(defect_sites)
    if any(isinstance(i, bool) or not isinstance(i, int) or i < 0 or i >= length
           for i in sites):
        raise ValueError("defect sites must be zero-based integer layer indices")
    if len(set(sites)) != len(sites):
        raise ValueError("duplicate defect site")
    return frozenset(sites)


def _precision_schedule(start_dps, max_dps):
    if (not isinstance(start_dps, int) or not isinstance(max_dps, int)
            or start_dps < 15 or max_dps < start_dps):
        raise ValueError("require 15 <= start_dps <= max_dps")
    dps = start_dps
    while True:
        yield dps
        if dps == max_dps:
            break
        dps = min(2 * dps, max_dps)


def _positive_inverse(ctx, matrix):
    determinant = matrix[0, 0] * matrix[1, 1] - matrix[0, 1] * matrix[1, 0]
    if not determinant.a > 0:
        raise ArithmeticError("block determinant is not certified positive")
    result = robust.inverse2(ctx, matrix)
    if any(not value.a >= 0 for value in result):
        raise ArithmeticError("block inverse is not certified nonnegative")
    return result


def _log_response_once(length, selected):
    """Original backward equations via interval block Thomas, O(L) storage.

    D_i = I - (G_i/2) B_(i-1), B_i = D_i^(-1) G_i/2.
    Back-substitution is h_i = B_i h_(i+1), with h_(L+1) = (1,1).
    Each rescaling uses a positive dyadic endpoint to limit interval widening.
    """
    ctx = mp.iv
    halves = [ctx.matrix(table) / 2 for table in MATERIALS]
    factors = []
    for layer in range(length):
        half = halves[int(layer in selected)]
        reduced = ctx.eye(2) if not factors else ctx.eye(2) - half * factors[-1]
        factors.append(_positive_inverse(ctx, reduced) * half)
    vector, log_scale = ctx.ones(2, 1), ctx.mpf(0)
    for factor in reversed(factors):
        vector = factor * vector
        if any(not value.a > 0 for value in vector):
            raise ArithmeticError("response vector positivity was not certified")
        scale = vector[0].a  # Exact dyadic point; never rounded through float.
        vector = vector / scale
        log_scale += ctx.ln(scale)
    return log_scale + ctx.ln(vector[0])


def certify_log_response(length, defect_sites, *, start_dps=60, max_dps=240,
                         target_width="1e-30"):
    """Enclose log p for one exact public material profile, adaptively."""
    selected = _validate_profile(length, defect_sites)
    if not Decimal(str(target_width)).is_finite() or Decimal(str(target_width)) <= 0:
        raise ValueError("target_width must be positive and finite")
    previous = mp.iv.dps
    failures = []
    try:
        for dps in _precision_schedule(start_dps, max_dps):
            mp.iv.dps = dps
            try:
                value = _log_response_once(length, selected)
                width = _width_upper(value)
                if Decimal(width) <= Decimal(str(target_width)):
                    return {**_interval_dict(value), "working_dps": dps,
                            "method": "interval block Thomas with positive point log scaling"}
                failures.append(f"dps={dps}: width={width}")
            except ArithmeticError as exc:
                failures.append(f"dps={dps}: {exc}")
    finally:
        mp.iv.dps = previous
    raise ArithmeticError("response enclosure did not reach requested width; "
                          + "; ".join(failures))


def certify_log_r(*, start_dps=60, max_dps=240, target_width="1e-30"):
    """Enclose log(r) for the specified material pair."""
    previous = mp.iv.dps
    try:
        for dps in _precision_schedule(start_dps, max_dps):
            mp.iv.dps = dps
            ctx = mp.iv
            g0, g1 = (ctx.matrix(table) for table in MATERIALS)
            roots, projectors, _ = robust.spectral_data(ctx, g0)
            pd = robust.exterior2(ctx, projectors[0] + projectors[2])
            replacement = robust.transfer(ctx, g1)
            n = robust.trace(projectors[0] * replacement) / roots[0]
            d = (robust.trace(pd * robust.exterior2(ctx, replacement))
                 / (roots[0] * roots[2]))
            r = n / d
            if not (r.a > 0 and r.b < 1):
                continue
            value = ctx.ln(r)
            if Decimal(_width_upper(value)) <= Decimal(str(target_width)):
                return {**_interval_dict(value), "working_dps": dps,
                        "material_scope": "fixed material pair with exact decimal entries"}
    finally:
        mp.iv.dps = previous
    raise ArithmeticError("point log r enclosure did not reach requested width")


def _residual_data(log_px, log_p0, log_r, weight):
    if not isinstance(weight, int) or weight < 0:
        raise ValueError("weight must be a nonnegative integer")
    ctx = mp.iv
    px_width = log_px.b - log_px.a
    p0_width = log_p0.b - log_p0.a
    r_width = weight * (log_r.b - log_r.a)
    if weight == 0:
        if log_px._mpi_ != log_p0._mpi_:
            raise ValueError("zero-weight identity requires the same baseline enclosure")
        eta = log_ratio = ctx.mpf(0)
    else:
        log_ratio = log_px - log_p0
        eta = log_ratio - weight * log_r
    return {"eta": _interval_dict(eta), "log_ratio": _interval_dict(log_ratio),
            "error_contributions": {
                "log_px_width": _raw_decimal(px_width._mpi_[1]),
                "log_p0_width": _raw_decimal(p0_width._mpi_[1]),
                "weighted_log_r_width": _raw_decimal(r_width._mpi_[1]),
                "sum_widths_upper": _raw_decimal((px_width + p0_width + r_width)._mpi_[1]),
                "zero_identity_cancellation": weight == 0}}


def _public_envelope(length, guard, weight):
    ctx = mp.iv
    if not weight:
        return ctx.mpf(0)
    return ((103 * weight + 78) * ctx.mpf("0.61") ** guard
            + (200 * weight + 156) * ctx.mpf("0.14") ** guard
            + 12 * ctx.mpf("0.61") ** length + 24 * ctx.mpf("0.14") ** length)


def _select_patterns(count, weight, enumeration_limit, max_samples, seed):
    total = math.comb(count, weight)
    if total <= enumeration_limit or total <= max_samples:
        return [(tuple(p), "enumerated") for p in combinations(range(count), weight)]
    if max_samples < 3:
        raise ValueError("sampled groups require max_samples >= 3")
    chosen = {}
    chosen[tuple(range(weight))] = "near-left"
    chosen[tuple(range(count - weight, count))] = "near-right"
    evenly = ((count // 2,) if weight == 1 else
              tuple((i * (count - 1)) // (weight - 1) for i in range(weight)))
    chosen[evenly] = "evenly-spaced"
    rng = random.Random(seed)
    while len(chosen) < min(total, max_samples):
        candidate = tuple(sorted(rng.sample(range(count), weight)))
        chosen.setdefault(candidate, "seeded-random")
    return list(chosen.items())


def _hull(intervals):
    lower = min((entry["lower"] for entry in intervals), key=Decimal)
    upper = max((entry["upper"] for entry in intervals), key=Decimal)
    return _interval_dict(mp.iv.mpf([lower, upper]))


def _sample_minimax(log_responses, enumerated_exactly):
    """Enclose extrema and the minimax common representative of these samples.

    The extrema may be correlated. Interval evaluation is conservative and the
    known ordering log(b) >= log(a) removes only an impossible negative spread.
    A singleton has zero error exactly, even when its response is uncertain.
    """
    if not log_responses:
        raise ValueError("at least one response enclosure is required")
    ctx = mp.iv
    log_a = ctx.mpf([min((v["lower"] for v in log_responses), key=Decimal),
                    min((v["upper"] for v in log_responses), key=Decimal)])
    log_b = ctx.mpf([max((v["lower"] for v in log_responses), key=Decimal),
                    max((v["upper"] for v in log_responses), key=Decimal)])
    if len(log_responses) == 1:
        spread, error, log_representative = ctx.mpf(0), ctx.mpf(0), log_a
    else:
        spread = log_b - log_a
        if spread.b < 0:
            raise ArithmeticError("inconsistent response extrema")
        spread = ctx.mpf([max(ctx.mpf(0), spread.a), spread.b])
        error = robust._finite_tanh(ctx, spread / 2)
        error = ctx.mpf([max(ctx.mpf(0), error.a), min(ctx.mpf(1), error.b)])
        log_representative = log_a + ctx.ln(2) - ctx.log1p(ctx.exp(log_a - log_b))
    return {
        "coverage": "actual_all_arrangements" if enumerated_exactly else "sample_only",
        "sample_count": len(log_responses),
        "log_min_response": _interval_dict(log_a),
        "log_max_response": _interval_dict(log_b),
        "log_response_spread": _interval_dict(spread),
        "optimal_relative_error": _interval_dict(error),
        "log_optimal_representative": _interval_dict(log_representative),
        "error_formula": "tanh((log(b)-log(a))/2)",
        "representative_formula": "z=2ab/(a+b); log(z)=log(a)+log(2)-log1p(exp(log(a)-log(b)))",
        "interpretation": ("encloses the actual optimum over all arrangements of this weight"
                           if enumerated_exactly else
                           "optimum over the recorded samples of this weight"),
    }


def _config_data(config, log_r):
    length, guard, budget = config["L"], config["g"], config["k"]
    epsilon = str(config.get("epsilon", "0.05"))
    if not hasattr(robust, "finite_layout_certificate"):
        raise RuntimeError("finite_layout_certificate is required before dataset generation")
    certificate = robust.finite_layout_certificate(length, guard, budget, epsilon, dps=60)
    if not certificate["layout"]["valid"]:
        raise ValueError("invalid finite guarded layout or sparse budget")
    sites = tuple(range(guard + 1, length - guard - 1, guard + 1))
    count = len(sites)
    if count != certificate["layout"]["M"]:
        raise AssertionError("layout slot count disagrees with independent certificate")
    weights = tuple(config.get("weights", range(budget + 1)))
    if not weights or len(set(weights)) != len(weights) or any(
            not isinstance(w, int) or w < 0 or w > budget for w in weights):
        raise ValueError("weights must be distinct integers in [0,k]")
    log_p0 = certify_log_response(length, [])
    all_weights = []
    max_width = max(Decimal(log_p0["width_upper"]), Decimal(log_r["width_upper"]))
    interval_dps = max(80, log_p0["working_dps"], log_r["working_dps"])
    for weight in weights:
        seed = int(config.get("seed", 20261019)) + 1009 * length + 9176 * guard + 37 * weight
        patterns = _select_patterns(count, weight, int(config.get("enumeration_limit", 200)),
                                    int(config.get("max_samples", 12)), seed)
        samples = []
        for selected_slots, pattern in patterns:
            defect_sites = [sites[i] for i in selected_slots]
            log_px = log_p0 if not weight else certify_log_response(length, defect_sites)
            previous = mp.iv.dps
            try:
                mp.iv.dps = max(interval_dps, log_px["working_dps"])
                residual = _residual_data(_as_interval(log_px), _as_interval(log_p0),
                                          _as_interval(log_r), weight)
            finally:
                mp.iv.dps = previous
            max_width = max(max_width, Decimal(residual["eta"]["width_upper"]))
            samples.append({"selected_slots": list(selected_slots),
                            "defect_sites": defect_sites, "pattern": pattern,
                            "lnp": log_px, "lnp0": log_p0, "lnr": log_r, **residual})
        previous = mp.iv.dps
        try:
            mp.iv.dps = interval_dps
            envelope = _public_envelope(length, guard, weight)
            centre = weight * _as_interval(log_r)
            band = centre + mp.iv.mpf([-1, 1]) * envelope.b
            band_valid = not weight or all(certificate["status"][key] for key in
                         ("physical", "spectral", "layout_budget", "localization", "envelope"))
            if band_valid:
                for sample in samples:
                    eta = _as_interval(sample["eta"])
                    if not (eta.a >= -envelope.b and eta.b <= envelope.b):
                        raise ArithmeticError("sample residual is not wholly inside its certified band")
            all_weights.append({
                "w": weight, "E_w": _interval_dict(envelope), "band_certified": band_valid,
                "certified_log_ratio_band": _interval_dict(band) if band_valid else None,
                "diagnostic_formula_log_ratio_band": _interval_dict(band),
                "sample_count": len(samples), "total_comb": math.comb(count, weight),
                "enumerated_exactly": len(samples) == math.comb(count, weight),
                "extrema_coverage": ("all arrangements" if len(samples) == math.comb(count, weight)
                                     else "sampled arrangements only"),
                "sampled_response_log_hull": _hull([s["lnp"] for s in samples]),
                "sampled_log_ratio_hull": _hull([s["log_ratio"] for s in samples]),
                "sampled_eta_hull": _hull([s["eta"] for s in samples]),
                "response_minimax": _sample_minimax([s["lnp"] for s in samples],
                                                     len(samples) == math.comb(count, weight)),
                "seed": seed, "samples": samples})
        finally:
            mp.iv.dps = previous
    return {"L": length, "g": guard, "M": count, "k": budget, "epsilon": epsilon,
            "defect_slot_sites_zero_based": list(sites), "finite_certificate": certificate,
            "lnp0": log_p0, "lnr": log_r, "weights": all_weights,
            "max_enclosure_width": str(max_width)}


def run_checks():
    """Check boundary orientation, residual weighting and output handling."""
    def exact_dense_response(labels):
        # Independent Fraction Gaussian elimination of the physical equations;
        # no block reduction, spectral projector, or floating arithmetic.
        length = len(labels)
        n = 2 * length
        matrix = [[Fraction(int(i == j)) for j in range(n)]
                  + [Fraction(0)] for i in range(n)]
        for layer, label in enumerate(labels):
            table = MATERIALS[label]
            for row in range(2):
                for col in range(2):
                    value = Fraction(table[row][col]) / 2
                    if layer:
                        matrix[2 * layer + row][2 * (layer - 1) + col] -= value
                    if layer + 1 < length:
                        matrix[2 * layer + row][2 * (layer + 1) + col] -= value
                    else:
                        matrix[2 * layer + row][-1] += value
        for col in range(n):
            pivot = next(row for row in range(col, n) if matrix[row][col])
            matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
            scale = matrix[col][col]
            matrix[col] = [value / scale for value in matrix[col]]
            for row in range(n):
                if row != col:
                    scale = matrix[row][col]
                    matrix[row] = [a - scale * b
                                   for a, b in zip(matrix[row], matrix[col])]
        return matrix[0][-1]

    cases = 0
    for length in range(1, 5):
        for labels in product((0, 1), repeat=length):
            exact = exact_dense_response(labels)
            response = certify_log_response(
                length, [i for i, label in enumerate(labels) if label],
                start_dps=40, max_dps=120, target_width="1e-25")
            with mp.workdps(150):
                expected = mp.log(mp.mpf(exact.numerator) / exact.denominator)
                require(mp.mpf(response["lower"]) <= expected <= mp.mpf(response["upper"]), 'numerical verification failed')
                require(mp.mpf(response["width_upper"]) < mp.mpf("1e-25"), 'numerical verification failed')
            cases += 1
    require(exact_dense_response((0,)) == Fraction(3, 8), 'numerical verification failed')
    require(exact_dense_response((1,)) == Fraction(937, 5000), 'numerical verification failed')

    iv = mp.iv
    old_dps = iv.dps
    try:
        iv.dps = 50
        residual = _residual_data(iv.mpf(["-10.1", "-10"]),
                                  iv.mpf(["-3.02", "-3"]),
                                  iv.mpf(["-0.701", "-0.700"]), 7)
        with mp.workdps(80):
            require(mp.mpf(residual["eta"]["lower"]) <= mp.mpf("-2.2"), 'numerical verification failed')
            require(mp.mpf(residual["eta"]["upper"]) >= mp.mpf("-2.073"), 'numerical verification failed')
            terms = residual["error_contributions"]
            require(abs(mp.mpf(terms["weighted_log_r_width"]) - mp.mpf("0.007")) < mp.mpf("1e-45"), 'numerical verification failed')
            require(mp.mpf(terms["sum_widths_upper"]) >= mp.mpf("0.127"), 'numerical verification failed')
        zero = iv.mpf(["-3.02", "-3"])
        result = _residual_data(zero, zero, iv.mpf([-1, 0]), 0)
        require(result["eta"]["lower"] == result["eta"]["upper"] == "0", 'numerical verification failed')
        require(result["error_contributions"]["weighted_log_r_width"] == "0", 'numerical verification failed')
    finally:
        iv.dps = old_dps

    for length, sites in ((0, []), (4, [4]), (4, [-1]), (4, [1, 1])):
        try:
            certify_log_response(length, sites)
        except (ValueError, TypeError):
            pass
        else:
            raise AssertionError("invalid physical profile was accepted")
    try:
        certify_log_response(4, [1], start_dps=15, max_dps=15,
                             target_width="1e-100")
    except ArithmeticError:
        pass
    else:
        raise AssertionError("insufficient precision was accepted")
    reference_r = certify_log_r()
    previous = iv.dps
    try:
        iv.dps = 80
        base = certify_log_response(256, [])
        defect = certify_log_response(256, [101])
        residual = _residual_data(_as_interval(defect), _as_interval(base),
                                  _as_interval(reference_r), 1)
        eta = _as_interval(residual["eta"])
        envelope = _public_envelope(256, 100, 1)
        require(eta.a >= -envelope.b and eta.b <= envelope.b, 'numerical verification failed')
    finally:
        iv.dps = previous
    enumerated = _select_patterns(8, 4, 200, 12, 123)
    sampled = _select_patterns(19, 9, 12, 12, 123)
    require(len(enumerated) == 70 and len(sampled) == 12, 'numerical verification failed')
    require(sampled == _select_patterns(19, 9, 12, 12, 123), 'numerical verification failed')
    require(len(set(pattern for pattern, _ in sampled)) == 12, 'numerical verification failed')
    previous = iv.dps
    try:
        iv.dps = 80
        known = _sample_minimax([_interval_dict(iv.mpf(0)),
                                _interval_dict(iv.ln(iv.mpf(3)))], True)
        require(_as_interval(known["optimal_relative_error"]).a <= iv.mpf(".5"), 'numerical verification failed')
        require(_as_interval(known["optimal_relative_error"]).b >= iv.mpf(".5"), 'numerical verification failed')
        representative = iv.exp(_as_interval(known["log_optimal_representative"]))
        require(representative.a <= iv.mpf("1.5") <= representative.b, 'numerical verification failed')
        require(known["coverage"] == "actual_all_arrangements", 'numerical verification failed')
        singleton_log = _interval_dict(iv.mpf(["-1001", "-1000"]))
        singleton = _sample_minimax([singleton_log], False)
        require(singleton["optimal_relative_error"]["lower"] == "0", 'numerical verification failed')
        require(singleton["optimal_relative_error"]["upper"] == "0", 'numerical verification failed')
        require(singleton["log_optimal_representative"] == singleton_log, 'numerical verification failed')
        require(singleton["coverage"] == "sample_only", 'numerical verification failed')
        uncertain_equal = _sample_minimax([singleton_log, singleton_log], False)
        require(uncertain_equal["optimal_relative_error"]["lower"] == "0", 'numerical verification failed')
        require(Decimal(uncertain_equal["optimal_relative_error"]["upper"]) > 0, 'numerical verification failed')
    finally:
        iv.dps = previous
    if hasattr(robust, "finite_layout_certificate"):
        zero_only = _config_data({"L": 32, "g": 8, "k": 1, "weights": [0]}, reference_r)
        require(Decimal(zero_only["max_enclosure_width"]) > 0, "baseline uncertainty was omitted")
        diagnostic = _config_data({"L": 20, "g": 2, "k": 2,
                                   "weights": [1], "enumeration_limit": 200}, reference_r)
        require(not diagnostic["weights"][0]["band_certified"], 'numerical verification failed')
        require(diagnostic["weights"][0]["certified_log_ratio_band"] is None, 'numerical verification failed')
    return {"passed": True, "exact_fraction_profiles": cases,
            "checks": ["dense original equations", "one-layer values",
                       "w-amplified r error", "zero identity", "bad inputs",
                       "precision failure",
                       "spectral r versus physical response", "sampling coverage",
                       "zero-only width", "uncertified layout labeling",
                       "known minimax pair", "singleton and overlapping extrema"]}
