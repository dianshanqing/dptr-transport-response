"""Four source tables for Figures 1–2; no plotting framework or transport solve."""
from __future__ import annotations
import csv
import io
import json
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from itertools import combinations, product
from pathlib import Path
from . import material as model
from .paths import data_path, read_json, require, require_empty_output


def _read_inputs(response_data=None, precision_data=None):
    response_dir = data_path("response_arrangements") if response_data is None else Path(response_data)
    precision_dir = data_path("precision_windows") if precision_data is None else Path(precision_data)
    data = read_json(response_dir / "arrangements.json")
    with (precision_dir / "precision_grid.csv").open(encoding="utf-8-sig", newline="") as stream:
        grid = list(csv.DictReader(stream))
    return data, grid


def export(output_dir: Path, *, response_data=None, precision_data=None) -> dict:
    """Export source tables to an empty directory using explicitly selected inputs."""
    output_dir = require_empty_output(output_dir)
    data, grid = _read_inputs(response_data, precision_data)
    outputs = _origin_csv_bytes(_origin_selfcheck(data, grid))
    for name, content in outputs.items():
        with (output_dir / name).open("xb") as stream:
            stream.write(content)
    return {"passed": True, "tables": dict(zip(ORIGIN_FILES, [5, 5, 57, 152])),
            "validation": "180-digit independent enclosure and strict-boundary checks"}


def check(data_dir: Path, *, response_data=None, precision_data=None) -> dict:
    data_dir = Path(data_dir)
    # Check requested saved files before loading default dependencies.
    saved = {name: (data_dir / name).read_bytes() for name in ORIGIN_FILES}
    data, grid = _read_inputs(response_data, precision_data)
    outputs = _origin_csv_bytes(_origin_selfcheck(data, grid))
    require(saved == outputs, "figure source contents differ from certified inputs")
    return {"passed": True, "tables": dict(zip(ORIGIN_FILES, [5, 5, 57, 152]))}

ORIGIN_FILES = ("figure1a_response_bands.csv", "figure1b_errors.csv",
                "figure2a_precision_windows.csv", "figure2b_precision_margins.csv")
ORIGIN_METRICS = ("Ebar", "tanh_Ebar", "representative_margin", "decoder_min_margin",
                  "uniform_margin", "epsilon_lower", "epsilon_upper",
                  "epsilon_upper_capped", "uniform_epsilon_upper",
                  "uniform_epsilon_upper_capped")

def _origin_require(condition, message):
    if not condition:
        raise ArithmeticError("Origin check: " + message)


def _origin_selfcheck(data, grid, tables=None):
    """Independent checks of saved enclosures; never solve transport again."""
    _origin_require("_origin_tables" in globals(), "Origin export is not implemented")
    if tables is None:
        tables = _origin_tables(data, grid)
    _origin_require(tuple(tables) == ORIGIN_FILES, "four fixed table names")
    _origin_require([len(tables[n]) for n in ORIGIN_FILES] == [5, 5, 57, 152], "slice sizes")
    config = next(c for c in data["configs"] if c["L"] == 192 and c["g"] == 20)
    ctx = model.mp.mp.clone()
    ctx.dps = 180
    # Synthetic equality cases: the cap is closed only below the raw strict limit.
    for lower, upper, epsilon, expected in ((".01", ".03", ".01", False),
                                             (".01", ".03", ".03", False),
                                             (".01", ".2", ".2", False),
                                             (".01", ".21", ".2", True),
                                             (".02", ".02", ".02", False)):
        low, high, point = map(Decimal, (lower, upper, epsilon))
        _origin_require((low < point <= Decimal(".2") and point < high) == expected, "synthetic strict boundary")

    def bounds(record):
        return [ctx.mpf(record[k]) for k in ("lower", "upper")]

    def contains(row, prefix, values):
        lo, hi = ctx.mpf(row[prefix + "_lower"]), ctx.mpf(row[prefix + "_upper"])
        _origin_require(lo <= hi and all(lo <= x <= hi for x in values), prefix + " enclosure")
        _origin_require(lo <= ctx.mpf(row[prefix + "_display"]) <= hi, prefix + " display")

    for group, row_a, row_b in zip(config["weights"], tables[ORIGIN_FILES[0]], tables[ORIGIN_FILES[1]]):
        w, samples = group["w"], group["samples"]
        _origin_require(group["enumerated_exactly"] and group["band_certified"], "all-arrangement coverage")
        _origin_require({tuple(s["selected_slots"]) for s in samples} == set(combinations(range(8), w)),
                        "complete distinct combinations")
        _origin_require(len(samples) == group["sample_count"] == group["total_comb"], "sample count")
        saved = group["response_minimax"]
        _origin_require(saved["coverage"] == "actual_all_arrangements", "minimax coverage")
        for end in ("lower", "upper"):
            raw = [Decimal(s["lnp"][end]) for s in samples]
            _origin_require(Decimal(saved["log_min_response"][end]) == min(raw), "minimum source enclosure")
            _origin_require(Decimal(saved["log_max_response"][end]) == max(raw), "maximum source enclosure")
        for p0, logr, error in product(bounds(config["lnp0"]), bounds(config["lnr"]), bounds(group["E_w"])):
            central = w * logr
            offsets = {"center": central, "envelope_low": central - error,
                       "envelope_high": central + error,
                       "output_low": central - error + ctx.log(ctx.mpf(".95")),
                       "output_high": central + error + ctx.log(ctx.mpf("1.05"))}
            for name, value in offsets.items():
                for coordinate, point in (("ln_ratio", value), ("ln_response", p0 + value),
                                          ("ratio", ctx.exp(value)), ("response", ctx.exp(p0 + value))):
                    contains(row_a, coordinate + "_" + name, [point])
        if w == 0:
            for end in ("lower", "upper"):
                _origin_require(Decimal(samples[0]["lnp"][end]) == Decimal(config["lnp0"][end]), "shared baseline identity")
                _origin_require(Decimal(group["E_w"][end]) == Decimal(saved["optimal_relative_error"][end]) == 0,
                                "source exact zero identity")
            for name in ("actual_optimal_relative_error", "public_representative_worst_error", "tanh_Ew"):
                _origin_require(row_b[name + "_lower"] == row_b[name + "_upper"] == "0", "exact zero")
                _origin_require(row_b[name + "_log_plot"] == "" and row_b[name + "_zero"] == "1", "zero plot gap")
        else:
            minimum, maximum = bounds(saved["log_min_response"]), bounds(saved["log_max_response"])
            contains(row_b, "actual_optimal_relative_error", bounds(saved["optimal_relative_error"]))
            contains(row_b, "actual_optimal_relative_error",
                     [ctx.tanh((maximum[0] - minimum[1]) / 2), ctx.tanh((maximum[1] - minimum[0]) / 2)])
            p0, logr, err = bounds(config["lnp0"]), bounds(config["lnr"]), bounds(group["E_w"])
            log_r = [p0[0] + w * logr[0] - ctx.log(ctx.cosh(err[1])),
                     p0[1] + w * logr[1] - ctx.log(ctx.cosh(err[0]))]
            lowers, uppers = [], []
            for sample in samples:
                a, b = bounds(sample["lnp"])
                left, right = ctx.expm1(log_r[0] - b), ctx.expm1(log_r[1] - a)
                lowers.append(0 if left <= 0 <= right else min(abs(left), abs(right)))
                uppers.append(max(abs(left), abs(right)))
            contains(row_b, "public_representative_worst_error", [max(lowers), max(uppers)])
            # The same worst error can be obtained using only the two actual extrema.
            extrema_worst = max(abs(ctx.expm1(z - p)) for z in log_r for p in (minimum + maximum))
            contains(row_b, "public_representative_worst_error", [extrema_worst])
            contains(row_b, "tanh_Ew", [ctx.tanh(e) for e in err])
            _origin_require(Decimal(row_b["actual_optimal_relative_error_upper"]) <
                            Decimal(row_b["public_representative_worst_error_lower"]) <
                            Decimal(row_b["tanh_Ew_upper"]), "error ordering for this slice")
    index = {(r["L"], r["g"], r["k"], r["epsilon"]): r for r in grid}
    for name, budgets in ((ORIGIN_FILES[2], (1, 2, 4)), (ORIGIN_FILES[3], range(1, 9))):
        rows = tables[name]
        _origin_require({(int(r["g"]), int(r["k"])) for r in rows} ==
                        set(product(range(10, 29), budgets)), "complete grid slice")
        for row in rows:
            source = index[tuple(str(row[k]) for k in ("L", "g", "k", "epsilon"))]
            valid = source["pass_envelope"] == "1"
            _origin_require(int(row["budget_max"]) == int(row["M"]) // 2, "budget boundary")
            for key in source:
                if key.startswith("pass_") or key.startswith("window_") or key == "failure_reasons":
                    _origin_require(str(row[key]) == source[key], "preserved status/rule: " + key)
            for metric in ORIGIN_METRICS:
                if valid:
                    contains(row, metric, [ctx.mpf(source[metric + suffix]) for suffix in ("_lower", "_upper")])
                else:
                    _origin_require(all(row[metric + s] == "" for s in ("_lower", "_upper", "_display")), "invalid numeric gap")
            if not valid:
                _origin_require(any(json.loads(row["failure_reasons"]).values()), "invalid failure reason")
            if valid:
                lower = Decimal(source["epsilon_lower_upper"])
                upper = Decimal(source["uniform_epsilon_upper_lower"])
                capped = min(Decimal(".2"), upper)
                _origin_require(Decimal(row["conservative_lower_endpoint"]) >= lower, "conservative lower direction")
                _origin_require(Decimal(row["conservative_uniform_capped_upper_endpoint"]) <= capped, "conservative upper direction")
                _origin_require(row["conservative_capped_upper_inclusive"] == str(int(upper > Decimal(".2"))), "cap strictness")
                # Evaluate strict boundaries using exact source decimals, including equality.
                eligible = lambda e: lower < e <= Decimal(".2") and e < upper
                _origin_require(not eligible(lower) and not eligible(upper), "strict endpoints")
                if lower < Decimal(".2") < upper:
                    _origin_require(eligible(Decimal(".2")), "inclusive cap")
    return tables


def _origin_exact_decimal(binary):
    """Exact decimal value of an mpmath finite dyadic endpoint (no float)."""
    sign, mantissa, exponent, _ = binary
    if binary[3] < 0:
        raise ArithmeticError("Origin export requires finite endpoints")
    if not mantissa:
        return Decimal(0)
    if exponent >= 0:
        digits, exponent = str(mantissa << exponent), 0
    else:
        digits = str(mantissa * 5 ** (-exponent))
    return Decimal((sign, tuple(map(int, digits)), exponent))


def _origin_decimal(value, rounding):
    with localcontext() as context:
        context.prec = 32
        context.rounding = rounding
        result = +value
    return "0" if result == 0 else str(result)


def _origin_columns(row, name, lower, upper):
    """CSV bounds are outward rounded; display is only a plotting midpoint."""
    lo = _origin_decimal(lower, ROUND_FLOOR)
    hi = _origin_decimal(upper, ROUND_CEILING)
    with localcontext() as context:
        context.prec = 80
        midpoint = (Decimal(lo) + Decimal(hi)) / 2
        context.prec = 32
        midpoint = +midpoint
    row.update({name + "_lower": lo, name + "_upper": hi,
                name + "_display": "0" if midpoint == 0 else str(midpoint)})


def _origin_interval_columns(row, name, value):
    _origin_columns(row, name, *map(_origin_exact_decimal, value._mpi_))


def _origin_interval(iv, record):
    return iv.mpf([record["lower"], record["upper"]])


def _origin_maximum(iv, intervals):
    endpoints = [tuple(map(_origin_exact_decimal, value._mpi_)) for value in intervals]
    return iv.mpf([str(max(p[0] for p in endpoints)), str(max(p[1] for p in endpoints))])


def _origin_tables(data, grid):
    """Transform saved intervals only. No finite certificate or solver calls."""
    selected = [c for c in data["configs"] if c["L"] == 192 and c["g"] == 20]
    _origin_require(len(selected) == 1, "unique arrangement configuration")
    config = selected[0]
    _origin_require((config["M"], config["k"], config["epsilon"]) == (8, 4, "0.05"), "fixed configuration")
    _origin_require([g["w"] for g in config["weights"]] == list(range(5)), "ordered weights")
    iv = model.MPIntervalContext()
    iv.dps = 100
    p0, logr = (_origin_interval(iv, config[key]) for key in ("lnp0", "lnr"))
    epsilon = iv.mpf(config["epsilon"])
    tables = {name: [] for name in ORIGIN_FILES}
    common = {key: config[key] for key in ("L", "g", "M", "k", "epsilon")}
    common.update(n=2 * config["L"], budget_max=config["M"] // 2,
                  scope="one exact public noncommuting material pair; finite layout; every arrangement",
                  envelope_scope="whole closed material box; sufficient analytic envelope",
                  source_file="arrangements.json",
                  numeric_contract="lower/upper: outward decimal enclosures; display: plotting only")
    common.update({"pass_" + key: str(int(value)) for key, value in config["finite_certificate"]["status"].items()})
    for group in config["weights"]:
        w, error = group["w"], _origin_interval(iv, group["E_w"])
        central = w * logr
        row = dict(common, w=w, enumerated_exactly=str(int(group["enumerated_exactly"])),
                   sample_count=group["sample_count"], total_arrangements=group["total_comb"],
                   band_certified=str(int(group["band_certified"])),
                   main_coordinate="ln_ratio=ln(p/p0)",
                   band_definition="envelope=[C*exp(-Ew),C*exp(Ew)]; C=p0*r^w",
                   output_definition="certified outer interval containing all successful outputs=[(1-epsilon)*C*exp(-Ew),(1+epsilon)*C*exp(Ew)]")
        _origin_interval_columns(row, "Ew", error)
        offsets = {"center": central, "envelope_low": central - error,
                   "envelope_high": central + error,
                   "output_low": central - error + iv.ln(1 - epsilon),
                   "output_high": central + error + iv.ln(1 + epsilon)}
        for name, value in offsets.items():
            for coordinate, interval in (("ln_ratio", value), ("ln_response", p0 + value),
                                          ("ratio", iv.exp(value)), ("response", iv.exp(p0 + value))):
                _origin_interval_columns(row, coordinate + "_" + name, interval)
        tables[ORIGIN_FILES[0]].append(row)
        cosh_error = (iv.exp(error) + iv.exp(-error)) / 2
        log_rw = p0 + central - iv.ln(cosh_error)
        if w == 0:
            optimal = actual = bound = iv.mpf(0)
            log_rw = p0  # Shared baseline identity, not independent uncertain copies.
        else:
            optimal = _origin_interval(iv, group["response_minimax"]["optimal_relative_error"])
            actual = _origin_maximum(iv, [abs(iv.exp(log_rw - _origin_interval(iv, s["lnp"])) - 1)
                                           for s in group["samples"]])
            bound = (iv.exp(2 * error) - 1) / (iv.exp(2 * error) + 1)
        row = dict(common, w=w, enumerated_exactly=str(int(group["enumerated_exactly"])),
                   sample_count=group["sample_count"], total_arrangements=group["total_comb"],
                   error_scope="actual errors use complete fixed-material enumeration; tanh(Ew) is a uniform envelope bound",
                   optimal_definition="saved response_minimax: min_z max_x abs(z/p_x-1)",
                   public_definition="Rw=C/cosh(Ew); actual error=max_x abs(Rw/p_x-1)",
                   zero_plot_rule="exact zero has blank log_plot; no positive floor")
        _origin_interval_columns(row, "Ew", error)
        _origin_interval_columns(row, "log_Rw", log_rw)
        for name, value in (("actual_optimal_relative_error", optimal),
                            ("public_representative_worst_error", actual), ("tanh_Ew", bound)):
            _origin_interval_columns(row, name, value)
            row[name + "_zero"] = str(int(w == 0))
            row[name + "_log_plot"] = "" if w == 0 else row[name + "_display"]
        tables[ORIGIN_FILES[1]].append(row)
    chosen = [r for r in grid if r["L"] == "256" and r["epsilon"] == "0.02"
              and 10 <= int(r["g"]) <= 28 and 1 <= int(r["k"]) <= 8]
    _origin_require(len(chosen) == len({(r["g"], r["k"]) for r in chosen}) == 152, "unique saved grid slice")
    for source in sorted(chosen, key=lambda r: (int(r["k"]), int(r["g"]))):
        valid = source["pass_envelope"] == "1"
        row = {key: source[key] for key in ("L", "g", "M", "k", "epsilon")}
        row.update(n=2 * int(source["L"]), budget_max=int(source["M"]) // 2,
                   scope="whole closed material box; public finite layout; sufficient certificates only",
                   source_file="precision_grid.csv",
                   numeric_contract="lower/upper: outward decimal enclosures; display: plotting only",
                   status="envelope_valid" if valid else "invalid_envelope",
                   failure_reasons=source["failure_reasons"], worst_pair=source["worst_pair"])
        row.update({key: value for key, value in source.items() if key.startswith(("pass_", "window_"))})
        for metric in ORIGIN_METRICS:
            if valid:
                _origin_columns(row, metric, Decimal(source[metric + "_lower"]), Decimal(source[metric + "_upper"]))
            else:
                row.update({metric + suffix: "" for suffix in ("_lower", "_upper", "_display")})
        row.update(conservative_lower_endpoint="", conservative_uniform_upper_endpoint="",
                   conservative_uniform_capped_upper_endpoint="", conservative_capped_upper_inclusive="")
        if valid:
            # These are exact saved decimal conservative endpoints, not rounded midpoints.
            upper = Decimal(source["uniform_epsilon_upper_lower"])
            row.update(conservative_lower_endpoint=source["epsilon_lower_upper"],
                       conservative_uniform_upper_endpoint=source["uniform_epsilon_upper_lower"],
                       conservative_uniform_capped_upper_endpoint=str(min(Decimal(".2"), upper)),
                       conservative_capped_upper_inclusive=str(int(upper > Decimal(".2"))))
        row["plot_window_eligible"] = str(int(valid and source["window_uniform_nonempty"] == "True"))
        if int(source["k"]) in (1, 2, 4):
            tables[ORIGIN_FILES[2]].append(dict(row))
        tables[ORIGIN_FILES[3]].append(row)
    return tables


def _origin_csv_bytes(tables):
    outputs = {}
    for name, rows in tables.items():
        stream = io.StringIO(newline="")
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        outputs[name] = stream.getvalue().encode("utf-8")
    return outputs
