"""Finite-layout sufficient certificates over the published 4,818-point grid."""
from __future__ import annotations
import csv
import json
from pathlib import Path
from . import material as model
from .paths import data_path, read_json, require, require_empty_output


def default_input() -> dict:
    return {"interval_dps": 60,
            "material_scope": "closed independent entrywise material box of radius 0.001 around BASE in dptr.material",
            "points": [{"L": length, "g": guard, "k": budget, "epsilon": epsilon}
                       for length, guard, budget, epsilon in scan_points()]}


def read_input(data_dir: Path) -> dict:
    inputs = read_json(Path(data_dir) / "input.json")
    require(inputs == default_input(), "precision-grid inputs differ from the prescribed task")
    return inputs


def reproduce(output_dir: Path) -> dict:
    """Recompute the full prescribed grid, retaining every native certificate."""
    output_dir = require_empty_output(output_dir)
    inputs = read_input(data_path("precision_windows"))
    core = model.interval_certificate()
    rows = []
    with (output_dir / "certificates.jsonl").open("x", encoding="utf-8") as stream:
        for point in inputs["points"]:
            length, guard, budget, epsilon = (point[key] for key in ("L", "g", "k", "epsilon"))
            certificate = model.finite_layout_certificate(length, guard, budget, epsilon, dps=inputs["interval_dps"])
            rows.append(flatten(length, guard, budget, epsilon, certificate))
            stream.write(json.dumps({"L": length, "g": guard, "k": budget, "epsilon": epsilon,
                                     "certificate": certificate}, separators=(",", ":")) + "\n")
    fieldnames = list(dict.fromkeys(key for row in rows for key in row))
    with (output_dir / "precision_grid.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    metadata = {
        "scope": "Uniform closed material box; sufficient certificates; failure does not prove impossibility",
        "interval_dps": 60,
        "grid_definition": "scan_points() in dptr.precision; exact parameter tuples retained in certificates.jsonl",
        "interval_certificate": core,
        "original_theorem_window": theorem_window(core),
        "representation_certificate": model.representation_certificate(),
        "rows": len(rows),
        "uniform_equivalence_passes": sum(row["pass_uniform_equivalence"] for row in rows),
    }
    with (output_dir / "certificates.json").open("x", encoding="utf-8") as stream:
        json.dump(metadata, stream, indent=2)
        stream.write("\n")
    with (output_dir / "input.json").open("x", encoding="utf-8") as stream:
        json.dump(inputs, stream, indent=2)
        stream.write("\n")
    return check(output_dir)


def _check_native(value):
    if isinstance(value, dict):
        if "lower" in value and "upper" in value:
            require("native_lower" in value and "native_upper" in value, "missing native precision endpoints")
            from fractions import Fraction
            from decimal import Decimal
            endpoints = []
            for side in ("lower", "upper"):
                record = value["native_" + side]
                sign, mantissa, exponent, bits = (record[k] for k in ("sign", "mantissa", "exponent", "bit_count"))
                require(sign in (0, 1) and int(mantissa) >= 0 and bits == int(mantissa).bit_length(),
                        "invalid native endpoint encoding")
                endpoints.append(Fraction((-1 if sign else 1) * int(mantissa)) * Fraction(2) ** exponent)
            require(Fraction(Decimal(value["lower"])) <= endpoints[0] <= endpoints[1]
                    <= Fraction(Decimal(value["upper"])), "native endpoint outside outward decimal bounds")
        for item in value.values():
            _check_native(item)
    elif isinstance(value, list):
        for item in value:
            _check_native(item)


def check(data_dir: Path) -> dict:
    """Validate all saved grid points and CSV projections, with no numerical solves."""
    data_dir = Path(data_dir)
    inputs = read_input(data_dir)
    metadata = read_json(data_dir / "certificates.json")
    require(type(metadata.get('interval_dps')) is int and metadata['interval_dps'] == inputs['interval_dps'],
            "precision metadata/input working precision mismatch")
    with (data_dir / "precision_grid.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    with (data_dir / "certificates.jsonl").open(encoding="utf-8") as stream:
        records = [json.loads(line) for line in stream]
    expected = scan_points()
    require(len(records) == len(rows) == len(expected) == metadata["rows"] == 4818, "grid size mismatch")
    require([(r["L"], r["g"], r["k"], r["epsilon"]) for r in records] == expected, "grid points mismatch")
    require([{key: r[key] for key in ("L", "g", "k", "epsilon")} for r in records] == inputs["points"],
            "saved precision input/output mismatch")
    passes = 0
    for row, record in zip(rows, records):
        certificate = record["certificate"]
        parameters = certificate.get('parameters')
        expected_parameters = {'length': record['L'], 'guard': record['g'], 'budget': record['k'],
                               'epsilon': record['epsilon'], 'dps': inputs['interval_dps']}
        require(isinstance(parameters, dict) and parameters == expected_parameters
                and all(type(parameters[key]) is int for key in ('length', 'guard', 'budget', 'dps')),
                "nested certificate parameters differ from the actual grid input")
        _check_native(certificate)
        flat = flatten(record["L"], record["g"], record["k"], record["epsilon"], certificate)
        require(all(row.get(key) == str(value) for key, value in flat.items()), "CSV certificate mismatch")
        require(all(value == "" for key, value in row.items() if key not in flat), "unexpected CSV field")
        passes += int(row["pass_uniform_equivalence"])
    require(passes == metadata["uniform_equivalence_passes"] == 1043, "pass count mismatch")
    return {"passed": True, "grid_points": len(rows), "uniform_equivalence_passes": passes,
            "validation": "complete saved point set, native endpoint encodings and CSV projections"}

def scan_points():
    points = set()
    depths = (32, 48, 64, 80, 96, 128, 192, 256, 512, 1024, 4096, 100000)
    guards = (0, 4, 8, 9, 10, 12, 14, 16, 18, 19, 20, 22, 24, 28, 34, 40)
    for length in depths:
        for guard in guards:
            maximum = max(0, ((length - guard - 2) // (guard + 1)) // 2)
            for budget in sorted({1, 2, 4, 8, 16, maximum} - {0}):
                if budget <= maximum or budget == 1:
                    for epsilon in ("0.02", "0.05", "0.1", "0.2"):
                        points.add((length, guard, budget, epsilon))
    # A compact regular slice for the second preview; invalid budgets retained.
    for guard in range(10, 29):
        for budget in range(1, 9):
            points.add((256, guard, budget, "0.02"))
    # Small-depth boundary search for the explicitly requested uniform window.
    for length in range(4, 81):
        for guard in range((length - 4) // 3 + 1):
            if (length - guard - 2) // (guard + 1) >= 2:
                for epsilon in ("0.02", "0.2"):
                    points.add((length, guard, 1, epsilon))
    return sorted(points)


def flatten(length, guard, budget, epsilon, certificate):
    row = dict(L=length, g=guard, k=budget, epsilon=epsilon,
               M=certificate["layout"]["M"])
    for key, value in certificate["status"].items():
        row["pass_" + key] = int(bool(value))
    row["failure_reasons"] = json.dumps(certificate["failure_reasons"], ensure_ascii=True, separators=(",", ":"))
    for group in ("metrics", "window"):
        for key, value in certificate[group].items():
            if isinstance(value, dict) and "lower" in value:
                row[key + "_lower"] = value["lower"]
                row[key + "_upper"] = value["upper"]
            elif isinstance(value, (bool, int, float, str)):
                row[group + "_" + key] = value
    row["worst_pair"] = json.dumps(certificate["decoder"].get("worst_pair"))
    # Retain every prerequisite and its interval margin, without another report.
    row["localization_conditions"] = json.dumps(
        certificate.get("localization_checks", {}),
        ensure_ascii=True, separators=(",", ":"))
    return row


def theorem_window(core):
    """Endpoint margins imply the entire original all-depth epsilon window."""
    iv = model.MPIntervalContext()
    iv.dps = 60
    precise = iv.mpf([part.strip() for part in core["envelope_L0_monotone_upper"][1:-1].split(",")])
    data = {}
    for name, ebar in (("coarse_Ebar_lt_0_02", iv.mpf(".02")),
                       ("monotone_Ebar_le_F_L0", precise)):
        representative = iv.mpf(".02") - model._finite_tanh(iv, ebar)
        decoder = -iv.ln(iv.mpf(".62")) - 2 * ebar - iv.ln(iv.mpf("1.5"))
        if not representative.a > 0 or not decoder.a > 0:
            raise ArithmeticError("Original all-depth precision window was not certified")
        data[name] = {key: model._finite_interval_record(iv, value) for key, value in
                      (("Ebar_upper_bound", ebar), ("representative_margin_at_0_02", representative),
                       ("uniform_decoder_log_margin_at_0_2", decoder))}
    return dict(scope="Every L>=100000 with original logarithmic guard and every allowed k; 0.02<=epsilon<=0.2",
                endpoint_monotonicity="Representative margin increases and decoder margin decreases with epsilon",
                margins=data)
