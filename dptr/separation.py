"""Finite-boundary separation of two substitution distances over a material box."""

import json
from pathlib import Path

from . import material, material_box
from .paths import data_path, read_json, require, require_empty_output


def _load():
    config = read_json(data_path("pair_separation/input.json"))
    require(config == {
        "interval_digits": 80, "minimum_gap": 34, "minimum_candidates": 4,
        "distances": [1, 9], "substitutions": 2, "relative_tolerance": ["0.01", "0.02"]
    }, "unexpected finite pair geometry or tolerances")
    return config


def _modes(iv, base, radius):
    """Enclose the growing-mode perturbation using the small material difference."""
    noise = iv.mpf([-1, 1]) * radius
    a, b, c, d = (iv.mpf(x) + noise for row in base for x in row)
    gap = iv.sqrt((a - d)**2 + 4*b*c)
    minus, plus = (a+d-gap)/2, (a+d+gap)/2
    h = (a-d+gap)/2
    require(0 < minus.a and minus.b < plus.a and plus.b < 1 and h.a > 0,
            "invalid baseline eigenbasis")
    x, y = b/h, c/h
    rho_m, rho_p = (1/iv.sqrt(1-lam**2) for lam in (minus, plus))
    qm = minus/(1+1/rho_m)
    qp = plus/(1+1/rho_p)

    # V = [[-x,1],[1,y]]. Each entry of 2 G1 - G0 has magnitude at most 3*radius.
    # H = V^-1 (2 G1 - G0) V diag(1/beta_minus,1/beta_plus).
    factor = 3*noise/(1+x*y)
    h11 = factor*(1+y)*(1+x)/minus
    h12 = factor*(1+y)**2/plus
    h21 = factor*(1+x)**2/minus
    h22 = factor*(1+x)*(1+y)/plus
    uv = h12*h21
    det = (1+h11)*(1+h22)-uv
    require((1+h11).a > 0 and (1+h22).a > 0 and det.a > 0, "singular modal transform")
    # Diagonals and off-diagonal product of diag(rho) [2(I+H)^(-1) - I].
    alpha = rho_m*(2/(1+h11-uv/(1+h22))-1)
    delta = rho_p*(2/(1+h22-uv/(1+h11))-1)
    bc = 4*rho_m*rho_p*uv/det**2
    require(alpha.a > 0 and delta.a > 0 and abs(bc).b < iv.mpf("0.000767").a,
            "modal coupling out of bounds")
    return dict(beta_minus=minus, beta_plus=plus, q_minus=qm, q_plus=qp, x=x, y=y,
                h11=h11, h12=h12, h21=h21, h22=h22, determinant=det,
                alpha=alpha, delta=delta, BC=bc)


def _block(iv, modes, distance):
    qm, qp = modes["q_minus"], modes["q_plus"]
    alpha, delta, bc = modes["alpha"], modes["delta"], modes["BC"]
    x, y = qm**(2*distance), qp**(2*distance)
    z = (qm/qp)**distance
    u, v = 1+alpha*(1-x), 1+delta*(1-y)
    n = (1+alpha)**2 - alpha**2*x + z*bc*(1-y)
    require(n.a > iv.mpf("4.2").b, "invalid numerator projection")
    # Expand the Schur complement before enclosing it. X/z = (qm*qp)^distance.
    f = ((qm*qp)**distance + 2*u*v + z*v**2 - bc*(1-x)*(1-y))/n
    s = (1+delta)**2 - delta**2*y - bc*f
    require(s.a > iv.mpf("4.9").b and s.b < iv.mpf("5.43").a,
            "invalid inverse response factor")
    return dict(nu_N=n, nu_D=n*s, F=f, S=s)


def _tails(iv, gap, length):
    """Recheck the uniform spectral bounds and evaluate both finite endpoint errors."""
    metrics, _, _, _, _ = material_box.calculate()
    errors = {}
    constants = {}
    for tag, power, decay, k, cu, kl, nu in (
        ("N", 5, "0.61", 3, "1.2", "3", "1.9"),
        ("D", 8, "0.14", 6, "1.5", "7.1", "3.7"),
    ):
        zeta, cu, kl, nu = map(iv.mpf, (decay, cu, kl, nu))
        for name, bound in (("power", power), ("zeta", zeta), ("K", k), ("Cu", cu),
                            ("Cv", 1), ("Kl", kl)):
            require(metrics[name+"_"+tag].b < bound, "spectral bound failed: "+name+"_"+tag)
        require(metrics[{"N": "n", "D": "d"}[tag]].a > nu, "replacement factor too small")
        cq = iv.mpf("6.5")
        tail = power*zeta**gap
        require(cq.a >= (4*k/nu).b and (cq*tail).b < 1
                and (2*kl*cq*tail/nu).b < 1 and (2*cu*cq*tail).b < 1
                and (2*cu*power*zeta**length).b < 1, "insufficient localization")
        # ||Pi|| <= 1+power. The middle segment has length zero or eight.
        projected = 1+power
        block_norm = k**2*(projected + power*zeta**8)
        errors[tag] = cu*block_norm*(2*projected*tail + tail**2)
        constants[tag] = dict(tail=tail, block_norm=block_norm, endpoint_error=errors[tag])
    e_n, e_d = errors["N"], errors["D"]
    require(e_n.b < iv.mpf("0.000199").a and e_d.b < iv.mpf("7e-25").a,
            "endpoint errors exceed bounds")
    shift = (e_d + iv.mpf("5.43")*e_n)/(iv.mpf("4.2")-e_n)
    require(shift.b < iv.mpf("0.00026").a, "insufficient boundary attenuation")
    return constants, shift


def _encode(values):
    if isinstance(values, dict):
        return {key: _encode(v) for key, v in values.items()}
    record = material_box.interval(values)
    material_box.validate_interval(record)
    return record


def compute():
    config = _load()
    box = read_json(data_path("material_box/input.json"))
    iv = material.MPIntervalContext()
    iv.dps = config["interval_digits"]
    g = config["minimum_gap"]
    length = (config["minimum_candidates"]+1)*(g+1)+1
    low, high = map(iv.mpf, config["relative_tolerance"])
    tails, shift = _tails(iv, g, length)
    modes = _modes(iv, box["base"], iv.mpf(box["radius"]))
    near, far = (_block(iv, modes, j) for j in config["distances"])
    delta, qp = modes["delta"], modes["q_plus"]
    t = (1-high)/(1+high)
    # Factor the shared material term before evaluating the two intervals.
    difference = (delta**2*((1-t)*(1+1/delta)**2 - (qp**2-t*qp**18))
                  - modes["BC"]*(near["F"]-t*far["F"]))
    margin = -difference - (1+t)*shift
    require(difference.b < iv.mpf("-0.0065").a and margin.a > iv.mpf("0.0059").b,
            "near and far response intervals may overlap")

    # Two separated substitutions. The endpoint terms use the minimum depth.
    zm, zp = iv.mpf("0.61"), iv.mpf("0.14")
    e2 = 284*zm**g + 556*zp**g + 12*zm**length + 24*zp**length
    # tanh(E2) <= E2. The slack also permits finite-precision evaluation.
    require(e2.b < iv.mpf("0.0000143").a and (low-e2).a > 0,
            "separated-pair representative failed")
    return {
        "scope": {"independent_closed_radius": box["radius"],
                  "minimum_gap": g, "minimum_layers_at_minimum_gap": length,
                  "minimum_candidates": config["minimum_candidates"],
                  "substitutions": 2, "relative_tolerance": config["relative_tolerance"],
                  "distances": config["distances"], "interval_digits": iv.dps},
        "modes": _encode(modes),
        "blocks": {"1": _encode(near), "9": _encode(far)},
        "endpoints": _encode(tails),
        "bounds": _encode(dict(inverse_ratio_threshold=t, principal_difference=difference,
                               inverse_factor_shift=shift, inverse_separation_margin=margin,
                               separated_log_halfwidth=e2, representative_slack=low-e2))
    }


def _status():
    return {"passed": True, "minimum_gap": 34, "minimum_candidates": 4,
            "minimum_layers_at_minimum_gap": 176, "tolerance": ["0.01", "0.02"],
            "uniform_cross_group_separation": True}


def reproduce(output_dir: Path):
    folder = require_empty_output(output_dir)
    with (folder/"separation.json").open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(compute(), stream, indent=2)
        stream.write("\n")
    return _status()


def check(data_dir: Path):
    require(read_json(data_dir/"separation.json") == compute(), "pair certificate mismatch")
    return _status()
