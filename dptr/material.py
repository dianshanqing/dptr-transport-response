"""Shared material, transfer and finite-layout certification kernels.

The entrywise radius is 0.001 around G and G/2. All eight entries vary
independently. Numerical kernels are shared by whole-box and finite-layout
certification. Importing this module performs no computation or file I/O.
"""
from __future__ import annotations
from decimal import Decimal, InvalidOperation, localcontext
from functools import lru_cache
from itertools import combinations
import mpmath as mp
from mpmath.ctx_iv import MPIntervalContext

PAIRS = tuple(combinations(range(4), 2))
BASE = (("0.6", "0.15"), ("0.05", "0.45"))



def inverse2(ctx, a, *, observer=None):
    det = a[0, 0] * a[1, 1] - a[0, 1] * a[1, 0]
    if hasattr(det, '_mpi_'):
        if det.a <= 0 and det.b >= 0:
            raise ValueError("Matrix determinant interval contains zero")
    elif det == 0:
        raise ValueError("Matrix is singular")
    if observer is not None:
        observer('inverse', det)
    return ctx.matrix([[a[1, 1] / det, -a[0, 1] / det],
                       [-a[1, 0] / det, a[0, 0] / det]])


def transfer(ctx, g, *, observer=None):
    gi = inverse2(ctx, g, observer=observer)
    out = ctx.matrix(4)
    for i in range(2):
        for j in range(2):
            out[i, j] = 2 * gi[i, j]
        out[i, i + 2] = -1
        out[i + 2, i] = 1
    return out


def exterior2(ctx, a):
    return ctx.matrix([[a[i, k] * a[j, ell] - a[i, ell] * a[j, k]
                        for k, ell in PAIRS] for i, j in PAIRS])


def trace(a):
    return sum(a[i, i] for i in range(a.rows))


def frobenius(ctx, a, *, observer=None):
    radicand = sum(x ** 2 for x in a)
    if observer is not None:
        observer('norm', radicand)
    return ctx.sqrt(radicand)


def spectral_data(ctx, g):
    a, b, c, d = g[0, 0], g[0, 1], g[1, 0], g[1, 1]
    disc = ctx.sqrt((a - d) ** 2 + 4 * b * c)
    bp, bm = (a + d + disc) / 2, (a + d - disc) / 2
    pm = (bp * ctx.eye(2) - g) / disc
    pp = (g - bm * ctx.eye(2)) / disc
    roots, projectors = [], []
    for beta, group_projector in ((bm, pm), (bp, pp)):
        z = ctx.sqrt(1 - beta ** 2)
        q, big = beta / (1 + z), (1 + z) / beta
        gap = 2 * z / beta
        for root, other, denom in ((big, q, gap), (q, big, -gap)):
            p = ctx.matrix(4)
            for i in range(2):
                for j in range(2):
                    v = group_projector[i, j] / denom
                    p[i, j] = root * v
                    p[i, j + 2] = -v
                    p[i + 2, j] = v
                    p[i + 2, j + 2] = -other * v
            roots.append(root)
            projectors.append(p)
    # Order is R_minus, q_minus, R_plus, q_plus.
    return roots, projectors, (bp, bm)


def assert_interval(value, lower=None, upper=None, *, ctx=None):
    """Explicit strict endpoint checks, also active under optimized Python."""
    iv = ctx if ctx is not None else value.ctx
    if lower is not None and not value.a > iv.mpf(str(lower)).b:
        raise ValueError(f"Interval lower bound is not strictly greater than {lower}: {value}")
    if upper is not None and not value.b < iv.mpf(str(upper)).a:
        raise ValueError(f"Interval upper bound is not strictly less than {upper}: {value}")



def interval_certificate_data(*, observer=None):
    iv = MPIntervalContext()

    def checked(value, lower=None, upper=None):
        assert_interval(value, lower, upper, ctx=iv)
        if observer is not None:
            observer('bound', value, lower, upper)
    iv.dps = 60
    radius = iv.mpf('0.001')
    noise = iv.mpf([-1, 1]) * radius
    g0 = iv.matrix([[iv.mpf(v) + noise for v in row] for row in BASE])
    g1 = iv.matrix([[iv.mpf(v) / 2 + noise for v in row] for row in BASE])
    for g in (g0, g1):
        for x in g:
            checked(x, '0.023')
        for i in range(2):
            checked(sum((g[i, j] for j in range(2))), upper='0.76')
        checked(g[0, 0] * g[1, 1] - g[0, 1] * g[1, 0], '0.06')
    for i in range(2):
        for j in range(2):
            checked(g0[i, j] - g1[i, j], '0')
    roots, ps, betas = spectral_data(iv, g0)
    rm, qm, rp, qp = roots
    pn = ps[0]
    exterior_projectors = {pair: exterior2(iv, ps[pair[0]] + ps[pair[1]]) for pair in combinations(range(4), 2)}
    pd = exterior_projectors[0, 2]
    dn = transfer(iv, g1, observer=observer) / rm
    dd = exterior2(iv, transfer(iv, g1, observer=observer)) / (rm * rp)
    un, vn = (iv.matrix([[-1, 1, 0, 0]]), iv.matrix([0, 1, 0, 0]))
    ud, vd = (iv.matrix([[1, 0, 0, 0, 0, 0]]), iv.matrix([1, 0, 0, 0, 0, 0]))
    cn, cd = ((un * pn * vn)[0], (ud * pd * vd)[0])
    n, d = (trace(pn * dn), trace(pd * dd))
    metrics = {'beta_plus': betas[0], 'beta_minus': betas[1], 'c_N': cn, 'c_D': cd, 'n': n, 'd': d, 'r': n / d, 'zeta_N': rp / rm, 'zeta_D': qp / rp, 'power_N': sum((frobenius(iv, ps[j], observer=observer) for j in (1, 2, 3))), 'power_D': sum((frobenius(iv, p, observer=observer) for pair, p in exterior_projectors.items() if pair != (0, 2)))}
    for label, p, defect, u, v, c in (('N', pn, dn, un, vn, cn), ('D', pd, dd, ud, vd, cd)):
        pvnorm = frobenius(iv, p * v, observer=observer)
        metrics['K_' + label] = frobenius(iv, defect, observer=observer)
        metrics['Kl_' + label] = frobenius(iv, p * defect, observer=observer)
        metrics['Cu_' + label] = frobenius(iv, u, observer=observer) * pvnorm / c
        metrics['Cv_' + label] = frobenius(iv, v, observer=observer) / pvnorm
    bounds = {'c_N': ('1.47', None), 'c_D': ('1.05', None), 'n': ('1.9', '2.3'), 'd': ('3.7', '6.1'), 'r': ('0.31', '0.62'), 'zeta_N': (None, '0.61'), 'zeta_D': (None, '0.14'), 'power_N': (None, '5'), 'power_D': (None, '8'), 'K_N': (None, '3'), 'Kl_N': (None, '3'), 'Cu_N': (None, '1.2'), 'Cv_N': (None, '1'), 'K_D': (None, '6'), 'Kl_D': (None, '7.1'), 'Cu_D': (None, '1.5'), 'Cv_D': (None, '1')}
    for key, (lo, hi) in bounds.items():
        checked(metrics[key], lo, hi)
    alpha = iv.ln((1 + iv.sqrt(1 - ((21 + iv.sqrt(21)) / 40) ** 2)) / ((21 + iv.sqrt(21)) / 40))
    checked(alpha, '1.017', '1.018')
    checked(-3 * iv.ln(iv.mpf('0.61')) / alpha, '1.45')
    checked(-3 * iv.ln(iv.mpf('0.14')) / alpha, '5.79')
    length = iv.mpf(100000)
    upper = (103 * iv.mpf('1.018') * length / (3 * iv.ln(length)) + 78) * length ** (-iv.mpf('1.45')) + (200 * iv.mpf('1.018') * length / (3 * iv.ln(length)) + 156) * length ** (-iv.mpf('5.79')) + 12 * iv.mpf('0.61') ** length + 24 * iv.mpf('0.14') ** length
    checked(upper, upper='0.02')
    for zeta, power, kl, dmin, cu, cv in (('0.61', 5, 3, '1.9', '1.2', 1), ('0.14', 8, '7.1', '3.7', '1.5', 1)):
        delta = power * iv.mpf(zeta) ** 34
        checked(iv.mpf('6.5') * delta, upper='1')
        checked(iv.mpf(kl) * iv.mpf('6.5') * delta / iv.mpf(dmin), upper='0.5')
        checked(iv.mpf(cu) * iv.mpf('6.5') * delta, upper='0.5')
        checked(iv.mpf(cu) * cv * power * iv.mpf(zeta) ** 100000, upper='0.5')
    if not (iv.mpf('0.62') * iv.exp(iv.mpf('0.04'))).b < (iv.mpf(2) / 3).a:
        raise ValueError('Decoded-response ratio separation failed')
    q = iv.mpf(19) / 25
    checked(q ** 17, upper='0.01')
    checked(q ** 17 / (1 - q), upper='0.05')
    metrics['envelope_L0_monotone_upper'] = upper
    return locals()


def interval_certificate():
    """Return the 20 core interval displays; native records use material_box."""
    return {key: str(value) for key, value in interval_certificate_data()['metrics'].items()}



def _finite_interval_record(iv, value):
    """Serialize with checked outward decimal endpoints, never binary floats.

    mpmath's ordinary interval display rounds endpoint decimal strings to
    nearest. Preserve that original display, but expand the plot endpoints
    by decimal ulps and check their inclusion using interval arithmetic.
    """
    endpoints = []
    for endpoint, lower in ((value.a, True), (value.b, False)):
        if endpoint == 0:
            endpoints.append("0")
            continue
        raw = str(endpoint)[1:-1].split(",")[0].strip()
        with localcontext() as decimal_context:
            decimal_context.prec = iv.dps
            decimal_value = Decimal(raw)
            if not decimal_value.is_finite():
                endpoints.append(raw)
                continue
            step = decimal_context.next_minus if lower else decimal_context.next_plus
            decimal_value = step(decimal_value)
            while True:
                encoded = str(decimal_value)
                parsed = iv.mpf(encoded)
                if ((parsed.b <= endpoint.a) if lower else (parsed.a >= endpoint.b)):
                    endpoints.append(encoded)
                    break
                decimal_value = step(decimal_value)
    def native(endpoint):
        sign, mantissa, exponent, bits = endpoint
        return {"sign": int(sign), "mantissa": str(mantissa),
                "exponent": int(exponent), "bit_count": int(bits)}
    return {"lower": endpoints[0], "upper": endpoints[1], "interval": str(value),
            "native_lower": native(value._mpi_[0]), "native_upper": native(value._mpi_[1])}


def _finite_tanh(iv, value):
    """Monotone endpoint evaluation, stable near zero; iv has no tanh API."""
    def at(endpoint):
        e = iv.expm1(2 * endpoint)
        return e / (e + 2)
    return iv.mpf([max(iv.mpf(-1), at(value.a).a),
                   min(iv.mpf(1), at(value.b).b)])


@lru_cache(maxsize=8)
def _finite_material_data(dps):
    """Cached whole-box constants in an isolated, fixed-precision context.

    Reuse the original transfer/projector operations, without invoking the
    full certificate or any file-writing entry point.
    """
    iv = MPIntervalContext()
    iv.dps = dps
    noise = iv.mpf([-1, 1]) * iv.mpf(".001")
    g0 = iv.matrix([[iv.mpf(v) + noise for v in row] for row in BASE])
    g1 = iv.matrix([[iv.mpf(v) / 2 + noise for v in row] for row in BASE])
    physical_failures, spectral_failures = [], []
    def require(value, label, lo=None, hi=None, failures=spectral_failures):
        if lo is not None and not value.a > iv.mpf(lo).b:
            failures.append(label + " lower bound not certified: " + str(lo))
        if hi is not None and not value.b < iv.mpf(hi).a:
            failures.append(label + " upper bound not certified: " + str(hi))
    for m, g in enumerate((g0, g1)):
        for i in range(2):
            for j in range(2):
                require(g[i, j], "G%d[%d,%d]" % (m, i, j), ".023",
                        failures=physical_failures)
            require(sum(g[i, j] for j in range(2)), "G%d row%d" % (m, i),
                    hi=".76", failures=physical_failures)
        require(g[0, 0] * g[1, 1] - g[0, 1] * g[1, 0], "det G%d" % m,
                ".06", failures=physical_failures)
    for i in range(2):
        for j in range(2):
            require(g0[i, j] - g1[i, j], "material dominance", "0",
                    failures=physical_failures)
    metrics = {}
    try:
        roots, ps, betas = spectral_data(iv, g0)
        rm, qm, rp, qp = roots
        pn = ps[0]
        projectors = {pair: exterior2(iv, ps[pair[0]] + ps[pair[1]]) for pair in PAIRS}
        pd = projectors[(0, 2)]
        dn, dd = transfer(iv, g1) / rm, exterior2(iv, transfer(iv, g1)) / (rm * rp)
        un, vn = iv.matrix([[-1, 1, 0, 0]]), iv.matrix([0, 1, 0, 0])
        ud, vd = iv.matrix([[1, 0, 0, 0, 0, 0]]), iv.matrix([1, 0, 0, 0, 0, 0])
        cn, cd = (un * pn * vn)[0], (ud * pd * vd)[0]
        n, denominator = trace(pn * dn), trace(pd * dd)
        metrics.update(beta_plus=betas[0], beta_minus=betas[1], c_N=cn, c_D=cd,
                       n=n, d=denominator, r=n / denominator, zeta_N=rp / rm,
                       zeta_D=qp / rp,
                       power_N=sum(frobenius(iv, ps[j]) for j in (1, 2, 3)),
                       power_D=sum(frobenius(iv, p) for pair, p in projectors.items()
                                   if pair != (0, 2)))
        for label, p, defect, u, v, c in (("N", pn, dn, un, vn, cn),
                                        ("D", pd, dd, ud, vd, cd)):
            pvnorm = frobenius(iv, p * v)
            metrics.update({"K_" + label: frobenius(iv, defect),
                            "Kl_" + label: frobenius(iv, p * defect),
                            "Cu_" + label: frobenius(iv, u) * pvnorm / c,
                            "Cv_" + label: frobenius(iv, v) / pvnorm})
        bounds = {"beta_minus": ("0", "1"), "beta_plus": ("0", "1"),
                  "c_N": ("1.47", None), "c_D": ("1.05", None),
                  "n": ("1.9", "2.3"), "d": ("3.7", "6.1"), "r": (".31", ".62"),
                  "zeta_N": ("0", ".61"), "zeta_D": ("0", ".14"),
                  "power_N": (None, "5"), "power_D": (None, "8"),
                  "K_N": (None, "3"), "K_D": (None, "6"),
                  "Kl_N": (None, "3"), "Kl_D": (None, "7.1"),
                  "Cu_N": (None, "1.2"), "Cu_D": (None, "1.5"),
                  "Cv_N": (None, "1"), "Cv_D": (None, "1")}
        for key, (lo, hi) in bounds.items():
            require(metrics[key], key, lo, hi)
        require(betas[0] - betas[1], "beta_plus-beta_minus", "0")
    except (ValueError, ZeroDivisionError, OverflowError) as error:
        spectral_failures.append("spectral interval domain failure: " + str(error))
    return {"iv": iv, "metrics": metrics, "physical_failures": tuple(physical_failures),
            "spectral_failures": tuple(spectral_failures)}


def finite_layout_certificate(length: int, guard: int, budget: int,
                              epsilon: str, *, dps=60) -> dict:
    """Certify one public finite layout uniformly over all allowed profiles.

    Candidates are j_r=1+r(g+1), 1<=r<=M=(L-g-2)//(g+1), and
    1<=k<=floor(M/2). E_0 is exactly zero. Monotonicity gives Ebar=E_k
    and the worst adjacent pair (k-1,k), so runtime does not scale with k.
    All scientific comparisons use outward mpmath.iv intervals. Decimal
    arithmetic is used only for exact scalar-input validation and formatting.

    Wrong types/nonfinite decimal input raise TypeError/ValueError. Invalid
    finite domains return explicit failed sufficient-condition statuses;
    they do not disprove an envelope, decoder, or algorithm. Negative margins
    are retained even if localization passes. For a box-uniform certified
    epsilon window require epsilon_lower.upper < epsilon <= 0.2 and
    epsilon < epsilon_upper.lower (the uncapped upper endpoint is strict).
    The strict lower endpoint reserves positive finite evaluation precision.
    No historical theorem threshold is changed.
    """
    for name, value in (("length", length), ("guard", guard), ("budget", budget), ("dps", dps)):
        if isinstance(value, bool) or not isinstance(value, int):
            raise TypeError(name + " must be an integer, not bool")
    if dps < 15:
        raise ValueError("dps must be at least 15")
    if not isinstance(epsilon, str):
        raise TypeError("epsilon must be a decimal string")
    try:
        epsilon_decimal = Decimal(epsilon)
    except InvalidOperation as error:
        raise ValueError("epsilon must be a finite decimal string") from error
    if not epsilon_decimal.is_finite():
        raise ValueError("epsilon must be finite")
    data = _finite_material_data(dps)
    iv = data["iv"]
    eps, cap = iv.mpf(str(epsilon_decimal)), iv.mpf(".2")
    failures = {key: [] for key in ("physical", "spectral", "layout_budget", "epsilon_domain",
                                     "localization", "representative", "decoder", "uniform_equivalence")}
    failures["physical"] = list(data["physical_failures"])
    failures["spectral"] = list(data["spectral_failures"])
    r = data["metrics"].get("r")
    if r is None or not (r.a > 0 and r.b < 1):
        failures["spectral"].append("r must have a finite enclosure strictly inside (0,1)")
    if length < 1:
        failures["layout_budget"].append("length must be positive")
    if guard < 0:
        failures["layout_budget"].append("guard must be nonnegative")
    m = (length - guard - 2) // (guard + 1) if guard >= 0 and length >= 1 else None
    if m is None or m < 2:
        failures["layout_budget"].append("layout has fewer than two candidate sites; no admissible k>=1")
    if budget < 1 or m is None or budget > m // 2:
        failures["layout_budget"].append("budget must satisfy 1<=k<=floor(M/2)")
    if not Decimal(0) < epsilon_decimal <= Decimal(".2"):
        failures["epsilon_domain"].append("epsilon must satisfy 0<epsilon<=0.2")
    status = {key: not failures[key] for key in ("physical", "spectral", "layout_budget", "epsilon_domain")}
    has_sites = m is not None and m >= 1
    first, last = (guard + 2, 1 + m * (guard + 1)) if has_sites else (None, None)
    layout = {"M": m, "n": 2 * length, "first_site": first, "last_site": last,
              "left_guard": first - 1 if has_sites else None,
              "right_guard": length - last if has_sites else None,
              "minimum_gap": guard if has_sites else None,
              "budget_max": m // 2 if m is not None else None, "valid": status["layout_budget"],
              "candidate_formula": "j_r=1+r*(g+1), 1<=r<=M (one-based)"}
    localization = {}
    if guard >= 0 and length >= 1:
        for label, zeta, power, k_norm, kl, nu, cu in (
                ("N", ".61", "5", "3", "3", "1.9", "1.2"),
                ("D", ".14", "8", "6", "7.1", "3.7", "1.5")):
            cq, cv = iv.mpf("6.5"), iv.mpf(1)
            delta = iv.mpf(power) * iv.mpf(zeta) ** guard
            conditions = {"Cq_ge_Cv": (cv, cq),
                          "Cq_ge_4K_over_nu": (4 * iv.mpf(k_norm) / iv.mpf(nu), cq),
                          "Cq_delta_le_1": (cq * delta, iv.mpf(1)),
                          "Kl_Cq_delta_over_nu_le_half": (iv.mpf(kl) * cq * delta / iv.mpf(nu), iv.mpf(".5")),
                          "Cu_Cq_delta_le_half": (iv.mpf(cu) * cq * delta, iv.mpf(".5")),
                          "Cu_Cv_Kpow_zetaL_le_half": (iv.mpf(cu) * cv * iv.mpf(power) * iv.mpf(zeta) ** length, iv.mpf(".5"))}
            localization[label] = {}
            for name, (lhs, rhs) in conditions.items():
                passed = bool(lhs.b <= rhs.a)
                localization[label][name] = {"passed": passed, "lhs": _finite_interval_record(iv, lhs),
                                            "rhs": _finite_interval_record(iv, rhs), "relation": "<="}
                if not passed:
                    failures["localization"].append(label + ": " + name + " not certified")
    else:
        failures["localization"].append("localization unavailable for nonpositive L or negative g")
    status["localization"] = status["physical"] and status["spectral"] and not failures["localization"]
    status["envelope"] = status["localization"] and status["layout_budget"]
    values = {name: None for name in ("E0", "E1", "Ebar", "E_k_minus_1", "tanh_Ebar", "representative_margin",
                                      "decoder_min_margin", "uniform_margin", "max_adjacent_error")}
    values["E0"], values["r"] = iv.mpf(0), r
    window = {name: None for name in ("epsilon_lower", "epsilon_upper", "epsilon_upper_capped",
                                     "uniform_epsilon_upper", "uniform_epsilon_upper_capped")}
    pair = None
    if status["layout_budget"]:
        power_n, power_d = iv.mpf(".61") ** guard, iv.mpf(".14") ** guard
        tail = 12 * iv.mpf(".61") ** length + 24 * iv.mpf(".14") ** length
        def error(w):
            return iv.mpf(0) if w == 0 else (103 * w + 78) * power_n + (200 * w + 156) * power_d + tail
        ebar, previous = error(budget), error(budget - 1)
        adjacent = ebar if budget == 1 else previous + ebar
        floor = _finite_tanh(iv, ebar)
        values.update(E1=error(1), Ebar=ebar, E_k_minus_1=previous, tanh_Ebar=floor,
                      representative_margin=eps - floor, max_adjacent_error=adjacent)
        window["epsilon_lower"] = floor
        pair = [budget - 1, budget]
        if status["spectral"]:
            log_r = -iv.ln(r)
            for name, penalty in (("epsilon_upper", adjacent), ("uniform_epsilon_upper", 2 * ebar)):
                upper = _finite_tanh(iv, (log_r - penalty) / 2)
                window[name] = upper
                window[name + "_capped"] = iv.mpf([min(upper.a, cap.a), min(upper.b, cap.b)])
            if status["epsilon_domain"]:
                log_ratio = iv.ln((1 + eps) / (1 - eps))
                values["decoder_min_margin"] = log_r - adjacent - log_ratio
                values["uniform_margin"] = log_r - 2 * ebar - log_ratio
    for name, metric, strict in (("representative", "representative_margin", True),
                                 ("decoder", "decoder_min_margin", True),
                                 ("uniform_equivalence", "uniform_margin", True)):
        margin = values[metric]
        good_margin = margin is not None and bool(margin.a > 0 if strict else margin.a >= 0)
        status[name] = status["envelope"] and status["epsilon_domain"] and good_margin
        if name == "uniform_equivalence":
            status[name] = status[name] and status["representative"]
        if not status[name]:
            for prerequisite in ("envelope", "epsilon_domain"):
                if not status[prerequisite]:
                    failures[name].append("prerequisite " + prerequisite + " is not certified")
            if name == "uniform_equivalence" and not status["representative"]:
                failures[name].append("prerequisite representative is not certified")
            if margin is None:
                failures[name].append(metric + " unavailable because its domain prerequisites failed")
            elif not good_margin:
                record = _finite_interval_record(iv, margin)
                failures[name].append(metric + " lower=" + record["lower"] + "; upper="
                                      + record["upper"] + "; required lower>0 is not certified")
    for name, upper_key in (("nonempty", "epsilon_upper_capped"),
                            ("uniform_nonempty", "uniform_epsilon_upper_capped")):
        window[name] = bool(status["envelope"] and window[upper_key] is not None
                            and window["epsilon_lower"].b < window[upper_key].a)
    window["upper_endpoint_strict"] = True
    window["lower_endpoint_strict"] = True
    window["epsilon_cap"] = "0.2"
    window["cap_endpoint_inclusive"] = True
    window["box_uniform_endpoint_rule"] = "epsilon_lower.upper < epsilon <= 0.2 and epsilon < epsilon_upper.lower"
    window["conservative_uniform_endpoint_rule"] = "epsilon_lower.upper < epsilon <= 0.2 and epsilon < uniform_epsilon_upper.lower"
    certified = status["representative"] and status["decoder"]
    return {"parameters": {"length": length, "guard": guard, "budget": budget, "epsilon": epsilon, "dps": dps},
            "scope": "whole closed material box and every profile of this public finite layout",
            "status": status, "layout": layout, "localization_checks": localization,
            "metrics": {key: _finite_interval_record(iv, value) if value is not None else None for key, value in values.items()},
            "decoder": {"worst_pair": pair, "all_adjacent_certified": status["decoder"],
                        "coverage": "0<=w<k; monotone E_w with E_0=0; minimum at (k-1,k)"},
            "window": {key: _finite_interval_record(iv, value) if hasattr(value, "_mpi_") else value for key, value in window.items()},
            "failure_reasons": failures, "certified": certified,
            "conclusion": "certified_sufficient_response_weight_equivalence" if certified else "not_certified_by_these_sufficient_conditions"}


def representation_certificate(*, dps=60) -> dict:
    """Whole-box Euclidean norm bounds for the unscaled A=I-P, not H0^-1 A H0."""
    if isinstance(dps, bool) or not isinstance(dps, int):
        raise TypeError("dps must be an integer, not bool")
    if dps < 15:
        raise ValueError("dps must be at least 15")
    iv = MPIntervalContext()
    iv.dps = dps
    t = iv.sqrt(iv.mpf(".752") * iv.mpf(".652"))
    values = {"t": t, "inverse_bound": 1 / (1 - t), "kappa_bound": (1 + t) / (1 - t)}
    return {"scope": "A=I-P for the original unscaled transport kernel; Euclidean operator norm",
            "row_sum_bound": ".752", "column_sum_bound": ".652", "dps": dps,
            "valid": bool(t.b < 1),
            **{key: _finite_interval_record(iv, value) for key, value in values.items()}}
