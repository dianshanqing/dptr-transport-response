"""Exact conditional hitting-time identities for finite absorbing chains.

The fixed two-group cases use reference gauges for algebraic verification.
They do not implement the certified approximate adjoint construction. All
calculations use Fraction; importing and calling this module performs no I/O.
"""

from collections import deque
from fractions import Fraction as F


CELLS = (2, 3, 4, 8)
GAUGES = ("one", "donor", "exact")


def solve_fraction(a, b):
    """Solve a square system by exact Gauss-Jordan elimination."""
    n = len(b)
    if len(a) != n or any(len(row) != n for row in a):
        raise ValueError("square matrix and matching vector required")
    rows = [[F(x) for x in row] + [F(b[i])] for i, row in enumerate(a)]
    for k in range(n):
        pivot = next((i for i in range(k, n) if rows[i][k]), None)
        if pivot is None:
            raise ValueError("singular matrix / nontransient chain")
        rows[k], rows[pivot] = rows[pivot], rows[k]
        scale = rows[k][k]
        rows[k] = [x / scale for x in rows[k]]
        for i in range(n):
            if i != k and rows[i][k]:
                scale = rows[i][k]
                rows[i] = [x - scale * y for x, y in zip(rows[i], rows[k])]
    return [row[-1] for row in rows]


def detector_distances(p, d):
    """Shortest successful step counts, including the detector transition."""
    distances, queue = [None] * len(d), deque()
    for i, probability in enumerate(d):
        if probability > 0:
            distances[i] = 1
            queue.append(i)
    while queue:
        j = queue.popleft()
        for i in range(len(d)):
            if p[i][j] > 0 and distances[i] is None:
                distances[i] = distances[j] + 1
                queue.append(i)
    return distances


def conditional_time(p, d, h0):
    """Compare Rh*, B^-1 u and the exact success-conditioned Q* clock.

    Here Q* is constructed from h*, not the approximate-adjoint sampling
    kernel. The final transition to the detector counts as one step.
    """
    n = len(d)
    if not n or len(p) != n or len(h0) != n or any(len(row) != n for row in p):
        raise ValueError("dimensions must match")
    p = [[F(x) for x in row] for row in p]
    d, h0 = list(map(F, d)), list(map(F, h0))
    if any(x < 0 for row in p for x in row) or any(x < 0 for x in d):
        raise ValueError("nonnegative probabilities required")
    if any(sum(p[i]) + d[i] > 1 for i in range(n)) or any(x <= 0 for x in h0):
        raise ValueError("substochastic event probabilities and positive gauge required")
    a = [[F(i == j) - p[i][j] for j in range(n)] for i in range(n)]
    h = solve_fraction(a, d)
    if any(x <= 0 for x in h):
        raise ValueError("conditional time undefined on zero-response states")
    first_moment = solve_fraction(a, h)
    m = [x / y for x, y in zip(first_moment, h)]
    u = [x / y for x, y in zip(h, h0)]
    b = [[a[i][j] * h0[j] / h0[i] for j in range(n)] for i in range(n)]
    w = solve_fraction(b, u)
    q_star = [[p[i][j] * h[j] / h[i] for j in range(n)] for i in range(n)]
    clock = solve_fraction(
        [[F(i == j) - q_star[i][j] for j in range(n)] for i in range(n)],
        [F(1)] * n,
    )
    identity = w == [x * y for x, y in zip(u, m)]
    if not identity or clock != m:
        raise ArithmeticError("exact conditional-time identities disagree")
    distances = detector_distances(p, d)
    if any(distances[i] is None or m[i] < distances[i] for i in range(n)):
        raise ArithmeticError("conditional time violates the shortest successful distance")
    return {"h": h, "first_moment": first_moment, "m": m, "u": u, "B": b,
            "B_inverse_u": w, "q_star": q_star, "conditioned_clock": clock,
            "exact_identity": identity, "detector_distances": distances}


def _mm(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(2)) for j in range(2)]
            for i in range(2)]


def _mv(a, v):
    return [sum(a[i][k] * v[k] for k in range(2)) for i in range(2)]


def _sub(a, b):
    return [[a[i][j] - b[i][j] for j in range(2)] for i in range(2)]


def _inv2(a):
    det = a[0][0] * a[1][1] - a[0][1] * a[1][0]
    if not det:
        raise ValueError("singular two-group block")
    return [[a[1][1] / det, -a[0][1] / det],
            [-a[1][0] / det, a[0][0] / det]]


def _rational_material(donor=False):
    survival = [F(97, 100), F(23, 25)] if donor else [F(77, 80), F(9, 10)]
    energy = [[F(49, 50), F(1, 50)], [F(1, 100), F(99, 100)]]
    group = [[survival[i] * energy[i][j] for j in range(2)] for i in range(2)]
    return group, [s / 2 for s in survival]


def _block_committor(cells, group, terminal):
    """Exact block Thomas solve for a uniform two-group reference chain."""
    identity = [[F(1), F(0)], [F(0), F(1)]]
    off = [[-x / 2 for x in row] for row in group]
    diagonal, rhs = [], []
    for layer in range(cells):
        b = terminal[:] if layer == cells - 1 else [F(0), F(0)]
        if layer == 0:
            diagonal.append(identity)
            rhs.append(b)
        else:
            factor = _mm(off, _inv2(diagonal[-1]))
            diagonal.append(_sub(identity, _mm(factor, off)))
            correction = _mv(factor, rhs[-1])
            rhs.append([b[k] - correction[k] for k in range(2)])
    solution = [[F(0), F(0)] for _ in range(cells)]
    for layer in reversed(range(cells)):
        correction = _mv(off, solution[layer + 1]) if layer + 1 < cells else [F(0), F(0)]
        solution[layer] = _mv(_inv2(diagonal[layer]),
                              [rhs[layer][k] - correction[k] for k in range(2)])
    return [x for block in solution for x in block]


def fixed_case(cells, gauge):
    """Evaluate one of the twelve fixed reference-material/gauge cases.

    ``donor`` denotes the reference donor-material committor; ``exact``
    denotes the target committor. Neither is the certified h0 algorithm.
    """
    if type(cells) is not int or cells not in CELLS:
        raise ValueError("fixed case lengths are 2, 3, 4, and 8")
    if gauge not in GAUGES:
        raise ValueError("reference gauge must be one, donor, or exact")
    group, terminal = _rational_material()
    h_exact = _block_committor(cells, group, terminal)
    if gauge == "one":
        h0 = [F(1)] * (2 * cells)
    elif gauge == "donor":
        donor_group, donor_terminal = _rational_material(True)
        h0 = _block_committor(cells, donor_group, donor_terminal)
    else:
        h0 = h_exact
    n = 2 * cells
    p, d = [[F(0)] * n for _ in range(n)], [F(0)] * n
    for layer in range(cells):
        for a in range(2):
            i = 2 * layer + a
            if layer == cells - 1:
                d[i] = terminal[a]
            for destination in (layer - 1, layer + 1):
                if 0 <= destination < cells:
                    for b in range(2):
                        p[i][2 * destination + b] = group[a][b] / 2
    result = conditional_time(p, d, h0)
    if result["h"] != h_exact:
        raise ArithmeticError("block and full response solves disagree")
    result.update(cells=cells, gauge=gauge, h0=h0)
    return result


def _case_summary(name, result):
    return dict(name=name, response=str(result["h"][0]),
                source_conditional_time=str(result["m"][0]),
                m_exact=[str(x) for x in result["m"]],
                detector_distances=result["detector_distances"],
                exact_time_identity=result["exact_identity"],
                exact_clock_match=result["m"] == result["conditioned_clock"])


def run_checks():
    """Return deterministic JSON-serializable results without reading files."""
    inputs = (
        ("self_loop", [[F(1, 2)]], [F(1, 4)], [F(1, 5)]),
        ("directed_two_state", [[F(0), F(1, 2)], [F(0), F(0)]],
         [F(0), F(1, 4)], [F(1), F(1)]),
        ("two_state_unit_gauge", [[F(0), F(1, 2)], [F(1, 4), F(0)]],
         [F(0), F(1, 4)], [F(1), F(1)]),
        ("two_state_positive_gauge", [[F(0), F(1, 2)], [F(1, 4), F(0)]],
         [F(0), F(1, 4)], [F(1, 7), F(3, 5)]),
    )
    simple = [conditional_time(p, d, h0) for _, p, d, h0 in inputs]
    expected_self_loop = ([F(1, 2)], [F(2)], [F(5, 2)], [F(5)])
    if tuple(simple[0][key] for key in ("h", "m", "u", "B_inverse_u")) != expected_self_loop:
        raise ArithmeticError("self-loop expected values disagree")
    if (simple[1]["h"] != [F(1, 8), F(1, 4)] or simple[1]["m"] != [F(2), F(1)]
            or simple[1]["detector_distances"] != [2, 1]):
        raise ArithmeticError("directed-chain expected values disagree")
    if (simple[2]["m"] != simple[3]["m"]
            or simple[2]["detector_distances"] != simple[3]["detector_distances"]):
        raise ArithmeticError("positive gauge changed the conditional clock or support")
    fixed = []
    for cells in CELLS:
        reference = None
        for gauge in GAUGES:
            result = fixed_case(cells, gauge)
            if reference is not None and result["m"] != reference:
                raise ArithmeticError("reference gauges changed the conditional clock")
            reference = result["m"]
            summary = _case_summary(f"L{cells}_{gauge}", result)
            summary.update(cells=cells, gauge=gauge)
            fixed.append(summary)
    return dict(
        scope="Exact finite-case conditional-time identities; reference gauges only, not certified h0 construction or asymptotic bounds.",
        simple_cases=[_case_summary(case[0], result) for case, result in zip(inputs, simple)],
        fixed_cases=fixed,
        checks=dict(simple_cases=len(simple), fixed_cases=len(fixed),
                    conditional_time_identities=len(simple) + len(fixed),
                    conditioned_clock_identities=len(simple) + len(fixed),
                    distance_bounds=len(simple) + len(fixed),
                    block_response_identities=len(fixed), gauge_clock_comparisons=9),
    )


def input_definition():
    """Exact inputs for the finite-chain checks, independent of manuscript labels."""
    return {
        "data_id": "conditional_time_identities",
        "simple_cases": [
            {"name":"self_loop","P":[["1/2"]],"d":["1/4"],"h0":["1/5"]},
            {"name":"directed_two_state","P":[["0","1/2"],["0","0"]],"d":["0","1/4"],"h0":["1","1"]},
            {"name":"two_state_unit_gauge","P":[["0","1/2"],["1/4","0"]],"d":["0","1/4"],"h0":["1","1"]},
            {"name":"two_state_positive_gauge","P":[["0","1/2"],["1/4","0"]],"d":["0","1/4"],"h0":["1/7","3/5"]}
        ],
        "two_group_cases":{"cells":list(CELLS),"gauges":list(GAUGES),
            "survival":["77/80","9/10"],"donor_survival":["97/100","23/25"],
            "energy":[["49/50","1/50"],["1/100","99/100"]],
            "left_right_probability":"1/2","source_index_zero_based":0},
        "scope":"Finite rational consistency checks, not an asymptotic proof or certified adjoint construction."}

def reproduce(output_dir):
    from .paths import require_empty_output, read_json, data_path, require
    import json
    output_dir=require_empty_output(output_dir)
    inputs=read_json(data_path('algebra')/'input.json')
    require(inputs==input_definition(),'algebra input definition mismatch')
    result=run_checks()
    # Verify the declared simple inputs against the actual kernels.
    for case, recorded in zip(inputs['simple_cases'],result['simple_cases']):
        computed=_case_summary(case['name'],conditional_time(case['P'],case['d'],case['h0']))
        if computed!=recorded: raise ArithmeticError('declared algebra inputs differ')
    for name,value in [('input.json',inputs),('results.json',result)]:
        with (output_dir/name).open('x',encoding='utf-8') as stream:
            json.dump(value,stream,indent=2); stream.write('\n')
    return {'status':'PASS','arithmetic':'exact rational','cases':16,'checks':result['checks']}

def check(data_dir):
    from .paths import read_json, require
    from pathlib import Path
    data_dir=Path(data_dir)
    require(read_json(data_dir/'input.json')==input_definition(),'algebra input definition mismatch')
    expected=run_checks()
    require(read_json(data_dir/'results.json')==expected,'exact algebra results mismatch')
    return {'status':'PASS','validation_type':'exact rational recomputation','cases':16,'checks':expected['checks']}
