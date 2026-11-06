"""Native-endpoint export and read-only validation of the material-box certificate."""
from __future__ import annotations
import csv
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction
import json
from pathlib import Path
import mpmath as mp
from . import material
from .paths import DATA_ROOT, require, read_json, require_empty_output

DIGITS = 70
ROW_KEYS = [('c_N', 'c_D'), ('n', 'd'), ('n', 'd'), ('power_N', 'power_D'),
            ('zeta_N', 'zeta_D'), ('K_N', 'K_D'), ('Kl_N', 'Kl_D'),
            ('Cu_N', 'Cu_D'), ('Cv_N', 'Cv_D')]



def dump(path, value):
    with path.open('x', encoding='utf-8', newline='\n') as f:
        json.dump(value, f, ensure_ascii=False, indent=2)
        f.write('\n')


def fraction(t):
    sign, mantissa, exponent, bits = map(int, t)
    require(sign in (0, 1) and mantissa >= 0 and bits == mantissa.bit_length(),
            'Invalid or nonfinite native interval endpoint')
    require((mantissa == 0 and sign == 0 and exponent == 0) or mantissa % 2 == 1,
            'Noncanonical native interval endpoint')
    numerator = (-1 if sign else 1) * mantissa
    return (Fraction(numerator << exponent) if exponent >= 0 else
            Fraction(numerator, 1 << -exponent))


def directed_decimal(t, rounding):
    f = fraction(t)
    with localcontext() as ctx:
        ctx.prec = DIGITS
        ctx.rounding = rounding
        return str(Decimal(f.numerator) / Decimal(f.denominator))


def endpoint(t):
    return {'sign': int(t[0]), 'mantissa': str(t[1]),
            'exponent': int(t[2]), 'bit_count': int(t[3])}


def endpoint_tuple(t):
    return (t['sign'], int(t['mantissa']), t['exponent'], t['bit_count'])


def interval(value):
    lo, hi = value._mpi_
    return {'lower': directed_decimal(lo, ROUND_FLOOR),
            'upper': directed_decimal(hi, ROUND_CEILING),
            'native_lower': endpoint(lo), 'native_upper': endpoint(hi),
            'decimal_significant_digits': DIGITS,
            'native_format': '(-1)^sign * mantissa * 2^exponent; exact dyadic'}


def validate_interval(rec):
    a, b = fraction(endpoint_tuple(rec['native_lower'])), fraction(endpoint_tuple(rec['native_upper']))
    require(Fraction(Decimal(rec['lower'])) <= a <= b <= Fraction(Decimal(rec['upper'])),
            'Outward containment failed')
    return a, b


def calculate():
    """Recompute 20 metrics and all 153 endpoint comparisons at 60 dps."""
    configuration = read_json(DATA_ROOT/'material_box/input.json')
    require(configuration == {
        'base': [list(row) for row in material.BASE], 'second_base_scale':'0.5',
        'radius':'0.001', 'interval_dps':60, 'decimal_endpoint_digits':70,
        'dimension':8, 'independent_entries':True, 'minimum_depth':100000,
        'minimum_guard_checked':34}, 'Input differs from this fixed material-box certificate')
    thresholds = read_json(DATA_ROOT/'material_box/thresholds.json')
    EXPECTED_ROWS = [row['values'] for row in thresholds['rows']]
    require(len(EXPECTED_ROWS) == 9, 'Nine Table S1 rows required')
    for i, (row, keys) in enumerate(zip(thresholds['rows'], ROW_KEYS)):
        require(row['metrics'] == list(keys) and row['relation'] == ('>' if i < 2 else '<'),
                'Table S1 quantity or inequality mapping is invalid')
    checks, native_calls, norm_calls, inverse_calls = [], [], [], []
    def check(name, value, relation, threshold, location, group='support', references=None):
        rec = interval(value)
        a, b = validate_interval(rec)
        t = Fraction(str(threshold))
        ok = {'>': a > t, '>=': a >= t, '<': b < t, '<=': b <= t}[relation]
        margin = a - t if relation in ('>', '>=') else t - b
        # Margins as exact rational are modest for core comparisons, but
        # tiny exponential values use exact native endpoints instead.
        row = {'name': name, 'location': location, 'group': group,
               'interval': rec, 'relation': relation, 'threshold': str(threshold),
               'strict': relation in ('>', '<'), 'status': 'PASS' if ok else 'FAIL',
               'strict_margin_positive': margin > 0,
               'supporting_records': references or [],
               'input_box_ref': 'metadata.input_box'}
        checks.append(row)
        require(ok, f'{name}: comparison {relation} {threshold} failed')
        return row['name']


    def observe(kind, value, lower=None, upper=None):
        if kind == 'inverse':
            key = check(f'inverse_determinant_{len(inverse_calls)+1}', value, '>', '0',
                        'inverse2 division denominator; SI Note 1.5')
            inverse_calls.append(key)
        elif kind == 'norm':
            key = check(f'frobenius_sqrt_domain_{len(norm_calls)+1}', value, '>=', '0',
                        'frobenius square-root domain; SI Note 1.5')
            norm_calls.append(key)
        elif kind == 'bound':
            native_calls.append({'interval': interval(value), 'lower': lower, 'upper': upper})
            for op, threshold in (('>', lower), ('<', upper)):
                if threshold is not None:
                    check(f'original_{len(native_calls):03d}_{"lower" if op == ">" else "upper"}',
                          value, op, threshold, 'SI Notes 1.1, 1.5–1.8, 3',
                          'core_runtime_comparison')
        else:
            raise ValueError('Unknown arithmetic observation: '+kind)

    data = material.interval_certificate_data(observer=observe)
    iv = data['iv']
    metrics = data['metrics']
    require(len(metrics) == 20, '20 core metrics required')
    # Record real domains, all division denominators, spectral separation and
    # positivity assumptions without taking any ordinary-point approximations.
    g0 = data['g0']
    discriminant = (g0[0, 0]-g0[1, 1])**2 + 4*g0[0, 1]*g0[1, 0]
    check('eigen_discriminant_positive', discriminant, '>', '0', 'spectral_data sqrt; SI Note 1.4')
    disc = iv.sqrt(discriminant)
    check('eigen_projector_denominator', disc, '>', '0', 'spectral_data projectors; SI Notes 1.4-1.5')
    bp, bm = data['betas']
    for tag, beta in (('plus', bp), ('minus', bm)):
        check('beta_'+tag+'_positive', beta, '>', '0', 'transfer roots denominator; SI Note 1.4')
        check('beta_'+tag+'_below_one', beta, '<', '1', 'transfer roots real domain; SI Note 1.4')
        rad = 1-beta**2
        check('root_sqrt_domain_'+tag, rad, '>', '0', 'spectral_data sqrt(1-beta^2)')
        z = iv.sqrt(rad)
        check('q_denominator_'+tag, 1+z, '>', '0', 'q=beta/(1+sqrt(1-beta^2))')
        gap = 2*z/beta
        check('unstable_projector_denominator_'+tag, gap, '>', '0', 'tau-q; SI Note 1.5')
        check('stable_projector_denominator_'+tag, -gap, '<', '0', 'q-tau; SI Note 1.5')
    rm, qm, rp, qp = data['roots']
    for name, value in [('tau_minus_minus_tau_plus', rm-rp), ('tau_plus_minus_one', rp-1),
                        ('one_minus_q_plus', 1-qp), ('q_plus_minus_q_minus', qp-qm), ('q_minus', qm)]:
        check('root_separation_'+name, value, '>', '0', 'SI Note 1.4: tau_->tau_+>1>q_+>q_->0')
    for name, value in [('lambda_N', rm), ('lambda_D', rm*rp),
                        ('r_denominator_nu_D', metrics['d'])]:
        check(name+'_positive', value, '>', '0', 'SI Notes 1.4-1.5: normalization denominator')
    for tag in ('N', 'D'):
        p, u, v = (data['pn'], data['un'], data['vn']) if tag == 'N' else (data['pd'], data['ud'], data['vd'])
        pvnorm = material.frobenius(iv, p*v)
        a = check('projected_endpoint_norm_'+tag, pvnorm, '>', '0', 'SI Note 1.5: ||Pi_sigma v_sigma||_2')
        b = check('boundary_coefficient_'+tag, metrics['c_'+tag], '>', '0', 'SI Note 1.5: c_sigma=u^T Pi v')
        check('left_endpoint_'+tag, metrics['c_'+tag]/pvnorm, '>', '0', 'SI Note 1.5: u^T psi=c/||Pi v||', references=[a,b])
        check('right_endpoint_'+tag, pvnorm, '>', '0', 'SI Note 1.5: ell^T v=||Pi v||', references=[a])
        check('main_coefficient_'+tag, metrics['n' if tag == 'N' else 'd'], '>', '0', 'SI Note 1.5: nu_sigma')
        check('ratio_'+tag+'_positive', metrics['zeta_'+tag], '>', '0', 'SI Note 1.6: 0<zeta_sigma<1')
        check('ratio_'+tag+'_below_one', metrics['zeta_'+tag], '<', '1', 'SI Note 1.6: 0<zeta_sigma<1')
    for row, keys in enumerate(ROW_KEYS, 1):
        for col, key in enumerate(keys):
            check(f'threshold_row{row}_{"N" if col == 0 else "D"}', metrics[key],
                  '>' if row in (1,2) else '<', EXPECTED_ROWS[row-1][col],
                  f'Table S1, data row {row}, column {col+2}; SI Note 1.5', 'declared_thresholds')
    for key, bounds in [('beta_plus', ('0.63703','0.64210')), ('beta_minus', ('0.40790','0.41297')),
                        ('c_N', ('1.49144', None)), ('c_D', ('1.07120', None)),
                        ('n', ('1.92923','2.27532')), ('d', ('3.82805','5.92603')),
                        ('r', ('0.32555','0.59438'))]:
        for op, threshold in (('>', bounds[0]), ('<', bounds[1])):
            if threshold:
                check('si_tight_'+key+('_lower' if op == '>' else '_upper'), metrics[key], op, threshold,
                      'SI Note 1.5, displayed tighter enclosures immediately after Table S1', 'si_tighter_display')
    beta_ref = (21+iv.sqrt(21))/40
    check('alpha_sqrt_domain', 1-beta_ref**2, '>', '0', 'SI Note 1.2: alpha at reference beta+')
    check('alpha_division_beta_positive', beta_ref, '>', '0', 'alpha argument denominator')
    arg = (1+iv.sqrt(1-beta_ref**2))/beta_ref
    check('alpha_log_domain', arg, '>', '0', 'alpha=log((1+sqrt(1-beta_ref^2))/beta_ref)')
    check('alpha_denominator_positive', data['alpha'], '>', '0', 'SI Note 1.8: guard exponent conversion')
    for name, value in [('zeta_N_log', iv.mpf('0.61')), ('zeta_D_log', iv.mpf('0.14')),
                        ('length_log', data['length']), ('log_length_denominator', iv.ln(data['length'])),
                        ('truncation_one_minus_q', 1-data['q'])]:
        check(name+'_positive', value, '>', '0', 'SI Notes 1.1, 1.8, 3: logarithm/division domain')
    check('decoded_response_ratio', iv.mpf('0.62')*iv.exp(iv.mpf('0.04'))-iv.mpf(2)/3,
          '<', '0', 'Original final assert; SI Note 1.8: 0.62 exp(0.04)<2/3')
    for tag, minimum, bound in [('N', '1.9', '3'), ('D', '3.7', '6')]:
        check('Cq_dominates_4K_over_nu_'+tag, 4*iv.mpf(bound)/iv.mpf(minimum), '<=', '6.5',
              'SI Note 1.6: Cq>=4K/nu_min')
        check('Cq_dominates_Cv_'+tag, metrics['Cv_'+tag], '<=', '6.5', 'SI Note 1.6: Cq>=Cv')
    exact_box = {
        'G0': [[['0.599','0.601'],['0.149','0.151']], [['0.049','0.051'],['0.449','0.451']]],
        'G1': [[['0.299','0.301'],['0.074','0.076']], [['0.024','0.026'],['0.224','0.226']]]}
    # This records the exact user box separately from outward-rounded native inputs.
    input_native = {name: [[interval(mat[i,j]) for j in range(2)] for i in range(2)]
                    for name, mat in [('G0', data['g0']), ('G1', data['g1'])]}
    return metrics, checks, native_calls, exact_box, input_native


def reproduce(output_dir: Path) -> dict:
    """Write a freshly computed certificate to an existing empty directory."""
    output_dir = require_empty_output(output_dir)
    metrics, checks, calls, box, native_input = calculate()
    require(len(checks) == 153, 'Expected all 153 endpoint comparisons')
    payload = {
        'metadata': {
            'scope': 'whole closed eight-dimensional material box; uniform core certificate',
            'input_box': box, 'input_box_native': native_input,
            'depth_domain': 'L>=100000; analytical monotonicity extends the L0=100000 envelope',
            'guard_minimum_checked': 34, 'radius': '0.001',
            'interval_dps': 60, 'interval_binary_precision_bits': next(iter(metrics.values())).ctx.prec,
            'endpoint_export': 'Exact native dyadics with outward 70-significant-digit decimal bounds',
            'arithmetic': 'mpmath interval arithmetic; no formal library-verification claim',
            'table_source': 'Supporting_Information.pdf, page 7, Table S1; all 18 cells independently transcribed and verified',
            'result_origin': 'recomputed with dptr.material and dptr.material_box',
            'result': 'PASS'},
        'metrics': {k: interval(v) for k,v in metrics.items()},
        'checks': checks, 'core_interval_calls': calls}
    dump(output_dir/'core_certificate.json', payload)
    fields = ['name','group','location','input_box_ref','lower','upper','relation','threshold','strict','status','supporting_records']
    with (output_dir/'core_certificate.csv').open('x',encoding='utf-8',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=fields)
        writer.writeheader()
        for row in checks:
            writer.writerow({**{k:row[k] for k in fields if k not in ('lower','upper','supporting_records')},
                             'lower':row['interval']['lower'], 'upper':row['interval']['upper'],
                             'supporting_records':';'.join(row['supporting_records'])})
    result = check(output_dir)
    return {**result, 'mode':'recomputed_native_endpoint_certificate', 'recalculated':True}


def check(data_dir: Path) -> dict:
    """Validate saved endpoint arithmetic and CSV consistency without recomputation."""
    data_dir = Path(data_dir)
    payload = read_json(data_dir/'core_certificate.json')
    require(len(payload['metrics']) == 20, '20 metric count mismatch')
    expected_keys = {'beta_plus','beta_minus','c_N','c_D','n','d','r','zeta_N','zeta_D',
                     'power_N','power_D','K_N','K_D','Kl_N','Kl_D','Cu_N','Cu_D','Cv_N','Cv_D',
                     'envelope_L0_monotone_upper'}
    require(set(payload['metrics']) == expected_keys, 'Unexpected metric names')
    for rec in payload['metrics'].values():
        validate_interval(rec)
    checks = payload['checks']
    require(len(checks) == 153 and len({r['name'] for r in checks}) == 153,
            '153 unique comparisons required')
    names = {r['name'] for r in checks}
    for row in checks:
        a,b = validate_interval(row['interval'])
        t = Fraction(row['threshold'])
        ok = {'>': a>t, '>=': a>=t, '<': b<t, '<=': b<=t}[row['relation']]
        require(ok and row['status'] == 'PASS', 'Comparison failed: '+row['name'])
        require(row['strict'] == (row['relation'] in ('>','<')), 'Strict relation mismatch')
        margin = a-t if row['relation'] in ('>','>=') else t-b
        require(row['strict_margin_positive'] == (margin > 0), 'Comparison margin mismatch')
        require(all(x in names for x in row['supporting_records']), 'Missing support record')
    table = [r for r in checks if r['group']=='declared_thresholds']
    require(len(table) == 18, 'Table S1 coverage incomplete')
    thresholds = read_json(DATA_ROOT/'material_box/thresholds.json')['rows']
    require(len(thresholds) == 9, 'Nine Table S1 input rows required')
    for index, (record, keys) in enumerate(zip(thresholds,ROW_KEYS),1):
        for column,key in enumerate(keys):
            matching = [r for r in table if r['name']==f'threshold_row{index}_{"N" if column==0 else "D"}']
            require(len(matching)==1, 'Missing Table S1 cell')
            row=matching[0]
            require(row['threshold']==record['values'][column] and row['relation']==record['relation'],
                    'Table S1 threshold differs from declared input')
            require(row['interval']==payload['metrics'][key], 'Table S1 metric mismatch')
    calls = payload['core_interval_calls']
    require(len(calls) == 49, '49 core interval calls required')
    by_name = {row['name']:row for row in checks}
    for index, call in enumerate(calls,1):
        validate_interval(call['interval'])
        for side in ('lower','upper'):
            if call[side] is not None:
                row=by_name[f'original_{index:03d}_{side}']
                require(row['interval']==call['interval'] and row['threshold']==call[side],
                        'Core interval call and comparison disagree')
    for matrix in payload['metadata']['input_box_native'].values():
        for row in matrix:
            for record in row:
                validate_interval(record)
    with (data_dir/'core_certificate.csv').open(encoding='utf-8',newline='') as stream:
        rows=list(csv.DictReader(stream))
    require(len(rows)==len(checks), 'CSV count mismatch')
    for a,b in zip(rows,checks):
        for name in ('name','group','location','input_box_ref','relation','threshold','status'):
            require(a[name]==b[name], 'CSV mismatch: '+name)
        require(a['lower']==b['interval']['lower'] and a['upper']==b['interval']['upper'], 'CSV endpoint mismatch')
    return {'status':'PASS','mode':'read_only_saved_endpoint_check','metrics':20,
            'checks':153,'threshold_cells':18,'recalculated':False}

