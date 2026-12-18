"""Exact two-profile short-gap certificate and explicit read-only verification.

Solve the two-group system by rational block elimination, then check the
physical residuals and interval enclosures independently.
"""
from __future__ import annotations
import hashlib
import json
import platform
import time
from datetime import datetime, timezone
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from . import response as solver
from .paths import PACKAGE_ROOT, require, read_json, sha256, require_empty_output, data_path

MATERIALS = ((('0.6007','0.1493'),('0.0504','0.4494')),
             (('0.2992','0.0756'),('0.0245','0.2258')))
PROFILES = {'A': [28,37], 'B': [32,33]}
# Numerical regression values. Strict decisions use exact fractions.
REFERENCE_P = {'A':'1.3816288805813343e-29', 'B':'1.4424167047101632e-29'}
REFERENCE_ERROR = '0.0215250860132820'
sha = sha256

def fresh_directory(path):
    return require_empty_output(path)


def validate_interval(value):
    require('binary_endpoints' in value and len(value['binary_endpoints'])==2, 'native endpoint pair required')
    solver._validate_intervals(value)
    require(F(value['width_upper'])>=F(value['upper'])-F(value['lower'])>=0, 'invalid interval width')


def validate_response_record(log, response):
    validate_interval(log); validate_interval(response)
    require(log['working_dps']==60 and F(log['width_upper'])<=F('1e-30'), 'logarithm precision/width mismatch')
    old=mp.iv.dps
    try:
        mp.iv.dps=60
        derived=solver._interval_dict(mp.iv.exp(solver._as_interval(log)))
    finally:
        mp.iv.dps=old
    require(response==derived, 'response does not match certified logarithm')


def canonical(value): return json.dumps(value, sort_keys=True, separators=(',',':'), ensure_ascii=False).encode()

def digest(value): return hashlib.sha256(canonical(value)).hexdigest()

def dump(path, value):
    with Path(path).open('x', encoding='utf-8', newline='\n') as f:
        json.dump(value,f,ensure_ascii=False,indent=2); f.write('\n')

def frac(value): return {'numerator':str(value.numerator),'denominator':str(value.denominator)}

def unfrac(value): return F(int(value['numerator']),int(value['denominator']))

def bounds(value, digits=28):
    with localcontext() as ctx:
        ctx.prec=digits; ctx.rounding=ROUND_FLOOR
        lo=Decimal(value.numerator)/Decimal(value.denominator)
        ctx.rounding=ROUND_CEILING
        hi=Decimal(value.numerator)/Decimal(value.denominator)
    return {'lower':str(lo),'upper':str(hi),'significant_digits':digits,'rounding':'floor/ceiling from exact Fraction'}

def mm(a,b): return [[sum((a[i][k]*b[k][j] for k in range(2)),F(0)) for j in range(2)] for i in range(2)]

def mv(a,b): return [sum((a[i][k]*b[k] for k in range(2)),F(0)) for i in range(2)]

def exact_solution(length, selected):
    selected=solver._validate_profile(length,selected)
    mats=[[[F(x)/2 for x in row] for row in g] for g in MATERIALS]
    factors=[]; positive=[]
    for layer in range(length):
        g=mats[int(layer in selected)]
        prev=mm(g,factors[-1]) if factors else [[F(0),F(0)],[F(0),F(0)]]
        d=[[F(i==j)-prev[i][j] for j in range(2)] for i in range(2)]
        det=d[0][0]*d[1][1]-d[0][1]*d[1][0]
        if det<=0: raise ArithmeticError('nonpositive exact reduced determinant')
        positive.append(det)
        inv=[[d[1][1]/det,-d[0][1]/det],[-d[1][0]/det,d[0][0]/det]]
        factors.append(mm(inv,g))
    h=[[F(0),F(0)] for _ in range(length+2)]; h[-1]=[F(1),F(1)]
    for i in range(length-1,-1,-1): h[i+1]=mv(factors[i],h[i+2])
    # Reconstruct original physical equations independently of elimination.
    residual=[]
    for i in range(1,length+1):
        g=MATERIALS[int(i-1 in selected)]
        for group in range(2):
            rhs=sum((F(g[group][q])*(h[i-1][q]+h[i+1][q])/2 for q in range(2)),F(0))
            residual.append(h[i][group]-rhs)
    if any(residual): raise ArithmeticError('nonzero original-equation residual')
    return h,positive,residual

def interval_response(pair):
    log=solver.certify_log_response(64,[x-1 for x in pair],start_dps=60,max_dps=60,target_width='1e-30')
    old=mp.iv.dps
    try:
        mp.iv.dps=60
        p=solver._interval_dict(mp.iv.exp(solver._as_interval(log)))
    finally: mp.iv.dps=old
    return log,p

def source_hashes(family=False):
    # Hash imported implementation files, including numerical dependencies.
    from . import material
    modules = [Path(__file__), Path(solver.__file__), Path(material.__file__)]
    if family:
        from . import short_gap_family
        modules.append(Path(short_gap_family.__file__))
    return {p.resolve().relative_to(PACKAGE_ROOT).as_posix():sha(p) for p in modules}

def validate_sources(saved, family=False):
    require(saved == source_hashes(family), 'source hash mismatch')

def input_definition():
    return {'schema':'short-gap-pair-input-v2','L':64,'materials':json.loads(json.dumps(MATERIALS)),
            'profiles_one_based':PROFILES,'source':[1,1], 'left_boundary':[0,0],'right_boundary':[1,1],
            'equation':'h_i=G_i(h_(i-1)+h_(i+1))/2; p=h_1[0]',
            'precision':{'exact':'fractions.Fraction','interval_dps':60,'log_width_limit':'1e-30'},
            'scope':'Two specified 64-layer profiles with fixed noncommuting material matrices.'}

def validate_hashes(data_dir, required):
    manifest = read_json(data_dir/'output_hashes.json')
    require(set(manifest) == set(required), 'output manifest file set mismatch')
    for name in required:
        require(sha(data_dir/name) == manifest[name], 'output hash mismatch: '+name)

def provenance(data_dir, family=False):
    return {'schema':'short-gap-provenance-v2','computation':'interval block elimination' if family else 'exact rational and interval block elimination',
            'input_sha256':sha(data_dir/'input.json'),'source_hashes':source_hashes(family),
            'runtime':{'python':platform.python_version(),'mpmath':mp.__version__},
            'started_utc':datetime.now(timezone.utc).isoformat()}

def check(data_dir: Path) -> dict:
    data_dir = Path(data_dir)
    plan=read_json(data_dir/'input.json')
    require(plan==input_definition(), 'scientific input mismatch')
    prov=read_json(data_dir/'provenance.json')
    validate_sources(prov['source_hashes'])
    require(prov['input_sha256']==sha(data_dir/'input.json'), 'input provenance mismatch')
    result=read_json(data_dir/'short_gap_pair.json')
    comparison=read_json(data_dir/'exact_comparisons.json')
    require(result['input_sha256']==sha(data_dir/'input.json'), 'input hash mismatch')
    require(set(result['profiles'])=={'A','B'}, 'incomplete profile set')
    residual_count=0
    for name,entry in result['profiles'].items():
        require(entry['layers_one_based']==PROFILES[name], 'profile mismatch')
        require(entry['layers_zero_based']==[x-1 for x in PROFILES[name]], 'index convention mismatch')
        validate_response_record(entry['log_response_interval'], entry['response_interval'])
        p=unfrac(entry['response_exact'])
        require(F(entry['response_interval']['lower'])<=p<=F(entry['response_interval']['upper']), 'exact/interval disagreement')
        h=[[unfrac(v) for v in row] for row in entry['full_solution_exact']]
        require(len(h)==66 and all(len(row)==2 for row in h) and h[0]==[F(0),F(0)] and h[-1]==[F(1),F(1)] and h[1][0]==p, 'boundary/source mismatch')
        for layer in range(1,65):
            g=MATERIALS[int(layer in PROFILES[name])]
            for group in range(2):
                rhs=sum((F(g[group][q])*(h[layer-1][q]+h[layer+1][q])/2 for q in range(2)),F(0))
                require(h[layer][group]==rhs, 'original physical residual not zero')
                residual_count+=1
        require(entry['all_128_original_residuals_exact_zero'] is True, 'residual status mismatch')
        require(entry['positive_reduced_determinants']==64, 'determinant count mismatch')
        require(entry['log_response_interval']['working_dps']==60, 'precision mismatch')
        require(F(entry['verified_display_bounds']['lower'])<=p<=F(entry['verified_display_bounds']['upper']), 'display enclosure invalid')
        with localcontext() as ctx:
            ctx.prec=17
            rounded=str(Decimal(p.numerator)/Decimal(p.denominator))
        require(entry['display_17_digits']==rounded and entry['display_matches'] is True
                and entry['reference_17_digits']==REFERENCE_P[name]
                and Decimal(rounded)==Decimal(REFERENCE_P[name]), 'display value mismatch')
    a,b=(unfrac(result['profiles'][x]['response_exact']) for x in ['A','B'])
    epsilon=(b-a)/(b+a)
    left=98*b.numerator*a.denominator; right=102*a.numerator*b.denominator
    require(comparison['epsilon_star_exact']==frac(epsilon), 'epsilon exact mismatch')
    with localcontext() as ctx:
        ctx.prec = 15
        rounded_error = Decimal(epsilon.numerator) / Decimal(epsilon.denominator)
    require(comparison['display_target_epsilon']==REFERENCE_ERROR
            and rounded_error==Decimal(REFERENCE_ERROR), 'reference error mismatch')
    require(left>right and str(left)==comparison['integer_comparison']['left'] and str(right)==comparison['integer_comparison']['right'], 'integer strict comparison failed')
    require(str(left-right)==comparison['integer_comparison']['positive_integer_margin'], 'integer margin mismatch')
    require(comparison['integer_comparison']['passed'] is True and comparison['epsilon_star_gt_002'] is True and epsilon>F(1,50), 'strict separation status mismatch')
    require(F(comparison['epsilon_star_display_bounds']['lower'])<=epsilon<=F(comparison['epsilon_star_display_bounds']['upper']), 'epsilon display invalid')
    validate_hashes(data_dir, ['input.json','provenance.json','short_gap_pair.json','exact_comparisons.json'])
    return {'status':'passed','profiles':2,'original_equation_residuals_exact_zero':residual_count,
            'strict_separation':'98 p_B > 102 p_A','solves_during_check':0}

def load_input():
    """Read the packaged fixed scientific definition and reject any alteration."""
    definition=read_json(data_path('short_gap_pair')/'input.json')
    require(definition==input_definition(), 'scientific input mismatch')
    return definition


def reproduce(output_dir: Path) -> dict:
    output_dir=fresh_directory(output_dir)
    require(solver.MATERIALS==MATERIALS, 'fixed materials differ from numerical solver')
    definition=load_input()
    dump(output_dir/'input.json',definition)
    dump(output_dir/'provenance.json',provenance(output_dir))
    started=time.perf_counter()
    output={'input_sha256':sha(output_dir/'input.json'),'profiles':{}}
    for name,pair in PROFILES.items():
        t=time.perf_counter()
        h,dets,residual=exact_solution(64,[x-1 for x in pair]); p=h[1][0]
        log,iv=interval_response(pair)
        require(F(iv['lower'])<=p<=F(iv['upper']), 'exact value outside interval')
        with localcontext() as ctx:
            ctx.prec=17
            rounded=str(Decimal(p.numerator)/Decimal(p.denominator))
        output['profiles'][name]={'layers_one_based':pair,'layers_zero_based':[x-1 for x in pair],
            'response_exact':frac(p),'verified_display_bounds':bounds(p),'display_17_digits':rounded,
            'reference_17_digits':REFERENCE_P[name],'display_matches':Decimal(rounded)==Decimal(REFERENCE_P[name]),
            'response_interval':iv,'log_response_interval':log,'all_128_original_residuals_exact_zero':not any(residual),
            'full_solution_exact':[[frac(v) for v in row] for row in h],
            'positive_reduced_determinants':len(dets),'seconds':time.perf_counter()-t}
        print('short-gap-pair',name,'exact residuals',len(residual),'seconds',output['profiles'][name]['seconds'],flush=True)
    a,b=(unfrac(output['profiles'][x]['response_exact']) for x in ['A','B'])
    eps=(b-a)/(b+a); left=98*b.numerator*a.denominator; right=102*a.numerator*b.denominator
    comparisons={'epsilon_star_exact':frac(eps),'epsilon_star_display_bounds':bounds(eps),
       'integer_comparison':{'relation':'98 p_B > 102 p_A','left':str(left),'right':str(right),
          'positive_integer_margin':str(left-right),'passed':left>right},
       'epsilon_star_gt_002':eps>F(1,50),'display_target_epsilon':REFERENCE_ERROR}
    require(left>right and eps>F(1,50), 'strict two-profile separation failed')
    output['seconds_total']=time.perf_counter()-started
    dump(output_dir/'short_gap_pair.json',output)
    dump(output_dir/'exact_comparisons.json',comparisons)
    dump(output_dir/'output_hashes.json',{p:sha(output_dir/p) for p in ['input.json','provenance.json','short_gap_pair.json','exact_comparisons.json']})
    return check(output_dir)

