"""Response intervals for all two-substitution profiles at 64 layers.

Every reproduction computes all 1,891 base profiles once, then derives all
61 by 31 subfamilies using exact rational arithmetic on saved interval endpoints.
"""
from __future__ import annotations
import csv
import io
import itertools
import json
import os
import time
from datetime import datetime, timezone
from fractions import Fraction as F
from pathlib import Path
from . import short_gap_pair as core
from .paths import require, read_json, data_path

PAIRS=list(itertools.combinations(range(2,64),2))
def pair_input(pair):
    i,j=pair
    return {'L':64,'w':2,'layers_one_based':[i,j],'layers_zero_based':[i-1,j-1],
      'Delta':j-i,'left_baseline_layers':i-1,'right_baseline_layers':64-j,
      'materials':core.MATERIALS,'source':[1,1],'left_boundary':[0,0],'right_boundary':[1,1]}

def response_extrema(entries):
    require(bool(entries),'empty extrema input')
    low=[F(x['response']['lower']) for x in entries]; high=[F(x['response']['upper']) for x in entries]
    a=(min(low),min(high));b=(max(low),max(high))
    minimum=[x['input']['layers_one_based'] for x,l in zip(entries,low) if l<=a[1]]
    maximum=[x['input']['layers_one_based'] for x,h in zip(entries,high) if h>=b[0]]
    if len(entries)==1: eps=(F(0),F(0)); rep=a
    else:
        eps=(max(F(0),(b[0]-a[1])/(b[0]+a[1])),(b[1]-a[0])/(b[1]+a[0]))
        rep=(2*a[0]*b[0]/(a[0]+b[0]),2*a[1]*b[1]/(a[1]+b[1]))
    require(F(0)<=eps[0]<=eps[1]<1,'invalid optimal error interval')
    decision='sufficient' if eps[1]<=F(1,50) else ('insufficient' if eps[0]>F(1,50) else 'unresolved')
    return {'a':a,'b':b,'eps':eps,'rep':rep,'min_candidates':minimum,'max_candidates':maximum,'decision':decision}

def display_interval(v,digits=22):
    return {'lower':core.bounds(v[0],digits)['lower'],'upper':core.bounds(v[1],digits)['upper']}

def serialized_extrema(result):
    return {'p_min':display_interval(result['a']),'p_max':display_interval(result['b']),
       'epsilon_star':display_interval(result['eps']),'R_star':display_interval(result['rep']),
       'epsilon_star_exact_endpoint_fractions':[core.frac(v) for v in result['eps']],
       'R_star_exact_endpoint_fractions':[core.frac(v) for v in result['rep']],
       'min_candidates':result['min_candidates'],'max_candidates':result['max_candidates'],
       'decision':result['decision'],
       'candidate_semantics':'unique if one candidate; otherwise tied or unresolved, never midpoint-ranked'}

def derive(records):
    allrows=[]; extrema={}; table=[]; monotonic={'certified_by_disjoint_intervals':0,'overlap_compatible':0,'contradictions':0}
    for b in range(1,32):
        for delta in range(1,62):
            subset=[x for x in records if x['input']['Delta']>=delta and x['input']['left_baseline_layers']>=b and x['input']['right_baseline_layers']>=b]
            n=64-2*b; expected=(n-delta)*(n-delta+1)//2 if delta<n else 0
            require(len(subset)==expected,'closed-form subset count mismatch')
            row={'b_boundary':b,'Delta0':delta,'count':len(subset),'status':'NA' if not subset else 'nonempty'}
            if subset:
                result=response_extrema(subset);extrema[b,delta]=result;row.update(serialized_extrema(result))
            allrows.append(row)
    # Exact set inclusion proves true epsilon monotonicity; endpoints detect inconsistency.
    for (b,delta),child in extrema.items():
        for parent_key in [(b-1,delta),(b,delta-1)]:
            if parent_key not in extrema:continue
            parent=extrema[parent_key]
            require(child['eps'][0]<=parent['eps'][1],'nested-family optimum intervals contradict monotonicity')
            if child['eps'][1]<=parent['eps'][0]:monotonic['certified_by_disjoint_intervals']+=1
            else:monotonic['overlap_compatible']+=1
    for b in [1,4,8,12,16]:
        rows=[r for r in allrows if r['b_boundary']==b and r['status']=='nonempty']
        passed=[r for r in rows if r['decision']=='sufficient']
        if not passed:table.append({'b_boundary':b,'minimum_certified_passing_Delta0':None,'status':'no certified passing nonempty family'});continue
        chosen=passed[0];delta=chosen['Delta0'];prev=next((r for r in rows if r['Delta0']==delta-1),None)
        is_threshold=delta==1 or (prev is not None and prev['decision']=='insufficient')
        table.append({'b_boundary':b,'minimum_certified_passing_Delta0':delta,'actual_threshold_certified':is_threshold,
           'preceding_decision':prev['decision'] if prev else None,'preceding_epsilon_star':prev['epsilon_star'] if prev else None,**chosen})
    return {'family_count':1891,'nonempty_count':len(extrema),'empty_count':1891-len(extrema),
       'rows':allrows,'summary_table':table,'monotonicity':monotonic,
       'scope':'All 1,891 position pairs and 1,891 spacing and boundary constraints at the fixed material pair.',
       'display':'Bounds are rounded outward to 22 significant digits. Exact endpoint fractions are stored for epsilon_star and R_star.'}

def write_csv(path,rows,fields):
    with path.open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for r in rows:w.writerow({k:(json.dumps(r.get(k),ensure_ascii=False,separators=(',',':')) if isinstance(r.get(k),(dict,list)) else r.get(k,'NA')) for k in fields})

def input_definition():
    return {'schema':'short-gap-family-input-v2','L':64,'w':2,'materials':json.loads(json.dumps(core.MATERIALS)),
      'pairs_one_based':[list(p) for p in PAIRS],'order':'lexicographic; each exactly once','count':1891,
      'Delta0_values':list(range(1,62)),'boundary_values':list(range(1,32)),
      'family':'2<=i<j<=63; j-i>=Delta0; i-1>=b_boundary; 64-j>=b_boundary',
      'source':[1,1],'left_boundary':[0,0],'right_boundary':[1,1],
      'interval_dps':60,'log_width_limit':'1e-30','threshold':'0.02',
      'display_digits':22,'endpoint_export':'native dyadic endpoint -> exact decimal; derived arithmetic exact Fraction; displayed bounds floor/ceiling',
      'summary_boundary_rows':[1,4,8,12,16],
      'scope':'Two substitutions among layers 2 through 63 of a 64-layer medium with fixed noncommuting material matrices.'}

def load_records(data_dir):
    input_hash=core.sha(data_dir/'input.json')
    entries=[]; previous=input_hash
    with (data_dir/'responses.jsonl').open(encoding='utf-8') as f:
        for line in f:
            require(line.endswith('\n'), 'incomplete record line; retain and investigate')
            entry=json.loads(line); saved=entry.pop('record_sha256')
            require(core.digest(entry)==saved, 'record hash mismatch')
            require(entry['previous_record_sha256']==previous, 'broken record chain')
            require(entry['plan_sha256']==input_hash, 'record scientific input hash mismatch')
            entry['record_sha256']=saved; previous=saved
            require(len(entries)<len(PAIRS), 'excess records')
            pair=PAIRS[len(entries)]
            require(entry['input']==json.loads(json.dumps(pair_input(pair))), 'record input/order mismatch')
            require(entry['input_sha256']==core.digest(entry['input']), 'record input hash mismatch')
            require(entry['status']=='passed', 'failed record retained; reproduction failed')
            require(F(entry['response']['lower'])>0 and F(entry['response']['upper'])>=F(entry['response']['lower']), 'bad response interval')
            core.validate_response_record(entry['log_response'], entry['response'])
            require(entry['log_response']['working_dps']==60, 'unexpected working precision')
            require(F(entry['log_response']['lower'])<=F(entry['log_response']['upper']), 'bad logarithm interval')
            entries.append(entry)
    require(len(entries)==1891, 'base family incomplete')
    return entries,previous

def base_rows(records):
    return [{'i':r['input']['layers_one_based'][0],'j':r['input']['layers_one_based'][1],
       'Delta':r['input']['Delta'],'left_baseline_layers':r['input']['left_baseline_layers'],
       'right_baseline_layers':r['input']['right_baseline_layers'],'p_lower':r['response']['lower'],
       'p_upper':r['response']['upper'],'status':r['status'],'input_sha256':r['input_sha256'],
       'record_sha256':r['record_sha256'],'seconds':r['seconds']} for r in records]

FAMILY_FIELDS=['b_boundary','Delta0','count','status','decision','p_min','p_max','epsilon_star','R_star','min_candidates','max_candidates']
OUTPUT_FILES=['input.json','provenance.json','responses.jsonl','family_summary.json','all_pairs.csv','all_subfamilies.csv','extrema_candidates.json','summary_table.json']

def candidates(result):
    return {'method':'interval dominance; include all potential ties; no midpoint ranking',
       'rows':[{k:r[k] for k in ['b_boundary','Delta0','count','min_candidates','max_candidates']} for r in result['rows'] if r['status']=='nonempty']}

def csv_rows(rows,fields):
    return [{k: (json.dumps(r[k],ensure_ascii=False,separators=(',',':')) if isinstance(r.get(k),(dict,list)) else str(r.get(k,'NA'))) for k in fields} for r in rows]

def check(data_dir: Path) -> dict:
    data_dir=Path(data_dir)
    require(read_json(data_dir/'input.json')==input_definition(), 'scientific input mismatch')
    prov=read_json(data_dir/'provenance.json'); core.validate_sources(prov['source_hashes'],family=True)
    require(prov['input_sha256']==core.sha(data_dir/'input.json'), 'input provenance mismatch')
    core.validate_hashes(data_dir,OUTPUT_FILES)
    records,last=load_records(data_dir)
    recorded=read_json(data_dir/'family_summary.json'); derived=derive(records)
    for key,value in derived.items():
        require(recorded[key]==value, 'derived evidence mismatch: '+key)
    require(recorded['last_record_sha256']==last, 'last record hash mismatch')
    require(recorded['input_sha256']==core.sha(data_dir/'input.json'), 'summary input mismatch')
    require(read_json(data_dir/'summary_table.json')==derived['summary_table'], 'table mismatch')
    require(read_json(data_dir/'extrema_candidates.json')==candidates(derived), 'extrema candidates mismatch')
    for name,expected,fields in [('all_pairs.csv',base_rows(records),list(base_rows(records)[0])),('all_subfamilies.csv',derived['rows'],FAMILY_FIELDS)]:
        with (data_dir/name).open(encoding='utf-8',newline='') as f:
            actual=list(csv.DictReader(f))
        require(actual==csv_rows(expected,fields), 'CSV scientific content mismatch: '+name)
    decisions={d:sum(r.get('decision')==d for r in derived['rows']) for d in ['sufficient','insufficient','unresolved']}
    require(derived['nonempty_count']==961 and derived['empty_count']==930, 'family count mismatch')
    require(decisions=={'sufficient':931,'insufficient':30,'unresolved':0}, 'classification mismatch')
    return {'status':'passed','base_pairs':len(records),'subfamilies':len(derived['rows']),
            'nonempty':derived['nonempty_count'],'empty':derived['empty_count'],**decisions,'solves_during_check':0}

def load_input():
    """Read the packaged fixed scientific definition and reject any alteration."""
    definition=read_json(data_path('short_gap_family')/'input.json')
    require(definition==input_definition(), 'scientific input mismatch')
    return definition


def reproduce(output_dir: Path) -> dict:
    output_dir=core.fresh_directory(output_dir)
    definition=load_input()
    core.dump(output_dir/'input.json',definition)
    core.dump(output_dir/'provenance.json',core.provenance(output_dir,family=True))
    previous=input_hash=core.sha(output_dir/'input.json'); records=[]
    with (output_dir/'responses.jsonl').open('x',encoding='utf-8',newline='\n') as f:
        for index,pair in enumerate(PAIRS,1):
            t=time.perf_counter(); inp=pair_input(pair)
            entry={'input':inp,'input_sha256':core.digest(inp),'plan_sha256':input_hash,
                   'previous_record_sha256':previous,'started_utc':datetime.now(timezone.utc).isoformat()}
            try:
                log,p=core.interval_response(pair)
                require(F(p['lower'])>0, 'response not positive')
                entry.update(status='passed',log_response=log,response=p,seconds=time.perf_counter()-t)
            except BaseException as exc:
                entry.update(status='failed',error=repr(exc),seconds=time.perf_counter()-t)
                entry['record_sha256']=core.digest(entry)
                f.write(json.dumps(entry,ensure_ascii=False)+'\n'); f.flush(); os.fsync(f.fileno())
                raise
            entry['record_sha256']=core.digest(entry); previous=entry['record_sha256']
            f.write(json.dumps(entry,ensure_ascii=False)+'\n'); f.flush(); os.fsync(f.fileno())
            records.append(entry)
            if index<=3 or index%200==0 or index==len(PAIRS):
                print('short-gap-family pair',pair,'completed',index,'of',len(PAIRS),'seconds',entry['seconds'],flush=True)
    result=derive(records); result['input_sha256']=input_hash; result['last_record_sha256']=previous
    core.dump(output_dir/'family_summary.json',result)
    base=base_rows(records); write_csv(output_dir/'all_pairs.csv',base,list(base[0]))
    write_csv(output_dir/'all_subfamilies.csv',result['rows'],FAMILY_FIELDS)
    core.dump(output_dir/'extrema_candidates.json',candidates(result)); core.dump(output_dir/'summary_table.json',result['summary_table'])
    core.dump(output_dir/'output_hashes.json',{name:core.sha(output_dir/name) for name in OUTPUT_FILES})
    return check(output_dir)
