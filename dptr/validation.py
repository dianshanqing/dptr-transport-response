"""Read-only integrity, dependency and scientific-record validation."""
import csv
from fractions import Fraction
import importlib
import json
from pathlib import Path, PurePosixPath
from . import __version__
from .paths import PACKAGE_ROOT, DATA_ROOT, read_json, require, sha256
from .runtime import INPUTS, TASK_MODULES, source_hashes

EXCLUDED = {'.git','.venv','__pycache__','outputs','reruns'}

def release_files():
    return {p.relative_to(PACKAGE_ROOT).as_posix():p for p in PACKAGE_ROOT.rglob('*')
            if p.is_file() and not any(part in EXCLUDED for part in p.relative_to(PACKAGE_ROOT).parts)}

def checked_path(name):
    rel=PurePosixPath(name)
    require(not rel.is_absolute() and '..' not in rel.parts and '\\' not in name and ':' not in name,
            'unsafe relative release path: '+name)
    path=(PACKAGE_ROOT/name).resolve()
    require(path.is_relative_to(PACKAGE_ROOT) and path.is_file(), 'missing release dependency: '+name)
    return path

def check_integrity():
    actual=release_files()
    require(all(not p.is_symlink() for p in PACKAGE_ROOT.rglob('*')), 'symbolic links are not part of the release')
    manifest={}
    for line in (PACKAGE_ROOT/'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
        checksum,name=line.split('  ',1)
        require(name not in manifest and name!='SHA256SUMS.txt','duplicate or self-containing manifest')
        require(sha256(checked_path(name))==checksum,'SHA-256 mismatch: '+name)
        manifest[name]=checksum
    require(set(manifest)==set(actual)-{'SHA256SUMS.txt'},'release file set differs from SHA256SUMS.txt')
    require((PACKAGE_ROOT/'VERSION').read_text(encoding='utf-8').splitlines()[0]==__version__,'version mismatch')
    return manifest

def check_indexes():
    all_paths=set(release_files())
    for filename,prefix,suffix in [('code_index.csv','dptr/','.py'),('data_index.csv','data/',None)]:
        with (PACKAGE_ROOT/filename).open(encoding='utf-8-sig',newline='') as stream:
            rows=list(csv.DictReader(stream))
        expected={p for p in all_paths if (p.startswith(prefix) and (suffix is None or p.endswith(suffix)))}
        if filename=='code_index.csv':
            expected|={p for p in all_paths if p.startswith('tests/') and p.endswith('.py')}
            expected.add('check.py')
        require(len({r['path'] for r in rows})==len(rows),'duplicate index path')
        require({r['path'] for r in rows}==expected,'incomplete index: '+filename)
        for row in rows:
            path=checked_path(row['path'])
            require(sha256(path)==row['sha256'] and path.stat().st_size==int(row['bytes']), 'index mismatch: '+row['path'])
            require(bool(row['purpose']), 'file purpose missing: '+row['path'])
    with (PACKAGE_ROOT/'evidence_index.csv').open(encoding='utf-8-sig',newline='') as stream:
        rows=list(csv.DictReader(stream))
    require(len({r['evidence_id'] for r in rows})==len(rows),'duplicate evidence ID')
    for row in rows:
        for field in ['input_files','output_files']:
            for name in row[field].split(';'):
                checked_path(name)
    manifest = read_json(DATA_ROOT/'input_manifest.json')
    require(manifest['version'] == __version__ and manifest['task_inputs'] == INPUTS,
            'incorrect task manifest')
    require(set(manifest['files']) == {path for paths in INPUTS.values() for path in paths},
            'incomplete input manifest')
    require({row['task'] for row in rows} == set(INPUTS), 'missing evidence task')
    for row in rows:
        task = row['task']
        require(row['input_files'].split(';') == INPUTS[task], 'evidence input mismatch: '+task)
        require(row['scope'] and row['verification_type'] and row['scientific_conclusion'],
                'incomplete evidence description')
    for name,checksum in manifest['files'].items():
        require(sha256(checked_path(name))==checksum,'input manifest mismatch: '+name)
    for row in rows:
        folder = TASK_MODULES.get(row['task'], ('figures', 'figure_sources'))[1]
        recorded = read_json(DATA_ROOT / folder / 'run_metadata.json')['outputs_sha256']
        require(set(row['output_files'].split(';')) <= {f'data/{folder}/{p}' for p in recorded},
                'wrong evidence output: '+row['task'])
    return {'code_data_evidence_indexes':'PASS','evidence_items':len(rows)}

def check_runtime_metadata():
    results=[]
    for task,(_,folder) in {**TASK_MODULES,'figure-sources':('figures','figure_sources')}.items():
        data_dir=DATA_ROOT/folder
        record=read_json(data_dir/'run_metadata.json')
        require(record['version']==__version__ and record['task']==task and record['status']=='completed','runtime version/task mismatch')
        require(record['source_sha256']==source_hashes(),'current code differs from recorded recomputation: '+task)
        require(set(record['inputs_sha256']) == set(INPUTS[task]), 'incorrect task inputs: '+task)
        expected = {p.relative_to(data_dir).as_posix() for p in data_dir.rglob('*') if p.is_file()
                    and p.name != 'run_metadata.json'
                    and p.relative_to(PACKAGE_ROOT).as_posix() not in INPUTS[task]}
        outputs = set(record['outputs_sha256'])
        require(expected <= outputs and outputs <= expected | {'input.json'}, 'incomplete output set: '+task)
        for name,checksum in record['inputs_sha256'].items():
            require(sha256(checked_path(name))==checksum,'recorded calculation input mismatch: '+name)
        for name,checksum in record['outputs_sha256'].items():
            require(name not in ('run_metadata.json',) and '..' not in PurePosixPath(name).parts,'invalid result path')
            path=data_dir/name
            require(path.is_file() and sha256(path)==checksum,'recorded calculation output mismatch: '+task+'/'+name)
        results.append(task)
    return results

def check_pair_family_inclusion():
    pair=read_json(DATA_ROOT/'short_gap_pair/short_gap_pair.json')['profiles']
    with (DATA_ROOT/'short_gap_family/responses.jsonl').open(encoding='utf-8') as stream:
        records={tuple(r['input']['layers_one_based']):r for r in map(json.loads,stream)}
    for profile in pair.values():
        exact=Fraction(int(profile['response_exact']['numerator']),int(profile['response_exact']['denominator']))
        item=records[tuple(profile['layers_one_based'])]['response']
        require(Fraction(item['lower'])<=exact<=Fraction(item['upper']),'exact pair response outside corresponding family interval')
    return {'exact_profiles_in_complete_family':2}

def check_all():
    before=check_integrity()
    indexes=check_indexes()
    results={}
    for task,(module,folder) in TASK_MODULES.items():
        results[task]=importlib.import_module('.'+module,__package__).check(DATA_ROOT/folder)
    from . import figures
    results['figure-sources']=figures.check(DATA_ROOT/'figure_sources')
    results['pair_family_consistency']=check_pair_family_inclusion()
    results['runtime_metadata']=check_runtime_metadata()
    require(check_integrity()==before,'read-only check changed release contents')
    return {'status':'PASS','version':__version__,'release_hashes_verified':len(before),'indexes':indexes,'scientific_checks':results,'release_unchanged':True}
