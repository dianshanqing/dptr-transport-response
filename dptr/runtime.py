"""Reproduction provenance for explicitly requested computations."""
from datetime import datetime, timezone
from pathlib import Path
import json
import platform
import mpmath
from . import __version__
from .paths import PACKAGE_ROOT, sha256, require

TASK_MODULES = {
    'pair-separation': ('separation', 'pair_separation'),
    'paired-layouts': ('paired_layouts', 'paired_layouts'),
    'material-box': ('material_box','material_box'),
    'response-arrangements': ('response','response_arrangements'),
    'precision-grid': ('precision','precision_windows'),
    'center-analysis': ('center','center_analysis'),
    'short-gap-pair': ('short_gap_pair','short_gap_pair'),
    'short-gap-family': ('short_gap_family','short_gap_family'),
    'algebra': ('algebra','algebra'),
    'transport-controls': ('controls','transport_controls'),
    'layout-bounds': ('bounds','layout_bounds'),
}

INPUTS = {
    'pair-separation': ['data/pair_separation/input.json', 'data/material_box/input.json',
                        'data/material_box/thresholds.json'],
    'paired-layouts': ['data/paired_layouts/input.json'],
    'material-box':['data/material_box/input.json','data/material_box/thresholds.json'],
    'response-arrangements':['data/response_arrangements/input.json'],
    'precision-grid':['data/precision_windows/input.json'],
    'center-analysis':['data/response_arrangements/arrangements.json','data/figure_sources/representative_errors.csv'],
    'short-gap-pair':['data/short_gap_pair/input.json'],
    'short-gap-family':['data/short_gap_family/input.json'],
    'algebra':['data/algebra/input.json'],
    'transport-controls':['data/transport_controls/input.json'],
    'layout-bounds':['data/layout_bounds/input.json'],
    'figure-sources':['data/response_arrangements/arrangements.json','data/precision_windows/precision_grid.csv'],
}

def source_hashes():
    return {p.relative_to(PACKAGE_ROOT).as_posix():sha256(p)
            for p in sorted((PACKAGE_ROOT/'dptr').glob('*.py'))}

def write_metadata(task, output_dir, seconds, result, input_overrides=None):
    output_dir=Path(output_dir)
    paths={name:PACKAGE_ROOT/name for name in INPUTS[task]}
    if input_overrides:
        paths.update(input_overrides)
    require(all(p.is_file() for p in paths.values()), 'reproduction dependency is missing')
    outputs={p.relative_to(output_dir).as_posix():sha256(p)
             for p in sorted(output_dir.rglob('*')) if p.is_file()}
    record={
        'project':'Transport Response and Material Information', 'short_name':'DPTR',
        'version':__version__, 'task':task, 'completed_utc':datetime.now(timezone.utc).isoformat(),
        'status':'completed', 'python':platform.python_version(), 'mpmath':mpmath.__version__,
        'seconds':seconds, 'source_sha256':source_hashes(),
        'inputs_sha256':{name:sha256(p) for name,p in paths.items()}, 'outputs_sha256':outputs,
        'validation':result,
        'calculation_type':'interval postprocessing' if task in ('center-analysis','figure-sources') else 'fresh numerical or exact calculation',
    }
    with (output_dir/'run_metadata.json').open('x',encoding='utf-8') as stream:
        json.dump(record,stream,indent=2);stream.write('\n')
    return record
