"""DPTR command line: read-only checks and isolated reproducible outputs."""
import argparse
import importlib
import json
import sys
import time
from pathlib import Path
from .paths import prepare_output
from .runtime import TASK_MODULES, write_metadata

def main(argv=None):
    parser=argparse.ArgumentParser(prog='python -B -m dptr')
    sub=parser.add_subparsers(dest='action',required=True)
    sub.add_parser('check',help='read-only release and scientific validation')
    rep=sub.add_parser('reproduce',help='run one complete calculation into a new directory')
    rep.add_argument('--task',required=True,choices=sorted(TASK_MODULES))
    rep.add_argument('--output-dir',required=True,type=Path)
    fig=sub.add_parser('export-figures',help='export the four numeric source tables used for author-prepared figures')
    fig.add_argument('--output-dir',required=True,type=Path)
    fig.add_argument('--response-dir',type=Path)
    fig.add_argument('--precision-dir',type=Path)
    args=parser.parse_args(argv)
    try:
        if args.action=='check':
            from .validation import check_all
            result=check_all()
        else:
            output=prepare_output(args.output_dir)
            started=time.perf_counter()
            if args.action=='reproduce':
                module=importlib.import_module('.'+TASK_MODULES[args.task][0],__package__)
                result=module.reproduce(output)
                write_metadata(args.task,output,time.perf_counter()-started,result)
            else:
                from .figures import export
                result=export(output,response_data=args.response_dir,precision_data=args.precision_dir)
                overrides={}
                if args.response_dir: overrides['data/response_arrangements/arrangements.json']=args.response_dir/'arrangements.json'
                if args.precision_dir: overrides['data/precision_windows/precision_grid.csv']=args.precision_dir/'precision_grid.csv'
                write_metadata('figure-sources',output,time.perf_counter()-started,result,overrides)
        print(json.dumps(result,ensure_ascii=False,indent=2))
        return 0
    except Exception as error:
        print(f'DPTR failed: {type(error).__name__}: {error}',file=sys.stderr)
        return 1

if __name__=='__main__':
    raise SystemExit(main())
