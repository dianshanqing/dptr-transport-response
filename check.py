"""Read-only release verification entry point."""
import argparse
from dptr.__main__ import main
if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true',required=True)
    parser.parse_args()
    raise SystemExit(main(['check']))
