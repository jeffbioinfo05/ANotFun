#!/usr/bin/env python3
"""Check the virulence databases required by ANotFun.

Does not auto-download (URLs change often); it only verifies the files
are present and points to where to get them. See docs/databases.md.

Usage:
    python workflow/scripts/prepare_databases.py --config config/config.yaml
"""
import argparse
import sys

import yaml

INFO = {
    "phibase": "PHI-base (protein FASTA) - http://www.phi-base.org/download.htm",
    "dfvf": "DFVF (protein FASTA) - http://sysbio.unl.edu/DFVF/ (Download section)",
}


def is_fasta(path):
    try:
        with open(path) as fh:
            return fh.read(1) == ">"
    except OSError:
        return False


def main():
    ap = argparse.ArgumentParser(description="Check ANotFun databases.")
    ap.add_argument("--config", default="config/config.yaml")
    args = ap.parse_args()
    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    ok = True
    for key, path in cfg["databases"].items():
        if is_fasta(path):
            print(f"[OK]    {key}: {path}")
        else:
            ok = False
            print(f"[MISSING] {key}: '{path}' absent or not a FASTA.")
            print(f"          {INFO.get(key, '')}")
    print("\nFungAMR is downloaded automatically by ChroQueTas at install time.")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
