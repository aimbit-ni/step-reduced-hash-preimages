#!/usr/bin/env python3
"""Unified zero-dependency verifier for step-reduced hash preimages (34 families).

Verifies full-round official test vectors, every preimage JSON dataset under
`families/`, and mandatory negative controls (N - 1, N + 1, and 1-bit flip)
using only the Python 3 standard library.

Usage:
  python3 verify.py
  python3 verify.py --family md5
  python3 verify.py --family haval-256-4
  python3 verify.py --selftest
"""
from __future__ import annotations

import argparse
from pathlib import Path

from verifiers import FAMILIES, self_test, verify_family


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--family", choices=("all",) + FAMILIES, default="all")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)

    self_test()
    if args.selftest:
        return 0

    root = Path(__file__).resolve().parent
    targets = FAMILIES if args.family == "all" else (args.family,)
    tot_ok = 0
    tot_all = 0
    for fam in targets:
        ok, cnt = verify_family(root, fam)
        tot_ok += ok
        tot_all += cnt
    print(f"TOTAL: {tot_ok}/{tot_all} PASS")
    return 0 if tot_ok == tot_all else 1


if __name__ == "__main__":
    raise SystemExit(main())
