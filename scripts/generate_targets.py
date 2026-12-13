#!/usr/bin/env python3
"""Deterministic uniform random target generator for step-reduced hash benchmarks.

Derives each target as SHA-256(f"{prefix}-{i}")[:digest_bytes] using only the
Python 3 standard library.

Examples:
  python3 -B scripts/generate_targets.py --prefix md5-n32-2blk-test --count 3 --bytes 16
  python3 -B scripts/generate_targets.py --prefix haval2564-bench --count 20 --bytes 32 --json
"""
from __future__ import annotations

import argparse
import hashlib
import json


def generate_targets(prefix: str, count: int, digest_bytes: int, start: int = 0) -> list[dict[str, object]]:
    if count < 1:
        raise ValueError(f"count must be >= 1, got {count}")
    if not 1 <= digest_bytes <= 32:
        raise ValueError(f"bytes must be in 1..32, got {digest_bytes}")
    rows: list[dict[str, object]] = []
    for idx in range(start, start + count):
        seed_str = f"{prefix}-{idx}"
        digest = hashlib.sha256(seed_str.encode("utf-8")).digest()[:digest_bytes]
        rows.append(
            {
                "index": idx,
                "seed": seed_str,
                "bytes": digest_bytes,
                "target_hex": digest.hex(),
            }
        )
    return rows


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--prefix", required=True, help="Seed prefix; hashes f'{prefix}-{i}'")
    ap.add_argument("--count", type=int, default=20, help="Number of targets to generate (default: 20)")
    ap.add_argument("--bytes", type=int, default=16, help="Digest length in bytes, e.g. 16 or 32 (default: 16)")
    ap.add_argument("--start", type=int, default=0, help="Starting index i (default: 0)")
    ap.add_argument("--json", action="store_true", help="Emit JSON array instead of plain hex lines")
    args = ap.parse_args(argv)

    rows = generate_targets(args.prefix, args.count, args.bytes, start=args.start)
    if args.json:
        print(json.dumps(rows, indent=2))
    else:
        for row in rows:
            print(row["target_hex"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
