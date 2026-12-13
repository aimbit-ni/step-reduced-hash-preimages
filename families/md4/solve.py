#!/usr/bin/env python3
"""Solve step-reduced MD4 compression preimages at N = 32, 33, 35, 36, 37, 38, or 39 steps.

Uses the standalone portable C11 solvers under ``solver/`` and independently
verifies every recovered 64-byte block against ``verifiers.md4`` (including N+-1
step and 1-bit-flip negative controls).

Target convention: ``physical_no_feedforward`` (default) or
``rolling_with_feedforward`` (supported for N = 36..39 via ``--mode rolling``).
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import struct
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from verifiers.common import check_neg_controls
from verifiers.md4 import (
    MD4_IV,
    md4_compress_physical,
    md4_compress_rolling,
    self_test as md4_self_test,
)

SOLVER_DIR = ROOT / "solver"
BINARY = SOLVER_DIR / "md4_solve"


def ensure_binary(force_build: bool = False) -> Path:
    if force_build or not BINARY.exists():
        make_exe = shutil.which("make")
        if make_exe:
            cmd = [make_exe, "-C", str(SOLVER_DIR)]
            if force_build:
                cmd.extend(["clean", "all"])
            else:
                cmd.append("all")
        else:
            cc = os.environ.get("CC") or shutil.which("cc") or shutil.which("gcc") or shutil.which("clang")
            if not cc:
                raise RuntimeError("No C compiler or 'make' found in PATH")
            srcs = [
                str(SOLVER_DIR / name)
                for name in ("main.c", "md4_ref.c", "solver_n32.c", "solver_n33.c", "solver_n35.c", "solver_n36_39.c")
            ]
            cmd = [cc, "-O3", "-Wall", "-Wextra", "-Wpedantic", "-std=c11", "-pthread", *srcs, "-o", str(BINARY)]
        subprocess.run(cmd, check=True)
    return BINARY


def normalize_hex(value: str, expected_len: int, label: str) -> str:
    cleaned = value.strip().lower()
    if cleaned.startswith("0x"):
        cleaned = cleaned[2:]
    if len(cleaned) != expected_len:
        raise ValueError(f"{label} must be {expected_len} hex chars, got {len(cleaned)}")
    bytes.fromhex(cleaned)
    return cleaned


def verify_hit(
    block_hex: str,
    steps: int,
    target_hex: str,
    iv_words: tuple[int, int, int, int],
    rolling: bool = False,
) -> dict[str, object]:
    block = bytes.fromhex(block_hex)
    if len(block) != 64:
        raise AssertionError(f"expected 64-byte block, got {len(block)}")
    fn = md4_compress_rolling if rolling else md4_compress_physical
    ff = bool(rolling)
    passed, out = check_neg_controls(
        lambda b, s: fn(b, s, cv=iv_words, feed_forward=ff),
        block,
        steps,
        48,
        target_hex,
    )
    if not passed:
        raise AssertionError(f"reference or negative-control check failed at steps={steps}: got {out}, expected {target_hex}")
    return {"block_hex": block_hex, "output_hex": out, "verified": True, "negative_controls": "ok"}


def main() -> int:
    default_threads = min(os.cpu_count() or 1, 3)
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("target_pos", nargs="?", help="128-bit target digest (32 hex chars, little-endian)")
    ap.add_argument("--steps", type=int, choices=(32, 33, 35, 36, 37, 38, 39),
                    help="step count (32, 33, 35, 36, 37, 38, or 39)")
    ap.add_argument("--target", dest="target_opt", help="128-bit target digest (32 hex chars)")
    ap.add_argument("--mode", choices=("physical", "rolling"), default="physical",
                    help="target convention for N=36..39 (default: physical)")
    ap.add_argument("--threads", type=int, default=default_threads,
                    help=f"worker threads (default: {default_threads})")
    ap.add_argument("--seed", type=int, default=0, help="sweep offset / fallback anchor seed (default: 0)")
    ap.add_argument("--anchor", help="N35 Q26 / N36-39 M+4 anchor constant (32-bit hex)")
    ap.add_argument("--max-anchors", type=int, default=16,
                    help="N35..N39 max anchors when --anchor is omitted (default: 16)")
    ap.add_argument("--all", action="store_true", help="sweep entire 2^32 domain instead of stopping on 1st hit")
    ap.add_argument("--iv", help="custom 128-bit IV (32 hex chars, default: standard MD4 IV)")
    ap.add_argument("--build", action="store_true", help="rebuild solver binary before running")
    ap.add_argument("--json", action="store_true", help="emit JSON summary")
    ap.add_argument("--self-test", action="store_true", help="run C + Python reference self-tests")
    args = ap.parse_args()

    binary = ensure_binary(force_build=args.build)

    if args.self_test:
        md4_self_test()
        subprocess.run([str(binary), "--self-test"], check=True)
        if args.steps is None and args.target_pos is None and args.target_opt is None:
            return 0

    if args.target_pos and args.target_opt:
        ap.error("pass target either positionally or via --target, not both")
    target_raw = args.target_opt or args.target_pos
    if args.steps is None or not target_raw:
        ap.error("--steps {32,33,35,36,37,38,39} and target_hex are required")
    if args.mode == "rolling" and args.steps < 36:
        ap.error("--mode rolling is only supported for --steps 36..39")

    rolling = args.mode == "rolling"
    target_hex = normalize_hex(target_raw, 32, "target")
    iv_words = MD4_IV
    iv_hex = None
    if args.iv:
        iv_hex = normalize_hex(args.iv, 32, "iv")
        iv_words = struct.unpack("<4I", bytes.fromhex(iv_hex))

    cmd = [
        str(binary),
        "--steps", str(args.steps),
        "--target", target_hex,
        "--threads", str(args.threads),
        "--seed", str(args.seed),
        "--json",
    ]
    if rolling:
        cmd.extend(["--mode", "rolling"])
    if args.all:
        cmd.append("--all")
    if iv_hex:
        cmd.extend(["--iv", iv_hex])
    if args.anchor is not None:
        cmd.extend(["--anchor", args.anchor])
    elif args.steps >= 35:
        cmd.extend(["--max-anchors", str(args.max_anchors)])

    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode not in (0, 1):
        sys.stderr.write(proc.stderr)
        return proc.returncode

    hits = []
    summary = None
    for line in proc.stdout.splitlines():
        if not line.strip():
            continue
        rec = json.loads(line)
        if rec.get("type") == "hit":
            checked = verify_hit(rec["block_hex"], args.steps, target_hex, iv_words, rolling=rolling)
            entry = {**rec, **checked}
            hits.append(entry)
        elif rec.get("type") == "summary":
            summary = rec

    if args.json:
        print(json.dumps({"steps": args.steps, "mode": args.mode, "target_hex": target_hex,
                          "hits": hits, "summary": summary}, indent=2))
    else:
        for idx, h in enumerate(hits):
            coord = f"q31={h['q31']}" if "q31" in h else f"q27={h['q27']}"
            extra = f" anchor={h['anchor']}" if "anchor" in h else ""
            print(f"[{idx}] steps={args.steps} {coord}{extra} verified=True "
                  f"neg(N+-1,1bit)=OK\n    block={h['block_hex']}")
        if summary:
            rate_m = summary["rate"] / 1e6
            print(f"done: steps={args.steps} threads={summary['threads']} hits={summary['hits']} "
                  f"evals={summary['evals']} seconds={summary['seconds']:.4f} rate={rate_m:.2f}M/s")

    return 0 if hits else 1


if __name__ == "__main__":
    raise SystemExit(main())
