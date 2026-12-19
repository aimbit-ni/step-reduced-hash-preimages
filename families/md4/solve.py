#!/usr/bin/env python3
"""Live arbitrary-target preimage solver for step-reduced MD4 (N = 32..45).

Compiles standalone C11/NEON solvers into a temporary build cache (never writing
binaries into the repository) and independently verifies every recovered message
against ``verifiers.md4`` (including N-1, N+1, and 1-bit flip negative controls).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from verifiers.md4 import (  # noqa: E402
    MD4_IV,
    md4_compress_physical,
    md4_compress_rolling,
    md4_padded,
    self_test as md4_self_test,
)

SOLVER_DIR = ROOT / "solver"


def find_compiler() -> str:
    for cand in (os.environ.get("CC"), "cc", "gcc", "clang"):
        if cand and shutil.which(cand):
            return cand
    raise RuntimeError("No C11 compiler found in PATH (install gcc or clang, or set CC=...)")


def _cache_dir() -> Path:
    uid = os.getuid() if hasattr(os, "getuid") else 0
    tag = f"{platform.system().lower()}_{platform.machine().lower()}_{uid}"
    cache = Path(tempfile.gettempdir()) / f"md4_live_solvers_{tag}"
    cache.mkdir(parents=True, exist_ok=True)
    return cache


def compile_single(src_name: str, force_build: bool = False) -> Path:
    src = SOLVER_DIR / src_name
    cc = find_compiler()
    cache = _cache_dir()
    key = hashlib.sha256(f"{cc}:{src}".encode()).hexdigest()[:10]
    exe = cache / f"{src.stem}_{key}"
    if not force_build and exe.is_file() and exe.stat().st_mtime >= src.stat().st_mtime:
        return exe
    cmd = [cc, "-O3", "-std=c11", "-D_POSIX_C_SOURCE=200809L", "-pthread", str(src), "-o", str(exe)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Compilation failed for {src}:\n{res.stderr}")
    return exe


def ensure_binary(force_build: bool = False) -> Path:
    cc = find_compiler()
    srcs = [
        SOLVER_DIR / name
        for name in ("main.c", "md4_ref.c", "solver_n32.c", "solver_n33.c", "solver_n35.c", "solver_n36_39.c")
    ]
    hdr = SOLVER_DIR / "md4_common.h"
    cache = _cache_dir()
    key = hashlib.sha256(f"{cc}:{[str(p) for p in srcs]}".encode()).hexdigest()[:10]
    exe = cache / f"md4_solve_{key}"
    newest = max(p.stat().st_mtime for p in (*srcs, hdr) if p.is_file())
    if not force_build and exe.is_file() and exe.stat().st_mtime >= newest:
        return exe
    cmd = [
        cc, "-O3", "-Wall", "-Wextra", "-Wpedantic", "-std=c11",
        "-D_POSIX_C_SOURCE=200809L", "-pthread", *(str(p) for p in srcs), "-o", str(exe),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Compilation failed for md4_solve:\n{res.stderr}")
    return exe


def normalize_hex(value: str, expected_len: int, label: str) -> str:
    cleaned = value.strip().lower()
    if cleaned.startswith("0x"):
        cleaned = cleaned[2:]
    if len(cleaned) != expected_len:
        raise ValueError(f"{label} must be {expected_len} hex chars, got {len(cleaned)}")
    bytes.fromhex(cleaned)
    return cleaned


def verify_hit(block_hex: str, steps: int, target_hex: str, iv_words: tuple[int, int, int, int],
               rolling: bool = False) -> dict[str, object]:
    block = bytes.fromhex(block_hex)
    if len(block) != 64:
        raise AssertionError(f"expected 64-byte block, got {len(block)}")
    fn = md4_compress_rolling if rolling else md4_compress_physical
    ff = bool(rolling)
    out = fn(block, steps, cv=iv_words, feed_forward=ff).hex()
    if out != target_hex:
        raise AssertionError(f"reference mismatch at steps={steps}: got {out}, expected {target_hex}")

    flipped = bytes([block[0] ^ 1]) + block[1:]
    neg_bit = fn(flipped, steps, cv=iv_words, feed_forward=ff).hex() == target_hex
    neg_minus = fn(block, steps - 1, cv=iv_words, feed_forward=ff).hex() == target_hex
    neg_plus = fn(block, steps + 1, cv=iv_words, feed_forward=ff).hex() == target_hex
    if neg_bit or neg_minus or neg_plus:
        raise AssertionError(f"negative control failed (bit={neg_bit}, N-1={neg_minus}, N+1={neg_plus})")
    return {"block_hex": block_hex, "output_hex": out, "verified": True, "negative_controls": "ok"}


def verify_padded_hit(msg_hex: str, steps: int, target_hex: str) -> dict[str, object]:
    msg = bytes.fromhex(msg_hex)
    out = md4_padded(msg, steps, rolling=True).hex()
    if out != target_hex:
        raise AssertionError(f"padded mismatch at steps={steps}: got {out}, expected {target_hex}")
    flipped = bytes([msg[0] ^ 1]) + msg[1:]
    neg_bit = md4_padded(flipped, steps, rolling=True).hex() == target_hex
    neg_minus = md4_padded(msg, steps - 1, rolling=True).hex() == target_hex
    neg_plus = md4_padded(msg, steps + 1, rolling=True).hex() == target_hex
    if neg_bit or neg_minus or neg_plus:
        raise AssertionError(f"padded negative control failed (bit={neg_bit}, N-1={neg_minus}, N+1={neg_plus})")
    return {"message_hex": msg_hex, "output_hex": out, "verified": True, "negative_controls": "ok"}


def main() -> int:
    default_threads = min(os.cpu_count() or 2, 8)
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("target_pos", nargs="?", help="128-bit target digest (32 hex chars, little-endian)")
    ap.add_argument("--setting", choices=("compress", "1blk-padded", "2blk-padded"), default="compress")
    ap.add_argument("--steps", type=int, choices=tuple(range(32, 46)))
    ap.add_argument("--target", dest="target_opt", help="128-bit target digest (32 hex chars)")
    ap.add_argument("--target-text", help="derive unbiased 128-bit target from any string via SHA-256")
    ap.add_argument("--random", action="store_true", help="draw a fresh random 128-bit target from os.urandom")
    ap.add_argument("--mode", choices=("physical", "rolling"), default="physical")
    ap.add_argument("--threads", type=int, default=default_threads)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--anchor", help="N35 Q26 / N36-39 M+4 anchor constant (32-bit hex)")
    ap.add_argument("--max-anchors", type=int, default=16)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--iv", help="custom 128-bit IV (32 hex chars)")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        binary = ensure_binary(force_build=args.build)
        md4_self_test()
        subprocess.run([str(binary), "--self-test"], check=True)
        if args.steps is None and not (args.target_pos or args.target_opt or args.target_text or args.random):
            return 0

    if args.target_pos and args.target_opt:
        ap.error("pass target either positionally or via --target, not both")
    raw_hex = args.target_opt or args.target_pos
    if raw_hex and args.target_text:
        ap.error("pass either hex target or --target-text, not both")

    if args.steps is None:
        args.steps = 40 if args.setting == "1blk-padded" else 44

    if args.target_text is not None:
        target_hex = hashlib.sha256(args.target_text.encode("utf-8")).digest()[:16].hex()
        origin = f'SHA-256("{args.target_text}")[:16]'
    elif raw_hex is not None:
        target_hex = normalize_hex(raw_hex, 32, "target")
        origin = "explicit hex"
    elif args.random:
        target_hex = os.urandom(16).hex()
        origin = "os.urandom(16)"
    else:
        ap.error("provide a target via 32-hex, --target-text, or --random")

    if args.setting in ("1blk-padded", "2blk-padded"):
        t0 = time.perf_counter()
        if args.setting == "1blk-padded":
            if args.steps != 40:
                ap.error("--setting 1blk-padded supports --steps 40")
            exe = compile_single("md4_1blk_padded_n40.c", force_build=args.build)
            cmd = [str(exe), target_hex, str(args.threads), str(args.seed)]
        elif args.steps == 45:
            exe = compile_single("md4_padded_n45.c", force_build=args.build)
            cmd = [str(exe), target_hex, str(args.threads), "4", "16"]
        elif 40 <= args.steps <= 44:
            exe = compile_single("md4_padded_n44.c", force_build=args.build)
            cmd = [str(exe), str(args.steps), target_hex, str(args.threads), "3", "16"]
        else:
            ap.error("--setting 2blk-padded supports --steps 40..45")
        proc = subprocess.run(cmd, capture_output=True, text=True)
        wall = time.perf_counter() - t0
        if proc.returncode != 0:
            sys.stderr.write(proc.stderr)
            return proc.returncode
        m = re.search(r"(?:MSG55=|MSG119=|msg_hex=)([0-9a-fA-F]{110,})", proc.stdout)
        if not m:
            raise RuntimeError(f"could not parse recovered message hex:\n{proc.stdout[-600:]}")
        checked = verify_padded_hit(m.group(1).lower(), args.steps, target_hex)
        rec = {
            "setting": args.setting, "steps": args.steps, "origin": origin,
            "target_hex": target_hex, "wall_sec": round(wall, 4), "threads": args.threads, **checked,
        }
        if args.json:
            print(json.dumps(rec, indent=2))
        else:
            print(f"setting={args.setting} steps={args.steps} origin={origin} wall={wall:.3f}s verified=True neg(N+-1,1bit)=OK")
            print(f"target={target_hex}\nmessage={checked['message_hex']}")
        return 0

    if args.steps == 34 or args.steps >= 40:
        if args.iv:
            ap.error("--iv is only supported for N=32,33,35..39")
        rolling = args.mode == "rolling"
        t0 = time.perf_counter()
        if args.steps == 34:
            exe = compile_single("md4_n34.c", force_build=args.build)
            cmd = [str(exe), args.mode, target_hex, str(args.threads), str(max(args.seed, 0))]
        elif args.steps == 45:
            exe = compile_single("md4_g45w.c", force_build=args.build)
            cmd = [str(exe), args.mode, target_hex, str(args.threads), "3", "8"]
        else:
            exe = compile_single("md4_g44w.c", force_build=args.build)
            cmd = [str(exe), str(args.steps), args.mode, target_hex, str(args.threads), str(max(args.seed, 1))]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        wall = time.perf_counter() - t0
        if proc.returncode != 0:
            sys.stderr.write(proc.stderr)
            return proc.returncode
        m = re.search(r"(?:msg=|block_hex=)([0-9a-fA-F]{128})", proc.stdout)
        if not m:
            raise RuntimeError(f"could not parse recovered 64-byte block:\n{proc.stdout[-600:]}")
        checked = verify_hit(m.group(1).lower(), args.steps, target_hex, MD4_IV, rolling=rolling)
        rec = {
            "setting": "compress", "steps": args.steps, "mode": args.mode, "origin": origin,
            "target_hex": target_hex, "wall_sec": round(wall, 4), "threads": args.threads, **checked,
        }
        if args.json:
            print(json.dumps(rec, indent=2))
        else:
            print(f"steps={args.steps} mode={args.mode} origin={origin} wall={wall:.3f}s verified=True neg(N+-1,1bit)=OK")
            print(f"target={target_hex}\nblock={checked['block_hex']}")
        return 0

    if args.mode == "rolling" and args.steps < 36:
        ap.error("--mode rolling is only supported for --steps 36..45")
    binary = ensure_binary(force_build=args.build)
    rolling = args.mode == "rolling"
    iv_words = MD4_IV
    iv_hex = None
    if args.iv:
        iv_hex = normalize_hex(args.iv, 32, "iv")
        iv_words = struct.unpack("<4I", bytes.fromhex(iv_hex))

    cmd = [
        str(binary), "--steps", str(args.steps), "--target", target_hex,
        "--threads", str(args.threads), "--seed", str(args.seed), "--json",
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
            hits.append({**rec, **checked})
        elif rec.get("type") == "summary":
            summary = rec

    if args.json:
        print(json.dumps({"steps": args.steps, "mode": args.mode, "origin": origin, "target_hex": target_hex,
                          "hits": hits, "summary": summary}, indent=2))
    else:
        for idx, h in enumerate(hits):
            coord = f"q31={h['q31']}" if "q31" in h else f"q27={h['q27']}"
            extra = f" anchor={h['anchor']}" if "anchor" in h else ""
            print(f"[{idx}] steps={args.steps} origin={origin} {coord}{extra} verified=True neg(N+-1,1bit)=OK\n    block={h['block_hex']}")
        if summary:
            rate_m = summary["rate"] / 1e6
            print(f"done: steps={args.steps} threads={summary['threads']} hits={summary['hits']} "
                  f"evals={summary['evals']} seconds={summary['seconds']:.4f} rate={rate_m:.2f}M/s")
    return 0 if hits else 1


if __name__ == "__main__":
    raise SystemExit(main())
