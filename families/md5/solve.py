#!/usr/bin/env python3
"""Live arbitrary-target preimage solver for step-reduced MD5.

Supports:
  - 1-block unpadded compression (`--setting compress`, 64 B): --steps 29|30|31|33
  - 1-block padded full hash (`--setting 1blk-padded`, 55 B): --steps 30
  - 2-block padded full hash (`--setting 2blk-padded`, 119 B): --steps 31

Targets can be supplied as raw 32-hex (`TARGET_HEX` or `--target-hex`), derived
from any user string (`--target-text "my test"`), or drawn from `os.urandom`
(`--random`). Compiles into a temporary build cache (never writing binaries into
the repository) and verifies every hit independently including N-1, N+1, and
1-bit flip negative controls.
"""
from __future__ import annotations

import argparse
import hashlib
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

from verifiers.common import check_neg_controls  # noqa: E402
from verifiers.md5 import MD5_IV, md5_compress, md5_padded  # noqa: E402

TUNING = {29: ["1024", "262144"], 30: ["1024", "131072"], 31: ["256", "1048576", "6"]}


def find_compiler() -> str:
    for cand in (os.environ.get("CC"), "cc", "gcc", "clang"):
        if cand and shutil.which(cand):
            return cand
    raise RuntimeError("No C11 compiler found in PATH (install gcc or clang, or set CC=...)")


def compile_cached(src: Path, cc: str, simd_x86_sse41: bool = False) -> Path:
    uid = os.getuid() if hasattr(os, "getuid") else 0
    tag = f"{platform.system().lower()}_{platform.machine().lower()}_{uid}"
    cache = Path(tempfile.gettempdir()) / f"md5_live_solvers_{tag}"
    cache.mkdir(parents=True, exist_ok=True)
    arch_flags = ["-msse4.1"] if (simd_x86_sse41 and platform.machine().lower() in ("x86_64", "amd64")) else []
    key = hashlib.sha256(f"{cc}:{src}:{arch_flags}".encode()).hexdigest()[:10]
    exe = cache / f"{src.stem}_{key}"
    if exe.is_file() and exe.stat().st_mtime >= src.stat().st_mtime:
        return exe
    cmd = [cc, "-O3", "-std=c11", "-D_POSIX_C_SOURCE=200809L", "-pthread", *arch_flags, str(src), "-lm", "-o", str(exe)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Compilation failed for {src}:\n{res.stderr}")
    return exe


def resolve_target(target_pos: str | None, target_hex: str | None, target_text: str | None, use_random: bool) -> tuple[str, str]:
    raw_hex = target_hex or target_pos
    if raw_hex and target_text:
        raise SystemExit("pass either a hex target or --target-text, not both")
    if target_text is not None:
        return hashlib.sha256(target_text.encode("utf-8")).digest()[:16].hex(), f'SHA-256("{target_text}")[:16]'
    if raw_hex is not None:
        cleaned = raw_hex.strip().lower()
        if cleaned.startswith("0x"):
            cleaned = cleaned[2:]
        if len(cleaned) != 32:
            raise SystemExit(f"target must be 32 hex digits, got {len(cleaned)}")
        bytes.fromhex(cleaned)
        return cleaned, "explicit hex"
    if use_random:
        return os.urandom(16).hex(), "os.urandom(16)"
    return "f" * 32, "default all-ones (use --target-text or --random for arbitrary targets)"


def main(argv: list[str] | None = None) -> int:
    default_threads = min(os.cpu_count() or 2, 8)
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("target", nargs="?", help="optional 32-hex target digest")
    ap.add_argument("--target-hex", help="arbitrary 32-hex target digest")
    ap.add_argument("--target-text", help="derive unbiased 128-bit target from any string via SHA-256")
    ap.add_argument("--random", action="store_true", help="draw a fresh random 128-bit target from os.urandom")
    ap.add_argument("--setting", choices=("compress", "1blk-padded", "2blk-padded"), default="compress")
    ap.add_argument("--steps", type=int, default=None, help="step count (compress: 29|30|31|33; 1blk-padded: 30; 2blk-padded: 31)")
    ap.add_argument("--threads", type=int, default=default_threads, help=f"CPU threads for N=33 and padded solvers (default: {default_threads})")
    ap.add_argument("--seed", default="1", help="search seed (default: 1)")
    ap.add_argument("--limit", default="300", help="time limit in seconds for compress solvers (default: 300)")
    args = ap.parse_args(argv)

    if args.steps is None:
        args.steps = 30 if args.setting == "1blk-padded" else 31

    target, origin = resolve_target(args.target, args.target_hex, args.target_text, args.random)
    cc = find_compiler()

    if args.setting == "compress":
        if args.steps == 33:
            exe = compile_cached(ROOT / "solver" / "n33t" / "n33t_bitdp.c", cc, simd_x86_sse41=True)
            cmd = [str(exe), "--target", target, "--threads", str(args.threads), "--seed", str(args.seed)]
            t0 = time.perf_counter()
            proc = subprocess.run(cmd, capture_output=True, text=True)
            wall = time.perf_counter() - t0
            if proc.returncode != 0:
                sys.exit(f"solver failed (rc={proc.returncode}):\n{proc.stderr[-600:]}")
            m = re.search(r"msg=([0-9a-fA-F]{128})", proc.stdout)
            if not m:
                sys.exit(f"no preimage found (seed {args.seed}); try another seed:\n{proc.stdout[-600:]}")
            block = m.group(1).lower()
            ok, _ = check_neg_controls(md5_compress, bytes.fromhex(block), 33, 64, target)
            print(
                f"setting compress (64 B, N33-T Bit-DP)\nsteps   33\norigin  {origin}\ntarget  {target}\n"
                f"block   {block}\nwall    {wall:.3f} s ({args.threads} threads on {platform.system()} {platform.machine()})\n"
                f"verified (N+-1, 1-bit flip): {ok}"
            )
            return 0 if ok else 1
        if args.steps not in TUNING:
            ap.error("--setting compress supports --steps 29, 30, 31, or 33")
        exe = compile_cached(ROOT / "solver" / f"z{args.steps}.c", cc)
        words = struct.unpack("<4I", bytes.fromhex(target))
        state = [f"{(w - v) & 0xFFFFFFFF:08x}" for w, v in zip(words, MD5_IV)]
        cmd = [str(exe), *state, str(args.seed), str(args.limit), *TUNING[args.steps]]
        t0 = time.perf_counter()
        proc = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, "FIRST": "1"})
        wall = time.perf_counter() - t0
        hits = [line for line in proc.stdout.splitlines() if line.startswith("HIT")]
        if not hits:
            sys.exit(f"no preimage within {args.limit} s (seed {args.seed}); try another seed")
        block = hits[0].split("block=")[1].split()[0]
        ok, _ = check_neg_controls(md5_compress, bytes.fromhex(block), args.steps, 64, target)
        print(
            f"setting compress (64 B)\nsteps   {args.steps}\norigin  {origin}\ntarget  {target}\n"
            f"block   {block}\nwall    {wall:.3f} s (1 core on {platform.system()} {platform.machine()})\n"
            f"verified (N+-1, 1-bit flip): {ok}"
        )
        return 0 if ok else 1

    if args.setting == "1blk-padded":
        if args.steps != 30:
            ap.error("--setting 1blk-padded supports --steps 30")
        exe = compile_cached(ROOT / "solver" / "md5_1blk_padded_n30.c", cc)
        cmd = [str(exe), "--target", target, "--threads", str(args.threads), "--seed", str(args.seed)]
    else:
        if args.steps != 31:
            ap.error("--setting 2blk-padded supports --steps 31")
        exe = compile_cached(ROOT / "solver" / "md5_2blk_padded_n31.c", cc)
        cmd = [str(exe), "--target", target, "--threads", str(args.threads), "--seed", str(args.seed)]

    t0 = time.perf_counter()
    proc = subprocess.run(cmd, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    if proc.returncode != 0:
        sys.exit(f"solver failed (rc={proc.returncode}):\n{proc.stderr[-600:]}")
    m = re.search(r"(?:MESSAGE_HEX=|message:\s*)([0-9a-fA-F]{110,})", proc.stdout)
    if not m:
        sys.exit(f"could not parse recovered message hex:\n{proc.stdout[-600:]}")
    msg_hex = m.group(1).lower()
    ok, _ = check_neg_controls(md5_padded, bytes.fromhex(msg_hex), args.steps, 64, target)
    print(
        f"setting {args.setting} ({len(msg_hex)//2} B)\nsteps   {args.steps}\norigin  {origin}\ntarget  {target}\n"
        f"message {msg_hex}\nwall    {wall:.3f} s ({args.threads} threads on {platform.system()} {platform.machine()})\n"
        f"verified (N+-1, 1-bit flip): {ok}"
    )
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
