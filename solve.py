#!/usr/bin/env python3
"""Unified live arbitrary-target preimage solver for step-reduced hash functions.

Compiles standalone C11 solvers on the fly for the local OS/CPU (Linux x86_64,
Linux ARM64, macOS Apple Silicon/Intel), solves any user-chosen target live on
CPU (never replaying stored preimages), and independently verifies every
recovered preimage in pure Python including N-1, N+1, and 1-bit flip negative
controls.

Examples:
  python3 solve.py --list
  python3 solve.py --demo --target-text "my-own-test-2026"
  python3 solve.py sha256-n19-1blk --target-text "hello linux"
  python3 solve.py md4-n44 --random --threads 4
  python3 solve.py sha1-n21 --target-hex 0123456789abcdef0123456789abcdef01234567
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
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from verifiers import (  # noqa: E402
    ascon,
    blake,
    has160,
    haval,
    md4,
    md5,
    ripemd,
    sha0,
    sha1,
    sha256,
    sha3,
    sha3_finalists,
    sha512,
    sm3,
    streebog,
    tiger,
    whirlpool,
)
from verifiers.common import check_neg_controls  # noqa: E402

EvalFn = Callable[[bytes, int], bytes]


@dataclass(frozen=True)
class SolverSpec:
    name: str
    family: str
    setting: str
    steps: int
    max_steps: int
    digest_bytes: int
    tier: str  # instant, fast, medium, heavy
    src: str
    build_cmd: Callable[[Path, str, int, int], list[str]]
    eval_fn: EvalFn
    extra_srcs: tuple[str, ...] = ()
    extra_cflags: tuple[str, ...] = ()
    extra_env: tuple[tuple[str, str], ...] = ()
    max_threads: int = 0  # 0 = unrestricted
    simd_x86_sse41: bool = False
    mini_algo: str | None = None


def _md5_z_cmd(steps: int) -> Callable[[Path, str, int, int], list[str]]:
    tuning = {29: ["1024", "262144"], 30: ["1024", "131072"], 31: ["256", "262144", "6"]}

    def _build(exe: Path, target_hex: str, threads: int, seed: int) -> list[str]:
        _ = threads
        words = struct.unpack("<4I", bytes.fromhex(target_hex))
        state = [f"{(w - v) & 0xFFFFFFFF:08x}" for w, v in zip(words, md5.MD5_IV)]
        return [str(exe), *state, str(max(seed, 1)), "300", *tuning[steps]]

    return _build


def _flag_target(
    extra: tuple[str, ...] = (),
    with_threads: bool = True,
    with_seed: bool = True,
) -> Callable[[Path, str, int, int], list[str]]:
    def _build(exe: Path, target_hex: str, threads: int, seed: int) -> list[str]:
        cmd = [str(exe), *extra, "--target", target_hex]
        if with_threads:
            cmd.extend(["--threads", str(threads)])
        if with_seed:
            cmd.extend(["--seed", str(seed)])
        return cmd

    return _build


def _pos_target(
    prefix: tuple[str, ...] = (),
    with_threads: bool = True,
    with_seed: bool = True,
) -> Callable[[Path, str, int, int], list[str]]:
    def _build(exe: Path, target_hex: str, threads: int, seed: int) -> list[str]:
        cmd = [str(exe), *prefix, target_hex]
        if with_threads:
            cmd.extend(["--threads", str(threads)])
        if with_seed:
            cmd.extend(["--seed", str(seed)])
        return cmd

    return _build


def _md4_g44w_cmd(steps: int, mode: str = "physical") -> Callable[[Path, str, int, int], list[str]]:
    def _build(exe: Path, target_hex: str, threads: int, seed: int) -> list[str]:
        return [str(exe), str(steps), mode, target_hex, str(threads), str(max(seed, 1))]

    return _build


def _md4_pos_ts(prefix: tuple[str, ...] = (), suffix: tuple[str, ...] = ()) -> Callable[[Path, str, int, int], list[str]]:
    def _build(exe: Path, target_hex: str, threads: int, seed: int) -> list[str]:
        _ = seed
        return [str(exe), *prefix, target_hex, str(threads), *suffix]

    return _build


def _md4_1blk_cmd() -> Callable[[Path, str, int, int], list[str]]:
    def _build(exe: Path, target_hex: str, threads: int, seed: int) -> list[str]:
        return [str(exe), target_hex, str(threads), str(seed)]

    return _build


def _md4_n34_cmd(mode: str = "physical") -> Callable[[Path, str, int, int], list[str]]:
    def _build(exe: Path, target_hex: str, threads: int, seed: int) -> list[str]:
        return [str(exe), mode, target_hex, str(threads), str(seed)]

    return _build


def _md4_solve_cmd(steps: int, mode: str = "physical") -> Callable[[Path, str, int, int], list[str]]:
    def _build(exe: Path, target_hex: str, threads: int, seed: int) -> list[str]:
        cmd = [
            str(exe), "--steps", str(steps), "--target", target_hex,
            "--threads", str(threads), "--seed", str(seed), "--max-anchors", "16", "--json",
        ]
        if mode == "rolling":
            cmd.extend(["--mode", "rolling"])
        return cmd

    return _build


SPECS: tuple[SolverSpec, ...] = (
    # --- Instant (< 50 ms) ---
    SolverSpec(
        "sha512-n18", "sha512", "1-block padded (111 B)", 18, 80, 64, "instant",
        "families/sha512/solver/sha512_n18_1block.c",
        _pos_target(with_threads=False, with_seed=True),
        lambda m, n: sha512.sha512_padded(n, m),
        max_threads=1,
        mini_algo="sha512",
    ),
    SolverSpec(
        "sha256-n18", "sha256", "1-block padded (55 B)", 18, 64, 32, "instant",
        "families/sha256/solver/sha256_n18.c",
        _pos_target(with_threads=True, with_seed=True),
        lambda m, n: sha256.sha256_padded(n, m),
        mini_algo="sha256",
    ),
    SolverSpec(
        "blake3-9g", "blake3", "1-block (64 B, 9G / 1.125 R)", 9, 56, 32, "instant",
        "families/blake3/solver/blake3_g9.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: blake.blake3_gsteps(n, m),
        mini_algo="blake3",
    ),
    SolverSpec(
        "blake2b-8g", "blake2b", "1-block (128 B, 8G / 1.0 R)", 8, 96, 64, "instant",
        "families/blake2b/solver/blake2b_n1.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: blake.blake2b_gsteps(n, m),
    ),
    SolverSpec(
        "blake-512-8g", "blake-512", "2-block padded (239 B, 8G)", 8, 128, 64, "instant",
        "families/blake-512/solver/blake512_g8_2blk_solver.c",
        _flag_target(with_threads=False, with_seed=True),
        lambda m, n: blake.blake512_gsteps(n, m),
        max_threads=1,
    ),
    SolverSpec(
        "blake-512-8g-1blk", "blake-512", "1-block padded (111 B, 8G)", 8, 128, 64, "instant",
        "families/blake-512/solver/blake512_g8_1blk_solver.c",
        _flag_target(with_threads=False, with_seed=True),
        lambda m, n: blake.blake512_gsteps(n, m),
        max_threads=1,
    ),
    SolverSpec(
        "sha3-256-n2", "sha3-256", "1-block padded (135 B)", 2, 24, 32, "instant",
        "families/sha3-256/solver/sha3_256_n2.c",
        _flag_target(with_threads=True, with_seed=False),
        lambda m, n: sha3.fips202_sponge(m, 136, 0x06, 32, n),
        mini_algo="sha3-256",
    ),
    SolverSpec(
        "sha3-224-n2", "sha3-224", "1-block padded (143 B)", 2, 24, 28, "instant",
        "families/sha3-224/solver/sha3_224_n2.c",
        _flag_target(with_threads=True, with_seed=False),
        lambda m, n: sha3.fips202_sponge(m, 144, 0x06, 28, n),
        mini_algo="sha3-224",
    ),
    SolverSpec(
        "shake128-n3", "shake128", "1-block XOF (167 B, 128-bit out)", 3, 24, 16, "instant",
        "families/shake128/solver/shake128_n3.c",
        _flag_target(with_threads=True, with_seed=False),
        lambda m, n: sha3.fips202_sponge(m, 168, 0x1F, 16, n),
        mini_algo="shake128",
    ),
    SolverSpec(
        "shake256-n3", "shake256", "4-block XOF (543 B, 128-bit out)", 3, 24, 16, "instant",
        "families/shake256/solver/shake256_n3_128bit.c",
        _flag_target(with_threads=True, with_seed=False),
        lambda m, n: sha3.fips202_sponge(m, 136, 0x1F, 16, n),
        max_threads=3,
        mini_algo="shake256",
    ),
    SolverSpec(
        "ripemd128-n16", "ripemd-128", "1-block unpadded (64 B)", 16, 64, 16, "instant",
        "families/ripemd-128/solver/ripemd128_n16_compress_solver.c",
        _flag_target(with_threads=False, with_seed=True),
        lambda m, n: ripemd.ripemd128_compress(n, m),
        max_threads=1,
    ),
    SolverSpec(
        "whirlpool-n1", "whirlpool", "multi-block padded (5121 B)", 1, 10, 64, "instant",
        "families/whirlpool/solver/whirlpool_n1_solver.c",
        _flag_target(with_threads=True, with_seed=False),
        lambda m, n: whirlpool.whirlpool_padded(n, m),
    ),
    SolverSpec(
        "streebog256-n1", "streebog-256", "multi-block padded (32832 B)", 1, 12, 32, "instant",
        "families/streebog-256/solver/streebog_n1_solver.c",
        _flag_target(extra=("--mode", "256"), with_threads=False, with_seed=False),
        lambda m, n: streebog.streebog_hash(m, bits=256, rounds=n),
        max_threads=1,
    ),
    SolverSpec(
        "streebog512-n1", "streebog-512", "multi-block chaining (32768 B)", 1, 12, 64, "instant",
        "families/streebog-256/solver/streebog_n1_solver.c",
        _flag_target(extra=("--mode", "512-compress"), with_threads=False, with_seed=False),
        lambda m, n: streebog.streebog_chain_512(m, rounds=n),
        max_threads=1,
    ),
    SolverSpec(
        "groestl256-n1", "groestl-256", "1-block padded (55 B)", 1, 10, 32, "instant",
        "families/groestl-256/solver/groestl_n1_solver.c",
        _flag_target(extra=("--mode", "256"), with_threads=False, with_seed=False),
        lambda m, n: sha3_finalists.groestl_hash(m, 256, n),
        max_threads=1,
    ),
    SolverSpec(
        "groestl512-n1", "groestl-512", "1-block padded (119 B)", 1, 14, 64, "instant",
        "families/groestl-256/solver/groestl_n1_solver.c",
        _flag_target(extra=("--mode", "512"), with_threads=False, with_seed=False),
        lambda m, n: sha3_finalists.groestl_hash(m, 512, n),
        max_threads=1,
    ),
    SolverSpec(
        "skein256-n3", "skein-256", "full UBI (20544 B)", 3, 72, 32, "instant",
        "families/skein-256/solver/skein_n3_solver.c",
        _flag_target(extra=("--mode", "256"), with_threads=False, with_seed=False),
        lambda m, n: sha3_finalists.skein_hash(m, 256, n),
        max_threads=1,
    ),
    SolverSpec(
        "skein512-n3", "skein-512", "full UBI (83-99 KB)", 3, 72, 64, "instant",
        "families/skein-256/solver/skein_n3_solver.c",
        _flag_target(extra=("--mode", "512"), with_threads=False, with_seed=False),
        lambda m, n: sha3_finalists.skein_hash(m, 512, n),
        max_threads=1,
    ),
    SolverSpec(
        "jh256-n1", "jh-256", "2-block padded (64 B)", 1, 42, 32, "instant",
        "families/jh-256/solver/jh256_solver.c",
        _flag_target(extra=("--mode", "full-n1"), with_threads=False, with_seed=False),
        lambda m, n: sha3_finalists.jh256_hash(m, n),
        max_threads=1,
    ),
    # --- Fast (~0.1 s to ~5 s) ---
    SolverSpec(
        "md5-n29", "md5", "1-block unpadded (64 B)", 29, 64, 16, "fast",
        "families/md5/solver/z29.c",
        _md5_z_cmd(29),
        lambda m, n: md5.md5_compress(m, n),
        extra_env=(("FIRST", "1"),),
        max_threads=1,
        mini_algo="md5-compress",
    ),
    SolverSpec(
        "md5-n30", "md5", "1-block unpadded (64 B)", 30, 64, 16, "fast",
        "families/md5/solver/z30.c",
        _md5_z_cmd(30),
        lambda m, n: md5.md5_compress(m, n),
        extra_env=(("FIRST", "1"),),
        max_threads=1,
        mini_algo="md5-compress",
    ),
    SolverSpec(
        "md5-n31", "md5", "1-block unpadded (64 B)", 31, 64, 16, "fast",
        "families/md5/solver/z31.c",
        _md5_z_cmd(31),
        lambda m, n: md5.md5_compress(m, n),
        extra_env=(("FIRST", "1"),),
        max_threads=1,
        mini_algo="md5-compress",
    ),
    SolverSpec(
        "md5-n32-2blk", "md5", "2-block unpadded (128 B)", 32, 64, 16, "heavy",
        "families/md5/solver/n32_2blk/n32_2blk.c",
        _flag_target(extra=("solve",), with_threads=True, with_seed=True),
        lambda m, n: md5.md5_compress_chain(m, n),
        extra_srcs=("families/md5/solver/n32_2blk/n32_2blk_m1.c",),
        max_threads=3,
        simd_x86_sse41=True,
        mini_algo="md5-compress",
    ),
    SolverSpec(
        "md4-n39", "md4", "1-block unpadded physical (64 B)", 39, 48, 16, "fast",
        "families/md4/solver/main.c",
        _md4_solve_cmd(39, "physical"),
        lambda m, n: md4.md4_compress_physical(m, n, feed_forward=False),
        extra_srcs=(
            "families/md4/solver/md4_ref.c",
            "families/md4/solver/solver_n32.c",
            "families/md4/solver/solver_n33.c",
            "families/md4/solver/solver_n35.c",
            "families/md4/solver/solver_n36_39.c",
        ),
        mini_algo="md4-compress-phys",
    ),
    SolverSpec(
        "md4-n34", "md4", "1-block unpadded physical (64 B)", 34, 48, 16, "fast",
        "families/md4/solver/md4_n34.c",
        _md4_n34_cmd("physical"),
        lambda m, n: md4.md4_compress_physical(m, n, feed_forward=False),
        mini_algo="md4-compress-phys",
    ),
    SolverSpec(
        "md4-n44", "md4", "1-block unpadded physical (64 B)", 44, 48, 16, "fast",
        "families/md4/solver/md4_g44w.c",
        _md4_g44w_cmd(44, "physical"),
        lambda m, n: md4.md4_compress_physical(m, n, feed_forward=False),
        mini_algo="md4-compress-phys",
    ),
    SolverSpec(
        "md4-n44-roll", "md4", "1-block unpadded rolling+FF (64 B)", 44, 48, 16, "fast",
        "families/md4/solver/md4_g44w.c",
        _md4_g44w_cmd(44, "rolling"),
        lambda m, n: md4.md4_compress_rolling(m, n, feed_forward=True),
        mini_algo="md4-compress-roll",
    ),
    SolverSpec(
        "sha256-n19-1blk", "sha256", "1-block padded (55 B)", 19, 64, 32, "fast",
        "families/sha256/solver/sha256_n19_1block.c",
        _pos_target(with_threads=True, with_seed=True),
        lambda m, n: sha256.sha256_padded(n, m),
        mini_algo="sha256",
    ),
    SolverSpec(
        "sha256-n19-2blk", "sha256", "2-block padded (119 B)", 19, 64, 32, "fast",
        "families/sha256/solver/sha256_n19.c",
        _pos_target(with_threads=True, with_seed=True),
        lambda m, n: sha256.sha256_padded(n, m),
        mini_algo="sha256",
    ),
    SolverSpec(
        "sha224-n19", "sha224", "1-block padded (55 B)", 19, 64, 28, "fast",
        "families/sha224/solver/sha224_n19_1block.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: sha256.sha224_padded(n, m),
        mini_algo="sha224",
    ),
    SolverSpec(
        "sha512-256-n19", "sha512-256", "1-block padded (111 B)", 19, 80, 32, "fast",
        "families/sha512-256/solver/sha512_256_n19_1block.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: sha512.sha512_256_padded(n, m),
        mini_algo="sha512-256",
    ),
    SolverSpec(
        "sha1-n21", "sha1", "2-block padded (119 B)", 21, 80, 20, "fast",
        "families/sha1/solver/sha1_n21.c",
        _pos_target(with_threads=True, with_seed=True),
        lambda m, n: sha1.sha1_padded(n, m),
        mini_algo="sha1",
    ),
    SolverSpec(
        "sha0-n21", "sha0", "2-block padded (119 B)", 21, 80, 20, "fast",
        "families/sha0/solver/sha0_n21.c",
        _pos_target(with_threads=True, with_seed=True),
        lambda m, n: sha0.sha0_padded(n, m),
    ),
    SolverSpec(
        "sm3-n8", "sm3", "1-block padded (48 B)", 8, 64, 32, "fast",
        "families/sm3/solver/sm3_n8.c",
        _pos_target(with_threads=True, with_seed=True),
        lambda m, n: sm3.sm3_padded(n, m),
    ),
    SolverSpec(
        "blake2s-9g", "blake2s", "1-block (64 B, 9G / 1.125 R)", 9, 80, 32, "fast",
        "families/blake2s/solver/blake2s_g9.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: blake.blake2s_gsteps(n, m),
        max_threads=3,
    ),
    SolverSpec(
        "blake-256-8g", "blake-256", "1-block padded (55 B, 8G)", 8, 112, 32, "fast",
        "families/blake-256/solver/blake256_g8_1blk_solver.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: blake.blake256_gsteps(n, m),
    ),
    SolverSpec(
        "blake-256-9g", "blake-256", "2-block padded (119 B, 9G)", 9, 112, 32, "fast",
        "families/blake-256/solver/blake256_g9_2blk_solver.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: blake.blake256_gsteps(n, m),
    ),
    SolverSpec(
        "ascon-n2", "ascon-xof128", "padded XOF (64-bit out)", 2, 12, 8, "fast",
        "families/ascon-xof128/solver/ascon_xof64_n2.c",
        _flag_target(extra=("--mode", "xof128", "--rounds", "2"), with_threads=True, with_seed=True),
        lambda m, n: ascon.ascon_sponge(ascon._IV_XOF128, m, 8, n),
        max_threads=3,
    ),
    SolverSpec(
        "has160-n22", "has160", "1-block padded (55 B)", 22, 80, 20, "fast",
        "families/has160/solver/has160_n22_1blk_solver.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: has160.has160_padded(n, m),
        max_threads=3,
    ),
    SolverSpec(
        "ripemd128-n14", "ripemd-128", "1-block padded (55 B)", 14, 64, 16, "fast",
        "families/ripemd-128/solver/ripemd128_1blk_padded_n14.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: ripemd.ripemd128_padded(n, m),
    ),
    SolverSpec(
        "ripemd128-n15-2blk", "ripemd-128", "2-block padded (119 B)", 15, 64, 16, "fast",
        "families/ripemd-128/solver/ripemd128_n15_2blk_solver.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: ripemd.ripemd128_padded(n, m),
    ),
    SolverSpec(
        "ripemd256-n13", "ripemd-256", "1-block padded (55 B)", 13, 64, 32, "fast",
        "families/ripemd-256/solver/ripemd256_n13_1blk_solver.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: ripemd.ripemd256_padded(n, m),
    ),
    SolverSpec(
        "ripemd0-n18", "ripemd-0", "1-block unpadded (64 B)", 18, 48, 16, "fast",
        "families/ripemd-0/solver/rmd0_unpadded_n18.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: ripemd.ripemd0_compress(n, m),
    ),
    SolverSpec(
        "jh256-n5", "jh-256", "1-block compression (64 B)", 5, 42, 32, "fast",
        "families/jh-256/solver/jh256_solver.c",
        _flag_target(extra=("--mode", "compress-n5"), with_threads=True, with_seed=False),
        lambda m, n: sha3_finalists.jh256_compress(m, n),
        max_threads=3,
    ),
    # --- Medium (~5 s to ~60 s) ---
    SolverSpec(
        "ripemd160-n13", "ripemd-160", "1-block unpadded (64 B)", 13, 80, 20, "medium",
        "families/ripemd-160/solver/ripemd160_n13_compress_solver.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: ripemd.ripemd160_compress(n, m),
        max_threads=3,
    ),
    SolverSpec(
        "ripemd320-n11-unpad", "ripemd-320", "1-block unpadded (64 B)", 11, 80, 40, "medium",
        "families/ripemd-320/solver/ripemd320_n11_2blk_solver.c",
        _flag_target(extra=("--unpadded",), with_threads=True, with_seed=True),
        lambda m, n: ripemd.ripemd320_compress(n, m),
        max_threads=3,
    ),
    SolverSpec(
        "ripemd320-n11-2blk", "ripemd-320", "2-block padded (119 B)", 11, 80, 40, "medium",
        "families/ripemd-320/solver/ripemd320_n11_2blk_solver.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: ripemd.ripemd320_padded(n, m),
        max_threads=3,
    ),
    SolverSpec(
        "has160-n23", "has160", "1-block unpadded (64 B)", 23, 80, 20, "medium",
        "families/has160/solver/has160_n23_unpad_solver.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: has160.has160_compress(n, m),
        max_threads=3,
    ),
    SolverSpec(
        "has160-n23-2blk", "has160", "2-block padded (119 B)", 23, 80, 20, "medium",
        "families/has160/solver/has160_n23_2blk_solver.c",
        _pos_target(with_threads=True, with_seed=True),
        lambda m, n: has160.has160_padded(n, m),
    ),
    SolverSpec(
        "has160-n24", "has160", "1-block unpadded (64 B)", 24, 80, 20, "fast",
        "families/has160/solver/has160_n24_unpad_solver.c",
        _pos_target(with_threads=True, with_seed=True),
        lambda m, n: has160.has160_compress(n, m),
    ),
    SolverSpec(
        "has160-n24-2blk", "has160", "2-block unpadded (128 B)", 24, 80, 20, "medium",
        "families/has160/solver/has160_n24_unpad_solver.c",
        _flag_target(extra=("--blocks", "2"), with_threads=True, with_seed=True),
        lambda m, n: has160.has160_compress(n, m),
    ),
    SolverSpec(
        "sha1-n21-1blk", "sha1", "1-block padded (55 B)", 21, 80, 20, "medium",
        "families/sha1/solver/sha1_n21_1blk_solver.c",
        _pos_target(with_threads=True, with_seed=True),
        lambda m, n: sha1.sha1_padded(n, m),
        mini_algo="sha1",
    ),
    SolverSpec(
        "sha0-n21-1blk", "sha0", "1-block padded (55 B)", 21, 80, 20, "medium",
        "families/sha0/solver/sha0_n21_1blk_solver.c",
        _pos_target(with_threads=True, with_seed=True),
        lambda m, n: sha0.sha0_padded(n, m),
    ),
    SolverSpec(
        "haval256-3-n53", "haval-256-3", "1-block padded (117 B)", 53, 96, 32, "medium",
        "families/haval-256-3/solver/haval3_n53_1block.c",
        _flag_target(extra=("--mode", "256"), with_threads=True, with_seed=True),
        lambda m, n: haval.haval2563_padded(n, m),
    ),
    SolverSpec(
        "haval128-3-n53", "haval-128-3", "1-block padded (117 B)", 53, 96, 16, "medium",
        "families/haval-256-3/solver/haval3_n53_1block.c",
        _flag_target(extra=("--mode", "128"), with_threads=True, with_seed=True),
        lambda m, n: haval.haval1283_padded(n, m),
    ),
    SolverSpec(
        "haval256-4-n52", "haval-256-4", "1-block padded (117 B)", 52, 128, 32, "medium",
        "families/haval-256-4/solver/haval4_n52_solver.c",
        _flag_target(extra=("--mode", "256"), with_threads=True, with_seed=True),
        lambda m, n: haval.haval2564_padded(n, m),
    ),
    SolverSpec(
        "haval128-4-n52", "haval-128-4", "1-block padded (117 B)", 52, 128, 16, "medium",
        "families/haval-256-4/solver/haval4_n52_solver.c",
        _flag_target(extra=("--mode", "128"), with_threads=True, with_seed=True),
        lambda m, n: haval.haval1284_padded(n, m),
    ),
    SolverSpec(
        "haval256-5-n52", "haval-256-5", "1-block padded (117 B)", 52, 160, 32, "medium",
        "families/haval-256-5/solver/haval5_n52_1block.c",
        _flag_target(extra=("--mode", "256"), with_threads=True, with_seed=True),
        lambda m, n: haval.haval2565_padded(n, m),
    ),
    SolverSpec(
        "haval128-5-n52", "haval-128-5", "1-block padded (117 B)", 52, 160, 16, "medium",
        "families/haval-256-5/solver/haval5_n52_1block.c",
        _flag_target(extra=("--mode", "128"), with_threads=True, with_seed=True),
        lambda m, n: haval.haval1285_padded(n, m),
    ),
    SolverSpec(
        "haval256-5-n53", "haval-256-5", "2-block padded (245 B)", 53, 160, 32, "medium",
        "families/haval-256-5/solver/haval5_n53_2block.c",
        _flag_target(extra=("--mode", "256"), with_threads=True, with_seed=True),
        lambda m, n: haval.haval2565_padded(n, m),
    ),
    SolverSpec(
        "tiger-n9", "tiger", "1-block padded (55 B)", 9, 24, 24, "medium",
        "families/tiger/solver/tiger_n9_1block.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: tiger.tiger_padded(n, m),
    ),
    SolverSpec(
        "ripemd256-n15-2blk", "ripemd-256", "2-block padded (119 B)", 15, 64, 32, "medium",
        "families/ripemd-256/solver/ripemd256_n15_2blk_solver.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: ripemd.ripemd256_padded(n, m),
    ),
    SolverSpec(
        "sha512-n19-1blk", "sha512", "1-block padded (111 B)", 19, 80, 64, "medium",
        "families/sha512/solver/sha512_n19_1block.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: sha512.sha512_padded(n, m),
        mini_algo="sha512",
    ),
    SolverSpec(
        "sha512-n19-2blk", "sha512", "2-block padded (239 B)", 19, 80, 64, "medium",
        "families/sha512/solver/sha512_n19_2block.c",
        _pos_target(with_threads=True, with_seed=True),
        lambda m, n: sha512.sha512_padded(n, m),
        mini_algo="sha512",
    ),
    SolverSpec(
        "sha384-n19", "sha384", "2-block padded (239 B)", 19, 80, 48, "medium",
        "families/sha384/solver/sha384_n19_2block.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: sha512.sha384_padded(n, m),
        mini_algo="sha384",
    ),
    SolverSpec(
        "sha384-n19-1blk", "sha384", "1-block padded (111 B)", 19, 80, 48, "medium",
        "families/sha384/solver/sha384_n19_1block.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: sha512.sha384_padded(n, m),
        mini_algo="sha384",
    ),
    SolverSpec(
        "md5-n30-1blk", "md5", "1-block padded (55 B)", 30, 64, 16, "medium",
        "families/md5/solver/md5_1blk_padded_n30.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: md5.md5_padded(m, n),
        mini_algo="md5-padded",
    ),
    # --- Heavy (~1 to ~10 min) ---
    SolverSpec(
        "sha1-n22", "sha1", "1-block unpadded (64 B)", 22, 80, 20, "fast",
        "families/sha1/solver/sha1_n22_resonance_solver.c",
        _pos_target(with_threads=True, with_seed=True),
        lambda m, n: sha1.sha1_compress(n, m),
        mini_algo="sha1-compress",
    ),
    SolverSpec(
        "sha0-n22", "sha0", "1-block unpadded (64 B)", 22, 80, 20, "fast",
        "families/sha0/solver/sha0_n22_resonance_solver.c",
        _pos_target(with_threads=True, with_seed=True),
        lambda m, n: sha0.sha0_compress(n, m),
    ),
    SolverSpec(
        "ripemd128-n17", "ripemd-128", "1-block unpadded (64 B)", 17, 64, 16, "heavy",
        "families/ripemd-128/solver/ripemd128_n17_compress_solver.c",
        _flag_target(with_threads=True, with_seed=False),
        lambda m, n: ripemd.ripemd128_compress(n, m),
        max_threads=3,
    ),
    SolverSpec(
        "haval256-4-n53", "haval-256-4", "2-block padded (245 B)", 53, 128, 32, "heavy",
        "families/haval-256-4/solver/haval4_n53_2block.c",
        _flag_target(extra=("--mode", "256"), with_threads=True, with_seed=True),
        lambda m, n: haval.haval2564_padded(n, m),
    ),
    SolverSpec(
        "haval128-4-n53", "haval-128-4", "2-block padded (245 B)", 53, 128, 16, "heavy",
        "families/haval-256-4/solver/haval4_n53_2block.c",
        _flag_target(extra=("--mode", "128"), with_threads=True, with_seed=True),
        lambda m, n: haval.haval1284_padded(n, m),
    ),
    SolverSpec(
        "sha3-384-n2", "sha3-384", "2-block padded (207 B)", 2, 24, 48, "heavy",
        "families/sha3-384/solver/sha3_384_n2.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: sha3.fips202_sponge(m, 104, 0x06, 48, n),
        mini_algo="sha3-384",
    ),
    SolverSpec(
        "md4-n40-1blk", "md4", "1-block padded (55 B)", 40, 48, 16, "heavy",
        "families/md4/solver/md4_1blk_padded_n40.c",
        _md4_1blk_cmd(),
        lambda m, n: md4.md4_padded(m, n, rolling=True),
        mini_algo="md4-padded",
    ),
    SolverSpec(
        "md4-n44-2blk", "md4", "2-block padded (119 B)", 44, 48, 16, "heavy",
        "families/md4/solver/md4_padded_n44.c",
        _md4_pos_ts(prefix=("44",), suffix=("3", "16")),
        lambda m, n: md4.md4_padded(m, n, rolling=True),
        mini_algo="md4-padded",
    ),
    SolverSpec(
        "md4-n45", "md4", "1-block unpadded physical (64 B)", 45, 48, 16, "heavy",
        "families/md4/solver/md4_g45w.c",
        _md4_pos_ts(prefix=("physical",), suffix=("3", "8")),
        lambda m, n: md4.md4_compress_physical(m, n, feed_forward=False),
        mini_algo="md4-compress-phys",
    ),
    SolverSpec(
        "md4-n45-2blk", "md4", "2-block padded (119 B)", 45, 48, 16, "heavy",
        "families/md4/solver/md4_padded_n45.c",
        _md4_pos_ts(suffix=("4", "16")),
        lambda m, n: md4.md4_padded(m, n, rolling=True),
        mini_algo="md4-padded",
    ),
    SolverSpec(
        "md5-n31-2blk", "md5", "2-block padded (119 B)", 31, 64, 16, "heavy",
        "families/md5/solver/md5_2blk_padded_n31.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: md5.md5_padded(m, n),
        mini_algo="md5-padded",
    ),
    SolverSpec(
        "md5-n33", "md5", "1-block unpadded (64 B, Bit-DP)", 33, 64, 16, "heavy",
        "families/md5/solver/n33t/n33t_bitdp.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: md5.md5_compress(m, n),
        simd_x86_sse41=True,
        mini_algo="md5-compress",
    ),
    SolverSpec(
        "md5-n33-2blk", "md5", "2-block unpadded (128 B, Bit-DP)", 33, 64, 16, "heavy",
        "families/md5/solver/n33_2blk/n33_2blk_bitdp.c",
        _flag_target(with_threads=True, with_seed=True),
        lambda m, n: md5.md5_compress_chain(m, n),
        simd_x86_sse41=True,
        mini_algo="md5-compress",
    ),
)

SPEC_MAP: dict[str, SolverSpec] = {s.name: s for s in SPECS}

DEMO_PRESETS = (
    "sha256-n18",
    "sha512-n18",
    "sha3-256-n2",
    "shake128-n3",
    "blake3-9g",
    "blake2b-8g",
    "ripemd128-n16",
    "whirlpool-n1",
    "groestl256-n1",
    "md5-n29",
)

DEMO_DEEP_PRESETS = (
    "sha256-n19-1blk",
    "sha1-n21",
    "md4-n44",
    "md5-n31",
    "sm3-n8",
    "blake2s-9g",
)

_MSG_PATTERNS = (
    re.compile(r'"block_hex"\s*:\s*"([0-9a-fA-F]{16,})"'),
    re.compile(r"(?:^|\s)(?:MESSAGE_HEX|MSG_HEX|BLOCK64_HEX|BLOCK64|BLOCK_HEX|PREIMAGE_HEX|PREIMAGE|M1M2)\s*[:=]\s*([0-9a-fA-F]{16,})"),
    re.compile(r"(?:^|\s)MSG\d+\s*=\s*([0-9a-fA-F]{16,})"),
    re.compile(r"(?:^|\s)(?:msg_hex|block_hex|preimage|message)\s*[:=]\s*([0-9a-fA-F]{16,})"),
    re.compile(r"(?:^|\s)(?:msg|block)=([0-9a-fA-F]{16,})"),
)


def extract_message_hex(stdout: str, spec_name: str, seed: int) -> str:
    for line in stdout.splitlines():
        for pat in _MSG_PATTERNS:
            m = pat.search(line)
            if m:
                return m.group(1).lower()
    if "verified=0" in stdout or "No solution" in stdout:
        raise RuntimeError(
            f"Solver {spec_name} found no preimage within its search limit (seed={seed}); retry with --seed {seed + 1}."
        )
    raise RuntimeError(f"Could not parse recovered preimage hex from solver output:\n{stdout[-800:]}")


def derive_target(spec: SolverSpec, target_hex: str | None, target_text: str | None) -> tuple[str, str]:
    want_hex = spec.digest_bytes * 2
    if target_hex is not None:
        cleaned = target_hex.strip().lower()
        if cleaned.startswith("0x"):
            cleaned = cleaned[2:]
        if len(cleaned) != want_hex:
            raise ValueError(f"{spec.name} requires {want_hex} hex chars ({spec.digest_bytes} bytes), got {len(cleaned)}")
        bytes.fromhex(cleaned)
        return cleaned, "explicit --target-hex"
    if target_text is not None:
        raw = target_text.encode("utf-8")
        if spec.digest_bytes <= 32:
            digest = hashlib.sha256(raw).digest()[: spec.digest_bytes]
            origin = f'SHA-256("{target_text}")[:{spec.digest_bytes}]'
        else:
            digest = hashlib.sha512(raw).digest()[: spec.digest_bytes]
            origin = f'SHA-512("{target_text}")[:{spec.digest_bytes}]'
        return digest.hex(), origin
    digest = os.urandom(spec.digest_bytes)
    return digest.hex(), f"os.urandom({spec.digest_bytes})"


def find_compiler() -> str:
    for cand in (os.environ.get("CC"), "cc", "gcc", "clang"):
        if cand and shutil.which(cand):
            return cand
    raise RuntimeError("No C11 compiler found in PATH (set CC=gcc or install gcc/clang)")


def build_cache_dir() -> Path:
    uid = os.getuid() if hasattr(os, "getuid") else 0
    tag = f"{platform.system().lower()}_{platform.machine().lower()}_{uid}"
    d = Path(tempfile.gettempdir()) / f"srhp_live_solvers_{tag}"
    d.mkdir(parents=True, exist_ok=True)
    return d


def ensure_compiled(spec: SolverSpec, cc: str, force: bool = False) -> Path:
    src_paths = [ROOT / spec.src, *(ROOT / p for p in spec.extra_srcs)]
    for sp in src_paths:
        if not sp.is_file():
            raise FileNotFoundError(f"Solver source not found: {sp}")
    arch_flags: list[str] = []
    if spec.simd_x86_sse41 and platform.machine().lower() in ("x86_64", "amd64"):
        arch_flags.append("-msse4.1")
    cache = build_cache_dir()
    key_material = f"{cc}:{[str(p) for p in src_paths]}:{spec.extra_cflags}:{arch_flags}"
    key = hashlib.sha256(key_material.encode()).hexdigest()[:10]
    exe = cache / f"{src_paths[0].stem}_{key}"
    newest_src = max(sp.stat().st_mtime for sp in src_paths)
    if not force and exe.is_file() and exe.stat().st_mtime >= newest_src:
        return exe
    cmd = [
        cc, "-O3", "-std=c11", "-D_POSIX_C_SOURCE=200809L", "-pthread",
        *arch_flags, *spec.extra_cflags, *(str(p) for p in src_paths), "-lm", "-o", str(exe),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Compilation failed for {spec.src}:\n$ {' '.join(cmd)}\n{res.stderr}")
    return exe


def run_one(
    spec: SolverSpec,
    target_hex: str | None,
    target_text: str | None,
    threads: int,
    seed: int,
    cc: str,
    force_build: bool = False,
    also_mini_verify: bool = False,
) -> dict[str, object]:
    t_hex, origin = derive_target(spec, target_hex, target_text)
    use_threads = min(threads, spec.max_threads) if spec.max_threads > 0 else threads
    use_threads = max(1, use_threads)

    t_build0 = time.perf_counter()
    exe = ensure_compiled(spec, cc=cc, force=force_build)
    build_s = time.perf_counter() - t_build0

    cmd = spec.build_cmd(exe, t_hex, use_threads, seed)
    env = os.environ.copy()
    for k, v in spec.extra_env:
        env[k] = v

    t0 = time.perf_counter()
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
    wall_s = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(
            f"Solver {spec.name} exited with code {proc.returncode}.\n"
            f"Command: {' '.join(cmd)}\nSTDOUT:\n{proc.stdout[-800:]}\nSTDERR:\n{proc.stderr[-800:]}"
        )

    msg_hex = extract_message_hex(proc.stdout, spec.name, seed)
    msg_bytes = bytes.fromhex(msg_hex)
    ok, got_hex = check_neg_controls(spec.eval_fn, msg_bytes, spec.steps, spec.max_steps, t_hex)
    if not ok:
        raise AssertionError(
            f"Independent verification FAILED for {spec.name}: expected {t_hex}, got {got_hex}"
        )

    mini_cmd: str | None = None
    mini_verified: bool | None = None
    if spec.mini_algo:
        mini_cmd = (
            f"python3 -B mini_verify.py check --algo {spec.mini_algo} --steps {spec.steps} "
            f"--message-hex {msg_hex} --target-hex {t_hex}"
        )
        if also_mini_verify:
            mv = subprocess.run(
                [
                    sys.executable, "-B", str(ROOT / "mini_verify.py"), "check",
                    "--algo", spec.mini_algo, "--steps", str(spec.steps),
                    "--message-hex", msg_hex, "--target-hex", t_hex,
                ],
                capture_output=True, text=True,
            )
            if mv.returncode != 0:
                raise AssertionError(f"mini_verify.py check FAILED:\n{mv.stdout}\n{mv.stderr}")
            mini_verified = True

    return {
        "solver": spec.name,
        "family": spec.family,
        "setting": spec.setting,
        "steps": f"{spec.steps}/{spec.max_steps}",
        "target_origin": origin,
        "target_hex": t_hex,
        "message_bytes": len(msg_bytes),
        "message_hex": msg_hex,
        "compile_sec": round(build_s, 3),
        "solve_sec": round(wall_s, 4),
        "threads": use_threads,
        "platform": f"{platform.system()} {platform.machine()}",
        "verified": True,
        "mini_verified": mini_verified,
        "mini_verify_cmd": mini_cmd,
        "negative_controls": "PASS (N-1, N+1, 1-bit flip)",
    }


def print_list() -> None:
    print(f"{'SOLVER':22s} {'TIER':8s} {'STEPS':8s} {'DIGEST':8s} {'SETTING'}")
    print("-" * 86)
    for s in SPECS:
        print(f"{s.name:22s} {s.tier:8s} {f'{s.steps}/{s.max_steps}':8s} {f'{s.digest_bytes*8}b':8s} {s.setting}")
    print(f"\nTotal live arbitrary-target solvers: {len(SPECS)}")
    print('Try: python3 solve.py --demo --target-text "your-own-string"')


def main(argv: list[str] | None = None) -> int:
    default_threads = min(os.cpu_count() or 2, 8)
    ap = argparse.ArgumentParser(
        description="Live arbitrary-target preimage solver & independent verifier (Linux/macOS)."
    )
    ap.add_argument("solver", nargs="?", help="solver preset name (see --list)")
    ap.add_argument("--list", action="store_true", help="list all live arbitrary-target solvers")
    ap.add_argument("--demo", action="store_true", help="live 10-family fast showcase (~5-15 s)")
    ap.add_argument("--demo-deep", action="store_true", help="live 6-family flagship showcase (SHA-256 N19, SHA-1 N21, MD4 N44, MD5 N31, SM3 N8, BLAKE2s 9G)")
    ap.add_argument("--target-hex", help="arbitrary target digest in hex")
    ap.add_argument("--target-text", help="derive unbiased NUMS target from any string via SHA-256/SHA-512")
    ap.add_argument("--random", action="store_true", help="draw a fresh random target from os.urandom (default)")
    ap.add_argument("--threads", type=int, default=default_threads, help=f"CPU threads (default: {default_threads})")
    ap.add_argument("--seed", type=int, default=1, help="solver search seed (default: 1)")
    ap.add_argument("--rebuild", action="store_true", help="force recompile solver binary")
    ap.add_argument("--mini-verify", action="store_true", help="also cross-check the hit via standalone mini_verify.py")
    ap.add_argument("--full-hex", action="store_true", help="always print full preimage hex (even for multi-KB inputs)")
    ap.add_argument("--json", action="store_true", help="emit JSON output")
    args = ap.parse_args(argv)

    if args.list:
        print_list()
        return 0

    if args.target_hex and args.target_text:
        ap.error("pass either --target-hex or --target-text, not both")

    cc = find_compiler()

    if args.demo or args.demo_deep:
        presets = DEMO_DEEP_PRESETS if args.demo_deep else DEMO_PRESETS
        if args.target_hex:
            ap.error("--target-hex cannot be combined with --demo (digests have different lengths); use --target-text or --random")
        results = []
        if not args.json:
            label = f'text="{args.target_text}"' if args.target_text else "fresh os.urandom()"
            print(f"Live arbitrary-target demo on {platform.system()} {platform.machine()} ({cc}, threads={args.threads}, target={label})")
            print(f"{'SOLVER':18s} {'STEPS':8s} {'SOLVE':>10s}  {'TARGET (prefix)':24s}  {'VERIFY'}")
            print("-" * 86)
        for name in presets:
            spec = SPEC_MAP[name]
            t_text = f"{args.target_text}:{name}" if args.target_text else None
            r = run_one(
                spec, None, t_text, args.threads, args.seed, cc,
                force_build=args.rebuild, also_mini_verify=args.mini_verify,
            )
            results.append(r)
            if not args.json:
                th = str(r["target_hex"])
                short_t = th if len(th) <= 22 else th[:18] + "..."
                vtag = "PASS (mini_verify + N+-1, 1-bit)" if r["mini_verified"] else "PASS (N+-1, 1-bit)"
                print(
                    f"{name:18s} {str(r['steps']):8s} {r['solve_sec']:9.4f}s  {short_t:24s}  {vtag}"
                )
        if args.json:
            print(json.dumps(results, indent=2))
        else:
            print(f"\nALL {len(results)}/{len(results)} LIVE ARBITRARY-TARGET PREIMAGES SOLVED & INDEPENDENTLY VERIFIED.")
        return 0

    if not args.solver:
        ap.print_help()
        print("\nRun `python3 solve.py --list` to see all available solvers.")
        return 2

    if args.solver not in SPEC_MAP:
        ap.error(f"unknown solver '{args.solver}'. Run `python3 solve.py --list` to see valid names.")

    spec = SPEC_MAP[args.solver]
    r = run_one(
        spec, args.target_hex, args.target_text, args.threads, args.seed, cc,
        force_build=args.rebuild, also_mini_verify=args.mini_verify,
    )
    if args.json:
        print(json.dumps(r, indent=2))
    else:
        print(f"solver     {r['solver']} ({r['family']}, {r['setting']}, steps {r['steps']})")
        print(f"platform   {r['platform']} ({cc}, threads={r['threads']})")
        print(f"origin     {r['target_origin']}")
        print(f"target     {r['target_hex']}")
        mhex = str(r["message_hex"])
        if args.full_hex or len(mhex) <= 1024:
            print(f"preimage   {mhex} ({r['message_bytes']} bytes)")
        else:
            print(f"preimage   {mhex[:64]}...{mhex[-32:]} ({r['message_bytes']} bytes; pass --full-hex or --json for all)")
        print(f"timing     solve={r['solve_sec']:.4f}s (compile={r['compile_sec']:.3f}s)")
        vstr = f"{r['verified']} | {r['negative_controls']}"
        if r["mini_verified"]:
            vstr += " | mini_verify.py PASS"
        print(f"verified   {vstr}")
        if r["mini_verify_cmd"] and len(mhex) <= 1024:
            print(f"recheck    {r['mini_verify_cmd']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
