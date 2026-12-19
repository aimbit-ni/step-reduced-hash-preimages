"""Step-reduced RFC 7693 BLAKE2s-256, RFC 7693 BLAKE2b-512, and BLAKE3 verifiers."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from .common import MASK32, check_neg_controls, rotr32

MASK64 = 0xFFFFFFFFFFFFFFFF

_IV32 = (
    0x6A09E667, 0xBB67AE85, 0x3C6EF372, 0xA54FF53A,
    0x510E527F, 0x9B05688C, 0x1F83D9AB, 0x5BE0CD19,
)

_IV64 = (
    0x6A09E667F3BCC908, 0xBB67AE8584CAA73B, 0x3C6EF372FE94F82B, 0xA54FF53A5F1D36F1,
    0x510E527FADE682D1, 0x9B05688C2B3E6C1F, 0x1F83D9ABFB41BD6B, 0x5BE0CD19137E2179,
)

_SIGMA = (
    (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15),
    (14, 10, 4, 8, 9, 15, 13, 6, 1, 12, 0, 2, 11, 7, 5, 3),
    (11, 8, 12, 0, 5, 2, 15, 13, 10, 14, 3, 6, 7, 1, 9, 4),
    (7, 9, 3, 1, 13, 12, 11, 14, 2, 6, 5, 10, 4, 0, 15, 8),
    (9, 0, 5, 7, 2, 4, 10, 15, 14, 1, 11, 12, 6, 8, 3, 13),
    (2, 12, 6, 10, 0, 11, 8, 3, 4, 13, 7, 5, 15, 14, 1, 9),
    (12, 5, 1, 15, 14, 13, 4, 10, 0, 7, 6, 3, 9, 2, 8, 11),
    (13, 11, 7, 14, 12, 1, 3, 9, 5, 0, 15, 4, 8, 6, 2, 10),
    (6, 15, 14, 9, 11, 3, 0, 8, 12, 2, 13, 7, 1, 4, 10, 5),
    (10, 2, 8, 4, 7, 6, 1, 5, 15, 11, 9, 14, 3, 12, 13, 0),
)

_B3_PERM = (2, 6, 3, 10, 7, 0, 4, 13, 1, 11, 12, 5, 9, 14, 15, 8)

_GROUPS = (
    (0, 4, 8, 12), (1, 5, 9, 13), (2, 6, 10, 14), (3, 7, 11, 15),
    (0, 5, 10, 15), (1, 6, 11, 12), (2, 7, 8, 13), (3, 4, 9, 14),
)

_BLAKE3_VECTORS = (
    (b"", "af1349b9f5f9a1a6a0404dea36dcc9499bcb25c9adc112b7cc9a93cae41f3262"),
    (b"\x00", "2d3adedff11b61f14c886e35afa036736dcd87a74d27b5c1510225d0f592e213"),
    (b"abc", "6437b3ac38465133ffb63b75273a8db548c558465d79db03fd359c6cd5bd9d85"),
)


def _rotr64(x: int, n: int) -> int:
    x &= MASK64
    return ((x >> n) | (x << (64 - n))) & MASK64


def _g32(v: list[int], a: int, b: int, c: int, d: int, x: int, y: int) -> None:
    v[a] = (v[a] + v[b] + x) & MASK32
    v[d] = rotr32(v[d] ^ v[a], 16)
    v[c] = (v[c] + v[d]) & MASK32
    v[b] = rotr32(v[b] ^ v[c], 12)
    v[a] = (v[a] + v[b] + y) & MASK32
    v[d] = rotr32(v[d] ^ v[a], 8)
    v[c] = (v[c] + v[d]) & MASK32
    v[b] = rotr32(v[b] ^ v[c], 7)


def _g64(v: list[int], a: int, b: int, c: int, d: int, x: int, y: int) -> None:
    v[a] = (v[a] + v[b] + x) & MASK64
    v[d] = _rotr64(v[d] ^ v[a], 32)
    v[c] = (v[c] + v[d]) & MASK64
    v[b] = _rotr64(v[b] ^ v[c], 24)
    v[a] = (v[a] + v[b] + y) & MASK64
    v[d] = _rotr64(v[d] ^ v[a], 16)
    v[c] = (v[c] + v[d]) & MASK64
    v[b] = _rotr64(v[b] ^ v[c], 63)


def blake2s_gsteps(g_steps: int, msg: bytes) -> bytes:
    """RFC 7693 BLAKE2s-256 truncated to `g_steps` G-function steps (8G = 1 full round, 80G = full)."""
    h = list(_IV32)
    h[0] ^= 0x01010020
    if not msg:
        blocks, lens = [b"\x00" * 64], [0]
    else:
        blocks, lens = [], []
        for off in range(0, len(msg), 64):
            chunk = msg[off : off + 64]
            lens.append(off + len(chunk))
            blocks.append(chunk + b"\x00" * (64 - len(chunk)))
    for idx, (blk, t) in enumerate(zip(blocks, lens)):
        m = struct.unpack("<16I", blk)
        v = h[:] + list(_IV32)
        v[12] ^= t & MASK32
        v[13] ^= (t >> 32) & MASK32
        if idx == len(blocks) - 1:
            v[14] ^= MASK32
        for g in range(min(g_steps, 80)):
            s = _SIGMA[(g // 8) % 10]
            gi = g % 8
            ia, ib, ic, id_ = _GROUPS[gi]
            _g32(v, ia, ib, ic, id_, m[s[2 * gi]], m[s[2 * gi + 1]])
        for i in range(8):
            h[i] ^= v[i] ^ v[i + 8]
    return struct.pack("<8I", *h)


def blake2b_gsteps(g_steps: int, msg: bytes) -> bytes:
    """RFC 7693 BLAKE2b-512 truncated to `g_steps` G-function steps (8G = 1 full round, 96G = full)."""
    h = list(_IV64)
    h[0] ^= 0x01010040
    if not msg:
        blocks, lens = [b"\x00" * 128], [0]
    else:
        blocks, lens = [], []
        for off in range(0, len(msg), 128):
            chunk = msg[off : off + 128]
            lens.append(off + len(chunk))
            blocks.append(chunk + b"\x00" * (128 - len(chunk)))
    for idx, (blk, t) in enumerate(zip(blocks, lens)):
        m = struct.unpack("<16Q", blk)
        v = h[:] + list(_IV64)
        v[12] ^= t & MASK64
        v[13] ^= (t >> 64) & MASK64
        if idx == len(blocks) - 1:
            v[14] ^= MASK64
        for g in range(min(g_steps, 96)):
            s = _SIGMA[(g // 8) % 10]
            gi = g % 8
            ia, ib, ic, id_ = _GROUPS[gi]
            _g64(v, ia, ib, ic, id_, m[s[2 * gi]], m[s[2 * gi + 1]])
        for i in range(8):
            h[i] ^= v[i] ^ v[i + 8]
    return struct.pack("<8Q", *h)


def blake3_gsteps(g_steps: int, msg: bytes) -> bytes:
    """Single-block BLAKE3 (<= 64 B) truncated to `g_steps` G-function steps (8G = 1 full round, 56G = full)."""
    if len(msg) > 64:
        raise ValueError(f"single-block BLAKE3 expects <= 64 B, got {len(msg)}")
    blk = msg + b"\x00" * (64 - len(msg))
    m = list(struct.unpack("<16I", blk))
    v = list(_IV32) + list(_IV32[:4]) + [0, 0, len(msg), 0x0B]
    for g in range(min(g_steps, 56)):
        gi = g % 8
        ia, ib, ic, id_ = _GROUPS[gi]
        _g32(v, ia, ib, ic, id_, m[2 * gi], m[2 * gi + 1])
        if gi == 7:
            m = [m[i] for i in _B3_PERM]
    return struct.pack("<8I", *(v[i] ^ v[i + 8] for i in range(8)))


def self_test() -> None:
    probes = (b"", b"abc", bytes(range(64)), bytes(range(65)), bytes(range(128)), bytes(range(129)))
    for m in probes:
        assert blake2s_gsteps(80, m) == hashlib.blake2s(m).digest()
        assert blake2b_gsteps(96, m) == hashlib.blake2b(m).digest()
    for m, want in _BLAKE3_VECTORS:
        got = blake3_gsteps(56, m).hex()
        assert got == want, f"BLAKE3 mismatch for {m!r}: {got} != {want}"


def verify_blake2s(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: blake2s_gsteps(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 80, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_blake2b(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: blake2b_gsteps(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 96, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_blake3(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: blake3_gsteps(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 56, e["target_hex"]
        )
        ok += int(passed)
    return ok, total
