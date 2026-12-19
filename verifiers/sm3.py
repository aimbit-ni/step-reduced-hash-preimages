"""Step-reduced GB/T 32905-2016 (ISO/IEC 10118-3) SM3 reference implementation, self-test, and verifier."""
from __future__ import annotations

import json
import struct
from pathlib import Path

from .common import MASK32, check_neg_controls, md_pad, rotl32

SM3_IV = (
    0x7380166F, 0x4914B2B9, 0x172442D7, 0xDA8A0600,
    0xA96F30BC, 0x163138AA, 0xE38DEE4D, 0xB0FB0E4E,
)

GBT32905_SM3_VECTORS = (
    (b"abc", "66c7f0f462eeedd9d1f2d46bdc10e4e24167c4875cf2f7a2297da02b8f4ba8e0"),
    (b"abcd" * 16, "debe9ff92275b8a138604889c18e5a4d6fdb70e5387e5765293dcba39c0c5732"),
)


def _p0(x: int) -> int:
    return (x ^ rotl32(x, 9) ^ rotl32(x, 17)) & MASK32


def _p1(x: int) -> int:
    return (x ^ rotl32(x, 15) ^ rotl32(x, 23)) & MASK32


def sm3_padded(n: int, msg: bytes) -> bytes:
    """Standard GB/T 32905-2016 SM3 truncated to `n` steps per 64-byte block."""
    h = list(SM3_IV)
    padded = md_pad(msg, big_endian=True)
    steps = min(n, 64)
    need_w = max(16, steps + 4)
    for off in range(0, len(padded), 64):
        w = list(struct.unpack_from(">16I", padded, off))
        for j in range(16, need_w):
            val = _p1(w[j - 16] ^ w[j - 9] ^ rotl32(w[j - 3], 15)) ^ rotl32(w[j - 13], 7) ^ w[j - 6]
            w.append(val & MASK32)
        wp = [(w[j] ^ w[j + 4]) & MASK32 for j in range(steps)]
        a, b, c, d, e, f, g, hh = h
        for j in range(steps):
            tj = 0x79CC4519 if j < 16 else 0x7A879D8A
            a12 = rotl32(a, 12)
            ss1 = rotl32((a12 + e + rotl32(tj, j)) & MASK32, 7)
            ss2 = ss1 ^ a12
            if j < 16:
                ff = a ^ b ^ c
                gg = e ^ f ^ g
            else:
                ff = (a & b) | (a & c) | (b & c)
                gg = (e & f) | ((~e & MASK32) & g)
            tt1 = (ff + d + ss2 + wp[j]) & MASK32
            tt2 = (gg + hh + ss1 + w[j]) & MASK32
            a, b, c, d = tt1, a, rotl32(b, 9), c
            e, f, g, hh = _p0(tt2), e, rotl32(f, 19), g
        h = [(x ^ y) & MASK32 for x, y in zip(h, (a, b, c, d, e, f, g, hh))]
    return struct.pack(">8I", *h)


def self_test() -> None:
    for msg, want in GBT32905_SM3_VECTORS:
        got = sm3_padded(64, msg).hex()
        assert got == want, f"GB/T 32905-2016 SM3 mismatch for {msg!r}: {got} != {want}"


def verify_sm3(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: sm3_padded(s, m),
            bytes.fromhex(e["message_hex"]),
            e["steps"],
            64,
            e["target_hex"],
        )
        ok += int(passed)
    return ok, total
