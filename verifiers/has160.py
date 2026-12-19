"""Step-reduced HAS-160 (TTAS.KO-12.0011/R1) reference implementation, self-test, and verifier."""
from __future__ import annotations

import json
import struct
from pathlib import Path

from .common import MASK32, check_neg_controls, md_pad, rotl32

HAS160_IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0)
HAS160_S1 = (5, 11, 7, 15, 6, 13, 8, 14, 7, 12, 9, 11, 8, 15, 6, 12, 9, 14, 5, 13)
HAS160_S2 = (10, 17, 25, 30)
HAS160_RK = (0x00000000, 0x5A827999, 0x6ED9EBA1, 0x8F1BBCDC)
HAS160_MSG_IDX = (
    18, 0, 1, 2, 3, 19, 4, 5, 6, 7, 16, 8, 9, 10, 11, 17, 12, 13, 14, 15,
    22, 3, 6, 9, 12, 23, 15, 2, 5, 8, 20, 11, 14, 1, 4, 21, 7, 10, 13, 0,
    26, 12, 5, 14, 7, 27, 0, 9, 2, 11, 24, 4, 13, 6, 15, 25, 8, 1, 10, 3,
    30, 7, 2, 13, 8, 31, 3, 14, 9, 4, 28, 15, 10, 5, 0, 29, 11, 6, 1, 12,
)

HAS160_VECTORS = (
    (b"", "307964ef34151d37c8047adec7ab50f4ff89762d"),
    (b"a", "4872bcbc4cd0f0a9dc7c2f7045e5b43b6c830db8"),
    (b"abc", "975e810488cf2a3d49838478124afce4b1c78804"),
    (b"message digest", "2338dbc8638d31225f73086246ba529f96710bc6"),
    (b"abcdefghijklmnopqrstuvwxyz", "596185c9ab6703d0d0dbb98702bc0f5729cd1d3c"),
    (b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789", "cb5d7efbca2f02e0fb7167cabb123af5795764e5"),
    (b"1234567890" * 8, "07f05c8c0773c55ca3a5a695ce6aca4c438911b5"),
)


def _expand(block: bytes) -> list[int]:
    x = list(struct.unpack("<16I", block)) + [0] * 16
    x[16] = x[0] ^ x[1] ^ x[2] ^ x[3]
    x[17] = x[4] ^ x[5] ^ x[6] ^ x[7]
    x[18] = x[8] ^ x[9] ^ x[10] ^ x[11]
    x[19] = x[12] ^ x[13] ^ x[14] ^ x[15]
    x[20] = x[3] ^ x[6] ^ x[9] ^ x[12]
    x[21] = x[2] ^ x[5] ^ x[8] ^ x[15]
    x[22] = x[1] ^ x[4] ^ x[11] ^ x[14]
    x[23] = x[0] ^ x[7] ^ x[10] ^ x[13]
    x[24] = x[5] ^ x[7] ^ x[12] ^ x[14]
    x[25] = x[0] ^ x[2] ^ x[9] ^ x[11]
    x[26] = x[4] ^ x[6] ^ x[13] ^ x[15]
    x[27] = x[1] ^ x[3] ^ x[8] ^ x[10]
    x[28] = x[2] ^ x[7] ^ x[8] ^ x[13]
    x[29] = x[3] ^ x[4] ^ x[9] ^ x[14]
    x[30] = x[0] ^ x[5] ^ x[10] ^ x[15]
    x[31] = x[1] ^ x[6] ^ x[11] ^ x[12]
    return x


def _has160_compress_state(h: list[int], block: bytes, steps: int) -> list[int]:
    x = _expand(block)
    st = list(h)
    for t in range(steps):
        base = (-t) % 5
        ia, ib, ic, id_, ie = ((base + k) % 5 for k in range(5))
        a, b, c, d, e = st[ia], st[ib], st[ic], st[id_], st[ie]
        rnd = t // 20
        if rnd == 0:
            f = (d ^ (b & (c ^ d))) & MASK32
        elif rnd == 2:
            f = (c ^ (b | (~d & MASK32))) & MASK32
        else:
            f = (b ^ c ^ d) & MASK32
        st[ie] = (e + rotl32(a, HAS160_S1[t % 20]) + f + x[HAS160_MSG_IDX[t]] + HAS160_RK[rnd]) & MASK32
        st[ib] = rotl32(b, HAS160_S2[rnd])
    return [(h[i] + st[i]) & MASK32 for i in range(5)]


def has160_compress(n: int, block: bytes) -> bytes:
    """Unpadded 64*k-byte HAS-160 compression chain truncated to `n` steps per block (no padding)."""
    if len(block) < 64 or len(block) % 64 != 0:
        raise ValueError(f"unpadded block(s) must be a positive multiple of 64 bytes, got {len(block)}")
    h = list(HAS160_IV)
    steps = min(n, 80)
    for off in range(0, len(block), 64):
        h = _has160_compress_state(h, block[off : off + 64], steps)
    return struct.pack("<5I", *h)


def has160_padded(n: int, msg: bytes) -> bytes:
    """Standard TTAS.KO-12.0011/R1 HAS-160 truncated to `n` steps per 64-byte block."""
    h = list(HAS160_IV)
    padded = md_pad(msg, big_endian=False)
    steps = min(n, 80)
    for off in range(0, len(padded), 64):
        h = _has160_compress_state(h, padded[off : off + 64], steps)
    return struct.pack("<5I", *h)


def self_test() -> None:
    for msg, want in HAS160_VECTORS:
        got = has160_padded(80, msg).hex()
        assert got == want, f"HAS-160 mismatch for {msg!r}: {got} != {want}"


def verify_has160(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        fn = (
            (lambda m, s: has160_compress(s, m))
            if e.get("mode") in ("has160-compress", "has160-compress-2blk")
            else (lambda m, s: has160_padded(s, m))
        )
        passed, _ = check_neg_controls(
            fn,
            bytes.fromhex(e["message_hex"]),
            e["steps"],
            80,
            e["target_hex"],
        )
        ok += int(passed)
    return ok, total
