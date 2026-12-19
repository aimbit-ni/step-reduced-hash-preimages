"""Step-reduced FIPS 180 (1993) SHA-0 reference implementation, self-test, and verifier."""
from __future__ import annotations

import json
import struct
from pathlib import Path

from .common import MASK32, check_neg_controls, md_pad, rotl32

SHA0_IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0)

FIPS180_SHA0_VECTORS = (
    (b"abc", "0164b8a914cd2a5e74c4f7ff082c4d97f1edf880"),
    (
        b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq",
        "d2516ee1acfa5baf33dfc1c471e438449ef134c8",
    ),
)


def sha0_padded(n: int, msg: bytes) -> bytes:
    """Standard FIPS 180 (1993) SHA-0 truncated to `n` steps per 64-byte block."""
    h = list(SHA0_IV)
    padded = md_pad(msg, big_endian=True)
    steps = min(n, 80)
    for off in range(0, len(padded), 64):
        w = list(struct.unpack_from(">16I", padded, off))
        for i in range(16, steps):
            # FIPS 180 SHA-0: unrotated XOR message expansion
            w.append((w[i - 3] ^ w[i - 8] ^ w[i - 14] ^ w[i - 16]) & MASK32)
        a, b, c, d, e = h
        for i in range(steps):
            if i < 20:
                f, k = ((b & c) | ((~b & MASK32) & d)), 0x5A827999
            elif i < 40:
                f, k = (b ^ c ^ d), 0x6ED9EBA1
            elif i < 60:
                f, k = ((b & c) | (b & d) | (c & d)), 0x8F1BBCDC
            else:
                f, k = (b ^ c ^ d), 0xCA62C1D6
            t = (rotl32(a, 5) + f + e + k + w[i]) & MASK32
            a, b, c, d, e = t, a, rotl32(b, 30), c, d
        h = [(x + y) & MASK32 for x, y in zip(h, (a, b, c, d, e))]
    return struct.pack(">5I", *h)


def self_test() -> None:
    for msg, want in FIPS180_SHA0_VECTORS:
        got = sha0_padded(80, msg).hex()
        assert got == want, f"FIPS 180 SHA-0 mismatch for {msg!r}: {got} != {want}"


def verify_sha0(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: sha0_padded(s, m),
            bytes.fromhex(e["message_hex"]),
            e["steps"],
            80,
            e["target_hex"],
        )
        ok += int(passed)
    return ok, total
