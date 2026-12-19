"""Step-reduced FIPS 180-4 SHA-1 reference implementation, self-test, and verifier."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from .common import MASK32, check_neg_controls, md_pad, rotl32

FIPS180_4_VECTORS = (
    (b"", "da39a3ee5e6b4b0d3255bfef95601890afd80709"),
    (b"abc", "a9993e364706816aba3e25717850c26c9cd0d89d"),
    (
        b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq",
        "84983e441c3bd26ebaae4aa1f95129e5e54670f1",
    ),
    (
        b"abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmnhijklmno"
        b"ijklmnopjklmnopqklmnopqrlmnopqrsmnopqrstnopqrstu",
        "a49b2446a02c645bf419f995b67091253a04a259",
    ),
)


SHA1_IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0)


def _sha1_block(h: list[int], block: bytes, steps: int) -> list[int]:
    w = list(struct.unpack(">16I", block))
    for i in range(16, steps):
        w.append(rotl32(w[i - 3] ^ w[i - 8] ^ w[i - 14] ^ w[i - 16], 1))
    a, b, c, d, e = h
    for i in range(steps):
        rnd = i // 20
        if rnd == 0:
            f, k = (b & c) | ((~b & MASK32) & d), 0x5A827999
        elif rnd == 1:
            f, k = b ^ c ^ d, 0x6ED9EBA1
        elif rnd == 2:
            f, k = (b & c) | (b & d) | (c & d), 0x8F1BBCDC
        else:
            f, k = b ^ c ^ d, 0xCA62C1D6
        t = (rotl32(a, 5) + f + e + k + w[i]) & MASK32
        a, b, c, d, e = t, a, rotl32(b, 30), c, d
    return [(x + y) & MASK32 for x, y in zip(h, (a, b, c, d, e))]


def sha1_compress(n: int, block: bytes) -> bytes:
    """Single-block unpadded FIPS 180-4 SHA-1 compression (64 B, standard IV + feed-forward)."""
    if len(block) != 64:
        raise ValueError(f"sha1_compress requires a 64-byte block, got {len(block)}")
    h = _sha1_block(list(SHA1_IV), block, min(n, 80))
    return struct.pack(">5I", *h)


def sha1_padded(n: int, msg: bytes) -> bytes:
    """Standard FIPS 180-4 SHA-1 truncated to `n` steps per 64-byte block."""
    h = list(SHA1_IV)
    padded = md_pad(msg, big_endian=True)
    steps = min(n, 80)
    for off in range(0, len(padded), 64):
        h = _sha1_block(h, padded[off : off + 64], steps)
    return struct.pack(">5I", *h)


def self_test() -> None:
    for msg, want in FIPS180_4_VECTORS:
        got = sha1_padded(80, msg).hex()
        assert got == want, f"FIPS 180-4 SHA-1 mismatch for {msg!r}: {got} != {want}"
        assert got == hashlib.sha1(msg).hexdigest()
    # Cross-check a 119-byte 2-block message against hashlib.sha1 at full 80 steps.
    probe = bytes(range(119))
    assert sha1_padded(80, probe).hex() == hashlib.sha1(probe).hexdigest()
    # Cross-check sha1_compress against sha1_padded on padded "abc" block.
    assert sha1_compress(80, md_pad(b"abc", big_endian=True)).hex() == hashlib.sha1(b"abc").hexdigest()


def verify_sha1(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        fn = (lambda m, s: sha1_compress(s, m)) if e.get("mode") == "sha1-compress" else (lambda m, s: sha1_padded(s, m))
        passed, _ = check_neg_controls(
            fn,
            bytes.fromhex(e["message_hex"]),
            e["steps"],
            80,
            e["target_hex"],
        )
        ok += int(passed)
    return ok, total
