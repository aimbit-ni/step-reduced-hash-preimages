"""Step-reduced MD4 reference implementation, RFC 1320 self-test, and verifier."""
from __future__ import annotations

import json
import struct
from pathlib import Path

from .common import MASK32, check_neg_controls, md_pad, rotl32

MD4_IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476)
MD4_WORD_INDICES = (
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
    0, 4, 8, 12, 1, 5, 9, 13, 2, 6, 10, 14, 3, 7, 11, 15,
    0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15,
)
MD4_SHIFTS = (
    3, 7, 11, 19, 3, 7, 11, 19, 3, 7, 11, 19, 3, 7, 11, 19,
    3, 5, 9, 13, 3, 5, 9, 13, 3, 5, 9, 13, 3, 5, 9, 13,
    3, 9, 11, 15, 3, 9, 11, 15, 3, 9, 11, 15, 3, 9, 11, 15,
)
MD4_CONSTANTS = (0x00000000, 0x5A827999, 0x6ED9EBA1)
RFC1320_VECTORS = (
    (b"", "31d6cfe0d16ae931b73c59d7e0c089c0"),
    (b"a", "bde52cb31de33e46245e05fbdbd6fb24"),
    (b"abc", "a448017aaf21d8525fc10ae87aa6729d"),
    (b"message digest", "d9130a8164549fe818874806e1c7014b"),
    (b"abcdefghijklmnopqrstuvwxyz", "d79e1c308aa5bbcdeea8ed63df412da9"),
    (
        b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789",
        "043f8582f241db351ce627e153e7f0e4",
    ),
    (b"1234567890" * 8, "e33b4ddc9c38f2199c3e7b164fcc0536"),
)


def _md4_f(rnd: int, x: int, y: int, z: int) -> int:
    if rnd == 0:
        return ((x & y) | ((~x) & z)) & MASK32
    if rnd == 1:
        return ((x & y) | (x & z) | (y & z)) & MASK32
    return (x ^ y ^ z) & MASK32


def md4_compress_physical(
    block: bytes,
    steps: int,
    cv: tuple[int, int, int, int] = MD4_IV,
    feed_forward: bool = False,
) -> bytes:
    if len(block) != 64:
        raise ValueError(f"MD4 block must be 64 bytes, got {len(block)}")
    m = struct.unpack("<16I", block)
    a, b, c, d = cv
    for step in range(steps):
        rnd = step // 16
        k = MD4_CONSTANTS[rnd]
        w = m[MD4_WORD_INDICES[step]]
        s = MD4_SHIFTS[step]
        pos = step % 4
        if pos == 0:
            a = rotl32(a + _md4_f(rnd, b, c, d) + w + k, s)
        elif pos == 1:
            d = rotl32(d + _md4_f(rnd, a, b, c) + w + k, s)
        elif pos == 2:
            c = rotl32(c + _md4_f(rnd, d, a, b) + w + k, s)
        else:
            b = rotl32(b + _md4_f(rnd, c, d, a) + w + k, s)
    out = (a, b, c, d)
    if feed_forward:
        out = tuple((x + y) & MASK32 for x, y in zip(out, cv))  # type: ignore[assignment]
    return struct.pack("<4I", *out)


def md4_compress_rolling(
    block: bytes,
    steps: int,
    cv: tuple[int, int, int, int] = MD4_IV,
    feed_forward: bool = True,
) -> bytes:
    if len(block) != 64:
        raise ValueError(f"MD4 block must be 64 bytes, got {len(block)}")
    m = struct.unpack("<16I", block)
    a, b, c, d = cv
    for step in range(steps):
        rnd = step // 16
        t = rotl32(
            a + _md4_f(rnd, b, c, d) + m[MD4_WORD_INDICES[step]] + MD4_CONSTANTS[rnd],
            MD4_SHIFTS[step],
        )
        a, d, c, b = d, c, b, t
    out = (a, b, c, d)
    if feed_forward:
        out = tuple((x + y) & MASK32 for x, y in zip(out, cv))  # type: ignore[assignment]
    return struct.pack("<4I", *out)


def md4_padded(msg: bytes, steps: int, rolling: bool = True) -> bytes:
    padded = md_pad(msg, big_endian=False)
    cv = MD4_IV
    fn = md4_compress_rolling if rolling else md4_compress_physical
    for off in range(0, len(padded), 64):
        cv = struct.unpack("<4I", fn(padded[off : off + 64], steps, cv, feed_forward=True))
    return struct.pack("<4I", *cv)


def self_test() -> None:
    for msg, want in RFC1320_VECTORS:
        assert md4_padded(msg, 48, rolling=False).hex() == want
        assert md4_padded(msg, 48, rolling=True).hex() == want


def verify_md4(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0

    entries = json.loads((fdir / "preimages.json").read_text())
    for e in entries:
        total += 1
        conv = e.get("convention", "physical_no_feedforward")
        if conv == "physical_no_feedforward":
            fn = lambda b, s: md4_compress_physical(b, s, feed_forward=False)
        elif conv == "rolling_with_feedforward":
            fn = lambda b, s: md4_compress_rolling(b, s, feed_forward=True)
        else:
            raise ValueError(f"Unsupported MD4 convention: {conv}")
        passed, _ = check_neg_controls(
            fn, bytes.fromhex(e["block_hex"]), e["steps"], 48, e["target_hex"],
        )
        ok += int(passed)

    padded = json.loads((fdir / "padded_preimages.json").read_text())
    for e in padded:
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: md4_padded(m, s, rolling=True),
            bytes.fromhex(e["message_hex"]), e["steps"], 48, e["target_hex"],
        )
        ok += int(passed)

    return ok, total
