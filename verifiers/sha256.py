"""Step-reduced FIPS 180-4 SHA-256 and SHA-224 reference implementations, self-test, and verifiers."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from .common import MASK32, check_neg_controls, md_pad

SHA256_IV = (
    0x6A09E667, 0xBB67AE85, 0x3C6EF372, 0xA54FF53A,
    0x510E527F, 0x9B05688C, 0x1F83D9AB, 0x5BE0CD19,
)

SHA224_IV = (
    0xC1059ED8, 0x367CD507, 0x3070DD17, 0xF70E5939,
    0xFFC00B31, 0x68581511, 0x64F98FA7, 0xBEFA4FA4,
)

SHA256_K = (
    0x428A2F98, 0x71374491, 0xB5C0FBCF, 0xE9B5DBA5, 0x3956C25B, 0x59F111F1, 0x923F82A4, 0xAB1C5ED5,
    0xD807AA98, 0x12835B01, 0x243185BE, 0x550C7DC3, 0x72BE5D74, 0x80DEB1FE, 0x9BDC06A7, 0xC19BF174,
    0xE49B69C1, 0xEFBE4786, 0x0FC19DC6, 0x240CA1CC, 0x2DE92C6F, 0x4A7484AA, 0x5CB0A9DC, 0x76F988DA,
    0x983E5152, 0xA831C66D, 0xB00327C8, 0xBF597FC7, 0xC6E00BF3, 0xD5A79147, 0x06CA6351, 0x14292967,
    0x27B70A85, 0x2E1B2138, 0x4D2C6DFC, 0x53380D13, 0x650A7354, 0x766A0ABB, 0x81C2C92E, 0x92722C85,
    0xA2BFE8A1, 0xA81A664B, 0xC24B8B70, 0xC76C51A3, 0xD192E819, 0xD6990624, 0xF40E3585, 0x106AA070,
    0x19A4C116, 0x1E376C08, 0x2748774C, 0x34B0BCB5, 0x391C0CB3, 0x4ED8AA4A, 0x5B9CCA4F, 0x682E6FF3,
    0x748F82EE, 0x78A5636F, 0x84C87814, 0x8CC70208, 0x90BEFFFA, 0xA4506CEB, 0xBEF9A3F7, 0xC67178F2,
)

FIPS180_4_VECTORS = (
    (b"", "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"),
    (b"abc", "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"),
    (
        b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq",
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1",
    ),
    (
        b"abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmnhijklmno"
        b"ijklmnopjklmnopqklmnopqrlmnopqrsmnopqrstnopqrstu",
        "cf5b16a778af8380036ce59e7b0492370b249b11e8f07a51afac45037afee9d1",
    ),
)


def _rotr32(x: int, n: int) -> int:
    x &= MASK32
    return ((x >> n) | (x << (32 - n))) & MASK32


def _sha256_family_padded(n: int, msg: bytes, iv: tuple[int, ...], out_words: int) -> bytes:
    h = list(iv)
    padded = md_pad(msg, big_endian=True)
    steps = min(n, 64)
    for off in range(0, len(padded), 64):
        w = list(struct.unpack_from(">16I", padded, off))
        for i in range(16, steps):
            s0 = _rotr32(w[i - 15], 7) ^ _rotr32(w[i - 15], 18) ^ (w[i - 15] >> 3)
            s1 = _rotr32(w[i - 2], 17) ^ _rotr32(w[i - 2], 19) ^ (w[i - 2] >> 10)
            w.append((w[i - 16] + s0 + w[i - 7] + s1) & MASK32)
        a, b, c, d, e, f, g, hh = h
        for i in range(steps):
            S1 = _rotr32(e, 6) ^ _rotr32(e, 11) ^ _rotr32(e, 25)
            ch = (e & f) ^ ((~e & MASK32) & g)
            t1 = (hh + S1 + ch + SHA256_K[i] + w[i]) & MASK32
            S0 = _rotr32(a, 2) ^ _rotr32(a, 13) ^ _rotr32(a, 22)
            maj = (a & b) ^ (a & c) ^ (b & c)
            t2 = (S0 + maj) & MASK32
            hh, g, f, e = g, f, e, (d + t1) & MASK32
            d, c, b, a = c, b, a, (t1 + t2) & MASK32
        h = [(x + y) & MASK32 for x, y in zip(h, (a, b, c, d, e, f, g, hh))]
    return struct.pack(f">{out_words}I", *h[:out_words])


def sha256_padded(n: int, msg: bytes) -> bytes:
    """Standard FIPS 180-4 SHA-256 truncated to `n` steps per 64-byte block."""
    return _sha256_family_padded(n, msg, SHA256_IV, 8)


def sha224_padded(n: int, msg: bytes) -> bytes:
    """Standard FIPS 180-4 SHA-224 truncated to `n` steps per 64-byte block."""
    return _sha256_family_padded(n, msg, SHA224_IV, 7)


def self_test() -> None:
    for msg, want in FIPS180_4_VECTORS:
        got = sha256_padded(64, msg).hex()
        assert got == want, f"FIPS 180-4 SHA-256 mismatch for {msg!r}: {got} != {want}"
        assert got == hashlib.sha256(msg).hexdigest()
        assert sha224_padded(64, msg).hex() == hashlib.sha224(msg).hexdigest()
    for length in (55, 56, 64, 119):
        probe = bytes((37 * i + 11) & 0xFF for i in range(length))
        assert sha256_padded(64, probe).hex() == hashlib.sha256(probe).hexdigest()
        assert sha224_padded(64, probe).hex() == hashlib.sha224(probe).hexdigest()


def verify_sha256(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: sha256_padded(s, m),
            bytes.fromhex(e["message_hex"]),
            e["steps"],
            64,
            e["target_hex"],
        )
        ok += int(passed)
    return ok, total


def verify_sha224(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: sha224_padded(s, m),
            bytes.fromhex(e["message_hex"]),
            e["steps"],
            64,
            e["target_hex"],
        )
        ok += int(passed)
    return ok, total
