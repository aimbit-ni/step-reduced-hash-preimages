#!/usr/bin/env python3
"""Unified zero-dependency verifier for step-reduced hash preimages (8 families).

Verifies full-round official test vectors, every preimage JSON dataset under
`families/`, and mandatory negative controls (N - 1, N + 1, and 1-bit flip)
using only the Python 3 standard library.

Usage:
  python3 verify.py
  python3 verify.py --family md5
  python3 verify.py --family haval-256-4
  python3 verify.py --selftest
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import struct
import sys
from pathlib import Path

MASK32 = 0xFFFFFFFF
FAMILIES = (
    "md5",
    "md4",
    "md2",
    "haval-256-4",
    "haval-128-4",
    "ripemd-256",
    "ripemd-160",
    "sha1v",
)


def rotl32(x: int, s: int) -> int:
    x &= MASK32
    s &= 31
    return ((x << s) | (x >> (32 - s))) & MASK32 if s else x


def rotr32(x: int, s: int) -> int:
    x &= MASK32
    s &= 31
    return ((x >> s) | (x << (32 - s))) & MASK32 if s else x


def flip_bit0(data: bytes) -> bytes:
    if not data:
        raise ValueError("input must be non-empty for bit-0 flip")
    return bytes([data[0] ^ 0x01]) + data[1:]


def md_pad(msg: bytes, big_endian: bool) -> bytes:
    bit_len = (len(msg) * 8) & 0xFFFFFFFFFFFFFFFF
    out = bytearray(msg)
    out.append(0x80)
    while (len(out) % 64) != 56:
        out.append(0)
    out.extend(struct.pack(">Q" if big_endian else "<Q", bit_len))
    return bytes(out)


# ---------------------------------------------------------------------------
# MD5 (64 steps)
# ---------------------------------------------------------------------------

MD5_IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476)
MD5_K = tuple(int(abs(math.sin(i + 1)) * (1 << 32)) & MASK32 for i in range(64))
MD5_S = (
    (7, 12, 17, 22) * 4
    + (5, 9, 14, 20) * 4
    + (4, 11, 16, 23) * 4
    + (6, 10, 15, 21) * 4
)
RFC1321_VECTORS = (
    (b"", "d41d8cd98f00b204e9800998ecf8427e"),
    (b"a", "0cc175b9c0f1b6a831c399e269772661"),
    (b"abc", "900150983cd24fb0d6963f7d28e17f72"),
    (b"message digest", "f96b697d7cb7938d525a2f31aaf161d0"),
    (b"abcdefghijklmnopqrstuvwxyz", "c3fcd3d76192e4007dfb496cca67e13b"),
    (
        b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789",
        "d174ab98d277d9f5a5611c2c9f419d9f",
    ),
    (b"1234567890" * 8, "57edf4a22be3c955ac49da2e2107b67a"),
)


def md5_compress(block: bytes, steps: int, cv: tuple[int, int, int, int] = MD5_IV) -> bytes:
    if len(block) != 64:
        raise ValueError(f"MD5 block must be 64 bytes, got {len(block)}")
    m = struct.unpack("<16I", block)
    a, b, c, d = cv
    for i in range(steps):
        if i < 16:
            f, g = (b & c) | ((~b) & d), i
        elif i < 32:
            f, g = (d & b) | ((~d) & c), (5 * i + 1) % 16
        elif i < 48:
            f, g = b ^ c ^ d, (3 * i + 5) % 16
        else:
            f, g = c ^ (b | (~d)), (7 * i) % 16
        f &= MASK32
        a, d, c, b = d, c, b, (b + rotl32((a + f + MD5_K[i] + m[g]) & MASK32, MD5_S[i])) & MASK32
    return struct.pack("<4I", *((x + y) & MASK32 for x, y in zip((a, b, c, d), cv)))


def md5_padded(msg: bytes, steps: int) -> bytes:
    data = md_pad(msg, big_endian=False)
    cv = MD5_IV
    for off in range(0, len(data), 64):
        cv = struct.unpack("<4I", md5_compress(data[off : off + 64], steps, cv))
    return struct.pack("<4I", *cv)


def md5_compress_chain(data: bytes, steps: int) -> bytes:
    if len(data) == 0 or len(data) % 64 != 0:
        raise ValueError(f"MD5 unpadded chain length must be a positive multiple of 64, got {len(data)}")
    cv = MD5_IV
    for off in range(0, len(data), 64):
        cv = struct.unpack("<4I", md5_compress(data[off : off + 64], steps, cv))
    return struct.pack("<4I", *cv)


# ---------------------------------------------------------------------------
# MD4 (48 steps)
# ---------------------------------------------------------------------------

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
    cv: tuple[int, int, int, int] = MD5_IV,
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
    cv: tuple[int, int, int, int] = MD5_IV,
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
    cv = MD5_IV
    fn = md4_compress_rolling if rolling else md4_compress_physical
    for off in range(0, len(padded), 64):
        cv = struct.unpack("<4I", fn(padded[off : off + 64], steps, cv, feed_forward=True))
    return struct.pack("<4I", *cv)


# ---------------------------------------------------------------------------
# MD2 (18 passes)
# ---------------------------------------------------------------------------

MD2_S = (
    41, 46, 67, 201, 162, 216, 124, 1, 61, 54, 84, 161, 236, 240, 6,
    19, 98, 167, 5, 243, 192, 199, 115, 140, 152, 147, 43, 217, 188,
    76, 130, 202, 30, 155, 87, 60, 253, 212, 224, 22, 103, 66, 111, 24,
    138, 23, 229, 18, 190, 78, 196, 214, 218, 158, 222, 73, 160, 251,
    245, 142, 187, 47, 238, 122, 169, 104, 121, 145, 21, 178, 7, 63,
    148, 194, 16, 137, 11, 34, 95, 33, 128, 127, 93, 154, 90, 144, 50,
    39, 53, 62, 204, 231, 191, 247, 151, 3, 255, 25, 48, 179, 72, 165,
    181, 209, 215, 94, 146, 42, 172, 86, 170, 198, 79, 184, 56, 210,
    150, 164, 125, 182, 118, 252, 107, 226, 156, 116, 4, 241, 69, 157,
    112, 89, 100, 113, 135, 32, 134, 91, 207, 101, 230, 45, 168, 2, 27,
    96, 37, 173, 174, 176, 185, 246, 28, 70, 97, 105, 52, 64, 126, 15,
    85, 71, 163, 35, 221, 81, 175, 58, 195, 92, 249, 206, 186, 197,
    234, 38, 44, 83, 13, 110, 133, 40, 132, 9, 211, 223, 205, 244, 65,
    129, 77, 82, 106, 220, 55, 200, 108, 193, 171, 250, 36, 225, 123,
    8, 12, 189, 177, 74, 120, 136, 149, 139, 227, 99, 232, 109, 233,
    203, 213, 254, 59, 0, 29, 57, 242, 239, 183, 14, 102, 88, 208, 228,
    166, 119, 114, 248, 235, 117, 75, 10, 49, 68, 80, 180, 143, 237,
    31, 26, 219, 153, 141, 51, 159, 17, 131, 20,
)
MD2_IV = bytes(16)
RFC1319_VECTORS = (
    (b"", "8350e5a3e24c153df2275c9f80692773"),
    (b"a", "32ec01ec4a6dac72c0ab96fb34c0b5d1"),
    (b"abc", "da853b0d3f88d99b30283a69e6ded6bb"),
    (b"message digest", "ab4f496bfb2a530b219ff33031fe06b0"),
    (b"abcdefghijklmnopqrstuvwxyz", "4e8ddff3650292ab5a4108c3aa47940b"),
    (
        b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789",
        "da33def2a42df13975352846c30338cd",
    ),
    (b"1234567890" * 8, "d5976f79d83d3a0dc9806c3c66f3efd8"),
)


def md2_compress(h: bytes, m: bytes, passes: int = 18) -> bytes:
    x = list(h) + list(m) + [a ^ b for a, b in zip(h, m)]
    t = 0
    for j in range(passes):
        for k in range(48):
            x[k] ^= MD2_S[t]
            t = x[k]
        t = (t + j) & 0xFF
    return bytes(x[:16])


def md2_digest(msg: bytes, passes: int = 18) -> bytes:
    pad_len = 16 - (len(msg) % 16)
    padded = msg + bytes([pad_len]) * pad_len
    chk = [0] * 16
    last = 0
    for off in range(0, len(padded), 16):
        for j in range(16):
            chk[j] ^= MD2_S[padded[off + j] ^ last]
            last = chk[j]
    p = padded + bytes(chk)
    h = MD2_IV
    for off in range(0, len(p), 16):
        h = md2_compress(h, p[off : off + 16], passes)
    return h


# ---------------------------------------------------------------------------
# RIPEMD-256 (64 steps/branch) & RIPEMD-160 (80 steps/branch)
# ---------------------------------------------------------------------------

_RMD256_RL = (
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
    7, 4, 13, 1, 10, 6, 15, 3, 12, 0, 9, 5, 2, 14, 11, 8,
    3, 10, 14, 4, 9, 15, 8, 1, 2, 7, 0, 6, 13, 11, 5, 12,
    1, 9, 11, 10, 0, 8, 12, 4, 13, 3, 7, 15, 14, 5, 6, 2,
)
_RMD256_RR = (
    5, 14, 7, 0, 9, 2, 11, 4, 13, 6, 15, 8, 1, 10, 3, 12,
    6, 11, 3, 7, 0, 13, 5, 10, 14, 15, 8, 12, 4, 9, 1, 2,
    15, 5, 1, 3, 7, 14, 6, 9, 11, 8, 12, 2, 10, 0, 4, 13,
    8, 6, 4, 1, 3, 11, 15, 0, 5, 12, 2, 13, 9, 7, 10, 14,
)
_RMD256_SL = (
    11, 14, 15, 12, 5, 8, 7, 9, 11, 13, 14, 15, 6, 7, 9, 8,
    7, 6, 8, 13, 11, 9, 7, 15, 7, 12, 15, 9, 11, 7, 13, 12,
    11, 13, 6, 7, 14, 9, 13, 15, 14, 8, 13, 6, 5, 12, 7, 5,
    11, 12, 14, 15, 14, 15, 9, 8, 9, 14, 5, 6, 8, 6, 5, 12,
)
_RMD256_SR = (
    8, 9, 9, 11, 13, 15, 15, 5, 7, 7, 8, 11, 14, 14, 12, 6,
    9, 13, 15, 7, 12, 8, 9, 11, 7, 7, 12, 7, 6, 15, 13, 11,
    9, 7, 15, 11, 8, 6, 6, 14, 12, 13, 5, 14, 13, 13, 7, 5,
    15, 5, 8, 11, 14, 14, 6, 14, 6, 9, 12, 9, 12, 5, 15, 8,
)
_RMD256_KL = (0x00000000, 0x5A827999, 0x6ED9EBA1, 0x8F1BBCDC)
_RMD256_KR = (0x50A28BE6, 0x5C4DD124, 0x6D703EF3, 0x00000000)

_RMD160_RL = _RMD256_RL + (4, 0, 5, 9, 7, 12, 2, 10, 14, 1, 3, 8, 11, 6, 15, 13)
_RMD160_RR = _RMD256_RR + (12, 15, 10, 4, 1, 5, 8, 7, 6, 2, 13, 14, 0, 3, 9, 11)
_RMD160_SL = _RMD256_SL + (9, 15, 5, 11, 6, 8, 13, 12, 5, 12, 13, 14, 11, 8, 5, 6)
_RMD160_SR = _RMD256_SR + (8, 5, 12, 9, 12, 5, 14, 6, 8, 13, 6, 5, 15, 13, 11, 11)
_RMD160_KL = (0x00000000, 0x5A827999, 0x6ED9EBA1, 0x8F1BBCDC, 0xA953FD4E)
_RMD160_KR = (0x50A28BE6, 0x5C4DD124, 0x6D703EF3, 0x7A6D76E9, 0x00000000)


def _rmd_f(rnd: int, x: int, y: int, z: int) -> int:
    if rnd == 0:
        return x ^ y ^ z
    if rnd == 1:
        return (x & y) | ((~x & MASK32) & z)
    if rnd == 2:
        return (x | (~y & MASK32)) ^ z
    if rnd == 3:
        return (x & z) | (y & (~z & MASK32))
    return x ^ (y | (~z & MASK32))


def ripemd256_padded(n: int, msg: bytes) -> bytes:
    h = [
        0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476,
        0x76543210, 0xFEDCBA98, 0x89ABCDEF, 0x01234567,
    ]
    padded = md_pad(msg, big_endian=False)
    steps = min(n, 64)
    for off in range(0, len(padded), 64):
        m = struct.unpack_from("<16I", padded, off)
        left, right = h[:4], h[4:]
        for step in range(steps):
            rnd = step // 16
            al, bl, cl, dl = left
            tl = rotl32(
                (al + _rmd_f(rnd, bl, cl, dl) + m[_RMD256_RL[step]] + _RMD256_KL[rnd]) & MASK32,
                _RMD256_SL[step],
            )
            left = [dl, tl, bl, cl]
            ar, br, cr, dr = right
            tr = rotl32(
                (ar + _rmd_f(3 - rnd, br, cr, dr) + m[_RMD256_RR[step]] + _RMD256_KR[rnd]) & MASK32,
                _RMD256_SR[step],
            )
            right = [dr, tr, br, cr]
            if step % 16 == 15:
                idx = step // 16
                left[idx], right[idx] = right[idx], left[idx]
        for i in range(4):
            h[i] = (h[i] + left[i]) & MASK32
            h[4 + i] = (h[4 + i] + right[i]) & MASK32
    return struct.pack("<8I", *h)


def ripemd160_padded(n: int, msg: bytes) -> bytes:
    h = [0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0]
    padded = md_pad(msg, big_endian=False)
    steps = min(n, 80)
    for off in range(0, len(padded), 64):
        m = struct.unpack_from("<16I", padded, off)
        left, right = list(h), list(h)
        for step in range(steps):
            rnd = step // 16
            al, bl, cl, dl, el = left
            tl = (
                rotl32(
                    (al + _rmd_f(rnd, bl, cl, dl) + m[_RMD160_RL[step]] + _RMD160_KL[rnd]) & MASK32,
                    _RMD160_SL[step],
                )
                + el
            ) & MASK32
            left = [el, tl, bl, rotl32(cl, 10), dl]
            ar, br, cr, dr, er = right
            tr = (
                rotl32(
                    (ar + _rmd_f(4 - rnd, br, cr, dr) + m[_RMD160_RR[step]] + _RMD160_KR[rnd]) & MASK32,
                    _RMD160_SR[step],
                )
                + er
            ) & MASK32
            right = [er, tr, br, rotl32(cr, 10), dr]
        al, bl, cl, dl, el = left
        ar, br, cr, dr, er = right
        h = [
            (h[1] + cl + dr) & MASK32,
            (h[2] + dl + er) & MASK32,
            (h[3] + el + ar) & MASK32,
            (h[4] + al + br) & MASK32,
            (h[0] + bl + cr) & MASK32,
        ]
    return struct.pack("<5I", *h)


# ---------------------------------------------------------------------------
# HAVAL-256/4 & HAVAL-128/4 (128 steps, 4 passes)
# ---------------------------------------------------------------------------

_HAVAL_IV = (
    0x243F6A88, 0x85A308D3, 0x13198A2E, 0x03707344,
    0xA4093822, 0x299F31D0, 0x082EFA98, 0xEC4E6C89,
)
_HAVAL_MP = (
    tuple(range(32)),
    (
        5, 14, 26, 18, 11, 28, 7, 16, 0, 23, 20, 22, 1, 10, 4, 8,
        30, 3, 21, 9, 17, 24, 29, 6, 19, 12, 15, 13, 2, 25, 31, 27,
    ),
    (
        19, 9, 4, 20, 28, 17, 8, 22, 29, 14, 25, 12, 24, 30, 16, 26,
        31, 15, 7, 3, 1, 0, 18, 27, 13, 6, 21, 10, 23, 11, 5, 2,
    ),
    (
        24, 4, 0, 14, 2, 7, 28, 23, 26, 6, 30, 20, 18, 25, 19, 3,
        22, 11, 31, 21, 8, 27, 12, 9, 1, 29, 5, 15, 17, 10, 16, 13,
    ),
)
_HAVAL_RK = (
    (0x00000000,) * 32,
    (
        0x452821E6, 0x38D01377, 0xBE5466CF, 0x34E90C6C,
        0xC0AC29B7, 0xC97C50DD, 0x3F84D5B5, 0xB5470917,
        0x9216D5D9, 0x8979FB1B, 0xD1310BA6, 0x98DFB5AC,
        0x2FFD72DB, 0xD01ADFB7, 0xB8E1AFED, 0x6A267E96,
        0xBA7C9045, 0xF12C7F99, 0x24A19947, 0xB3916CF7,
        0x0801F2E2, 0x858EFC16, 0x636920D8, 0x71574E69,
        0xA458FEA3, 0xF4933D7E, 0x0D95748F, 0x728EB658,
        0x718BCD58, 0x82154AEE, 0x7B54A41D, 0xC25A59B5,
    ),
    (
        0x9C30D539, 0x2AF26013, 0xC5D1B023, 0x286085F0,
        0xCA417918, 0xB8DB38EF, 0x8E79DCB0, 0x603A180E,
        0x6C9E0E8B, 0xB01E8A3E, 0xD71577C1, 0xBD314B27,
        0x78AF2FDA, 0x55605C60, 0xE65525F3, 0xAA55AB94,
        0x57489862, 0x63E81440, 0x55CA396A, 0x2AAB10B6,
        0xB4CC5C34, 0x1141E8CE, 0xA15486AF, 0x7C72E993,
        0xB3EE1411, 0x636FBC2A, 0x2BA9C55D, 0x741831F6,
        0xCE5C3E16, 0x9B87931E, 0xAFD6BA33, 0x6C24CF5C,
    ),
    (
        0x7A325381, 0x28958677, 0x3B8F4898, 0x6B4BB9AF,
        0xC4BFE81B, 0x66282193, 0x61D809CC, 0xFB21A991,
        0x487CAC60, 0x5DEC8032, 0xEF845D5D, 0xE98575B1,
        0xDC262302, 0xEB651B88, 0x23893E81, 0xD396ACC5,
        0x0F6D6FF3, 0x83F44239, 0x2E0B4482, 0xA4842004,
        0x69C8F04A, 0x9E1F9B5E, 0x21C66842, 0xF6E96C9A,
        0x670C9C61, 0xABD388F0, 0x6A51A0D2, 0xD8542F68,
        0x960FA728, 0xAB5133A3, 0x6EEF0B6C, 0x137A3BE4,
    ),
)


def _haval_f1(x6: int, x5: int, x4: int, x3: int, x2: int, x1: int, x0: int) -> int:
    return ((x1 & (x0 ^ x4)) ^ (x2 & x5) ^ (x3 & x6) ^ x0) & MASK32


def _haval_f2(x6: int, x5: int, x4: int, x3: int, x2: int, x1: int, x0: int) -> int:
    return (
        (x2 & ((x1 & (~x3 & MASK32)) ^ (x4 & x5) ^ x6 ^ x0))
        ^ (x4 & (x1 ^ x5))
        ^ (x3 & x5)
        ^ x0
    ) & MASK32


def _haval_f3(x6: int, x5: int, x4: int, x3: int, x2: int, x1: int, x0: int) -> int:
    return ((x3 & ((x1 & x2) ^ x6 ^ x0)) ^ (x1 & x4) ^ (x2 & x5) ^ x0) & MASK32


def _haval_f4(x6: int, x5: int, x4: int, x3: int, x2: int, x1: int, x0: int) -> int:
    return (
        (x3 & ((x1 & x2) ^ (x4 | x6) ^ x5))
        ^ (x4 & (((~x2 & MASK32) & x5) ^ x1 ^ x6 ^ x0))
        ^ (x2 & x6)
        ^ x0
    ) & MASK32


def _haval_fp4(p: int, x6: int, x5: int, x4: int, x3: int, x2: int, x1: int, x0: int) -> int:
    if p == 0:
        return _haval_f1(x2, x6, x1, x4, x5, x3, x0)
    if p == 1:
        return _haval_f2(x3, x5, x2, x0, x1, x6, x4)
    if p == 2:
        return _haval_f3(x1, x4, x3, x6, x0, x2, x5)
    return _haval_f4(x6, x4, x0, x5, x2, x1, x3)


def _haval4_pad(msg: bytes, olen: int) -> list[bytes]:
    bit_len = len(msg) * 8
    blocks: list[bytes] = []
    pos = 0
    while pos + 128 <= len(msg):
        blocks.append(msg[pos : pos + 128])
        pos += 128
    buf = bytearray(128)
    rem = len(msg) - pos
    buf[:rem] = msg[pos:]
    buf[rem] = 0x01
    if rem + 1 > 118:
        blocks.append(bytes(buf))
        buf = bytearray(128)
    buf[118] = 0x01 | (4 << 3)
    buf[119] = olen << 3
    struct.pack_into("<Q", buf, 120, bit_len)
    blocks.append(bytes(buf))
    return blocks


def _haval4_compress(s: list[int], block: bytes, steps: int) -> list[int]:
    w = struct.unpack("<32I", block)
    u, st = list(s), list(s)
    for step in range(steps):
        p = step // 32
        j = step % 32
        k = step % 8
        idx = [(7 - k - d) % 8 for d in range(8)]
        x7, x6, x5, x4, x3, x2, x1, x0 = (st[i] for i in idx)
        t = _haval_fp4(p, x6, x5, x4, x3, x2, x1, x0)
        st[idx[0]] = (rotr32(t, 7) + rotr32(x7, 11) + w[_HAVAL_MP[p][j]] + _HAVAL_RK[p][j]) & MASK32
    return [(st[i] + u[i]) & MASK32 for i in range(8)]


def _mix128(a0: int, a1: int, a2: int, a3: int, n: int) -> int:
    tmp = (a0 & 0x000000FF) | (a1 & 0x0000FF00) | (a2 & 0x00FF0000) | (a3 & 0xFF000000)
    return rotl32(tmp, n) if n > 0 else tmp


def haval2564_padded(n: int, msg: bytes) -> bytes:
    s = list(_HAVAL_IV)
    steps = min(n, 128)
    for block in _haval4_pad(msg, 8):
        s = _haval4_compress(s, block, steps)
    return struct.pack("<8I", *s)


def haval1284_padded(n: int, msg: bytes) -> bytes:
    s = list(_HAVAL_IV)
    steps = min(n, 128)
    for block in _haval4_pad(msg, 4):
        s = _haval4_compress(s, block, steps)
    s0, s1, s2, s3, s4, s5, s6, s7 = s
    out = (
        (s0 + _mix128(s7, s4, s5, s6, 24)) & MASK32,
        (s1 + _mix128(s6, s7, s4, s5, 16)) & MASK32,
        (s2 + _mix128(s5, s6, s7, s4, 8)) & MASK32,
        (s3 + _mix128(s4, s5, s6, s7, 0)) & MASK32,
    )
    return struct.pack("<4I", *out)


# ---------------------------------------------------------------------------
# SHA1v (80 steps; rotated shifts 7 / 25, schedule rotl 3)
# ---------------------------------------------------------------------------

def sha1v_padded(n: int, msg: bytes) -> bytes:
    h = [0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0]
    padded = md_pad(msg, big_endian=True)
    steps = min(n, 80)
    for off in range(0, len(padded), 64):
        w = list(struct.unpack_from(">16I", padded, off))
        for i in range(16, 80):
            w.append(rotl32(w[i - 2] ^ w[i - 7] ^ w[i - 13] ^ w[i - 16], 3))
        a, b, c, d, e = h
        for i in range(steps):
            rnd = i // 20
            if rnd == 0:
                f, k = (b & c) | ((~b & MASK32) & d), 0x5A827999
            elif rnd == 1:
                f, k = (b & c) | (b & d) | (c & d), 0x6ED9EBA1
            elif rnd == 2:
                f, k = b ^ c ^ d, 0x8F1BBCDC
            else:
                f, k = b ^ c ^ d, 0xCA62C1D6
            t = (rotl32(a, 7) + f + e + k + w[i]) & MASK32
            a, b, c, d, e = t, a, rotl32(b, 25), c, d
        h = [(x + y) & MASK32 for x, y in zip(h, (a, b, c, d, e))]
    return struct.pack(">5I", *h)


# ---------------------------------------------------------------------------
# Self-tests & family checks
# ---------------------------------------------------------------------------

def self_test() -> None:
    for msg, want in RFC1321_VECTORS:
        assert md5_padded(msg, 64).hex() == want
        assert hashlib.md5(msg).hexdigest() == want
    zaikin_words = (
        0xCA1ED26C, 0x53005D49, 0xECA03C53, 0xA3D7BA2E,
        0xE6068FEA, 0x60367546, 0xDDA0DC31, 0x2F8A23EC,
        0x9201CDB9, 0x6E805F20, 0xDE276453, 0xD40C08E8,
        0x4691E663, 0x63F8A4CC, 0x8F2807FB, 0x0FA40D5D,
    )
    zblk = struct.pack("<16I", *zaikin_words)
    assert md5_compress(zblk, 29) == b"\xff" * 16
    assert md5_compress(zblk, 28) != b"\xff" * 16
    assert md5_compress(zblk, 30) != b"\xff" * 16
    assert md5_compress(flip_bit0(zblk), 29) != b"\xff" * 16

    for msg, want in RFC1320_VECTORS:
        assert md4_padded(msg, 48, rolling=False).hex() == want
        assert md4_padded(msg, 48, rolling=True).hex() == want

    for msg, want in RFC1319_VECTORS:
        assert md2_digest(msg, 18).hex() == want
    assert md2_compress(MD2_IV, b"\x00" * 16, 1) == md2_compress(MD2_IV, b"\xff" * 16, 1)

    assert ripemd256_padded(64, b"").hex() == "02ba4c4e5f8ecd1877fc52d64d30e37a2d9774fb1e5d026380ae0168e3c5522d"
    assert ripemd256_padded(64, b"abc").hex() == "afbd6e228b9d8cbbcef5ca2d03e6dba10ac0bc7dcbe4680e1e42d2e975459b65"
    assert ripemd160_padded(80, b"").hex() == "9c1185a5c5e9fc54612808977ee8f548b2258d31"
    assert ripemd160_padded(80, b"abc").hex() == "8eb208f7e05d987a9b044a8e98c6b087f15a0bfc"
    assert haval1284_padded(128, b"").hex() == "ee6bbf4d6a46a679b3a856c88538bb98"
    assert haval1284_padded(128, b"abc").hex() == "6f2132867c9648419adcd5013e532fa2"
    assert haval2564_padded(128, b"").hex() == "c92b2e23091e80e375dadce26982482d197b1a2521be82da819f8ca2c579b99b"
    assert haval2564_padded(128, b"abc").hex() == "8f409f1bb6b30c5016fdce55f652642261575bedca0b9533f32f5455459142b5"
    print("self-test ok: RFC 1321 (MD5 + Zaikin N29), RFC 1320 (MD4), RFC 1319 (MD2), RIPEMD-256/160, HAVAL-256/128")


def _check_neg_controls(eval_fn, data: bytes, steps: int, max_steps: int, target: str) -> tuple[bool, str]:
    out = eval_fn(data, steps).hex()
    hit = out == target
    bad_prev = steps > 1 and eval_fn(data, steps - 1).hex() == target
    bad_next = steps < max_steps and eval_fn(data, steps + 1).hex() == target
    bad_flip = eval_fn(flip_bit0(data), steps).hex() == target
    return (hit and not bad_prev and not bad_next and not bad_flip), out


def verify_family(root: Path, family: str) -> tuple[int, int]:
    fdir = root / "families" / family
    ok = 0
    total = 0

    if family == "md5":
        entries = json.loads((fdir / "preimages.json").read_text())
        for e in entries:
            total += 1
            passed, _ = _check_neg_controls(
                lambda b, s: md5_compress(b, s), bytes.fromhex(e["block_hex"]), e["steps"], 64, e["target_hex"]
            )
            ok += int(passed)
        padded = json.loads((fdir / "padded_preimages.json").read_text())
        for e in padded:
            total += 1
            passed, _ = _check_neg_controls(
                lambda m, s: md5_padded(m, s), bytes.fromhex(e["message_hex"]), e["steps"], 64, e["target_hex"]
            )
            ok += int(passed)
        for rep_file in sorted((fdir / "replication").glob("*.json")):
            for e in json.loads(rep_file.read_text()):
                total += 1
                passed, _ = _check_neg_controls(
                    lambda b, s: md5_compress(b, s), bytes.fromhex(e["block_hex"]), e["steps"], 64, e["target_hex"]
                )
                ok += int(passed)
        two_blk_path = fdir / "two_block_preimages.json"
        if two_blk_path.exists():
            for e in json.loads(two_blk_path.read_text()):
                total += 1
                m1 = bytes.fromhex(e["m1_hex"])
                m2 = bytes.fromhex(e["m2_hex"])
                if len(m1) != 64 or len(m2) != 64:
                    continue
                cv1_ok = md5_compress(m1, e["steps"], MD5_IV).hex() == e["cv1_hex"]
                passed, _ = _check_neg_controls(
                    md5_compress_chain, m1 + m2, e["steps"], 64, e["target_hex"]
                )
                m2_flip_ok = md5_compress_chain(m1 + flip_bit0(m2), e["steps"]).hex() != e["target_hex"]
                ok += int(cv1_ok and passed and m2_flip_ok)

    elif family == "md4":
        entries = json.loads((fdir / "preimages.json").read_text())
        for e in entries:
            total += 1
            passed, _ = _check_neg_controls(
                lambda b, s: md4_compress_physical(b, s, feed_forward=False),
                bytes.fromhex(e["block_hex"]), e["steps"], 48, e["target_hex"],
            )
            ok += int(passed)
        padded = json.loads((fdir / "padded_preimages.json").read_text())
        for e in padded:
            total += 1
            passed, _ = _check_neg_controls(
                lambda m, s: md4_padded(m, s, rolling=True),
                bytes.fromhex(e["message_hex"]), e["steps"], 48, e["target_hex"],
            )
            ok += int(passed)

    elif family == "md2":
        entries = json.loads((fdir / "preimages.json").read_text())
        for e in entries:
            total += 1
            iv = bytes.fromhex(e["iv_hex"])
            blk = bytes.fromhex(e["block_hex"])
            src = bytes.fromhex(e["source_block_hex"])
            assert md2_compress(iv, src, e["steps"]).hex() == e["target_hex"]
            passed, _ = _check_neg_controls(
                lambda b, s, _iv=iv: md2_compress(_iv, b, s), blk, e["steps"], 18, e["target_hex"]
            )
            ok += int(passed and blk != src)

    else:
        fn_map = {
            "haval-256-4": (lambda m, s: haval2564_padded(s, m), 128),
            "haval-128-4": (lambda m, s: haval1284_padded(s, m), 128),
            "ripemd-256": (lambda m, s: ripemd256_padded(s, m), 64),
            "ripemd-160": (lambda m, s: ripemd160_padded(s, m), 80),
            "sha1v": (lambda m, s: sha1v_padded(s, m), 80),
        }
        eval_fn, max_steps = fn_map[family]
        entries = json.loads((fdir / "preimages.json").read_text())
        for e in entries:
            total += 1
            passed, _ = _check_neg_controls(
                eval_fn, bytes.fromhex(e["message_hex"]), e["steps"], max_steps, e["target_hex"]
            )
            ok += int(passed)

    print(f"[{family:12s}] {ok:3d}/{total:3d} PASS (neg controls N+-1, 1-bit flip verified)")
    return ok, total


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--family", choices=("all",) + FAMILIES, default="all")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)

    self_test()
    if args.selftest:
        return 0

    root = Path(__file__).resolve().parent
    targets = FAMILIES if args.family == "all" else (args.family,)
    tot_ok = 0
    tot_all = 0
    for fam in targets:
        ok, cnt = verify_family(root, fam)
        tot_ok += ok
        tot_all += cnt
    print(f"TOTAL: {tot_ok}/{tot_all} PASS")
    return 0 if tot_ok == tot_all else 1


if __name__ == "__main__":
    raise SystemExit(main())
