"""Step-reduced RIPEMD-320, RIPEMD-256, RIPEMD-160, RIPEMD-128, and Original RIPEMD (1992) verifiers."""
from __future__ import annotations

import json
import struct
from pathlib import Path

from .common import MASK32, check_neg_controls, md_pad, rotl32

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

_RMD0_RL = (
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
    7, 4, 13, 1, 10, 6, 15, 3, 12, 0, 9, 5, 14, 2, 11, 8,
    3, 10, 2, 4, 9, 15, 8, 1, 14, 7, 0, 6, 11, 13, 5, 12,
)
_RMD0_SL = (
    11, 14, 15, 12, 5, 8, 7, 9, 11, 13, 14, 15, 6, 7, 9, 8,
    7, 6, 8, 13, 11, 9, 7, 15, 7, 12, 15, 9, 7, 11, 13, 12,
    11, 13, 14, 7, 14, 9, 13, 15, 6, 8, 13, 6, 12, 5, 7, 5,
)
_RMD0_KL = (0x00000000, 0x5A827999, 0x6ED9EBA1)
_RMD0_KR = (0x50A28BE6, 0x00000000, 0x5C4DD124)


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


def ripemd160_compress(n: int, block: bytes) -> bytes:
    """Single 64-byte block RIPEMD-160 compression truncated to `n` steps per branch (no padding)."""
    if len(block) != 64:
        raise ValueError(f"block must be 64 bytes, got {len(block)}")
    h = [0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0]
    m = struct.unpack("<16I", block)
    left, right = list(h), list(h)
    for step in range(min(n, 80)):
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
    out = [
        (h[1] + cl + dr) & MASK32,
        (h[2] + dl + er) & MASK32,
        (h[3] + el + ar) & MASK32,
        (h[4] + al + br) & MASK32,
        (h[0] + bl + cr) & MASK32,
    ]
    return struct.pack("<5I", *out)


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


def ripemd128_compress(n: int, block: bytes) -> bytes:
    """Single 64-byte block RIPEMD-128 compression truncated to `n` steps per branch (no padding)."""
    if len(block) != 64:
        raise ValueError(f"block must be 64 bytes, got {len(block)}")
    h = [0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476]
    m = struct.unpack("<16I", block)
    left, right = list(h), list(h)
    for step in range(min(n, 64)):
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
    out = [
        (h[1] + left[2] + right[3]) & MASK32,
        (h[2] + left[3] + right[0]) & MASK32,
        (h[3] + left[0] + right[1]) & MASK32,
        (h[0] + left[1] + right[2]) & MASK32,
    ]
    return struct.pack("<4I", *out)


def ripemd128_padded(n: int, msg: bytes) -> bytes:
    h = [0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476]
    padded = md_pad(msg, big_endian=False)
    steps = min(n, 64)
    for off in range(0, len(padded), 64):
        m = struct.unpack_from("<16I", padded, off)
        left, right = list(h), list(h)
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
        h = [
            (h[1] + left[2] + right[3]) & MASK32,
            (h[2] + left[3] + right[0]) & MASK32,
            (h[3] + left[0] + right[1]) & MASK32,
            (h[0] + left[1] + right[2]) & MASK32,
        ]
    return struct.pack("<4I", *h)


def _rmd320_compress_state(h: list[int], block: bytes, steps: int) -> list[int]:
    m = struct.unpack("<16I", block)
    al, bl, cl, dl, el, ar, br, cr, dr, er = h
    for step in range(steps):
        rnd = step // 16
        tl = (
            rotl32(
                (al + _rmd_f(rnd, bl, cl, dl) + m[_RMD160_RL[step]] + _RMD160_KL[rnd]) & MASK32,
                _RMD160_SL[step],
            )
            + el
        ) & MASK32
        al, el, dl, cl, bl = el, dl, rotl32(cl, 10), bl, tl
        tr = (
            rotl32(
                (ar + _rmd_f(4 - rnd, br, cr, dr) + m[_RMD160_RR[step]] + _RMD160_KR[rnd]) & MASK32,
                _RMD160_SR[step],
            )
            + er
        ) & MASK32
        ar, er, dr, cr, br = er, dr, rotl32(cr, 10), br, tr
        if step == 15:
            bl, br = br, bl
        elif step == 31:
            dl, dr = dr, dl
        elif step == 47:
            al, ar = ar, al
        elif step == 63:
            cl, cr = cr, cl
        elif step == 79:
            el, er = er, el
    return [(x + y) & MASK32 for x, y in zip(h, (al, bl, cl, dl, el, ar, br, cr, dr, er))]


_RMD320_IV = [
    0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0,
    0x76543210, 0xFEDCBA98, 0x89ABCDEF, 0x01234567, 0x3C2D1E0F,
]


def ripemd320_compress(n: int, block: bytes) -> bytes:
    """Single 64-byte block RIPEMD-320 compression truncated to `n` steps per branch (no padding)."""
    if len(block) != 64:
        raise ValueError(f"block must be 64 bytes, got {len(block)}")
    out = _rmd320_compress_state(list(_RMD320_IV), block, min(n, 80))
    return struct.pack("<10I", *out)


def ripemd320_padded(n: int, msg: bytes) -> bytes:
    h = list(_RMD320_IV)
    padded = md_pad(msg, big_endian=False)
    steps = min(n, 80)
    for off in range(0, len(padded), 64):
        h = _rmd320_compress_state(h, padded[off : off + 64], steps)
    return struct.pack("<10I", *h)


def _rmd0_f(rnd: int, x: int, y: int, z: int) -> int:
    if rnd == 0:
        return ((x & y) | ((~x & MASK32) & z)) & MASK32
    if rnd == 1:
        return ((x & y) | (x & z) | (y & z)) & MASK32
    return (x ^ y ^ z) & MASK32


def _rmd0_compress_state(h: list[int], block: bytes, steps: int) -> list[int]:
    m = struct.unpack("<16I", block)
    al, bl, cl, dl = h
    ar, br, cr, dr = h
    for t in range(min(steps, 48)):
        rnd = t // 16
        w = m[_RMD0_RL[t]]
        s = _RMD0_SL[t]
        tl = rotl32((al + _rmd0_f(rnd, bl, cl, dl) + w + _RMD0_KL[rnd]) & MASK32, s)
        al, dl, cl, bl = dl, cl, bl, tl
        tr = rotl32((ar + _rmd0_f(rnd, br, cr, dr) + w + _RMD0_KR[rnd]) & MASK32, s)
        ar, dr, cr, br = dr, cr, br, tr
    return [
        (h[1] + cl + dr) & MASK32,
        (h[2] + dl + ar) & MASK32,
        (h[3] + al + br) & MASK32,
        (h[0] + bl + cr) & MASK32,
    ]


def ripemd0_compress(n: int, block: bytes) -> bytes:
    """Single 64-byte block Original RIPEMD (RIPE 1992) compression truncated to `n` steps per branch."""
    if len(block) != 64:
        raise ValueError(f"block must be 64 bytes, got {len(block)}")
    h = [0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476]
    return struct.pack("<4I", *_rmd0_compress_state(h, block, min(n, 48)))


def ripemd0_padded(n: int, msg: bytes) -> bytes:
    """Original RIPEMD (RIPE 1992) truncated to `n` steps per branch (48 full)."""
    h = [0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476]
    padded = md_pad(msg, big_endian=False)
    steps = min(n, 48)
    for off in range(0, len(padded), 64):
        h = _rmd0_compress_state(h, padded[off : off + 64], steps)
    return struct.pack("<4I", *h)


def self_test() -> None:
    assert ripemd320_padded(80, b"").hex() == "22d65d5661536cdc75c1fdf5c6de7b41b9f27325ebc61e8557177d705a0ec880151c3a32a00899b8"
    assert ripemd320_padded(80, b"abc").hex() == "de4c01b3054f8930a79d09ae738e92301e5a17085beffdc1b8d116713e74f82fa942d64cdbc4682d"
    assert ripemd320_padded(80, b"message digest").hex() == "3a8e28502ed45d422f68844f9dd316e7b98533fa3f2a91d29f84d425c88d6b4eff727df66a7c0197"
    assert ripemd256_padded(64, b"").hex() == "02ba4c4e5f8ecd1877fc52d64d30e37a2d9774fb1e5d026380ae0168e3c5522d"
    assert ripemd256_padded(64, b"abc").hex() == "afbd6e228b9d8cbbcef5ca2d03e6dba10ac0bc7dcbe4680e1e42d2e975459b65"
    assert ripemd160_padded(80, b"").hex() == "9c1185a5c5e9fc54612808977ee8f548b2258d31"
    assert ripemd160_padded(80, b"abc").hex() == "8eb208f7e05d987a9b044a8e98c6b087f15a0bfc"
    assert ripemd128_padded(64, b"").hex() == "cdf26213a150dc3ecb610f18f6b38b46"
    assert ripemd128_padded(64, b"abc").hex() == "c14a12199c66e4ba84636b0f69144c77"
    assert ripemd128_padded(64, b"message digest").hex() == "9e327b3d6e523062afc1132d7df9d1b8"
    assert ripemd0_padded(48, b"").hex() == "9f73aa9b372a9dacfb86a6108852e2d9"
    assert ripemd0_padded(48, b"abc").hex() == "3f14bad4c2f9b0ea805e5485d3d6882d"


def verify_ripemd320(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        fn = (
            (lambda m, s: ripemd320_compress(s, m))
            if e.get("mode") == "ripemd320-compress"
            else (lambda m, s: ripemd320_padded(s, m))
        )
        passed, _ = check_neg_controls(
            fn, bytes.fromhex(e["message_hex"]), e["steps"], 80, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_ripemd256(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: ripemd256_padded(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 64, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_ripemd160(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        fn = (
            (lambda m, s: ripemd160_compress(s, m))
            if e.get("mode") == "ripemd160-compress"
            else (lambda m, s: ripemd160_padded(s, m))
        )
        passed, _ = check_neg_controls(
            fn, bytes.fromhex(e["message_hex"]), e["steps"], 80, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_ripemd128(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        fn = (
            (lambda m, s: ripemd128_compress(s, m))
            if e.get("mode") == "ripemd128-compress"
            else (lambda m, s: ripemd128_padded(s, m))
        )
        passed, _ = check_neg_controls(
            fn, bytes.fromhex(e["message_hex"]), e["steps"], 64, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_ripemd0(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        fn = (
            (lambda m, s: ripemd0_compress(s, m))
            if e.get("mode") == "ripemd0-compress"
            else (lambda m, s: ripemd0_padded(s, m))
        )
        passed, _ = check_neg_controls(
            fn, bytes.fromhex(e["message_hex"]), e["steps"], 48, e["target_hex"]
        )
        ok += int(passed)
    return ok, total
