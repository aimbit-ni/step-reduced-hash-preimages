#!/usr/bin/env python3
"""Independent, single-file, zero-dependency mini-verifier for headline hash families.

Designed to be audited top-to-bottom in a few minutes. Imports ONLY the Python 3
standard library (nothing from `verifiers/` or the C solvers). Derives round
constants from their textbook mathematical definitions and cross-checks every
full-round implementation against Python's OpenSSL-backed `hashlib` (plus
official RFC 1320 MD4, FIPS 180-4 SHA-512/256, and BLAKE3 test vectors), proving
that each step-reduced hash uses the exact standard step function truncated to N.

Usage:
  python3 mini_verify.py                      # self-test vs hashlib + audit headline JSONs
  python3 mini_verify.py selftest             # full-round cross-check vs hashlib only
  python3 mini_verify.py check --algo sha256 --steps 19 --message-hex <hex> --target-hex <hex>
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import struct
import sys
from pathlib import Path

M32, M64 = 0xFFFFFFFF, 0xFFFFFFFFFFFFFFFF
rol32 = lambda x, s: ((x << s) | (x >> (32 - s))) & M32 if s else x & M32
ror32 = lambda x, s: ((x >> s) | (x << (32 - s))) & M32 if s else x & M32
rol64 = lambda x, s: ((x << s) | (x >> (64 - s))) & M64 if s else x & M64
ror64 = lambda x, s: ((x >> s) | (x << (64 - s))) & M64 if s else x & M64


def _primes(n: int) -> list[int]:
    out, x = [], 2
    while len(out) < n:
        if all(x % p for p in out):
            out.append(x)
        x += 1
    return out


def _md_pad(msg: bytes, blk: int, len_bytes: int, big_endian: bool) -> bytes:
    out = bytearray(msg) + b"\x80"
    while len(out) % blk != blk - len_bytes:
        out.append(0)
    out.extend((len(msg) * 8).to_bytes(len_bytes, "big" if big_endian else "little"))
    return bytes(out)


# 1. MD4 (RFC 1320) ------------------------------------------------------------
MD4_IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476)
_MD4_IDX = list(range(16)) + [0, 4, 8, 12, 1, 5, 9, 13, 2, 6, 10, 14, 3, 7, 11, 15] + [
    0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15
]
_MD4_S = [3, 7, 11, 19] * 4 + [3, 5, 9, 13] * 4 + [3, 9, 11, 15] * 4


def md4_compress(block: bytes, steps: int, cv=MD4_IV, rolling: bool = True, ff: bool = True) -> bytes:
    w = struct.unpack("<16I", block)
    a, b, c, d = cv
    if rolling:
        for i in range(steps):
            if i < 16:
                f, k = (b & c) | ((~b & M32) & d), 0
            elif i < 32:
                f, k = (b & c) | (b & d) | (c & d), 0x5A827999
            else:
                f, k = b ^ c ^ d, 0x6ED9EBA1
            t = rol32((a + f + w[_MD4_IDX[i]] + k) & M32, _MD4_S[i])
            a, d, c, b = d, c, b, t
    else:
        r = [a, b, c, d]  # physical slots (A,B,C,D); step writes A, D, C, B
        order = (0, 3, 2, 1)
        for i in range(steps):
            dst = order[i & 3]
            x, y, z = r[order[(i - 1) & 3]], r[order[(i - 2) & 3]], r[order[(i - 3) & 3]]
            if i < 16:
                f, k = (x & y) | ((~x & M32) & z), 0
            elif i < 32:
                f, k = (x & y) | (x & z) | (y & z), 0x5A827999
            else:
                f, k = x ^ y ^ z, 0x6ED9EBA1
            r[dst] = rol32((r[dst] + f + w[_MD4_IDX[i]] + k) & M32, _MD4_S[i])
        a, b, c, d = r
    out = ((a + cv[0]) & M32, (b + cv[1]) & M32, (c + cv[2]) & M32, (d + cv[3]) & M32) if ff else (a, b, c, d)
    return struct.pack("<4I", *out)


def md4_hash(msg: bytes, steps: int) -> bytes:
    cv = MD4_IV
    p = _md_pad(msg, 64, 8, False)
    for off in range(0, len(p), 64):
        cv = struct.unpack("<4I", md4_compress(p[off : off + 64], steps, cv, True, True))
    return struct.pack("<4I", *cv)


# 2. MD5 (RFC 1321) ------------------------------------------------------------
_MD5_K = [int(abs(math.sin(i + 1)) * (1 << 32)) & M32 for i in range(64)]
_MD5_S = [7, 12, 17, 22] * 4 + [5, 9, 14, 20] * 4 + [4, 11, 16, 23] * 4 + [6, 10, 15, 21] * 4


def md5_compress(block: bytes, steps: int, cv=MD4_IV) -> bytes:
    w = struct.unpack("<16I", block)
    a, b, c, d = cv
    for i in range(steps):
        if i < 16:
            f, g = (b & c) | ((~b & M32) & d), i
        elif i < 32:
            f, g = (d & b) | ((~d & M32) & c), (5 * i + 1) & 15
        elif i < 48:
            f, g = b ^ c ^ d, (3 * i + 5) & 15
        else:
            f, g = c ^ (b | (~d & M32)), (7 * i) & 15
        nb = (b + rol32((a + f + _MD5_K[i] + w[g]) & M32, _MD5_S[i])) & M32
        a, d, c, b = d, c, b, nb
    return struct.pack("<4I", (a + cv[0]) & M32, (b + cv[1]) & M32, (c + cv[2]) & M32, (d + cv[3]) & M32)


def md5_chain(data: bytes, steps: int) -> bytes:
    cv = MD4_IV
    for off in range(0, len(data), 64):
        cv = struct.unpack("<4I", md5_compress(data[off : off + 64], steps, cv))
    return struct.pack("<4I", *cv)


def md5_hash(msg: bytes, steps: int) -> bytes:
    return md5_chain(_md_pad(msg, 64, 8, False), steps)


# 3. SHA-1 (FIPS 180-4) --------------------------------------------------------
_SHA1_IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0)


def _sha1_block(h: list[int], block: bytes, steps: int) -> list[int]:
    w = list(struct.unpack(">16I", block))
    for i in range(16, steps):
        w.append(rol32(w[i - 3] ^ w[i - 8] ^ w[i - 14] ^ w[i - 16], 1))
    a, b, c, d, e = h
    for i in range(steps):
        if i < 20:
            f, k = (b & c) | ((~b & M32) & d), 0x5A827999
        elif i < 40:
            f, k = b ^ c ^ d, 0x6ED9EBA1
        elif i < 60:
            f, k = (b & c) | (b & d) | (c & d), 0x8F1BBCDC
        else:
            f, k = b ^ c ^ d, 0xCA62C1D6
        a, b, c, d, e = (rol32(a, 5) + f + e + k + w[i]) & M32, a, rol32(b, 30), c, d
    return [(x + y) & M32 for x, y in zip(h, (a, b, c, d, e))]


def sha1_compress(block: bytes, steps: int) -> bytes:
    assert len(block) == 64, f"sha1_compress requires 64 bytes, got {len(block)}"
    return struct.pack(">5I", *_sha1_block(list(_SHA1_IV), block, steps))


def sha1_hash(msg: bytes, steps: int) -> bytes:
    h = list(_SHA1_IV)
    p = _md_pad(msg, 64, 8, True)
    for off in range(0, len(p), 64):
        h = _sha1_block(h, p[off : off + 64], steps)
    return struct.pack(">5I", *h)


# 4. SHA-256 / SHA-224 (FIPS 180-4) --------------------------------------------
def _frac_root_u32(p: int, root: int) -> int:
    # Exact integer floor(frac(p^(1/root)) * 2^32) via integer binary search
    shift = 32 * root
    lo, hi = 0, 1 << 36
    target = p << shift
    while lo + 1 < hi:
        mid = (lo + hi) >> 1
        if mid**root <= target:
            lo = mid
        else:
            hi = mid
    return lo & M32


_SHA256_K = [_frac_root_u32(p, 3) for p in _primes(64)]
_SHA256_IV = [_frac_root_u32(p, 2) for p in _primes(8)]
_SHA224_IV = [0xC1059ED8, 0x367CD507, 0x3070DD17, 0xF70E5939, 0xFFC00B31, 0x68581511, 0x64F98FA7, 0xBEFA4FA4]


def _sha256_core(msg: bytes, steps: int, iv: list[int], out_words: int) -> bytes:
    h = list(iv)
    p = _md_pad(msg, 64, 8, True)
    for off in range(0, len(p), 64):
        w = list(struct.unpack(">16I", p[off : off + 64]))
        for i in range(16, steps):
            s0 = ror32(w[i - 15], 7) ^ ror32(w[i - 15], 18) ^ (w[i - 15] >> 3)
            s1 = ror32(w[i - 2], 17) ^ ror32(w[i - 2], 19) ^ (w[i - 2] >> 10)
            w.append((w[i - 16] + s0 + w[i - 7] + s1) & M32)
        a, b, c, d, e, f, g, hh = h
        for i in range(steps):
            S1 = ror32(e, 6) ^ ror32(e, 11) ^ ror32(e, 25)
            ch = (e & f) ^ ((~e & M32) & g)
            t1 = (hh + S1 + ch + _SHA256_K[i] + w[i]) & M32
            S0 = ror32(a, 2) ^ ror32(a, 13) ^ ror32(a, 22)
            maj = (a & b) ^ (a & c) ^ (b & c)
            t2 = (S0 + maj) & M32
            a, b, c, d, e, f, g, hh = (t1 + t2) & M32, a, b, c, (d + t1) & M32, e, f, g
        h = [(x + y) & M32 for x, y in zip(h, (a, b, c, d, e, f, g, hh))]
    return struct.pack(f">{out_words}I", *h[:out_words])


sha256_hash = lambda m, n: _sha256_core(m, n, _SHA256_IV, 8)
sha224_hash = lambda m, n: _sha256_core(m, n, _SHA224_IV, 7)


# 5. SHA-512 / SHA-384 / SHA-512/256 (FIPS 180-4) ------------------------------
def _frac_root_u64(p: int, root: int) -> int:
    shift = 64 * root
    lo, hi = 0, 1 << 72
    target = p << shift
    while lo + 1 < hi:
        mid = (lo + hi) >> 1
        if mid**root <= target:
            lo = mid
        else:
            hi = mid
    return lo & M64


_P80 = _primes(80)
_SHA512_K = [_frac_root_u64(p, 3) for p in _P80]
_SHA512_IV = [_frac_root_u64(p, 2) for p in _P80[:8]]
_SHA384_IV = [_frac_root_u64(p, 2) for p in _P80[8:16]]
_SHA512_256_IV = [
    0x22312194FC2BF72C, 0x9F555FA3C84C64C2, 0x2393B86B6F53B151, 0x963877195940EABD,
    0x96283EE2A88EFFE3, 0xBE5E1E2553863992, 0x2B0199FC2C85B8AA, 0x0EB72DDC81C52CA2,
]


def _sha512_core(msg: bytes, steps: int, iv: list[int], out_bytes: int) -> bytes:
    h = list(iv)
    p = _md_pad(msg, 128, 16, True)
    for off in range(0, len(p), 128):
        w = list(struct.unpack(">16Q", p[off : off + 128]))
        for i in range(16, steps):
            s0 = ror64(w[i - 15], 1) ^ ror64(w[i - 15], 8) ^ (w[i - 15] >> 7)
            s1 = ror64(w[i - 2], 19) ^ ror64(w[i - 2], 61) ^ (w[i - 2] >> 6)
            w.append((w[i - 16] + s0 + w[i - 7] + s1) & M64)
        a, b, c, d, e, f, g, hh = h
        for i in range(steps):
            S1 = ror64(e, 14) ^ ror64(e, 18) ^ ror64(e, 41)
            ch = (e & f) ^ ((~e & M64) & g)
            t1 = (hh + S1 + ch + _SHA512_K[i] + w[i]) & M64
            S0 = ror64(a, 28) ^ ror64(a, 34) ^ ror64(a, 39)
            maj = (a & b) ^ (a & c) ^ (b & c)
            t2 = (S0 + maj) & M64
            a, b, c, d, e, f, g, hh = (t1 + t2) & M64, a, b, c, (d + t1) & M64, e, f, g
        h = [(x + y) & M64 for x, y in zip(h, (a, b, c, d, e, f, g, hh))]
    return struct.pack(">8Q", *h)[:out_bytes]


sha512_hash = lambda m, n: _sha512_core(m, n, _SHA512_IV, 64)
sha384_hash = lambda m, n: _sha512_core(m, n, _SHA384_IV, 48)
sha512_256_hash = lambda m, n: _sha512_core(m, n, _SHA512_256_IV, 32)


# 6. FIPS 202 Keccak (SHA3-224/256/384, SHAKE128/256) --------------------------
def _keccak_rc() -> list[int]:
    r, rc = 1, []
    for _ in range(24):
        v = 0
        for j in range(7):
            if r & 1:
                v ^= 1 << ((1 << j) - 1)
            r = ((r << 1) ^ (0x71 if (r & 0x80) else 0)) & 0xFF
        rc.append(v)
    return rc


_KECCAK_RC = _keccak_rc()


def _keccak_f(lanes: list[int], rounds: int) -> None:
    for ir in range(rounds):
        c = [lanes[x] ^ lanes[x + 5] ^ lanes[x + 10] ^ lanes[x + 15] ^ lanes[x + 20] for x in range(5)]
        d = [c[(x - 1) % 5] ^ rol64(c[(x + 1) % 5], 1) for x in range(5)]
        for i in range(25):
            lanes[i] ^= d[i % 5]
        x, y, cur = 1, 0, lanes[1]
        for t in range(24):
            x, y = y, (2 * x + 3 * y) % 5
            lanes[x + 5 * y], cur = rol64(cur, ((t + 1) * (t + 2) // 2) % 64), lanes[x + 5 * y]
        for y in range(5):
            row = [lanes[x + 5 * y] for x in range(5)]
            for x in range(5):
                lanes[x + 5 * y] = row[x] ^ ((~row[(x + 1) % 5] & M64) & row[(x + 2) % 5])
        lanes[0] ^= _KECCAK_RC[ir]


def keccak_sponge(msg: bytes, rate: int, suffix: int, out_len: int, rounds: int) -> bytes:
    buf = bytearray(msg)
    buf.append(suffix)
    while len(buf) % rate != 0:
        buf.append(0)
    buf[-1] ^= 0x80
    lanes = [0] * 25
    for off in range(0, len(buf), rate):
        for i in range(rate // 8):
            lanes[i] ^= int.from_bytes(buf[off + 8 * i : off + 8 * i + 8], "little")
        _keccak_f(lanes, rounds)
    out = bytearray()
    while len(out) < out_len:
        for i in range(rate // 8):
            out.extend(lanes[i].to_bytes(8, "little"))
        if len(out) < out_len:
            _keccak_f(lanes, rounds)
    return bytes(out[:out_len])


# 7. BLAKE3 (single-block 64 B, step-reduced G-steps) --------------------------
_B3_PERM = (2, 6, 3, 10, 7, 0, 4, 13, 1, 11, 12, 5, 9, 14, 15, 8)
_B3_G_POS = ((0, 4, 8, 12), (1, 5, 9, 13), (2, 6, 10, 14), (3, 7, 11, 15),
             (0, 5, 10, 15), (1, 6, 11, 12), (2, 7, 8, 13), (3, 4, 9, 14))


def blake3_hash(msg: bytes, g_steps: int) -> bytes:
    assert len(msg) <= 64, "mini_verify BLAKE3 handles 1-block messages (<= 64 B)"
    m = list(struct.unpack("<16I", msg.ljust(64, b"\x00")))
    v = list(_SHA256_IV) + list(_SHA256_IV[:4]) + [0, 0, len(msg), 0x0B]  # CHUNK_START|END|ROOT
    done = 0
    for r in range(7):
        for g in range(8):
            if done >= g_steps:
                break
            a, b, c, d = _B3_G_POS[g]
            mx, my = m[2 * g], m[2 * g + 1]
            v[a] = (v[a] + v[b] + mx) & M32; v[d] = ror32(v[d] ^ v[a], 16)
            v[c] = (v[c] + v[d]) & M32;      v[b] = ror32(v[b] ^ v[c], 12)
            v[a] = (v[a] + v[b] + my) & M32; v[d] = ror32(v[d] ^ v[a], 8)
            v[c] = (v[c] + v[d]) & M32;      v[b] = ror32(v[b] ^ v[c], 7)
            done += 1
        if done >= g_steps:
            break
        if r < 6:
            m = [m[i] for i in _B3_PERM]
    return struct.pack("<8I", *(v[i] ^ v[i + 8] for i in range(8)))


ALGOS = {
    "md4-compress-phys": (lambda m, n: md4_compress(m, n, rolling=False, ff=False), 48),
    "md4-compress-roll": (lambda m, n: md4_compress(m, n, rolling=True, ff=True), 48),
    "md4-padded": (md4_hash, 48),
    "md5-compress": (md5_chain, 64),
    "md5-padded": (md5_hash, 64),
    "sha1": (sha1_hash, 80),
    "sha1-compress": (sha1_compress, 80),
    "sha256": (sha256_hash, 64),
    "sha224": (sha224_hash, 64),
    "sha512": (sha512_hash, 80),
    "sha384": (sha384_hash, 80),
    "sha512-256": (sha512_256_hash, 80),
    "sha3-256": (lambda m, n: keccak_sponge(m, 136, 0x06, 32, n), 24),
    "sha3-224": (lambda m, n: keccak_sponge(m, 144, 0x06, 28, n), 24),
    "sha3-384": (lambda m, n: keccak_sponge(m, 104, 0x06, 48, n), 24),
    "shake128": (lambda m, n: keccak_sponge(m, 168, 0x1F, 16, n), 24),
    "shake256": (lambda m, n: keccak_sponge(m, 136, 0x1F, 16, n), 24),
    "blake3": (blake3_hash, 56),
}


def verify_one(algo: str, data: bytes, steps: int, target_hex: str) -> bool:
    fn, max_steps = ALGOS[algo]
    t = target_hex.lower()
    hit = fn(data, steps).hex() == t
    bad_prev = steps > 1 and fn(data, steps - 1).hex() == t
    bad_next = steps < max_steps and fn(data, steps + 1).hex() == t
    flipped = (bytes([data[0] ^ 1]) + data[1:]) if data else b"\x00"
    bad_flip = fn(flipped, steps).hex() == t
    return hit and not bad_prev and not bad_next and not bad_flip


def selftest() -> None:
    samples = (b"", b"abc", b"The quick brown fox jumps over the lazy dog", bytes(range(64)))
    for s in samples:
        assert md5_hash(s, 64) == hashlib.md5(s).digest()
        assert sha1_hash(s, 80) == hashlib.sha1(s).digest()
        assert sha256_hash(s, 64) == hashlib.sha256(s).digest()
        assert sha224_hash(s, 64) == hashlib.sha224(s).digest()
        assert sha512_hash(s, 80) == hashlib.sha512(s).digest()
        assert sha384_hash(s, 80) == hashlib.sha384(s).digest()
        assert keccak_sponge(s, 136, 0x06, 32, 24) == hashlib.sha3_256(s).digest()
        assert keccak_sponge(s, 144, 0x06, 28, 24) == hashlib.sha3_224(s).digest()
        assert keccak_sponge(s, 104, 0x06, 48, 24) == hashlib.sha3_384(s).digest()
        assert keccak_sponge(s, 168, 0x1F, 16, 24) == hashlib.shake_128(s).digest(16)
        assert keccak_sponge(s, 136, 0x1F, 16, 24) == hashlib.shake_256(s).digest(16)
    # RFC 1320 MD4 Appendix A.5 vectors
    assert md4_hash(b"", 48).hex() == "31d6cfe0d16ae931b73c59d7e0c089c0"
    assert md4_hash(b"abc", 48).hex() == "a448017aaf21d8525fc10ae87aa6729d"
    # FIPS 180-4 SHA-512/256 official vector ("abc")
    assert sha512_256_hash(b"abc", 80).hex() == "53048e2681941ef99b2e29b76b4c7dabe4c2d0c634fc6d46e0e2f13107e7af23"
    # Official BLAKE3 test vectors ("", 64-byte ramp 00..3f)
    assert blake3_hash(b"", 56).hex() == "af1349b9f5f9a1a6a0404dea36dcc9499bcb25c9adc112b7cc9a93cae41f3262"
    assert blake3_hash(bytes(range(64)), 56).hex() == "4eed7141ea4a5cd4b788606bd23f46e212af9cacebacdc7d1f4c6dc7f2511b98"
    print("mini_verify selftest PASS: full-round MD5/SHA-1/SHA-2/SHA-3/SHAKE match OpenSSL hashlib + RFC 1320 MD4 + BLAKE3 vectors")


def audit_repo(root: Path) -> tuple[int, int]:
    fam_dir = root / "families"
    ok = tot = 0
    jobs = [
        ("md4", "preimages.json", None),
        ("md4", "padded_preimages.json", "md4-padded"),
        ("md5", "preimages.json", "md5-compress"),
        ("md5", "two_block_preimages.json", "md5-compress"),
        ("md5", "padded_preimages.json", "md5-padded"),
        ("sha1", "preimages.json", None),
        ("sha256", "preimages.json", "sha256"),
        ("sha224", "preimages.json", "sha224"),
        ("sha512", "preimages.json", "sha512"),
        ("sha384", "preimages.json", "sha384"),
        ("sha512-256", "preimages.json", "sha512-256"),
        ("sha3-256", "preimages.json", "sha3-256"),
        ("sha3-224", "preimages.json", "sha3-224"),
        ("sha3-384", "preimages.json", "sha3-384"),
        ("shake128", "preimages.json", "shake128"),
        ("shake256", "preimages.json", "shake256"),
        ("blake3", "preimages.json", "blake3"),
    ]
    for fam, fname, algo_fixed in jobs:
        path = fam_dir / fam / fname
        if not path.is_file():
            continue
        rows = json.loads(path.read_text())
        f_ok = 0
        for row in rows:
            algo = algo_fixed
            if algo is None:
                if fam == "sha1":
                    algo = "sha1-compress" if row.get("mode") == "sha1-compress" else "sha1"
                else:
                    algo = "md4-compress-roll" if row.get("convention") == "rolling_with_feedforward" else "md4-compress-phys"
            if "m1_hex" in row and "m2_hex" in row:
                data = bytes.fromhex(row["m1_hex"] + row["m2_hex"])
            else:
                data = bytes.fromhex(row.get("message_hex") or row["block_hex"])
            if verify_one(algo, data, int(row["steps"]), row["target_hex"]):
                f_ok += 1
            else:
                print(f"FAIL: {fam}/{fname} steps={row['steps']} target={row['target_hex']}", file=sys.stderr)
        ok += f_ok
        tot += len(rows)
        print(f"  [{fam:10s} {fname:24s}] {f_ok:3d}/{len(rows):3d} PASS (N+-1, 1-bit flip OK)")
    print(f"MINI-VERIFY AUDIT TOTAL: {ok}/{tot} PASS")
    return ok, tot


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Independent single-file mini-verifier (stdlib only).")
    sub = ap.add_subparsers(dest="cmd")
    sub.add_parser("selftest", help="verify full-round implementations against OpenSSL hashlib & RFC vectors")
    sub.add_parser("audit", help="self-test + verify all headline family JSON datasets")
    ck = sub.add_parser("check", help="verify a single arbitrary preimage + negative controls")
    ck.add_argument("--algo", required=True, choices=sorted(ALGOS))
    ck.add_argument("--steps", required=True, type=int)
    ck.add_argument("--message-hex", required=True)
    ck.add_argument("--target-hex", required=True)
    args = ap.parse_args(argv)

    selftest()
    if args.cmd == "selftest":
        return 0
    if args.cmd == "check":
        data = bytes.fromhex(args.message_hex.strip())
        ok = verify_one(args.algo, data, args.steps, args.target_hex.strip())
        print(f"CHECK {args.algo} N={args.steps}: {'PASS (N+-1, 1-bit flip OK)' if ok else 'FAIL'}")
        return 0 if ok else 1

    ok, tot = audit_repo(Path(__file__).resolve().parent)
    return 0 if ok == tot else 1


if __name__ == "__main__":
    raise SystemExit(main())
