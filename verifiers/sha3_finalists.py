"""Round-reduced SHA-3 Finalists Groestl-256/512, Skein-256/512 v1.3, and JH-256 verifiers."""
from __future__ import annotations

import json
import struct
from pathlib import Path

from .common import check_neg_controls

# ============================================================================
# 1. Groestl-256 & Groestl-512 (2011 tweaked SHA-3 Finalist specification)
# ============================================================================

AES_SBOX = [
    0x63,0x7c,0x77,0x7b,0xf2,0x6b,0x6f,0xc5,0x30,0x01,0x67,0x2b,0xfe,0xd7,0xab,0x76,
    0xca,0x82,0xc9,0x7d,0xfa,0x59,0x47,0xf0,0xad,0xd4,0xa2,0xaf,0x9c,0xa4,0x72,0xc0,
    0xb7,0xfd,0x93,0x26,0x36,0x3f,0xf7,0xcc,0x34,0xa5,0xe5,0xf1,0x71,0xd8,0x31,0x15,
    0x04,0xc7,0x23,0xc3,0x18,0x96,0x05,0x9a,0x07,0x12,0x80,0xe2,0xeb,0x27,0xb2,0x75,
    0x09,0x83,0x2c,0x1a,0x1b,0x6e,0x5a,0xa0,0x52,0x3b,0xd6,0xb3,0x29,0xe3,0x2f,0x84,
    0x53,0xd1,0x00,0xed,0x20,0xfc,0xb1,0x5b,0x6a,0xcb,0xbe,0x39,0x4a,0x4c,0x58,0xcf,
    0xd0,0xef,0xaa,0xfb,0x43,0x4d,0x33,0x85,0x45,0xf9,0x02,0x7f,0x50,0x3c,0x9f,0xa8,
    0x51,0xa3,0x40,0x8f,0x92,0x9d,0x38,0xf5,0xbc,0xb6,0xda,0x21,0x10,0xff,0xf3,0xd2,
    0xcd,0x0c,0x13,0xec,0x5f,0x97,0x44,0x17,0xc4,0xa7,0x7e,0x3d,0x64,0x5d,0x19,0x73,
    0x60,0x81,0x4f,0xdc,0x22,0x2a,0x90,0x88,0x46,0xee,0xb8,0x14,0xde,0x5e,0x0b,0xdb,
    0xe0,0x32,0x3a,0x0a,0x49,0x06,0x24,0x5c,0xc2,0xd3,0xac,0x62,0x91,0x95,0xe4,0x79,
    0xe7,0xc8,0x37,0x6d,0x8d,0xd5,0x4e,0xa9,0x6c,0x56,0xf4,0xea,0x65,0x7a,0xae,0x08,
    0xba,0x78,0x25,0x2e,0x1c,0xa6,0xb4,0xc6,0xe8,0xdd,0x74,0x1f,0x4b,0xbd,0x8b,0x8a,
    0x70,0x3e,0xb5,0x66,0x48,0x03,0xf6,0x0e,0x61,0x35,0x57,0xb9,0x86,0xc1,0x1d,0x9e,
    0xe1,0xf8,0x98,0x11,0x69,0xd9,0x8e,0x94,0x9b,0x1e,0x87,0xe9,0xce,0x55,0x28,0xdf,
    0x8c,0xa1,0x89,0x0d,0xbf,0xe6,0x42,0x68,0x41,0x99,0x2d,0x0f,0xb0,0x54,0xbb,0x16,
]

def _gf_mul(a: int, b: int) -> int:
    r = 0
    for _ in range(8):
        if b & 1:
            r ^= a
        hi = a & 0x80
        a = (a << 1) & 0xff
        if hi:
            a ^= 0x1b
        b >>= 1
    return r

_GF = [[_gf_mul(i, j) for j in range(256)] for i in range(8)]
_MIX_ROW = [2, 2, 3, 4, 5, 3, 5, 7]
_B_MAT = [[_MIX_ROW[(j - i) % 8] for j in range(8)] for i in range(8)]

def _groestl_perm(state: bytes, cols: int, is_q: bool, nr: int) -> bytes:
    A = [[state[r + 8 * c] for c in range(cols)] for r in range(8)]
    if cols == 8:
        shifts = (1, 3, 5, 7, 0, 2, 4, 6) if is_q else (0, 1, 2, 3, 4, 5, 6, 7)
    else:
        shifts = (1, 3, 5, 11, 0, 2, 4, 6) if is_q else (0, 1, 2, 3, 4, 5, 6, 11)
    for rnd in range(nr):
        if is_q:
            for c in range(cols):
                for r in range(7):
                    A[r][c] ^= 0xff
                A[7][c] ^= (0xff ^ ((c << 4) & 0xff)) ^ rnd
        else:
            for c in range(cols):
                A[0][c] ^= ((c << 4) & 0xff) ^ rnd
        for r in range(8):
            row = A[r]
            for c in range(cols):
                row[c] = AES_SBOX[row[c]]
        for r in range(8):
            s = shifts[r]
            A[r] = [A[r][(c + s) % cols] for c in range(cols)]
        for c in range(cols):
            col = [A[r][c] for r in range(8)]
            for r in range(8):
                acc = 0
                br = _B_MAT[r]
                for k in range(8):
                    acc ^= _GF[br[k]][col[k]]
                A[r][c] = acc
    out = bytearray(8 * cols)
    for c in range(cols):
        for r in range(8):
            out[r + 8 * c] = A[r][c]
    return bytes(out)

def groestl_hash(msg: bytes, out_bits: int, nr: int) -> bytes:
    cols = 8 if out_bits == 256 else 16
    bsize = 8 * cols
    # Padding: msg || 0x80 || 0^z || BE64(w)
    rem = (len(msg) + 1 + 8) % bsize
    z = (bsize - rem) % bsize
    total_len = len(msg) + 1 + z + 8
    w = total_len // bsize
    padded = msg + b"\x80" + (b"\x00" * z) + struct.pack(">Q", w)
    H = bytearray(bsize)
    H[-2] = (out_bits >> 8) & 0xff
    H[-1] = out_bits & 0xff
    H = bytes(H)
    for off in range(0, len(padded), bsize):
        M = padded[off : off + bsize]
        HM = bytes(a ^ b for a, b in zip(H, M))
        P = _groestl_perm(HM, cols, False, nr)
        Q = _groestl_perm(M, cols, True, nr)
        H = bytes(p ^ q ^ h for p, q, h in zip(P, Q, H))
    PH = _groestl_perm(H, cols, False, nr)
    omega = bytes(p ^ h for p, h in zip(PH, H))
    return omega[bsize - (out_bits // 8) :]


# ============================================================================
# 2. Skein-256-256 & Skein-512-512 (Skein v1.3 specification)
# ============================================================================

MASK64 = (1 << 64) - 1
C240 = 0x1BD11BDAA9FC1A22
R256 = [(14, 16), (52, 57), (23, 40), (5, 37), (25, 33), (46, 12), (58, 22), (32, 32)]
R512 = [
    (46, 36, 19, 37), (33, 27, 14, 42), (17, 49, 36, 39), (44, 9, 54, 56),
    (39, 30, 34, 24), (13, 50, 10, 17), (25, 29, 39, 43), (8, 35, 56, 22),
]
PI256 = (0, 3, 2, 1)
PI512 = (2, 1, 4, 7, 6, 5, 0, 3)

IV_SKEIN256 = (
    0xfc9da860d048b449, 0x2fca66479fa7d833,
    0xb33bc3896656840f, 0x6a54e920fde8da69,
)
IV_SKEIN512 = (
    0x4903adff749c51ce, 0x0d95de399746df03,
    0x8fd1934127c79bce, 0x9a255629ff352cb1,
    0x5db62599df6ca7b0, 0xeabe394ca9d5c3f4,
    0x991112c71a75b523, 0xae18a40b660fcc33,
)

def _rol64(x: int, r: int) -> int:
    return ((x << r) | (x >> (64 - r))) & MASK64

def _threefish(key: tuple, t0: int, t1: int, pt: tuple, nr: int, nw: int) -> tuple:
    kw = list(key)
    acc = C240
    for k in kw:
        acc ^= k
    kw.append(acc)
    tw = (t0, t1, t0 ^ t1)
    v = list(pt)
    rot_tbl = R256 if nw == 4 else R512
    pi = PI256 if nw == 4 else PI512
    nmod = nw + 1
    for d in range(nr):
        if (d & 3) == 0:
            s = d >> 2
            for i in range(nw - 3):
                v[i] = (v[i] + kw[(s + i) % nmod]) & MASK64
            v[nw - 3] = (v[nw - 3] + kw[(s + nw - 3) % nmod] + tw[s % 3]) & MASK64
            v[nw - 2] = (v[nw - 2] + kw[(s + nw - 2) % nmod] + tw[(s + 1) % 3]) & MASK64
            v[nw - 1] = (v[nw - 1] + kw[(s + nw - 1) % nmod] + s) & MASK64
        r = rot_tbl[d & 7]
        for j in range(nw // 2):
            x0, x1 = v[2 * j], v[2 * j + 1]
            y0 = (x0 + x1) & MASK64
            y1 = _rol64(x1, r[j]) ^ y0
            v[2 * j], v[2 * j + 1] = y0, y1
        v = [v[pi[i]] for i in range(nw)]
    if (nr & 3) == 0:
        s = nr >> 2
        for i in range(nw - 3):
            v[i] = (v[i] + kw[(s + i) % nmod]) & MASK64
        v[nw - 3] = (v[nw - 3] + kw[(s + nw - 3) % nmod] + tw[s % 3]) & MASK64
        v[nw - 2] = (v[nw - 2] + kw[(s + nw - 2) % nmod] + tw[(s + 1) % 3]) & MASK64
        v[nw - 1] = (v[nw - 1] + kw[(s + nw - 1) % nmod] + s) & MASK64
    return tuple(v)

def _skein_ubi(H: tuple, msg: bytes, btype: int, nr: int, nw: int) -> tuple:
    nb = 8 * nw
    nblocks = 1 if len(msg) == 0 else (len(msg) + nb - 1) // nb
    fmt = f"<{nw}Q"
    for b in range(nblocks):
        off = b * nb
        chunk = msg[off : off + nb]
        t0 = off + len(chunk)
        blk = chunk + b"\x00" * (nb - len(chunk))
        m = struct.unpack(fmt, blk)
        t1 = btype << 56
        if b == 0:
            t1 |= 1 << 62
        if b + 1 == nblocks:
            t1 |= 1 << 63
        ct = _threefish(H, t0, t1, m, nr, nw)
        H = tuple(c ^ x for c, x in zip(ct, m))
    return H

def skein_hash(msg: bytes, out_bits: int, nr: int) -> bytes:
    nw = 4 if out_bits == 256 else 8
    iv = IV_SKEIN256 if nw == 4 else IV_SKEIN512
    H = _skein_ubi(iv, msg, 48, nr, nw)
    t_out = (1 << 62) | (1 << 63) | (63 << 56)
    ct = _threefish(H, 8, t_out, (0,) * nw, nr, nw)
    return struct.pack(f"<{nw}Q", *ct)


# ============================================================================
# 3. JH-256 (SHA-3 Finalist 2011 specification)
# ============================================================================

JH_S0 = (9, 0, 4, 11, 13, 12, 3, 15, 1, 10, 2, 6, 7, 5, 8, 14)
JH_S1 = (3, 12, 6, 13, 5, 7, 1, 9, 15, 2, 0, 4, 11, 10, 14, 8)
JH_MUL2 = tuple(((x << 1) & 15) ^ (3 if (x & 8) else 0) for x in range(16))

def _make_p(n: int) -> list:
    half = n // 2
    out = [0] * n
    for i in range(n):
        x = i
        if (x & 3) == 2:
            x += 1
        elif (x & 3) == 3:
            x -= 1
        x = (x >> 1) if ((x & 1) == 0) else ((x >> 1) + half)
        if x >= half:
            x ^= 1
        out[i] = x
    return out

JH_P8 = _make_p(256)
JH_P6 = _make_p(64)

def _init_jh_rc() -> list:
    c0_hex = "6a09e667f3bcc908b2fb1366ea957d3e3adec17512775099da2f590b0667322a"
    C = [int(ch, 16) for ch in c0_hex]
    rcs = []
    for _ in range(42):
        bits = []
        for nib in C:
            bits.extend(((nib >> 3) & 1, (nib >> 2) & 1, (nib >> 1) & 1, nib & 1))
        rcs.append(tuple(bits))
        C = [JH_S0[x] for x in C]
        for p in range(32):
            a, b = C[2 * p], C[2 * p + 1]
            b ^= JH_MUL2[a]
            a ^= JH_MUL2[b]
            C[2 * p], C[2 * p + 1] = a, b
        nxt = [0] * 64
        for i in range(64):
            nxt[JH_P6[i]] = C[i]
        C = nxt
    return rcs

JH_RC = _init_jh_rc()

def _jh_group(h: bytes) -> list:
    bits = []
    for byte in h:
        for s in range(7, -1, -1):
            bits.append((byte >> s) & 1)
    A = [0] * 256
    for i in range(128):
        A[2 * i] = (bits[i] << 3) | (bits[i + 256] << 2) | (bits[i + 512] << 1) | bits[i + 768]
        A[2 * i + 1] = (bits[i + 128] << 3) | (bits[i + 384] << 2) | (bits[i + 640] << 1) | bits[i + 896]
    return A

def _jh_degroup(A: list) -> bytes:
    bits = [0] * 1024
    for i in range(128):
        a0, a1 = A[2 * i], A[2 * i + 1]
        bits[i] = (a0 >> 3) & 1
        bits[i + 256] = (a0 >> 2) & 1
        bits[i + 512] = (a0 >> 1) & 1
        bits[i + 768] = a0 & 1
        bits[i + 128] = (a1 >> 3) & 1
        bits[i + 384] = (a1 >> 2) & 1
        bits[i + 640] = (a1 >> 1) & 1
        bits[i + 896] = a1 & 1
    out = bytearray(128)
    for i in range(128):
        v = 0
        for b in range(8):
            v = (v << 1) | bits[8 * i + b]
        out[i] = v
    return bytes(out)

def _jh_e8(state: bytes, nr: int) -> bytes:
    A = _jh_group(state)
    for r in range(nr):
        rc = JH_RC[r]
        A = [JH_S1[A[i]] if rc[i] else JH_S0[A[i]] for i in range(256)]
        for p in range(128):
            a, b = A[2 * p], A[2 * p + 1]
            b ^= JH_MUL2[a]
            a ^= JH_MUL2[b]
            A[2 * p], A[2 * p + 1] = a, b
        nxt = [0] * 256
        for i in range(256):
            nxt[JH_P8[i]] = A[i]
        A = nxt
    return _jh_degroup(A)

def _jh_f8(H: bytes, M: bytes, nr: int) -> bytes:
    x_in = bytes(H[i] ^ M[i] for i in range(64)) + H[64:]
    y = _jh_e8(x_in, nr)
    return y[:64] + bytes(y[64 + i] ^ M[i] for i in range(64))

JH_H0 = _jh_f8(b"\x01\x00" + b"\x00" * 126, b"\x00" * 64, 42)

def jh256_hash(msg: bytes, nr: int) -> bytes:
    H = JH_H0
    bitlen = len(msg) * 8
    rem = len(msg) % 64
    z = 47 if rem == 0 else (64 - rem - 1) + 48
    padded = msg + b"\x80" + (b"\x00" * z) + bitlen.to_bytes(16, "big")
    for off in range(0, len(padded), 64):
        H = _jh_f8(H, padded[off : off + 64], nr)
    return H[96:]

def jh256_compress(M: bytes, nr: int) -> bytes:
    assert len(M) == 64
    return _jh_f8(JH_H0, M, nr)[96:]


# ============================================================================
# 4. KAT verification & full preimage + negative-control suite
# ============================================================================

def verify_kats() -> None:
    # Groestl-256 & 512 (10 / 14 rounds)
    assert groestl_hash(b"", 256, 10).hex() == "1a52d11d550039be16107f9c58db9ebcc417f16f736adb2502567119f0083467"
    assert groestl_hash(b"The quick brown fox jumps over the lazy dog", 256, 10).hex() == "8c7ad62eb26a21297bc39c2d7293b4bd4d3399fa8afab29e970471739e28b301"
    assert groestl_hash(b"", 512, 14).hex() == (
        "6d3ad29d279110eef3adbd66de2a0345a77baede1557f5d099fce0c03d6dc2ba"
        "8e6d4a6633dfbd66053c20faa87d1a11f39a7fbe4a6c2f009801370308fc4ad8"
    )
    # Skein-256-256 & 512-512 (CFG -> IV + 72 rounds)
    cfg256 = b"SHA3" + struct.pack("<HHQ", 1, 0, 256) + b"\x00" * 16
    assert _skein_ubi((0,) * 4, cfg256, 4, 72, 4) == IV_SKEIN256
    cfg512 = b"SHA3" + struct.pack("<HHQ", 1, 0, 512) + b"\x00" * 16
    assert _skein_ubi((0,) * 8, cfg512, 4, 72, 8) == IV_SKEIN512
    assert skein_hash(b"", 256, 72).hex() == "c8877087da56e072870daa843f176e9453115929094c3a40c463a196c29bf7ba"
    assert skein_hash(b"", 512, 72).hex() == (
        "bc5b4c50925519c290cc634277ae3d6257212395cba733bbad37a4af0fa06af4"
        "1fca7903d06564fea7a2d3730dbdb80c1f85562dfcc070334ea4d1d9e72cba7a"
    )
    assert skein_hash(b"The quick brown fox jumps over the lazy dog", 512, 72).hex() == (
        "94c2ae036dba8783d0b3f7d6cc111ff810702f5c77707999be7e1c9486ff238a"
        "7044de734293147359b4ac7e1d09cd247c351d69826b78dcddd951f0ef912713"
    )
    # JH-256 (42 rounds)
    assert jh256_hash(b"", 42).hex() == "46e64619c18bb0a92a5e87185a47eef83ca747b8fcc8e1412921357e326df434"
    assert jh256_hash(b"abc", 42).hex() == "924bc82f24a76d519d4f69493da7fa70dc88bdb6016b6d1cc1dcf7def15e9cdd"

def self_test() -> None:
    verify_kats()

def verify_groestl256(fdir: Path) -> tuple[int, int]:
    ok, total = 0, 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(lambda m, s: groestl_hash(m, 256, s), bytes.fromhex(e['message_hex']), e['steps'], 10, e['target_hex'].lower())
        ok += int(passed)
    return ok, total

def verify_groestl512(fdir: Path) -> tuple[int, int]:
    ok, total = 0, 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(lambda m, s: groestl_hash(m, 512, s), bytes.fromhex(e['message_hex']), e['steps'], 14, e['target_hex'].lower())
        ok += int(passed)
    return ok, total

def verify_skein256(fdir: Path) -> tuple[int, int]:
    ok, total = 0, 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(lambda m, s: skein_hash(m, 256, s), bytes.fromhex(e['message_hex']), e['steps'], 72, e['target_hex'].lower())
        ok += int(passed)
    return ok, total

def verify_skein512(fdir: Path) -> tuple[int, int]:
    ok, total = 0, 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(lambda m, s: skein_hash(m, 512, s), bytes.fromhex(e['message_hex']), e['steps'], 72, e['target_hex'].lower())
        ok += int(passed)
    return ok, total

def verify_jh256(fdir: Path) -> tuple[int, int]:
    ok, total = 0, 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        fn = (lambda m, s: jh256_compress(m, s)) if e.get('mode') == 'jh256-compress' else (lambda m, s: jh256_hash(m, s))
        passed, _ = check_neg_controls(fn, bytes.fromhex(e['message_hex']), e['steps'], 42, e['target_hex'].lower())
        ok += int(passed)
    return ok, total
