"""Step-reduced RFC 7693 BLAKE2s/BLAKE2b, BLAKE3, and SHA-3 Finalist BLAKE-256/BLAKE-512 verifiers."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from .common import MASK32, check_neg_controls, rotr32

MASK64 = 0xFFFFFFFFFFFFFFFF

_IV32 = (
    0x6A09E667, 0xBB67AE85, 0x3C6EF372, 0xA54FF53A,
    0x510E527F, 0x9B05688C, 0x1F83D9AB, 0x5BE0CD19,
)

_IV64 = (
    0x6A09E667F3BCC908, 0xBB67AE8584CAA73B, 0x3C6EF372FE94F82B, 0xA54FF53A5F1D36F1,
    0x510E527FADE682D1, 0x9B05688C2B3E6C1F, 0x1F83D9ABFB41BD6B, 0x5BE0CD19137E2179,
)

_SIGMA = (
    (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15),
    (14, 10, 4, 8, 9, 15, 13, 6, 1, 12, 0, 2, 11, 7, 5, 3),
    (11, 8, 12, 0, 5, 2, 15, 13, 10, 14, 3, 6, 7, 1, 9, 4),
    (7, 9, 3, 1, 13, 12, 11, 14, 2, 6, 5, 10, 4, 0, 15, 8),
    (9, 0, 5, 7, 2, 4, 10, 15, 14, 1, 11, 12, 6, 8, 3, 13),
    (2, 12, 6, 10, 0, 11, 8, 3, 4, 13, 7, 5, 15, 14, 1, 9),
    (12, 5, 1, 15, 14, 13, 4, 10, 0, 7, 6, 3, 9, 2, 8, 11),
    (13, 11, 7, 14, 12, 1, 3, 9, 5, 0, 15, 4, 8, 6, 2, 10),
    (6, 15, 14, 9, 11, 3, 0, 8, 12, 2, 13, 7, 1, 4, 10, 5),
    (10, 2, 8, 4, 7, 6, 1, 5, 15, 11, 9, 14, 3, 12, 13, 0),
)

_B3_PERM = (2, 6, 3, 10, 7, 0, 4, 13, 1, 11, 12, 5, 9, 14, 15, 8)

_GROUPS = (
    (0, 4, 8, 12), (1, 5, 9, 13), (2, 6, 10, 14), (3, 7, 11, 15),
    (0, 5, 10, 15), (1, 6, 11, 12), (2, 7, 8, 13), (3, 4, 9, 14),
)

_BLAKE3_VECTORS = (
    (b"", "af1349b9f5f9a1a6a0404dea36dcc9499bcb25c9adc112b7cc9a93cae41f3262"),
    (b"\x00", "2d3adedff11b61f14c886e35afa036736dcd87a74d27b5c1510225d0f592e213"),
    (b"abc", "6437b3ac38465133ffb63b75273a8db548c558465d79db03fd359c6cd5bd9d85"),
)

_C256 = (
    0x243F6A88, 0x85A308D3, 0x13198A2E, 0x03707344,
    0xA4093822, 0x299F31D0, 0x082EFA98, 0xEC4E6C89,
    0x452821E6, 0x38D01377, 0xBE5466CF, 0x34E90C6C,
    0xC0AC29B7, 0xC97C50DD, 0x3F84D5B5, 0xB5470917,
)

_C512 = (
    0x243F6A8885A308D3, 0x13198A2E03707344, 0xA4093822299F31D0, 0x082EFA98EC4E6C89,
    0x452821E638D01377, 0xBE5466CF34E90C6C, 0xC0AC29B7C97C50DD, 0x3F84D5B5B5470917,
    0x9216D5D98979FB1B, 0xD1310BA698DFB5AC, 0x2FFD72DBD01ADFB7, 0xB8E1AFED6A267E96,
    0xBA7C9045F12C7F99, 0x24A19947B3916CF7, 0x0801F2E2858EFC16, 0x636920D871574E69,
)

_BLAKE256_VECTORS = (
    (b"", "716f6e863f744b9ac22c97ec7b76ea5f5908bc5b2f67c61510bfc4751384ea7a"),
    (b"abc", "1833a9fa7cf4086bd5fda73da32e5a1d75b4c3f89d5c436369f9d78bb2da5c28"),
    (b"The quick brown fox jumps over the lazy dog", "7576698ee9cad30173080678e5965916adbb11cb5245d386bf1ffda1cb26c9d7"),
)

_BLAKE512_VECTORS = (
    (b"", "a8cfbbd73726062df0c6864dda65defe58ef0cc52a5625090fa17601e1eecd1b628e94f396ae402a00acc9eab77b4d4c2e852aaaa25a636d80af3fc7913ef5b8"),
    (b"The quick brown fox jumps over the lazy dog", "1f7e26f63b6ad25a0896fd978fd050a1766391d2fd0471a77afb975e5034b7ad2d9ccf8dfb47abbbe656e1b82fbc634ba42ce186e8dc5e1ce09a885d41f43451"),
)


def _rotr64(x: int, n: int) -> int:
    x &= MASK64
    return ((x >> n) | (x << (64 - n))) & MASK64


def _g32(v: list[int], a: int, b: int, c: int, d: int, x: int, y: int) -> None:
    v[a] = (v[a] + v[b] + x) & MASK32
    v[d] = rotr32(v[d] ^ v[a], 16)
    v[c] = (v[c] + v[d]) & MASK32
    v[b] = rotr32(v[b] ^ v[c], 12)
    v[a] = (v[a] + v[b] + y) & MASK32
    v[d] = rotr32(v[d] ^ v[a], 8)
    v[c] = (v[c] + v[d]) & MASK32
    v[b] = rotr32(v[b] ^ v[c], 7)


def _g64(v: list[int], a: int, b: int, c: int, d: int, x: int, y: int) -> None:
    v[a] = (v[a] + v[b] + x) & MASK64
    v[d] = _rotr64(v[d] ^ v[a], 32)
    v[c] = (v[c] + v[d]) & MASK64
    v[b] = _rotr64(v[b] ^ v[c], 24)
    v[a] = (v[a] + v[b] + y) & MASK64
    v[d] = _rotr64(v[d] ^ v[a], 16)
    v[c] = (v[c] + v[d]) & MASK64
    v[b] = _rotr64(v[b] ^ v[c], 63)


def blake2s_gsteps(g_steps: int, msg: bytes) -> bytes:
    """RFC 7693 BLAKE2s-256 truncated to `g_steps` G-function steps (8G = 1 full round, 80G = full)."""
    h = list(_IV32)
    h[0] ^= 0x01010020
    if not msg:
        blocks, lens = [b"\x00" * 64], [0]
    else:
        blocks, lens = [], []
        for off in range(0, len(msg), 64):
            chunk = msg[off : off + 64]
            lens.append(off + len(chunk))
            blocks.append(chunk + b"\x00" * (64 - len(chunk)))
    for idx, (blk, t) in enumerate(zip(blocks, lens)):
        m = struct.unpack("<16I", blk)
        v = h[:] + list(_IV32)
        v[12] ^= t & MASK32
        v[13] ^= (t >> 32) & MASK32
        if idx == len(blocks) - 1:
            v[14] ^= MASK32
        for g in range(min(g_steps, 80)):
            s = _SIGMA[(g // 8) % 10]
            gi = g % 8
            ia, ib, ic, id_ = _GROUPS[gi]
            _g32(v, ia, ib, ic, id_, m[s[2 * gi]], m[s[2 * gi + 1]])
        for i in range(8):
            h[i] ^= v[i] ^ v[i + 8]
    return struct.pack("<8I", *h)


def blake2b_gsteps(g_steps: int, msg: bytes) -> bytes:
    """RFC 7693 BLAKE2b-512 truncated to `g_steps` G-function steps (8G = 1 full round, 96G = full)."""
    h = list(_IV64)
    h[0] ^= 0x01010040
    if not msg:
        blocks, lens = [b"\x00" * 128], [0]
    else:
        blocks, lens = [], []
        for off in range(0, len(msg), 128):
            chunk = msg[off : off + 128]
            lens.append(off + len(chunk))
            blocks.append(chunk + b"\x00" * (128 - len(chunk)))
    for idx, (blk, t) in enumerate(zip(blocks, lens)):
        m = struct.unpack("<16Q", blk)
        v = h[:] + list(_IV64)
        v[12] ^= t & MASK64
        v[13] ^= (t >> 64) & MASK64
        if idx == len(blocks) - 1:
            v[14] ^= MASK64
        for g in range(min(g_steps, 96)):
            s = _SIGMA[(g // 8) % 10]
            gi = g % 8
            ia, ib, ic, id_ = _GROUPS[gi]
            _g64(v, ia, ib, ic, id_, m[s[2 * gi]], m[s[2 * gi + 1]])
        for i in range(8):
            h[i] ^= v[i] ^ v[i + 8]
    return struct.pack("<8Q", *h)


def blake3_gsteps(g_steps: int, msg: bytes) -> bytes:
    """Single-block BLAKE3 (<= 64 B) truncated to `g_steps` G-function steps (8G = 1 full round, 56G = full)."""
    if len(msg) > 64:
        raise ValueError(f"single-block BLAKE3 expects <= 64 B, got {len(msg)}")
    blk = msg + b"\x00" * (64 - len(msg))
    m = list(struct.unpack("<16I", blk))
    v = list(_IV32) + list(_IV32[:4]) + [0, 0, len(msg), 0x0B]
    for g in range(min(g_steps, 56)):
        gi = g % 8
        ia, ib, ic, id_ = _GROUPS[gi]
        _g32(v, ia, ib, ic, id_, m[2 * gi], m[2 * gi + 1])
        if gi == 7:
            m = [m[i] for i in _B3_PERM]
    return struct.pack("<8I", *(v[i] ^ v[i + 8] for i in range(8)))


def blake256_gsteps(g_steps: int, msg: bytes) -> bytes:
    """SHA-3 Finalist BLAKE-256 truncated to `g_steps` G-function steps (8G = 1 round, 112G = full 14R)."""
    bitlen = len(msg) * 8
    rem = len(msg) % 64
    if rem == 55:
        padded = msg + b"\x81" + struct.pack(">Q", bitlen)
    elif rem < 55:
        padded = msg + b"\x80" + b"\x00" * (54 - rem) + b"\x01" + struct.pack(">Q", bitlen)
    else:
        padded = msg + b"\x80" + b"\x00" * (64 - rem + 54) + b"\x01" + struct.pack(">Q", bitlen)
    h = list(_IV32)
    steps = min(g_steps, 112)
    for blk in range(len(padded) // 64):
        m = struct.unpack_from(">16I", padded, blk * 64)
        start_b = blk * 64
        t = 0 if start_b >= len(msg) else min(len(msg), (blk + 1) * 64) * 8
        t0, t1 = t & MASK32, (t >> 32) & MASK32
        v = h[:] + [
            _C256[0], _C256[1], _C256[2], _C256[3],
            t0 ^ _C256[4], t0 ^ _C256[5], t1 ^ _C256[6], t1 ^ _C256[7],
        ]
        for g in range(steps):
            s = _SIGMA[(g // 8) % 10]
            gi = g % 8
            ia, ib, ic, id_ = _GROUPS[gi]
            i0, i1 = s[2 * gi], s[2 * gi + 1]
            _g32(v, ia, ib, ic, id_, m[i0] ^ _C256[i1], m[i1] ^ _C256[i0])
        for i in range(8):
            h[i] = (h[i] ^ v[i] ^ v[i + 8]) & MASK32
    return struct.pack(">8I", *h)


def blake512_gsteps(g_steps: int, msg: bytes) -> bytes:
    """SHA-3 Finalist BLAKE-512 truncated to `g_steps` G-function steps (8G = 1 round, 128G = full 16R)."""
    bitlen = len(msg) * 8
    rem = len(msg) % 128
    len16 = struct.pack(">QQ", bitlen >> 64, bitlen & MASK64)
    if rem == 111:
        padded = msg + b"\x81" + len16
    elif rem < 111:
        padded = msg + b"\x80" + b"\x00" * (110 - rem) + b"\x01" + len16
    else:
        padded = msg + b"\x80" + b"\x00" * (128 - rem + 110) + b"\x01" + len16
    h = list(_IV64)
    steps = min(g_steps, 128)
    for blk in range(len(padded) // 128):
        m = struct.unpack_from(">16Q", padded, blk * 128)
        start_b = blk * 128
        t = 0 if start_b >= len(msg) else min(len(msg), (blk + 1) * 128) * 8
        t0, t1 = t & MASK64, (t >> 64) & MASK64
        v = h[:] + [
            _C512[0], _C512[1], _C512[2], _C512[3],
            t0 ^ _C512[4], t0 ^ _C512[5], t1 ^ _C512[6], t1 ^ _C512[7],
        ]
        for g in range(steps):
            s = _SIGMA[(g // 8) % 10]
            gi = g % 8
            ia, ib, ic, id_ = _GROUPS[gi]
            i0, i1 = s[2 * gi], s[2 * gi + 1]
            v[ia] = (v[ia] + v[ib] + (m[i0] ^ _C512[i1])) & MASK64
            v[id_] = _rotr64(v[id_] ^ v[ia], 32)
            v[ic] = (v[ic] + v[id_]) & MASK64
            v[ib] = _rotr64(v[ib] ^ v[ic], 25)
            v[ia] = (v[ia] + v[ib] + (m[i1] ^ _C512[i0])) & MASK64
            v[id_] = _rotr64(v[id_] ^ v[ia], 16)
            v[ic] = (v[ic] + v[id_]) & MASK64
            v[ib] = _rotr64(v[ib] ^ v[ic], 11)
        for i in range(8):
            h[i] = (h[i] ^ v[i] ^ v[i + 8]) & MASK64
    return struct.pack(">8Q", *h)


def self_test() -> None:
    probes = (b"", b"abc", bytes(range(64)), bytes(range(65)), bytes(range(128)), bytes(range(129)))
    for m in probes:
        assert blake2s_gsteps(80, m) == hashlib.blake2s(m).digest()
        assert blake2b_gsteps(96, m) == hashlib.blake2b(m).digest()
    for m, want in _BLAKE3_VECTORS:
        got = blake3_gsteps(56, m).hex()
        assert got == want, f"BLAKE3 mismatch for {m!r}: {got} != {want}"
    for m, want in _BLAKE256_VECTORS:
        got = blake256_gsteps(112, m).hex()
        assert got == want, f"BLAKE-256 mismatch for {m!r}: {got} != {want}"
    for m, want in _BLAKE512_VECTORS:
        got = blake512_gsteps(128, m).hex()
        assert got == want, f"BLAKE-512 mismatch for {m!r}: {got} != {want}"


def verify_blake2s(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: blake2s_gsteps(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 80, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_blake2b(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: blake2b_gsteps(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 96, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_blake3(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: blake3_gsteps(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 56, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_blake256(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: blake256_gsteps(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 112, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_blake512(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: blake512_gsteps(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 128, e["target_hex"]
        )
        ok += int(passed)
    return ok, total
