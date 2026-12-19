"""Step-reduced HAVAL-256/128 (3-pass, 4-pass, and 5-pass) reference implementations and verifiers."""
from __future__ import annotations

import json
import struct
from pathlib import Path

from .common import MASK32, check_neg_controls, rotl32, rotr32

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
    (
        27, 3, 21, 26, 17, 11, 20, 29, 19, 0, 12, 7, 13, 8, 31, 10,
        5, 9, 14, 30, 18, 6, 28, 24, 2, 23, 16, 22, 4, 1, 25, 15,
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
    (
        0xBA3BF050, 0x7EFB2A98, 0xA1F1651D, 0x39AF0176,
        0x66CA593E, 0x82430E88, 0x8CEE8619, 0x456F9FB4,
        0x7D84A5C3, 0x3B8B5EBE, 0xE06F75D8, 0x85C12073,
        0x401A449F, 0x56C16AA6, 0x4ED3AA62, 0x363F7706,
        0x1BFEDF72, 0x429B023D, 0x37D0D724, 0xD00A1248,
        0xDB0FEAD3, 0x49F1C09B, 0x075372C9, 0x80991B7B,
        0x25D479D8, 0xF6E8DEF7, 0xE3FE501A, 0xB6794C3B,
        0x976CE0BD, 0x04C006BA, 0xC1A94FB6, 0x409F60C4,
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


def _haval_f5(x6: int, x5: int, x4: int, x3: int, x2: int, x1: int, x0: int) -> int:
    return (
        (x0 & (~((x1 & x2 & x3) ^ x5) & MASK32))
        ^ (x1 & x4)
        ^ (x2 & x5)
        ^ (x3 & x6)
    ) & MASK32


def _haval_fp3(p: int, x6: int, x5: int, x4: int, x3: int, x2: int, x1: int, x0: int) -> int:
    if p == 0:
        return _haval_f1(x1, x0, x3, x5, x6, x2, x4)
    if p == 1:
        return _haval_f2(x4, x2, x1, x0, x5, x3, x6)
    return _haval_f3(x6, x1, x2, x3, x4, x5, x0)


def _haval_fp4(p: int, x6: int, x5: int, x4: int, x3: int, x2: int, x1: int, x0: int) -> int:
    if p == 0:
        return _haval_f1(x2, x6, x1, x4, x5, x3, x0)
    if p == 1:
        return _haval_f2(x3, x5, x2, x0, x1, x6, x4)
    if p == 2:
        return _haval_f3(x1, x4, x3, x6, x0, x2, x5)
    return _haval_f4(x6, x4, x0, x5, x2, x1, x3)


def _haval_fp5(p: int, x6: int, x5: int, x4: int, x3: int, x2: int, x1: int, x0: int) -> int:
    if p == 0:
        return _haval_f1(x3, x4, x1, x0, x5, x2, x6)
    if p == 1:
        return _haval_f2(x6, x2, x1, x0, x3, x4, x5)
    if p == 2:
        return _haval_f3(x2, x6, x0, x4, x3, x1, x5)
    if p == 3:
        return _haval_f4(x1, x5, x3, x2, x0, x4, x6)
    return _haval_f5(x2, x5, x0, x6, x4, x3, x1)


def _haval_pad(msg: bytes, passes: int, olen: int) -> list[bytes]:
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
    buf[118] = 0x01 | (passes << 3)
    buf[119] = olen << 3
    struct.pack_into("<Q", buf, 120, bit_len)
    blocks.append(bytes(buf))
    return blocks


def _haval_compress(s: list[int], block: bytes, steps: int, passes: int) -> list[int]:
    w = struct.unpack("<32I", block)
    u, st = list(s), list(s)
    fp = _haval_fp3 if passes == 3 else (_haval_fp4 if passes == 4 else _haval_fp5)
    for step in range(steps):
        p = step // 32
        j = step % 32
        k = step % 8
        idx = [(7 - k - d) % 8 for d in range(8)]
        x7, x6, x5, x4, x3, x2, x1, x0 = (st[i] for i in idx)
        t = fp(p, x6, x5, x4, x3, x2, x1, x0)
        st[idx[0]] = (rotr32(t, 7) + rotr32(x7, 11) + w[_HAVAL_MP[p][j]] + _HAVAL_RK[p][j]) & MASK32
    return [(st[i] + u[i]) & MASK32 for i in range(8)]


def _mix128(a0: int, a1: int, a2: int, a3: int, n: int) -> int:
    tmp = (a0 & 0x000000FF) | (a1 & 0x0000FF00) | (a2 & 0x00FF0000) | (a3 & 0xFF000000)
    return rotl32(tmp, n) if n > 0 else tmp


def haval2563_padded(n: int, msg: bytes) -> bytes:
    s = list(_HAVAL_IV)
    steps = min(n, 96)
    for block in _haval_pad(msg, 3, 8):
        s = _haval_compress(s, block, steps, 3)
    return struct.pack("<8I", *s)


def haval1283_padded(n: int, msg: bytes) -> bytes:
    s = list(_HAVAL_IV)
    steps = min(n, 96)
    for block in _haval_pad(msg, 3, 4):
        s = _haval_compress(s, block, steps, 3)
    s0, s1, s2, s3, s4, s5, s6, s7 = s
    out = (
        (s0 + _mix128(s7, s4, s5, s6, 24)) & MASK32,
        (s1 + _mix128(s6, s7, s4, s5, 16)) & MASK32,
        (s2 + _mix128(s5, s6, s7, s4, 8)) & MASK32,
        (s3 + _mix128(s4, s5, s6, s7, 0)) & MASK32,
    )
    return struct.pack("<4I", *out)


def haval2564_padded(n: int, msg: bytes) -> bytes:
    s = list(_HAVAL_IV)
    steps = min(n, 128)
    for block in _haval_pad(msg, 4, 8):
        s = _haval_compress(s, block, steps, 4)
    return struct.pack("<8I", *s)


def haval1284_padded(n: int, msg: bytes) -> bytes:
    s = list(_HAVAL_IV)
    steps = min(n, 128)
    for block in _haval_pad(msg, 4, 4):
        s = _haval_compress(s, block, steps, 4)
    s0, s1, s2, s3, s4, s5, s6, s7 = s
    out = (
        (s0 + _mix128(s7, s4, s5, s6, 24)) & MASK32,
        (s1 + _mix128(s6, s7, s4, s5, 16)) & MASK32,
        (s2 + _mix128(s5, s6, s7, s4, 8)) & MASK32,
        (s3 + _mix128(s4, s5, s6, s7, 0)) & MASK32,
    )
    return struct.pack("<4I", *out)


def haval2565_padded(n: int, msg: bytes) -> bytes:
    s = list(_HAVAL_IV)
    steps = min(n, 160)
    for block in _haval_pad(msg, 5, 8):
        s = _haval_compress(s, block, steps, 5)
    return struct.pack("<8I", *s)


def haval1285_padded(n: int, msg: bytes) -> bytes:
    s = list(_HAVAL_IV)
    steps = min(n, 160)
    for block in _haval_pad(msg, 5, 4):
        s = _haval_compress(s, block, steps, 5)
    s0, s1, s2, s3, s4, s5, s6, s7 = s
    out = (
        (s0 + _mix128(s7, s4, s5, s6, 24)) & MASK32,
        (s1 + _mix128(s6, s7, s4, s5, 16)) & MASK32,
        (s2 + _mix128(s5, s6, s7, s4, 8)) & MASK32,
        (s3 + _mix128(s4, s5, s6, s7, 0)) & MASK32,
    )
    return struct.pack("<4I", *out)


def self_test() -> None:
    assert haval1283_padded(96, b"").hex() == "c68f39913f901f3ddf44c707357a7d70"
    assert haval1283_padded(96, b"a").hex() == "0cd40739683e15f01ca5dbceef4059f1"
    assert haval1283_padded(96, b"abc").hex() == "9e40ed883fb63e985d299b40cda2b8f2"
    assert haval1283_padded(96, b"HAVAL").hex() == "dc1f3c893d17cc4edd9ae94af76a0af0"
    assert haval2563_padded(96, b"").hex() == "4f6938531f0bc8991f62da7bbd6f7de3fad44562b8c6f4ebf146d5b4e46f7c17"
    assert haval2563_padded(96, b"a").hex() == "47c838fbb4081d9525a0ff9b1e2c05a98f625714e72db289010374e27db021d8"
    assert haval2563_padded(96, b"abc").hex() == "8699f1e3384d05b2a84b032693e2b6f46df85a13a50d93808d6874bb8fb9e86c"
    assert haval2563_padded(96, b"HAVAL").hex() == "91850c6487c9829e791fc5b58e98e372f3063256bb7d313a93f1f83b426aedcc"
    assert haval1284_padded(128, b"").hex() == "ee6bbf4d6a46a679b3a856c88538bb98"
    assert haval1284_padded(128, b"abc").hex() == "6f2132867c9648419adcd5013e532fa2"
    assert haval2564_padded(128, b"").hex() == "c92b2e23091e80e375dadce26982482d197b1a2521be82da819f8ca2c579b99b"
    assert haval2564_padded(128, b"abc").hex() == "8f409f1bb6b30c5016fdce55f652642261575bedca0b9533f32f5455459142b5"
    assert haval1285_padded(160, b"").hex() == "184b8482a0c050dca54b59c7f05bf5dd"
    assert haval1285_padded(160, b"a").hex() == "f23fbe704be8494bfa7a7fb4f8ab09e5"
    assert haval1285_padded(160, b"abc").hex() == "d054232fe874d9c6c6dc8e6a853519ea"
    assert haval1285_padded(160, b"HAVAL").hex() == "c97990f4fcc8fba76af935c405995355"
    assert haval2565_padded(160, b"").hex() == "be417bb4dd5cfb76c7126f4f8eeb1553a449039307b1a3cd451dbfdc0fbbe330"
    assert haval2565_padded(160, b"a").hex() == "de8fd5ee72a5e4265af0a756f4e1a1f65c9b2b2f47cf17ecf0d1b88679a3e22f"
    assert haval2565_padded(160, b"abc").hex() == "976cd6254c337969e5913b158392a2921af16fca51f5601d486e0a9de01156e7"
    assert haval2565_padded(160, b"HAVAL").hex() == "153d2c81cd3c24249ab7cd476934287af845af37f53f51f5c7e2be99ba28443f"


def verify_haval2563(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: haval2563_padded(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 96, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_haval1283(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: haval1283_padded(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 96, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_haval2564(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: haval2564_padded(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 128, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_haval1284(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: haval1284_padded(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 128, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_haval2565(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: haval2565_padded(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 160, e["target_hex"]
        )
        ok += int(passed)
    return ok, total


def verify_haval1285(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: haval1285_padded(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 160, e["target_hex"]
        )
        ok += int(passed)
    return ok, total
