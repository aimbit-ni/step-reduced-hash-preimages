"""Step-reduced MD5 reference implementation, RFC 1321 + Zaikin N29 self-test, and verifier."""
from __future__ import annotations

import hashlib
import json
import math
import struct
from pathlib import Path

from .common import MASK32, check_neg_controls, flip_bit0, md_pad, rotl32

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


def verify_md5(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0

    entries = json.loads((fdir / "preimages.json").read_text())
    for e in entries:
        total += 1
        passed, _ = check_neg_controls(
            lambda b, s: md5_compress(b, s), bytes.fromhex(e["block_hex"]), e["steps"], 64, e["target_hex"]
        )
        ok += int(passed)

    padded = json.loads((fdir / "padded_preimages.json").read_text())
    for e in padded:
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: md5_padded(m, s), bytes.fromhex(e["message_hex"]), e["steps"], 64, e["target_hex"]
        )
        ok += int(passed)

    for rep_file in sorted((fdir / "replication").glob("*.json")):
        for e in json.loads(rep_file.read_text()):
            total += 1
            passed, _ = check_neg_controls(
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
            passed, _ = check_neg_controls(
                md5_compress_chain, m1 + m2, e["steps"], 64, e["target_hex"]
            )
            m2_flip_ok = md5_compress_chain(m1 + flip_bit0(m2), e["steps"]).hex() != e["target_hex"]
            ok += int(cv1_ok and passed and m2_flip_ok)

    return ok, total
