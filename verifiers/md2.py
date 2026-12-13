"""Pass-reduced MD2 reference implementation, RFC 1319 self-test, and verifier."""
from __future__ import annotations

import json
from pathlib import Path

from .common import check_neg_controls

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


def self_test() -> None:
    for msg, want in RFC1319_VECTORS:
        assert md2_digest(msg, 18).hex() == want
    assert md2_compress(MD2_IV, b"\x00" * 16, 1) == md2_compress(MD2_IV, b"\xff" * 16, 1)


def verify_md2(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    entries = json.loads((fdir / "preimages.json").read_text())
    for e in entries:
        total += 1
        iv = bytes.fromhex(e["iv_hex"])
        blk = bytes.fromhex(e["block_hex"])
        src = bytes.fromhex(e["source_block_hex"])
        assert md2_compress(iv, src, e["steps"]).hex() == e["target_hex"]
        passed, _ = check_neg_controls(
            lambda b, s, _iv=iv: md2_compress(_iv, b, s), blk, e["steps"], 18, e["target_hex"]
        )
        ok += int(passed and blk != src)
    return ok, total
