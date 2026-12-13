"""Step-reduced SHA1v reference implementation and verifier (rotated shifts 7/25, schedule rotl 3)."""
from __future__ import annotations

import json
import struct
from pathlib import Path

from .common import MASK32, check_neg_controls, md_pad, rotl32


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


def verify_sha1v(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: sha1v_padded(s, m), bytes.fromhex(e["message_hex"]), e["steps"], 80, e["target_hex"]
        )
        ok += int(passed)
    return ok, total
