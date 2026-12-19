"""Round-reduced Whirlpool (ISO/IEC 10118-3) reference implementation and verifier."""
from __future__ import annotations

import json
from pathlib import Path

from .common import check_neg_controls

_E = (0x1, 0xB, 0x9, 0xC, 0xD, 0x6, 0xF, 0x3, 0xE, 0x8, 0x7, 0x4, 0xA, 0x2, 0x5, 0x0)
_E_INV = [0] * 16
for _i, _v in enumerate(_E):
    _E_INV[_v] = _i
_R = (0x7, 0xC, 0xB, 0xD, 0xE, 0x4, 0x9, 0xF, 0x6, 0x3, 0x8, 0xA, 0x2, 0x5, 0x1, 0x0)

_SBOX = tuple(
    (_E[_E[x >> 4] ^ _R[_E[x >> 4] ^ _E_INV[x & 0xF]]] << 4)
    | _E_INV[_E_INV[x & 0xF] ^ _R[_E[x >> 4] ^ _E_INV[x & 0xF]]]
    for x in range(256)
)
_C_ROW0 = (1, 1, 4, 1, 8, 5, 2, 9)


def _gf_mul(a: int, b: int) -> int:
    p = 0
    for _ in range(8):
        if b & 1:
            p ^= a
        hi = a & 0x80
        a = (a << 1) & 0xFF
        if hi:
            a ^= 0x1D
        b >>= 1
    return p


_MUL_TBL = tuple(tuple(_gf_mul(a, b) for b in range(256)) for a in range(256))
_C_MAT = tuple(tuple(_C_ROW0[(c - j) % 8] for c in range(8)) for j in range(8))


def _round_fn(st: list[int], rk: list[int]) -> list[int]:
    s = [_SBOX[b] for b in st]
    sc = [s[8 * ((r - c) % 8) + c] for r in range(8) for c in range(8)]
    out = [0] * 64
    for r in range(8):
        base = 8 * r
        for c in range(8):
            acc = rk[base + c]
            for j in range(8):
                acc ^= _MUL_TBL[sc[base + j]][_C_MAT[j][c]]
            out[base + c] = acc
    return out


def whirlpool_padded(rounds: int, msg: bytes) -> bytes:
    """ISO/IEC 10118-3 Whirlpool truncated to `rounds` compression rounds (1..10)."""
    bitlen = len(msg) * 8
    pad = bytearray(msg)
    pad.append(0x80)
    while len(pad) % 64 != 32:
        pad.append(0)
    pad.extend(bitlen.to_bytes(32, "big"))

    h = [0] * 64
    for off in range(0, len(pad), 64):
        m = list(pad[off : off + 64])
        k = list(h)
        st = [m[i] ^ k[i] for i in range(64)]
        for r in range(1, rounds + 1):
            rc = [_SBOX[8 * (r - 1) + c] if c < 8 else 0 for c in range(64)]
            k = _round_fn(k, rc)
            st = _round_fn(st, k)
        h = [st[i] ^ h[i] ^ m[i] for i in range(64)]
    return bytes(h)


_OFFICIAL_VECTORS = (
    (
        b"",
        "19fa61d75522a4669b44e39c1d2e1726c530232130d407f89afee0964997f7a7"
        "3e83be698b288febcf88e3e03c4f0757ea8964e59b63d93708b138cc42a66eb3",
    ),
    (
        b"a",
        "8aca2602792aec6f11a67206531fb7d7f0dff59413145e6973c45001d0087b42"
        "d11bc645413aeff63a42391a39145a591a92200d560195e53b478584fdae231a",
    ),
    (
        b"abc",
        "4e2448a4c6f486bb16b6562c73b4020bf3043e3a731bce721ae1b303d97e6d4c"
        "7181eebdb6c57e277d0e34957114cbd6c797fc9d95d8b582d225292076d4eef5",
    ),
    (
        b"message digest",
        "378c84a4126e2dc6e56dcc7458377aac838d00032230f53ce1f5700c0ffb4d3b"
        "8421557659ef55c106b4b52ac5a4aaa692ed920052838f3362e86dbd37a8903e",
    ),
    (
        b"abcdefghijklmnopqrstuvwxyz",
        "f1d754662636ffe92c82ebb9212a484a8d38631ead4238f5442ee13b8054e41b"
        "08bf2a9251c30b6a0b8aae86177ab4a6f68f673e7207865d5d9819a3dba4eb3b",
    ),
    (
        b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789",
        "dc37e008cf9ee69bf11f00ed9aba26901dd7c28cdec066cc6af42e40f82f3a1e"
        "08eba26629129d8fb7cb57211b9281a65517cc879d7b962142c65f5a7af01467",
    ),
    (
        b"1234567890" * 8,
        "466ef18babb0154d25b9d38a6414f5c08784372bccb204d6549c4afadb601429"
        "4d5bd8df2a6c44e538cd047b2681a51a2c60481e88c5a20b2c2a80cf3a9a083b",
    ),
    (
        b"abcdbcdecdefdefgefghfghighijhijk",
        "2a987ea40f917061f5d6f0a0e4644f488a7a5a52deee656207c562f988e95c69"
        "16bdc8031bc5be1b7b947639fe050b56939baaa0adff9ae6745b7b181c3be3fd",
    ),
)


def self_test() -> None:
    for msg, expected in _OFFICIAL_VECTORS:
        assert whirlpool_padded(10, msg).hex() == expected


def verify_whirlpool(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: whirlpool_padded(s, m),
            bytes.fromhex(e["message_hex"]),
            e["steps"],
            10,
            e["target_hex"].lower(),
        )
        ok += int(passed)
    return ok, total
