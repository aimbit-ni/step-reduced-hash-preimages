"""Round-reduced NIST SP 800-232 Ascon-XOF128 reference implementation, self-test, and verifier."""
from __future__ import annotations

import json
from pathlib import Path

from .common import check_neg_controls

MASK64 = 0xFFFFFFFFFFFFFFFF
_RC = (0xF0, 0xE1, 0xD2, 0xC3, 0xB4, 0xA5, 0x96, 0x87, 0x78, 0x69, 0x5A, 0x4B)
_IV_HASH256 = 0x0000080100CC0002
_IV_XOF128 = 0x0000080000CC0003


def _rotr64(x: int, r: int) -> int:
    return ((x >> r) | (x << (64 - r))) & MASK64 if r else (x & MASK64)


def _ascon_p(state: list[int], rounds: int) -> list[int]:
    x0, x1, x2, x3, x4 = state
    for r in range(min(rounds, 12)):
        x2 ^= _RC[r]
        x0 ^= x4
        x4 ^= x3
        x2 ^= x1
        t0 = (~x0 & MASK64) & x1
        t1 = (~x1 & MASK64) & x2
        t2 = (~x2 & MASK64) & x3
        t3 = (~x3 & MASK64) & x4
        t4 = (~x4 & MASK64) & x0
        x0 ^= t1
        x1 ^= t2
        x2 ^= t3
        x3 ^= t4
        x4 ^= t0
        x1 ^= x0
        x0 ^= x4
        x3 ^= x2
        x2 = (~x2) & MASK64
        x0 ^= _rotr64(x0, 19) ^ _rotr64(x0, 28)
        x1 ^= _rotr64(x1, 61) ^ _rotr64(x1, 39)
        x2 ^= _rotr64(x2, 1) ^ _rotr64(x2, 6)
        x3 ^= _rotr64(x3, 10) ^ _rotr64(x3, 17)
        x4 ^= _rotr64(x4, 7) ^ _rotr64(x4, 41)
    return [x0, x1, x2, x3, x4]


def ascon_sponge(iv: int, msg: bytes, out_bytes: int, rounds: int) -> bytes:
    s = _ascon_p([iv, 0, 0, 0, 0], rounds)
    padded = bytearray(msg) + b"\x01"
    while len(padded) % 8 != 0:
        padded.append(0)
    for i in range(0, len(padded), 8):
        s[0] ^= int.from_bytes(padded[i : i + 8], "little")
        s = _ascon_p(s, rounds)
    out = bytearray()
    while len(out) < out_bytes:
        out.extend(s[0].to_bytes(8, "little"))
        if len(out) < out_bytes:
            s = _ascon_p(s, rounds)
    return bytes(out[:out_bytes])


def self_test() -> None:
    init_h256 = _ascon_p([_IV_HASH256, 0, 0, 0, 0], 12)
    assert init_h256 == [
        0x9B1E5494E934D681, 0x4BC3A01E333751D2, 0xAE65396C6B34B81A,
        0x3C7FD4A4D56A4DB3, 0x1A5C464906C5976D,
    ]
    assert ascon_sponge(_IV_HASH256, b"", 32, 12).hex() == (
        "0b3be5850f2f6b98caf29f8fdea89b64a1fa70aa249b8f839bd53baa304d92b2"
    )
    assert ascon_sponge(_IV_HASH256, bytes((0, 1, 2)), 32, 12).hex() == (
        "265ab89a609f5a05dca57e83fbba700f9a2d2c4211ba4cc9f0a1a369e17b915c"
    )
    assert _ascon_p([_IV_XOF128, 0, 0, 0, 0], 12)[0] == 0xDA82CE768D9447EB


def verify_ascon_xof128(fdir: Path) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        out_bytes = e.get("output_bytes", 8)
        passed, _ = check_neg_controls(
            lambda m, s, ob=out_bytes: ascon_sponge(_IV_XOF128, m, ob, s),
            bytes.fromhex(e["message_hex"]),
            e["steps"],
            12,
            e["target_hex"],
        )
        ok += int(passed)
    return ok, total
