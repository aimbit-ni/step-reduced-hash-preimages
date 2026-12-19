"""Round-reduced FIPS 202 SHA3-256, SHA3-224, SHA3-384, SHAKE128, and SHAKE256 verifiers."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from .common import check_neg_controls

MASK64 = 0xFFFFFFFFFFFFFFFF

_RC = (
    0x0000000000000001, 0x0000000000008082, 0x800000000000808A, 0x8000000080008000,
    0x000000000000808B, 0x0000000080000001, 0x8000000080008081, 0x8000000000008009,
    0x000000000000008A, 0x0000000000000088, 0x0000000080008009, 0x000000008000000A,
    0x000000008000808B, 0x800000000000008B, 0x8000000000008089, 0x8000000000008003,
    0x8000000000008002, 0x8000000000000080, 0x000000000000800A, 0x800000008000000A,
    0x8000000080008081, 0x8000000000008080, 0x0000000080000001, 0x8000000080008008,
)

_RHO = (
    (0, 36, 3, 41, 18),
    (1, 44, 10, 45, 2),
    (62, 6, 43, 15, 61),
    (28, 55, 25, 21, 56),
    (27, 20, 39, 8, 14),
)


def _rotl64(x: int, r: int) -> int:
    return ((x << r) | (x >> (64 - r))) & MASK64 if r else (x & MASK64)


def _keccak_f(state: list[int], rounds: int) -> list[int]:
    a = [[state[x + 5 * y] for y in range(5)] for x in range(5)]
    for r in range(min(rounds, 24)):
        c = [a[x][0] ^ a[x][1] ^ a[x][2] ^ a[x][3] ^ a[x][4] for x in range(5)]
        d = [c[(x - 1) % 5] ^ _rotl64(c[(x + 1) % 5], 1) for x in range(5)]
        for x in range(5):
            for y in range(5):
                a[x][y] ^= d[x]
        b = [[0] * 5 for _ in range(5)]
        for x in range(5):
            for y in range(5):
                b[y][(2 * x + 3 * y) % 5] = _rotl64(a[x][y], _RHO[x][y])
        for x in range(5):
            for y in range(5):
                a[x][y] = b[x][y] ^ ((~b[(x + 1) % 5][y] & MASK64) & b[(x + 2) % 5][y])
        a[0][0] ^= _RC[r]
    return [a[i % 5][i // 5] for i in range(25)]


def fips202_sponge(msg: bytes, rate_bytes: int, suffix: int, out_bytes: int, rounds: int) -> bytes:
    state = [0] * 25
    data = bytearray(msg)
    data.append(suffix)
    while len(data) % rate_bytes != 0:
        data.append(0)
    data[-1] ^= 0x80
    lanes = rate_bytes // 8
    for off in range(0, len(data), rate_bytes):
        blk = data[off : off + rate_bytes]
        for i in range(lanes):
            state[i] ^= int.from_bytes(blk[8 * i : 8 * (i + 1)], "little")
        state = _keccak_f(state, rounds)
    out = bytearray()
    while len(out) < out_bytes:
        for i in range(lanes):
            out.extend(state[i].to_bytes(8, "little"))
        if len(out) < out_bytes:
            state = _keccak_f(state, rounds)
    return bytes(out[:out_bytes])


def self_test() -> None:
    for m in (b"", b"abc", b"A" * 135, b"B" * 136, b"C" * 167, b"D" * 207):
        assert fips202_sponge(m, 136, 0x06, 32, 24) == hashlib.sha3_256(m).digest()
        assert fips202_sponge(m, 144, 0x06, 28, 24) == hashlib.sha3_224(m).digest()
        assert fips202_sponge(m, 104, 0x06, 48, 24) == hashlib.sha3_384(m).digest()
        assert fips202_sponge(m, 168, 0x1F, 16, 24) == hashlib.shake_128(m).digest(16)
        assert fips202_sponge(m, 136, 0x1F, 16, 24) == hashlib.shake_256(m).digest(16)


def _verify_keccak(fdir: Path, rate_bytes: int, suffix: int, out_bytes: int) -> tuple[int, int]:
    ok = 0
    total = 0
    for e in json.loads((fdir / "preimages.json").read_text()):
        total += 1
        passed, _ = check_neg_controls(
            lambda m, s: fips202_sponge(m, rate_bytes, suffix, out_bytes, s),
            bytes.fromhex(e["message_hex"]),
            e["steps"],
            24,
            e["target_hex"],
        )
        ok += int(passed)
    return ok, total


def verify_sha3_256(fdir: Path) -> tuple[int, int]:
    return _verify_keccak(fdir, 136, 0x06, 32)


def verify_sha3_224(fdir: Path) -> tuple[int, int]:
    return _verify_keccak(fdir, 144, 0x06, 28)


def verify_shake128(fdir: Path) -> tuple[int, int]:
    return _verify_keccak(fdir, 168, 0x1F, 16)


def verify_sha3_384(fdir: Path) -> tuple[int, int]:
    return _verify_keccak(fdir, 104, 0x06, 48)


def verify_shake256(fdir: Path) -> tuple[int, int]:
    return _verify_keccak(fdir, 136, 0x1F, 16)
