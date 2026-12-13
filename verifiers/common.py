"""Shared 32-bit primitives, Merkle-Damgard padding, and negative-control harness."""
from __future__ import annotations

import struct
from typing import Callable

MASK32 = 0xFFFFFFFF


def rotl32(x: int, s: int) -> int:
    x &= MASK32
    s &= 31
    return ((x << s) | (x >> (32 - s))) & MASK32 if s else x


def rotr32(x: int, s: int) -> int:
    x &= MASK32
    s &= 31
    return ((x >> s) | (x << (32 - s))) & MASK32 if s else x


def flip_bit0(data: bytes) -> bytes:
    if not data:
        raise ValueError("input must be non-empty for bit-0 flip")
    return bytes([data[0] ^ 0x01]) + data[1:]


def md_pad(msg: bytes, big_endian: bool) -> bytes:
    bit_len = (len(msg) * 8) & 0xFFFFFFFFFFFFFFFF
    out = bytearray(msg)
    out.append(0x80)
    while (len(out) % 64) != 56:
        out.append(0)
    out.extend(struct.pack(">Q" if big_endian else "<Q", bit_len))
    return bytes(out)


def check_neg_controls(
    eval_fn: Callable[[bytes, int], bytes],
    data: bytes,
    steps: int,
    max_steps: int,
    target: str,
) -> tuple[bool, str]:
    out = eval_fn(data, steps).hex()
    hit = out == target
    bad_prev = steps > 1 and eval_fn(data, steps - 1).hex() == target
    bad_next = steps < max_steps and eval_fn(data, steps + 1).hex() == target
    bad_flip = eval_fn(flip_bit0(data), steps).hex() == target
    return (hit and not bad_prev and not bad_next and not bad_flip), out
