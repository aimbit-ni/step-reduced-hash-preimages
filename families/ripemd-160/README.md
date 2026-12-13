# Preimages for Step-Reduced RIPEMD-160 (`N = 9` Steps per Branch)

Verified `padded_full_hash` preimage for step-reduced **RIPEMD-160** (80 steps per parallel branch), reaching **`N = 9` steps/branch (11.25%)** on 55-byte single-block messages.

```bash
python3 -B ../../verify.py --family ripemd-160   # Bosselaers self-tests + 1/1 verified preimage + neg controls
```

## Specification

- **Step Counting (`N / 80` per branch):** `N` counts compression steps **per parallel branch** (`left` and `right` each execute steps `0..N-1`).
- **Padding:** Standard Merkle–Damgård little-endian padding (`0x80 || 0...0 || <Q` 64-bit bit length) over 64-byte blocks (`55`-byte single-block message).
- **IV & Feed-Forward:** Standard 5-word RIPEMD-160 IV (`0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0`), combined shifted feed-forward `(h[1]+cl+dr, h[2]+dl+er, h[3]+el+ar, h[4]+al+br, h[0]+bl+cr) mod 2^32` after every block.
- **Output Encoding:** Little-endian `<5I` (20 bytes / 160 bits).

## Verified Frontier & Current Scope

- **Verified preimages ([`preimages.json`](preimages.json)):** `1` canonical witness (`N = 9`, qualified `4/4` dynamic).
- **Pending:** Standalone C solver release and a `>= 100`-target pre-committed uniform random benchmark suite are pending.

## Files

- [`preimages.json`](preimages.json) — 1 verified 55-byte `padded_full_hash` preimage (`N = 9`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed `4/4` dynamic solve timings and `N = 10` probe
