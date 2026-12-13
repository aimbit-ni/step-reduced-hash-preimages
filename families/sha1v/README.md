# Preimages for Step-Reduced SHA1v (`N = 20`)

Verified `padded_full_hash` preimage for step-reduced **SHA1v** (80 full steps), a synthetic SHA-1 research variant (distinct from FIPS 180-4 SHA-1), reaching **`N = 20` steps (25.00%)** on 55-byte single-block messages.

```bash
python3 -B ../../verify.py --family sha1v   # 1/1 verified preimage + neg controls
```

## Specification

- **Variant Distinction:** `SHA1v` is a synthetic research benchmark variant and **not** FIPS 180-4 SHA-1. It replaces the message schedule `rotl(..., 1)` with `rotl32(w[i-2] ^ w[i-7] ^ w[i-13] ^ w[i-16], 3)` and uses state shifts `rotl32(a, 7)` and `rotl32(b, 25)` instead of `5` and `30`.
- **Padding:** Standard Merkle–Damgård big-endian padding (`0x80 || 0...0 || >Q` 64-bit bit length) over 64-byte blocks (`55`-byte single-block message).
- **IV & Feed-Forward:** Standard 5-word SHA-1 IV (`0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0`), wordwise feed-forward modulo `2^32` after every block.
- **Output Encoding:** Big-endian `>5I` (20 bytes / 160 bits).

## Verified Frontier & Current Scope

- **Verified preimages ([`preimages.json`](preimages.json)):** `1` canonical witness (`N = 20`, qualified `4/4` dynamic).
- **Pending:** Standalone C solver release and a `>= 100`-target pre-committed uniform random benchmark suite are pending.

## Files

- [`preimages.json`](preimages.json) — 1 verified 55-byte `padded_full_hash` preimage (`N = 20`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed `4/4` dynamic solve timings and `N = 21` probe
