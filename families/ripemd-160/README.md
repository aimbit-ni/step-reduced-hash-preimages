# Preimages for Step-Reduced RIPEMD-160 (`N = 9..11` Steps per Branch)

Verified **1-block padded** (`padded_full_hash`, 55 bytes) preimages for step-reduced **RIPEMD-160** (80 steps per parallel branch), covering `N = 9..11` steps per branch (up to 13.75%).

```bash
python3 -B ../../verify.py --family ripemd-160   # Bosselaers self-tests + 7/7 verified preimages + neg controls
```

## Specification

- **Step Counting (`N / 80` per branch):** `N` counts compression steps per parallel branch (`left` and `right` each execute steps `0..N-1`).
- **Padding:** Standard Merkle–Damgård little-endian padding (`0x80 || 0...0 || <Q` 64-bit bit length) over a single 64-byte block (`55`-byte message).
- **IV & Feed-Forward:** Standard 5-word RIPEMD-160 IV (`0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0`), combined shifted feed-forward `(h[1]+cl+dr, h[2]+dl+er, h[3]+el+ar, h[4]+al+br, h[0]+bl+cr) mod 2^32`.
- **Output Encoding:** Little-endian `<5I` (20 bytes / 160 bits).

## Verified Preimages & Scope

- **1-block padded (55 B, [`preimages.json`](preimages.json)):** `7` entries:
  - `N = 9`: `1` canonical witness (qualified `4/4` on unseen targets on CPU in `0.54 s` total, 3T M1 Max).
  - `N = 10`: `2` witnesses (`2^40.0` sweep on Tesla T4 GPU).
  - `N = 11`: `4 / 4` random `SHA-256` targets via a `2^40.0` additive-register-binding sweep (`32–121 s`, median `44.5 s` on Tesla T4 GPU at `19.24 B/s`; same construction runs at `0.532 B/s` on 8T Apple M1 Max CPU).
- **Pending:** Standalone C/NEON solver release for arbitrary user-supplied targets and a larger pre-committed uniform random benchmark suite.

## Files

- [`preimages.json`](preimages.json) — 7 verified 1-block padded (55 B) preimages (`N = 9..11`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed CPU and GPU solve timings
