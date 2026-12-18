# Preimages for Step-Reduced RIPEMD-256 (`N = 9..14` Steps per Branch)

Verified `padded_full_hash` preimages for step-reduced **RIPEMD-256** (64 steps per parallel branch) across two distinct padded settings:
1. **1-block padded (55 B):** `N = 9..11` steps per branch (up to 17.19%).
2. **2-block padded (119 B):** `N = 12..14` steps per branch (up to 21.88%).

```bash
python3 -B ../../verify.py --family ripemd-256   # Bosselaers self-tests + 20/20 verified preimages + neg controls
```

## Specification

- **Step Counting (`N / 64` per branch):** `N` counts compression steps per parallel branch (`left` and `right` each execute steps `0..N-1`). Inter-branch word swaps occur every 16 steps (`step % 16 == 15`), so no swaps occur for `N < 16`.
- **Padding:** Standard Merkle–Damgård little-endian padding (`0x80 || 0...0 || <Q` 64-bit bit length) over 64-byte blocks (`55 B` for 1-block padded `N = 9..11`; `119 B` for 2-block padded `N = 12..14`).
- **IV & Feed-Forward:** Standard 8-word RIPEMD-256 IV (`0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0x76543210, 0xFEDCBA98, 0x89ABCDEF, 0x01234567`), wordwise feed-forward modulo `2^32` on both branches after every block.
- **Output Encoding:** Little-endian `<8I` (32 bytes / 256 bits).

## Verified Preimages & Scope

- **1-block padded (55 B):** `3` verified entries (`N = 9..11`, 1 canonical witness stored per step, each qualified on `4/4` unseen random targets on CPU).
- **2-block padded (119 B):** `17` verified entries (`N = 12`: `8` witnesses across `4/4` unseen targets + `4/4` blind runs; `N = 13`: `4` unseen-target witnesses; `N = 14`: `5` witnesses solved in `17.2 s` on 4T and `27.2–46.8 s` on 2T).
- **Pending:** Standalone C solver release for arbitrary user-supplied targets and a larger pre-committed uniform random benchmark suite.

## Files

- [`preimages.json`](preimages.json) — 20 verified `padded_full_hash` preimages (`3` 1-block 55 B for `N = 9..11` + `17` 2-block 119 B for `N = 12..14`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed CPU solve timings
