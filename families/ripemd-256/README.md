# Preimages for Step-Reduced RIPEMD-256

Verified `padded_full_hash` preimages and standalone portable C11 CPU solvers for step-reduced **RIPEMD-256** (64 steps per parallel branch) across two distinct padded settings:
1. **1-block padded (55 B):** `N = 9..13` steps per branch (up to 20.31%).
2. **2-block padded (119 B):** `N = 12..15` steps per branch (up to 23.44%).

```bash
python3 -B ../../verify.py --family ripemd-256   # Bosselaers self-tests + 29/29 verified preimages + neg controls
```

## Specification

- **Step Counting (`N / 64` per branch):** `N` counts compression steps per parallel branch (`left` and `right` each execute steps `0..N-1`). Inter-branch word swaps occur every 16 steps (`step % 16 == 15`), so no swaps occur for `N < 16`.
- **Padding:** Standard Merkle–Damgård little-endian padding (`0x80 || 0...0 || <Q` 64-bit bit length) over 64-byte blocks (`55 B` for 1-block padded `N = 9..13`; `119 B` for 2-block padded `N = 12..15`).
- **IV & Feed-Forward:** Standard 8-word RIPEMD-256 IV (`0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0x76543210, 0xFEDCBA98, 0x89ABCDEF, 0x01234567`), wordwise feed-forward modulo `2^32` on both branches after every block.
- **Output Encoding:** Little-endian `<8I` (32 bytes / 256 bits).

## Verified Preimages & Scope

- **1-block padded (55 B):** `9` verified entries:
  - `N = 9..11`: 1 canonical witness per step (each qualified on `4/4` unseen random targets on CPU).
  - **`N = 12`:** `3/3` random `SHA-256` targets in **`30.128 s`, `51.181 s`, `76.259 s`** (`51.181 s` median, 3T Apple M1 Max, [`solver/ripemd256_n12_1blk_solver.c`](solver/ripemd256_n12_1blk_solver.c)).
  - **`N = 13`:** `3/3` random `SHA-256` targets in **`0.314 s`, `0.503 s`, `2.729 s`** (`0.503 s` median, 3T Apple M1 Max, [`solver/ripemd256_n13_1blk_solver.c`](solver/ripemd256_n13_1blk_solver.c)).
- **2-block padded (119 B):** `20` verified entries:
  - `N = 12..14`: `17` entries (`N = 14`: `5` witnesses in `17.2 s` on 4T and `27.2–46.8 s` on 2T).
  - **`N = 15`:** `3/3` random `SHA-256` targets in **`2.612 s`, `7.952 s`, `27.681 s`** (`7.952 s` median, 3T Apple M1 Max, [`solver/ripemd256_n15_2blk_solver.c`](solver/ripemd256_n15_2blk_solver.c)).

## Files

- [`preimages.json`](preimages.json) — 29 verified `padded_full_hash` preimages (`9` 1-block 55 B for `N = 9..13` + `20` 2-block 119 B for `N = 12..15`)
- [`solver/`](solver/) — standalone portable C11 arbitrary-target CPU solvers (`ripemd256_n12_1blk_solver.c`, `ripemd256_n13_1blk_solver.c`, `ripemd256_n15_2blk_solver.c`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed CPU solve timings
