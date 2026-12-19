# Preimages for Step-Reduced RIPEMD-128

Verified preimages and standalone portable C11/NEON CPU solvers for step-reduced **RIPEMD-128** (`64` steps per parallel branch = `128` total compression steps) across three distinct settings:

1. **1-block unpadded compression (`ripemd128-compress`, 64 B):** `N = 15..17 / 64` per branch (up to `34 / 128` steps, `26.56%`, entering Round 2).
2. **2-block padded full hash (`padded_full_hash`, 119 B):** `N = 15 / 64` per branch (`30 / 128` steps, `23.44%`).
3. **1-block padded full hash (`padded_full_hash`, 55 B):** `N = 14 / 64` per branch (`28 / 128` steps, `21.88%`).

```bash
python3 -B ../../verify.py --family ripemd-128   # official 64-step self-tests + 22/22 verified preimages + neg controls
make -C solver all test                          # compiles and self-tests N=17 compress, N=16 compress, and N=15 2-block solvers
```

---

## Summary of Results

| Setting | Steps (`N / 64` per branch) | Input Size | Solver | Targets Solved | Hardware | Measured Time (Apple M1 Max) |
|---|---:|---:|---|---|---|---|
| **1-block unpadded** (`ripemd128-compress`) | **17 / 64** (`34 / 128`, 26.56%) | 64 B | [`solver/ripemd128_n17_compress_solver.c`](solver/ripemd128_n17_compress_solver.c) | `1` zero + **3 / 3** random `SHA-256` | 3 CPU threads (NEON) | `47.460–411.163 s` (**`216.36 s` median**) |
| **1-block unpadded** (`ripemd128-compress`) | **16 / 64** (`32 / 128`, 25.00%) | 64 B | [`solver/ripemd128_n16_compress_solver.c`](solver/ripemd128_n16_compress_solver.c) | `1` zero + **3 / 3** random `SHA-256` | 1 CPU thread (`O(1)`) | `25–91 us` (**`73 us` median**) |
| **1-block unpadded** (`ripemd128-compress`) | **15 / 64** (`30 / 128`, 23.44%) | 64 B | [`solver/ripemd128_unpadded_n15.c`](solver/ripemd128_unpadded_n15.c) | **5 / 5** random `SHA-256` targets | 3 CPU threads (NEON) | `2.943–16.097 s` (**`3.493 s` median**) |
| **2-block padded** (`padded_full_hash`) | **15 / 64** (`30 / 128`, 23.44%) | 119 B | [`solver/ripemd128_n15_2blk_solver.c`](solver/ripemd128_n15_2blk_solver.c) | `1` zero + **3 / 3** random `SHA-256` | 3 CPU threads | `0.018–13.961 s` (**`3.360 s` median**) |
| **1-block padded** (`padded_full_hash`) | **14 / 64** (`28 / 128`, 21.88%) | 55 B | [`solver/ripemd128_1blk_padded_n14.c`](solver/ripemd128_1blk_padded_n14.c) | **5 / 5** random `SHA-256` targets | 3 CPU threads | `0.017–0.621 s` (**`0.154 s` median**) |

---

## Specification

- **Step Counting (`N / 64` per branch):** `N` counts compression steps per parallel branch (`left` and `right` each execute steps `0..N-1`).
- **IV & Feed-Forward:** Standard RIPEMD-128 IV (`0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476`) initialized identically in both branches, with standard twisted feed-forward `(h[1]+L2+R3, h[2]+L3+R0, h[3]+L0+R1, h[0]+L1+R2) mod 2^32`.
- **Padding:** Standard Merkle–Damgård little-endian padding (`0x80 || 0...0 || <Q` 64-bit bit length) for `padded_full_hash` (`55 B` 1-block, `119 B` 2-block); no padding for `ripemd128-compress` (`64 B`).
- **Output Encoding:** Little-endian `<4I` (16 bytes / 128 bits).

## Files

- [`preimages.json`](preimages.json) — 22 verified preimages (`4` unpadded `N = 17`, `4` unpadded `N = 16`, `5` unpadded `N = 15`, `4` 2-block padded `N = 15`, `5` 1-block padded `N = 14`)
- [`solver/ripemd128_n17_compress_solver.c`](solver/ripemd128_n17_compress_solver.c) — standalone C11/NEON solver for `N = 17` (`64 B` unpadded, Round 2 entry, 11 Right-branch bindings + 8-wide NEON carry solver)
- [`solver/ripemd128_n16_compress_solver.c`](solver/ripemd128_n16_compress_solver.c) — `O(1)` standalone C11 solver for `N = 16` (`64 B` unpadded, CRT mod `(2^32 - 1)/17` + 6-bit-seeded carry-state bit-DP)
- [`solver/ripemd128_n15_2blk_solver.c`](solver/ripemd128_n15_2blk_solver.c) — standalone C11 solver for `N = 15` (`119 B` 2-block padded)
- [`solver/ripemd128_1blk_padded_n14.c`](solver/ripemd128_1blk_padded_n14.c) — standalone C11 solver for `N = 14` (`55 B` 1-block padded)
- [`solver/ripemd128_unpadded_n15.c`](solver/ripemd128_unpadded_n15.c) — standalone C11 + NEON solver for `N = 15` (`64 B` unpadded)
