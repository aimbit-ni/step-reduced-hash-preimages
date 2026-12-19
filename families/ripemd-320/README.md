# Preimages for Step-Reduced RIPEMD-320

Verified preimages and standalone portable C11 CPU solver for step-reduced **RIPEMD-320** (`80` full steps per branch, `160` total steps, standard 320-bit IV) across two settings:

1. **1-block unpadded (`ripemd320-compress`, 64 B):** 11 steps per branch (`3` entries in [`preimages.json`](preimages.json)).
2. **2-block padded (`padded_full_hash`, 119 B):** 11 steps per branch (`3` entries in [`preimages.json`](preimages.json)).

```bash
python3 -B ../../verify.py --family ripemd-320   # official DBP vectors + all 6 preimages + neg controls
make -C solver all                               # compiles ripemd320_n11_2blk_solver (supports --unpadded)
```

---

## Summary of Results

| Mode | Steps (`N / 80` per branch) | Input Size | Solver | Targets Solved | Hardware | Measured Time (3T Apple M1 Max) |
|---|---:|---:|---|---|---|---|
| **1-block unpadded** | **11 / 80** (`22 / 160` total, 13.75%) | 64 B | [`solver/ripemd320_n11_2blk_solver.c`](solver/ripemd320_n11_2blk_solver.c) (`--unpadded`) | **3 / 3** random `SHA-256` targets | 3 CPU threads, `< 1 KB` RAM | `0.974–7.418 s` (**`4.302 s` median**, `~800 M/s`) |
| **2-block padded** | **11 / 80** (`22 / 160` total, 13.75%) | 119 B | [`solver/ripemd320_n11_2blk_solver.c`](solver/ripemd320_n11_2blk_solver.c) | **3 / 3** random `SHA-256` targets | 3 CPU threads, `< 1 KB` RAM | `13.273–198.655 s` (**`62.366 s` median**) |

---

## Method Summary

1. **Block 2 (119 B padded, `FreeCV -> Target`):** Right branch requires zero bindings/checks while fixing all 7 shared message words and exact 119-byte padding (`M13[31:24] = 0x80`, `M14 = 952`, `M15 = 0`). On the Left branch, 4 bindings (`L4 = L5 = L7 = 0`, `L6 = ~0`) linearize `L9` and cancel rotations (`19 + 13 = 32`) mod `2^32 - 1` into `3 * L8 == base(L3) + nu (mod 2^32 - 1)` (`gcd = 3`), solved via CRT with target-conditioned carry-noise offsets, leaving step `L0` as the single 32-bit check (`~133 M/s` on 3T).
2. **Block 1 / Standalone Unpadded (64 B, `IV -> CV1`):** Four Right-branch bindings (`R0 = 0`, `R2 = ~0`, `R3 = 0`, `R4 = 0`) decouple `M[0, 4, 5, 9]` and reduce Left steps `L4` and `L5` to the exact GF(2) linear equation `L2 ^ ROTL(L2, 10) == RHS(L1)`, inverted branchlessly via prefix-XOR doubling (`1.000` exact `L2` per `L1`), leaving step `R5` as the single 32-bit check (`~800 M/s` on 3T).
