# Preimages for Step-Reduced SHA-0 (FIPS 180)

Verified preimages and standalone portable C11 CPU solvers for step-reduced **FIPS 180 (1993) SHA-0** (`80` full steps, standard IV, full 160-bit targets):

- **1-block unpadded (`sha0-compress`, 64 B):** `N = 22 / 80` (`27.50%`, `4` entries).
- **1-block padded (`padded_full_hash`, 55 B):** `N = 21 / 80` (`26.25%`, `4` entries).
- **2-block padded (`padded_full_hash`, 119 B):** `N = 21 / 80` (`26.25%`, `4` entries).

```bash
python3 -B ../../verify.py --family sha0     # FIPS 180 vectors + all 12 SHA-0 preimages + neg controls
make -C solver all test                      # compiles and self-tests all 3 SHA-0 solvers
```

---

## Summary of Results

| Mode | Steps (`N / 80`) | Input Size | Solver | Targets Solved | Hardware | Measured Time (3T Apple M1 Max) |
|---|---:|---:|---|---|---|---|
| **1-block unpadded** (`sha0-compress`) | **22 / 80** (27.50%) | 64 B | [`solver/sha0_n22_unpad_solver.c`](solver/sha0_n22_unpad_solver.c) | `1` zero + **3 / 3** random `SHA-256` | 3 CPU threads, `< 1 KB` RAM | `91.771–1146.269 s` (`845.048 s` zero) |
| **1-block padded** (`padded_full_hash`) | **21 / 80** (26.25%) | 55 B | [`solver/sha0_n21_1blk_solver.c`](solver/sha0_n21_1blk_solver.c) | `1` zero + **3 / 3** random `SHA-256` | 3 CPU threads, `< 1 KB` RAM | `3.090–128.444 s` (**`18.34 s` median**) |
| **2-block padded** (`padded_full_hash`) | **21 / 80** (26.25%) | 119 B | [`solver/sha0_n21.c`](solver/sha0_n21.c) | `1` zero + **3 / 3** random `SHA-256` | 3 CPU threads, `< 1 KB` RAM | `3.081–9.778 s` (**`7.58 s` median**) |

---

## Method Summary

1. **Canonical `Q`-register parameterization (`Q[-4..21]`):** Under FIPS 180 SHA-0's unrotated message expansion `W[i] = W[i-3] ^ W[i-8] ^ W[i-14] ^ W[i-16]`, Round-1 `Ch` collapses isolate a 5-variable peeling chain for each block.
2. **Phase 1 (Block 2, `FreeCV -> Target`, exact 119-byte padding):** Constant/equal bindings (`Q[0] = 0`, `Q[1] = Q[2] = ~0`, `Q[5] = Q[6] = ~0`, `Q[8] = 0`, `Q[9] = ~0`, `Q[10] = Q[11]`, `Q[13] = 0`, `Q[14] = ~0`, `Q[-2] = Q[-3]`) and analytical padding (`W[13] & 0xFF = 0x80`, `W[14] = 0`, `W[15] = 952`) reduce the search to sweeping `Q[3]` while peeling `Q[4]` (`eq18`), `Q[12]` (`eq16`), `Q[-1]` (`eq17`), and `Q[7]` (`eq19`) linearly in `O(1)` and checking `eq20` (`~1.15 B/s` on 3 threads).
3. **Phase 2 (Block 1, `SHA0_IV -> CV1`, 64 B):** With `Q[3] = Q[4] = ~0`, `Q[6] = 0`, `Q[7] = ~0`, `Q[8] = Q[9]`, `Q[11] = 0`, `Q[12] = ~0`, `Q[13] = Q[14]`, `Q[16] = 0`, sweeping `Q[1]` peels `Q[2]` (`eq16`), `Q[5]` (`eq20`), `Q[15]` (`eq19`), and `Q[10]` (`eq18`) linearly in `O(1)` and checks `eq17` (`~0.90 B/s` on 3 threads).
