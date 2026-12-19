# Preimages for Step-Reduced HAS-160 (TTAS.KO-12.0011/R1)

Verified preimages and standalone portable C11 CPU solvers for step-reduced **TTAS.KO-12.0011/R1 HAS-160** (`80` full steps, standard IV, full 160-bit targets):

- **1-block unpadded (`has160-compress`, 64 B):** `N = 24 / 80` steps (`30.00%`, `4` entries) and `N = 23 / 80` steps (`28.75%`, `4` entries in [`preimages.json`](preimages.json)).
- **2-block unpadded (`has160-compress-2blk`, 128 B):** `N = 24 / 80` steps (`30.00%`, `4` entries in [`preimages.json`](preimages.json)).
- **2-block padded (`padded_full_hash`, 119 B):** `N = 23 / 80` steps (`28.75%`, `4` entries in [`preimages.json`](preimages.json)).
- **1-block padded (`padded_full_hash`, 55 B):** `N = 22 / 80` steps (`27.50%`, `3` entries in [`preimages.json`](preimages.json)).

```bash
python3 -B ../../verify.py --family has160   # TTAS.KO-12.0011/R1 vectors + all 19 preimages + neg controls
make -C solver all test                      # compiles and self-tests all 4 solvers
```

---

## Summary of Results

| Mode | Steps (`N / 80`) | Input Size | Solver | Targets Solved | Hardware | Measured Time (Apple M1 Max) |
|---|---:|---:|---|---|---|---|
| **1-block unpadded** | **24 / 80** (30.00%) | 64 B | [`solver/has160_n24_unpad_solver.c`](solver/has160_n24_unpad_solver.c) | `1` zero + **3 / 3** random `SHA-256` | 8T (`< 1 KB` RAM) | `0.372–2.650 s` (**`2.183 s` median**, `643–719 M/s`; 3T: `6.51 s` med) |
| **2-block unpadded** | **24 / 80** (30.00%) | 128 B | [`solver/has160_n24_unpad_solver.c`](solver/has160_n24_unpad_solver.c) | `1` zero + **3 / 3** random `SHA-256` | 8T (`< 1 KB` RAM) | `1.102–19.574 s` (**`8.067 s` median**, `655–698 M/s`) |
| **2-block padded** | **23 / 80** (28.75%) | 119 B | [`solver/has160_n23_2blk_solver.c`](solver/has160_n23_2blk_solver.c) | `1` zero + **3 / 3** random `SHA-256` | 3T (`< 1 KB` RAM) | `17.171–110.276 s` (**`42.59 s` median**) |
| **1-block unpadded** | **23 / 80** (28.75%) | 64 B | [`solver/has160_n23_unpad_solver.c`](solver/has160_n23_unpad_solver.c) | `1` zero + **3 / 3** random `SHA-256` | 3T (`< 1 KB` RAM) | `0.408–95.396 s` (**`1.491 s` random median**, `344–438 M/s`) |
| **1-block padded** | **22 / 80** (27.50%) | 55 B | [`solver/has160_n22_1blk_solver.c`](solver/has160_n22_1blk_solver.c) | **3 / 3** random `SHA-256` | 3T (`< 1 KB` RAM) | `1.937–5.264 s` (**`4.546 s` median**, `~880 M/s`) |

---

## Method Summary

- **`N = 24` 1- & 2-Block Unpadded (`has160_n24_unpad_solver.c`):** Combines 8 constant bindings + active equal pair `Q8 = Q7`, 100%-target-universal outer schedule resonance `X14 == X22` (`Step 18 == Step 20`, cancelling `-tQ15` identically via `2 * Q18 == K20 - (Q13 == 0 ? 1 : 2) (mod 2^32)`), multi-space zero-collapse `X1 ^ X4 ^ X11 == 0`, and `O(1)` invertible `Z/(2^32 - 1)Z` self-difference peeling (`Q7 - ROTL(Q7, 7)`, `127^{-1} = 0xDDBB76ED`) with zero lookup tables and `< 1 KB` RAM.

- **`N = 23` 2-Block Padded (`has160_n23_2blk_solver.c`):** Solves Block 2 (`FreeCV -> Target`, exact 119-B little-endian Merkle–Damgård padding) via a `2^32` sweep over `Q3` using exact `X17 == X7` zero-collapse + `Z/(2^32 - 1)Z` inversion, then chains Block 1 (`HAS160_IV -> CV1`, 64 B) with the `N = 23` unpadded algebraic solver (`< 1 KB` RAM).

- **`N = 23` Unpadded (`has160_n23_unpad_solver.c`):** Combines 9 minimal `Q`-register bindings with an XOR-to-additive zero-collapse (`X4 ^ X5 ^ X6 == 0` -> `X17 == X7`), a `3 x 3` linear-mod-`(2^{32}-1)` ring lift on `(Q9, Q10, Q14)` (`gcd(lambda, 2^{32}-1) = 3`), and outer carry-steering (`c16 < 0x04000000`) to recover arbitrary 160-bit targets in `< 1 KB` RAM.
- **`N = 22` 1-Block Padded (`has160_n22_1blk_solver.c`):** Uses 4 minimal Round-1 bindings (`Q3 = 0, Q8 = 0, Q9 = ~0, Q12 = ~0`), staged padding + backward Round-2 inversion, and a single 32-bit XOR check (`X4 ^ X5 ^ X6 ^ X7 == X17`).
