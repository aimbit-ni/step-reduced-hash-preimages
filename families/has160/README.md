# Preimages for Step-Reduced HAS-160 (TTAS.KO-12.0011/R1)

Verified full-hash preimages and standalone portable C11 CPU solver for step-reduced **TTAS.KO-12.0011/R1 HAS-160** (`80` full steps, standard IV, standard little-endian Merkle–Damgård padding, full 160-bit targets):

- **1-block padded (`padded_full_hash`, 55 B):** 22 steps (`3` entries in [`preimages.json`](preimages.json)).

```bash
python3 -B ../../verify.py --family has160   # TTAS.KO-12.0011/R1 vectors + all 3 preimages + neg controls
make -C solver all test                      # compiles and self-tests has160_n22_1blk_solver
```

---

## Summary of Results

| Mode | Steps (`N / 80`) | Input Size | Solver | Targets Solved | Hardware | Measured Time (3T Apple M1 Max) |
|---|---:|---:|---|---|---|---|
| **1-block padded** | **22 / 80** (27.50%) | 55 B | [`solver/has160_n22_1blk_solver.c`](solver/has160_n22_1blk_solver.c) | **3 / 3** random `SHA-256` targets | 3 CPU threads, `< 1 KB` RAM | `1.937–5.264 s` (**`4.546 s` median**, `~880 M/s`) |

---

## Method Summary

1. **Minimal 4-binding Round-1 collapse:** Binding only `Q3 = 0`, `Q8 = 0`, `Q9 = ~0`, and `Q12 = ~0` preserves `152` bits of solution freedom.
2. **Staged padding & backward Round-2 inversion:** Outer `(Q0, Q1, Q2, Q4)` yields `X18, X0..X3, X16` and solves `Q16` backward from step 21 (`X3`); sweeping `Q15` (~`256` trials, `~1 us`) solves `Q14` (`X15 = 0`), `Q13` (`X14 = 440`), and matches `X13[31:24] = 0x80`.
3. **Single 32-bit XOR check:** Sweeping `Q5` resolves `X19 -> X12 -> Q11 -> X11 -> X4 -> Q6 -> Q10 -> (X8, X10, X17) -> X9 -> Q7 -> (X5, X6, X7)` in ~35 register operations (`~880 M/s` on 3 threads), checking only `X4 ^ X5 ^ X6 ^ X7 == X17`.
