# Preimages for Step-Reduced SM3 (GB/T 32905-2016 / ISO/IEC 10118-3)

Verified full-hash preimages and standalone portable C11 CPU solver for step-reduced **GB/T 32905-2016 (ISO/IEC 10118-3) SM3** (`64` full steps, standard IV, standard big-endian Merkle–Damgård padding, full 256-bit targets):

- **1-block padded (`padded_full_hash`, 48 B):** 8 steps (`4` entries in [`preimages.json`](preimages.json)).

```bash
python3 -B ../../verify.py --family sm3      # GB/T 32905-2016 vectors + all 4 SM3 preimages + neg controls
make -C solver all test                      # compiles and self-tests sm3_n8
```

---

## Summary of Results

| Mode | Steps (`N / 64`) | Input Size | Solver | Targets Solved | Hardware | Measured Time (3T Apple M1 Max) |
|---|---:|---:|---|---|---|---|
| **1-block padded** | **8 / 64** (12.50%) | 48 B | [`solver/sm3_n8.c`](solver/sm3_n8.c) | 1 canonical zero + **3 / 3** random `SHA-256` targets | 3 CPU threads, `< 1 KB` RAM | `0.644 s` (zero); `0.328–9.463 s` (**`2.428 s` median**) |

---

## Method Summary

1. **Exact `P0^{-1}` inversion & `(A, E)` decoupling:** Using the exact 9-term GF(2)-linear inverse `P0^{-1}(x) = XOR_{r in {0,2,3,9,11,17,18,19,27}} ROTL(x, r)`, fixing random outer `(E_1, E_2, E_3, E_4)` immediately determines `W_0, W_5, W_6, W_7` in `O(1)` from the standard IV and XOR feed-forward target `T ^ IV`.
2. **1-residual cyclic peel on `W'_j = W_j ^ W_{j+4}`:** Sweeping `A_4 in [0, 2^32)` propagates `A_1` (`L_0`), `A_2` (`L_1`), `A_3` (`L_2`), and `A_4'` (`L_3`) in ~32 ALU operations per candidate (`~0.96 B/s` on 3 threads, `< 1 KB` RAM) and checks `A_4' == A_4`.
3. **Exact 48-byte padding:** On match, `W_8..W_{11}` follow analytically from `W'_4..W'_7`, while `W_{12..15} = (0x80000000, 0, 0, 384)` supply exact GB/T 32905-2016 padding for a 48-byte message.
