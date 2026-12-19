# Preimages for Step-Reduced SHA-256 (FIPS 180-4)

Verified full-hash preimages and standalone portable C11 CPU solvers for step-reduced **FIPS 180-4 SHA-256** (`64` full steps, standard IV, standard big-endian Merkle–Damgård padding, full 256-bit targets) across two padded settings:

1. **1-block padded (`padded_full_hash`, 55 B):** 18–19 steps (`8` entries in [`preimages.json`](preimages.json)).
2. **2-block padded (`padded_full_hash`, 119 B):** 19 steps (`4` entries in [`preimages.json`](preimages.json)).

```bash
python3 -B ../../verify.py --family sha256   # FIPS 180-4 vectors + all 12 SHA-256 preimages + neg controls
make -C solver all test                      # compiles and self-tests sha256_n18, sha256_n19_1block, sha256_n19
```

---

## Summary of Results

| Mode | Steps (`N / 64`) | Input Size | Solver | Targets Solved | Hardware | Measured Time (3T Apple M1 Max) |
|---|---:|---:|---|---|---|---|
| **1-block padded** | **18 / 64** (28.13%) | 55 B | [`solver/sha256_n18.c`](solver/sha256_n18.c) | 1 canonical zero + **3 / 3** random `SHA-256` targets | 2–3 CPU threads, 8 MB RAM | `0.0156 s` (zero); `0.0132–0.0233 s` (**`0.0165 s` median**) |
| **1-block padded** | **19 / 64** (29.69%) | 55 B | [`solver/sha256_n19_1block.c`](solver/sha256_n19_1block.c) | 1 canonical zero + **3 / 3** random `SHA-256` targets | 3 CPU threads, 512 MB RAM | `2.913 s` (zero); `2.925–4.811 s` (**`3.614 s` median**) |
| **2-block padded** | **19 / 64** (29.69%) | 119 B | [`solver/sha256_n19.c`](solver/sha256_n19.c) | 1 canonical zero + **3 / 3** random `SHA-256` targets | 3 CPU threads, 512 MB RAM | `3.840 s` (zero); `3.292–10.449 s` (**`3.537 s` median**) |

---

## Method Summary

1. **Two-register `(A, E)` parameterization:** Every message word `W_i` depends on `A_{i-7..i+1}` with exact linear endpoints `+A_{i+1}` and `-A_{i-7}` (via `-E_{i-3}`), while the 4 terminal `E`-relations determine `A_{N-4..N-7}` directly from the target state.
2. **Exact linear-endpoint decoupling via `H(x) = sigma0(x) - x (mod 2^32)`:** Because `W_{t-15}` contributes `+A_{t-14}` and `W_{t-7}` contributes `-A_{t-14}` to `W_t = W_{t-16} + sigma0(W_{t-15}) + W_{t-7} + sigma1(W_{t-2})`, collapsing `Maj`/`Ch` gates reduces `eq16..eq18` to sequential inversions of the fixed 32-bit map `H(x) = sigma0(x) - x (mod 2^32)` using a direct-mapped lookup table (`2^21` entries / `8 MB` for `N = 18`; `2^27` entries / `512 MB` for `N = 19`).
3. **Bitwise cancellation & near-equal source binding (`N = 19`):**
   - For 2-block `119 B` (`sha256_n19.c`), `A[5] = A[6] = 0` and `E[9] = E[10] = ~0` cancel the remaining nonlinear term in `W[9]` identically whenever `(A[4] & ~A[3]) == 0` (probability `(3/4)^32 = 2^{-13.28}`, zero carries). Block 2 (`FreeCV -> target`) fixes `CV1` with exact 119-byte padding, and Block 1 (`IV -> CV1`) applies the identical 3-stage `H`-table solver.
   - For 1-block `55 B` (`sha256_n19_1block.c`), a parallel outer sweep finds `(A[5], A[6])` satisfying exact 55-byte padding and `E[9] = E[10] = ~0` with `popcount(A[5] ^ A[6]) <= 3`, maintaining exact `Maj` cancellation in the inner loop at `0.585` bits per differing bit.
