# Preimages for Step-Reduced SHA-512 (FIPS 180-4)

Verified full-hash preimages and standalone portable C11 CPU solvers for step-reduced **FIPS 180-4 SHA-512** (`80` full steps, 64-bit words, 128-byte blocks, standard IV, standard big-endian Merkle–Damgård padding, full 512-bit targets) across two padded settings:

1. **1-block padded (`padded_full_hash`, 111 B):** 17–18 steps (`8` entries in [`preimages.json`](preimages.json)).
2. **2-block padded (`padded_full_hash`, 239 B):** 19 steps (`4` entries in [`preimages.json`](preimages.json)).

```bash
python3 -B ../../verify.py --family sha512   # FIPS 180-4 vectors + all 12 SHA-512 preimages + neg controls
make -C solver all test-fast                 # compiles all 3 solvers and self-tests N=17 & N=18
```

---

## Summary of Results

| Mode | Steps (`N / 80`) | Input Size | Solver | Targets Solved | Hardware | Measured Time (Apple M1 Max) |
|---|---:|---:|---|---|---|---|
| **1-block padded** | **17 / 80** (21.25%) | 111 B | [`solver/sha512_n17_1block.c`](solver/sha512_n17_1block.c) | 1 canonical zero + **3 / 3** random `SHA-256` targets | 1 CPU thread, `0 MB` RAM | `0.000002 s` (zero); `1–2 us` (**`1 us` median**) |
| **1-block padded** | **18 / 80** (22.50%) | 111 B | [`solver/sha512_n18_1block.c`](solver/sha512_n18_1block.c) | 1 canonical zero + **3 / 3** random `SHA-256` targets | 1 CPU thread, `0 MB` RAM | `0.000002 s` (zero); `2 us` (**`2 us` median**) |
| **2-block padded** | **19 / 80** (23.75%) | 239 B | [`solver/sha512_n19_2block.c`](solver/sha512_n19_2block.c) | 1 canonical zero + **3 / 3** random `SHA-256` targets | 3 CPU threads, `0 MB` RAM | `46.944 s` (zero); `16.623–27.574 s` (**`23.090 s` median**) |

---

## Method Summary

1. **Exact 256-branch bit-sliced inversion of `H_64(x) = sigma0(x) - x (mod 2^64)` (`0 MB` RAM):**
   - For SHA-512, `sigma0(x) = ROTR(x, 1) ^ ROTR(x, 8) ^ (x >> 7)` yields the exact LSB-to-MSB recurrence `x[i+8] = x[i+7] ^ x[i+1] ^ (x + C)[i]` once the 8 initial bits `x[0..7]` are branched across `256` parallel lanes (`4 x uint64_t` bit-sliced).
   - This inverts `H_64(x) = C` with **0 MB lookup tables** and **0.00 bits of table loss** in `~166 ns` on a single CPU thread.
2. **Instant `N = 17` and `N = 18` (`1–2 us`, 1-block `111 B`):** Sequential `H_64` inversions solve `eq16` and `eq17` directly with exact 111-byte padding (`W[13][7:0] = 0x80`, `W[14] = 0`, `W[15] = 888`).
3. **2-block `N = 19` (`23.09 s` median, `239 B`):** Fixing `A[5] = A[6] = 0` and `E[9] = E[10] = ~0` cancels the nonlinear term in `W[9]` whenever `(A[4] & ~A[3]) == 0` (probability `(3/4)^64 = 2^{-26.56}`), accelerated by LSB-to-MSB bit-sliced early-abort pruning on `eq18` (`~6.4M` trials/s on 3 threads).
