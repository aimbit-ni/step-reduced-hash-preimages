# Method: Step-Reduced MD5 Preimages (17–34 Steps)

This document explains how the step-reduced MD5 preimages were constructed across single-block compression (`md5-compress`), two-block unpadded compression (`two_block_unpadded_compress`), and Merkle–Damgård padded MD5 (`padded_full_hash`).

Notation: all words are 32 bits. `+` and `-` are modulo `2^32` unless another modulus is written. `ROTL`/`ROTR` are 32-bit rotations, `~x` is bitwise NOT, `0` and `~0` are the all-zero and all-one 32-bit words, and `N` is the number of compression steps (`0..N-1`).

---

## 1. Core Algebraic Framework

### MD5 in Register Form

Let `Q_i` be the register value written in step `i`. The chaining value fixes `Q_{-4}, Q_{-3}, Q_{-2}, Q_{-1} = A0, D0, C0, B0`. Step `i` computes:

```text
Q_i = Q_{i-1} + ROTL( Q_{i-4} + f_i(Q_{i-1}, Q_{i-2}, Q_{i-3}) + K_i + W_{g(i)} , s_i )
```

with:
- `f_i = F` for steps `0..15`, `F(x, y, z) = (x & y) | (~x & z)`;
- `f_i = G` for steps `16..31`, `G(x, y, z) = (x & z) | (y & ~z)`;
- `f_i = H` for steps `32..47`, `H(x, y, z) = x ^ y ^ z`;
- `g(i) = i` in round 1, `g(i) = (5i + 1) mod 16` in round 2, and `g(i) = (3i + 5) mod 16` in round 3.

After `N` steps, the pre-feed-forward working state is `(A, B, C, D) = (Q_{N-4}, Q_{N-1}, Q_{N-2}, Q_{N-3})`. Adding `(A0, B0, C0, D0)` mod `2^32` yields the post-feed-forward digest; conversely, subtracting the IV mod `2^32` maps any 128-bit digest target uniquely to `(Q_{N-4}, Q_{N-1}, Q_{N-2}, Q_{N-3})`.

### Message Word Inversion & Reuse Equations

Every step `i` inverts explicitly for its message word:

```text
W_{g(i)} = ROTR(Q_i - Q_{i-1}, s_i) - Q_{i-4} - f_i(Q_{i-1}, Q_{i-2}, Q_{i-3}) - K_i
```

Treating `Q_0 ... Q_{N-5}` as unknowns guarantees that round 1 defines `W_0 ... W_15` and the final four registers hit the target. From step `16` onward, each step `t >= 16` imposes a reuse equation `C_t`:

```text
C_t:   ROTR(Q_t - Q_{t-1}, s_t) - Q_{t-4} - f_t(Q_{t-1}, Q_{t-2}, Q_{t-3}) - K_t
     = ROTR(Q_j - Q_{j-1}, s_j) - Q_{j-4} - f_j(Q_{j-1}, Q_{j-2}, Q_{j-3}) - K_j
```

### Register Bindings

Constraining selected registers to constants (`0`, `~0`) or equal neighbors collapses `F` and `G` multiplexers into pass-throughs:

| Binding | Effect |
|---|---|
| `x = 0` | `F(x, y, z) = z` |
| `x = ~0` | `F(x, y, z) = y` |
| `y = z` | `F(x, y, z) = y` (selector `x` eliminated) |
| `z = ~0` | `G(x, y, z) = x` |
| `z = 0` | `G(x, y, z) = y` |
| `x = y` | `G(x, y, z) = x` (selector `z` eliminated) |

### Linearization Modulo `2^32 - 1`, Carry Noise, and CRT

Modulo `M = 2^32 - 1`, 32-bit rotation is exact multiplication:

```text
ROTL(x, s) ≡ 2^s * x   (mod 2^32 - 1)
```

A 32-bit addition differs from the integer sum only by a single-bit carry `c in {0, 1}` (`a + b mod 2^32 ≡ a + b - c (mod M)`). Coupled blocks therefore reduce to linear congruences `lambda * x + beta + nu ≡ 0 (mod 2^32 - 1)`, solved over ranked carry-noise tables `nu` (global or conditioned on upper operand bits) and checked against exact 32-bit equations. When `d = gcd(lambda, 2^32 - 1) > 1` (e.g., `d = 3` or `d = 5`), systems are solved modulo `M / d` and lifted modulo `d` via the Chinese Remainder Theorem (CRT).

---

## 2. Constructions by Step Count and Mode

### 2.1 `17–28` Steps (`md5-compress`): Kernel-Free Plans & `2x2` Cores

- **17–22 steps (no bindings needed):** `Q_0 ... Q_11` are free; every equation `C_t` (`t = 16..N-1`) solves explicitly backward for `Q_{t-4}` (median 2.4–3.2 ms/target on 1 CPU core).
- **23–27 steps (kernel-free with bindings):** `W_15` (`C_22`) introduces cycles, which register bindings break completely so no linear core remains (medians 2.4–5.8 ms; `N=23` at 32.8 ms due to target-dependent condition bits).
- **28 steps (`2x2` core mod `2^32 - 1`):** Leaves a `2x2` core `(Q_18, Q_21)` on `(C_22, C_25)` with one guessed coupling, solved in median **45.1 ms** (10/10 targets).

### 2.2 `29–31` Steps (`md5-compress`): Zero-Residual Solvers (`z29.c`, `z30.c`, `z31.c`)

- **29 steps (`solver/z29.c`):** Bindings `Q7 = 0, Q8 = ~0, Q12 = 0, Q13 = ~0, Q15 = 0, Q16 = ~0, Q18 = Q19 = Q20 = ~0, Q22 = Q23 = ~0` leave `Q2` free. `C27` splits on `T26 ^ T25`; a 5-word block `(Q14, Q21, Q11, Q17, Q6)` closes on `C17` via carry-noise table (`lambda = 0x619f7e5f`, 1,024 entries cover 98.5%). Median 0.14 s (`z29`) / 0.032 s (compiled plan).
- **30 steps (`solver/z30.c`):** Bindings `Q5 = Q6 = 0, Q7 = Q8, Q12 = 0, Q13 = ~0, Q15 = 0, Q16 = Q15, Q21 = Q22 = Q23 = ~0, Q25 = Q26` leave `Q0` free and a 6-word block `(C24, C18)` with coupling `F(Q10, Q9, Q8)`. **Absorption** substitutes `F := Q8` (exact with probability `~2^-13.5`), collapsing the block to a `2x2` linear system mod `2^32 - 1` followed by exact `C18` verification. Median 1.42 s (`z30`) / 0.088 s (compiled plan).
- **31 steps (`solver/z31.c`):** Bindings `Q1 = Q0, Q12 = Q13 = ~0, Q16 = Q15, Q19 = Q20 = ~0, Q22 = Q23 = ~0, Q25 = Q26` leave `F(Q10, Q9, Q8)` in `C18` (absorbed) and `F(Q9, Q8, Q7) = Q7 ^ (Q9 & D)` in `C21` where `D = Q8 ^ Q7` is outer. **Selector-bit guessing** filters outer states to `wt(D) <= 6`, enumerates `g = Q9 & D` over submasks of `D`, prunes invalid `Q9` values with a single bitwise test, and solves the `2x2` system (`gcd(det, 2^32 - 1) = 5`) via CRT. Median **3.47 s** (`z31`) across 30 random targets on 1 Xeon E5-2650 v2 core.

### 2.3 `32–33` Steps on GPU: Design `D1` (`solver/gpu/`)

- **32 steps (`D1`, `d1n32.cu`):** Bindings `Q11 = 0, Q12 = Q13 = ~0, Q16 = Q15, Q19 = Q20 = Q22 = Q23 = Q25 = Q26 = ~0`. A soft binding `Q7 = Q6` is steered through `C30`: `G(T29, T28, Q27) = k30(...)` splits into `(A)` bits where `T29 = T28` (steered bit-by-bit via a 4-carry dynamic program over `Q17`/`Q6`) and `(K)` bits (`T29 ^ T28`, constraining the 4-word block root `Q27`). Both the 4-word block `{Q8, Q9, Q24, Q27}` and 3-word block `{Q10, Q14, Q21}` solve mod `2^32 - 1`, leaving residual `C18`.
- **33 steps (`D1`, `d1n33.cu`):** Step 32 (`H(Q31, Q30, Q29)` with `W5`) gives `Q28 = c32 - W5` linearly (`W5` is known early), replacing `T28` with per-trial `Q28` pre-filtered to small `wt(T29 ^ Q28)`.

### 2.4 `33` Steps on CPU for Arbitrary Targets: Design `N33-T` (`solver/n33t/`)

`N33-T` eliminates `D1`'s target-dependent `(K)` mask wall by replacing `Q7 = Q6` with:

```text
Q11 = 0,  Q12 = Q13 = ~0,  Q16 = Q15,
Q19 = Q20 = Q22 = Q23 = Q25 = Q26 = ~0,
Q28 = Q29 (= target word A)
```

With `Q28 = Q29`, `G(Q29, Q28, Q27) = Q29` is constant, so `C30` solves `Q7` directly with **zero target mask `(K)`**:

1. Outer DFS over `(Q0, Q18, Q17)` enumerates exact `C19` solutions via backward reachability table, deriving `Q15` from `C32` and `Q1..Q7` along the explicit DAG chain.
2. SIMD popcount filter (ARM64 NEON / x86-64 SSE4.1 in `n33t_portable.c`) keeps `wt(Q6 ^ Q7) <= W0` (`W0 = 8`).
3. The 4-word block `{C24, C27, C28, C31} -> {Q8, Q9, Q24, Q27}` guesses `G = Q8 & (Q7 ^ Q6)` via Gray-code stepping and 8-lane SIMD checks with class-conditioned carry-noise tables mod `2^32 - 1`.
4. The 3-word block `{C21, C22, C25} -> {Q10, Q14, Q21}` solves mod `2^32 - 1` with class-conditioned noise tables, followed by exact `C18` verification and forward 33-step confirmation.

### 2.5 `32` Steps Two-Block Unpadded Compression (`solver/n32_2blk/`)

For `two_block_unpadded_compress` (`M1 || M2`, 128 bytes, `N = 32`), relaxing `wt(Q6 ^ Q7) <= W0` alone in 1-block `D1` does not remove the `(K) = T29 ^ T28` wall because `Q27` couples `C30` and the 4-word block across all active bits of `T29 ^ T28`. With a two-block unpadded input, block 1 solves `T28 = T29` (`Q28 = Q29` on `M2`) directly:

1. **Block 1 (`n32_2blk_m1.c`):** Precomputes steps `0..14` per `(m1[14], m1[15]_chunk)`, sweeps `m1[15]` across 8 NEON/SIMD lanes over steps `15..29`, and checks `Q1[29] - Q1[28] == target[3] - target[0] + IV[0] - IV[3]` (`773.59 M evals/s` on 3 M1 Max threads; `1.62 s` for the witness).
2. **Block 2 (`n32_2blk.c`):** Combines `D1 + Q28=Q29` with `Q15 = ~0` (eliminating `C19` Bit-DP so `q18, q17` are free), precomputes `Q0..Q4` per `q18` and `Q5` per `(q18, q17_base)`, filters `16` `q17` variants per NEON iteration (`popcnt(Q6 ^ Q7) <= W0 = 8`), solves the 4-word block (`KLB = 3`, 512 class tables) and 3-word block (`C22` constant `0x7112219f` has only **63** distinct `nu` values, 100% coverage with `K3 = 64`), and checks residual `C18` (`1.633 M C18/s` sustained on 3 M1 Max threads).

### 2.6 Full Merkle–Damgård Padded MD5 (`29–31` Steps)

- **2-block (`119` bytes, `padded_preimages.json`):** Block 2 carries `0x80`, zeros, and 64-bit length `952` (`W13..W15` constrained) and is solved first from a free chaining value `CV` to the target; block 1 then maps `IV -> CV - IV`. At 31 steps, **Design `J`** uses 13 bindings, a soft binding on `Q0` (`<= 2` zero bits), a `W13` padding-byte inverse table join, a linear 5-word block mod `2^32 - 1`, and residual `C24`, solving **6/7** CPU targets (0 USD). Automated search also solves 2-block N29 (3/3) and N30 (6/6).
- **1-block (`55` bytes, `padded_preimages.json`):** Automated algebraic planning solves 1-block padded MD5 directly up to **30 steps** on CPU: 3/3 random targets at N29 and 1/3 at N30 (where 2/3 timed out at 600 s on an outer `P13` condition).

### 2.7 `34` Steps (`md5-compress`): Design `F1` (Prepared, Not Solved to a Hit)

**Design `F1`** drops `Q11 = 0` and binds `Q28 = Q29 = Q30 = T30`, leaving one hard coupling `F(Q11, Q10, Q9)` in `C31` that is absorbed (`F := Q9`, holding with probability `(3/4)^32 ≈ 2^-13.3`) and checked before `C18`. Measured rate on 1 RTX 4090: `115,000 C18/s` (~10.4 GPU-hours per expected hit in a 7-minute benchmark run).

---

## 3. Verification

Every verified preimage in `preimages.json`, `two_block_preimages.json`, `padded_preimages.json`, and `replication/*.json` is checked by `../../verify.py --family md5` (`verifiers/md5.py`) against RFC 1321 + `hashlib.md5`, Zaikin's N29 all-ones witness, and mandatory `N - 1`, `N + 1`, and `flip_bit0` negative controls.
