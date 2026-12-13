# Method: Step-Reduced MD4 Preimages (N17–N39)

This note documents the exact algebraic formulation, register-group bindings, and solver
pipelines behind the preimages in [`preimages.json`](preimages.json) and
[`padded_preimages.json`](padded_preimages.json).

## 1. Register Formulation of MD4

Let `Q_{-4}, Q_{-3}, Q_{-2}, Q_{-1}` be the MD4 chaining values `(A, D, C, B)` (for standard
IV: `A = 0x67452301`, `D = 0x10325476`, `C = 0x98badcfe`, `B = 0xefcdab89`). For step
`i = 0, ..., N - 1`, MD4 computes

```text
Q_i = ROTL( Q_{i-4} + f_i(Q_{i-1}, Q_{i-2}, Q_{i-3}) + K_i + W_{g(i)}, s_i )
```

where all additions are modulo `2^32`, and:
- Round 1 (`0 <= i < 16`): `f_i(x, y, z) = (x & y) | (~x & z)` (`IF`), `K_i = 0x00000000`, `g(i) = i`.
- Round 2 (`16 <= i < 32`): `f_i(x, y, z) = (x & y) | (x & z) | (y & z)` (`MAJ`), `K_i = 0x5a827999`, `g(i) = 4*(i % 4) + (i - 16)//4`.
- Round 3 (`32 <= i < 48`): `f_i(x, y, z) = x ^ y ^ z` (`XOR3`), `K_i = 0x6ed9eba1`, `g(i)` is the 4-bit reversal of `i - 32`.

Because `ROTL(..., s_i)` is invertible (`ROTR(..., s_i)`), each step can be inverted for the
message word `W_{g(i)}`:

```text
W_{g(i)} = ROTR(Q_i, s_i) - Q_{i-4} - f_i(Q_{i-1}, Q_{i-2}, Q_{i-3}) - K_i   (mod 2^32)
```

Unlike MD5, MD4 has **no outer addition of `Q_{i-1}`** after the rotation, making individual steps simpler to invert for `Q_{i-4}` or `W_{g(i)}`. Any assignment to `(Q_0, ..., Q_{N-1})` whose last four registers match the target defines `W_0, ..., W_{15}` at steps `0..15` and imposes `N - 16` word-consistency equations for `i = 16..N-1`.

## 2. Target Conventions

For `N < 48`, truncating the MD4 compression loop leaves two choices for how the final 4-word
state is read:

1. **`physical_no_feedforward`** (`preimages.json`):
   Physical slots `(A, B, C, D)` are updated in place according to `i % 4`:
   `0 -> A`, `1 -> D`, `2 -> C`, `3 -> B`. No IV feed-forward is added.
   - `N = 32` (`32 % 4 == 0`): `(A, B, C, D) = (Q_{28}, Q_{31}, Q_{30}, Q_{29})`
   - `N = 33` (`33 % 4 == 1`): `(A, B, C, D) = (Q_{32}, Q_{31}, Q_{30}, Q_{29})`
   - `N = 34` (`34 % 4 == 2`): `(A, B, C, D) = (Q_{32}, Q_{31}, Q_{30}, Q_{33})`
   - `N = 35` (`35 % 4 == 3`): `(A, B, C, D) = (Q_{32}, Q_{31}, Q_{34}, Q_{33})`
   - `N = 36` (`36 % 4 == 0`): `(A, B, C, D) = (Q_{32}, Q_{35}, Q_{34}, Q_{33})`
   - `N = 37` (`37 % 4 == 1`): `(A, B, C, D) = (Q_{36}, Q_{35}, Q_{34}, Q_{33})`
   - `N = 38` (`38 % 4 == 2`): `(A, B, C, D) = (Q_{36}, Q_{35}, Q_{34}, Q_{37})`
   - `N = 39` (`39 % 4 == 3`): `(A, B, C, D) = (Q_{36}, Q_{35}, Q_{38}, Q_{37})`

2. **`rolling_with_feedforward`** (`padded_preimages.json`):
   Every step rotates `(a, d, c, b) <- (d, c, b, Q_i)`, and after `N` steps the chaining value
   is added wordwise mod `2^32`. The pre-feed-forward rolling tuple is always
   `(Q_{N-4}, Q_{N-1}, Q_{N-2}, Q_{N-3})`. When `N % 4 == 0` (including full 48-step MD4),
   both register layouts are identical.

## 3. Methods by Step Range

### N17–N30: Bit-Exact SAT
Direct bit-level Tseitin CNF encoding of steps `0..N-1` with all 512 message bits free,
solved via `CaDiCaL` (`1.5.3` for N17–N29, `1.0.3` for N30) on reachable targets
generated from a `seed=20260830` source block. Every verified solution is bytewise distinct
from the source block.

### N31: 15-Pivot Q-State AIG Bit-Lift
The 15 free 32-bit pivot words `(Q_{12}..Q_{15}, r_0..r_{10})` determine all 16 message words,
leaving 3 exact 32-bit consistency equations. Bit-blasting those 3 equations via Z3 AIG
produced a 9,366-variable, 62,055-clause DIMACS CNF, solved by `Kissat 4.0.4`.

### N32–N35 Compression: Periodic Register Groups & Exact Elimination
An automated structural group search discovered the periodic 12-register binding family:

```text
M = {Q12, Q13, Q14, Q16, Q17, Q18, Q20, Q21, Q22, Q24, Q25, Q26}
```

Setting all 12 registers in `M` equal to a single target-side register (or to constants)
collapses `IF` and `MAJ` multiplexers across Round 1 and Round 2, allowing exact word-level
back-substitution:

- **N32** (`genomes/n32_outputgroup_12_27_28.toml`): Bind `M = Q28` (a target register).
  Total elimination solves `Q0..Q10` directly from IV and target, leaving a single-word
  32-bit residual in `Q27` (53 IR operations; `Q11, Q23, Q19, Q15` follow sequentially from
  `Q27`). An exhaustive `2^32` native word sweep solved **3/3 independent uniform 128-bit
  targets** (5 blocks total).
- **N33** (`genomes/n33_anchor_q29.toml`): Bind `M = Q29` (a target register).
  Total elimination solves `Q0..Q6, Q28`, leaving a single-word 32-bit residual in `Q27`
  (80 IR operations; `Q7..Q11, Q23, Q19, Q15` follow from `Q27`).
- **N34** (`genomes/n34_anchor_q31.toml`): Bind `M = Q31` (a target register).
  Explicit pivot elimination leaves 4 residual words `(Q15, Q19, Q23, Q27)`, encoded as a
  4,673-variable, 18,093-clause bit-exact CNF and solved by `CaDiCaL` for `Random(202609270834)`.
- **N35** (`genomes/n35_single_anchor_v01.toml`): Bind `Q12..14, Q16..18, Q20..22, Q24..25 = 0`
  plus a single constant anchor `Q26 = 0x729b05a0` (from pre-registered 4-constant draw
  `Random(202609270815)`). Explicit elimination yields a single-word 32-bit residual in `Q27`
  (94 IR ops), swept over `2^32`.

### N36–N39 Compression: Shifted Periodic Group `M+4 = c` & Borrow Bit-DP
Shifting the 12-register periodic Round-2 binding by `+4` steps (`solver/solver_n36_39.c`)
yields:

```text
M+4 = {Q16, Q17, Q18, Q20, Q21, Q22, Q24, Q25, Q26, Q28, Q29, Q30} = c
```

for any constant anchor `c` (sweeping over `c = 0x00000000` plus deterministic fallback
anchors). This fixes 9 message words (`W1, W2, W3`, `W5, W6, W7`, `W9, W10, W11`) as exact
functions of `c`, so Round-3 steps `36 (W2)`, `37 (W10)`, and `38 (W6)` peel backward
linearly from the 4-word target (in either `physical_no_feedforward` or
`rolling_with_feedforward`) to determine `(Q32, Q33, Q34, Q35)`:

1. **Outer `Q31` sweep:** For each `Q31 in [0, 2^32)`, Round-3 steps `32..35` recover
   `(W0, W4, W8, W12)` directly, and Round-1 steps `0..12` recover `Q0..Q12`.
2. **2-register Round-2 core `(Q15, Q13)` & 5-step Kogge–Stone borrow filter:** Steps
   `16, 17, 18` reduce `(Q15, Q13)` to `Q13 = A - MAJ(c, Q15, Y) (mod 2^32)` and
   `MAJ(Q15, Y, Q13) = B` (`Y = Q14` from step `18`). Because both choices of `Q15_i`
   induce the same next borrow `bor_{i+1} = G_i | (K_i & bor_i)`, feasibility reduces to a
   deterministic 1-bit borrow chain evaluated branchlessly in 5 Kogge–Stone prefix steps.
3. **Candidate enumeration:** Surviving `Q31` values enumerate `(Q13, Q15)` solutions (solving
   `W13, W14, W15` and `Q19, Q23, Q27`) against the closing check
   `Q27 + W15 == ROTR(Q31, 13) - c - K2 (mod 2^32)`.

**Why `N = 40` and padded `N = 36+` remain open:** Step `39` introduces `W14` (used in steps
`14, 27, 39`), adding an independent 32-bit constraint under `M+4 = c` (`~2^64`).
Similarly, 1-block padded `N = 36+` fixes 72 padding bits inside `(W13, W14, W15)`, and
2-block padded `N = 36` adds step `35 (W12)`, coupling `W12` across steps `12, 19, 35` and
`target[1] = Q35 + CV1[1]`.

### N35 Padded Full Hash (119 bytes, 2 blocks)
Using a two-block Merkle–Damgård strategy (119-byte message so block 2 carries
`0x80`, zeros, and the 64-bit little-endian bit length `952 = 0x3b8`):
- Block 0 (`m0`) uses fixed zero bindings on `q0_13..q0_28` and shared constants
  `m0_1..m0_6, m0_8..m0_10 = 0xa57d8667`, with free `q0_27` to hit a controlled intermediate
  chaining value `CV1 = (0x129e7126, cv1_1, 0xffffffff, 0xffffffff)`.
- Block 1 (`m1`) enforces RFC 1320 padding (`m1_14 = 952`, `m1_15 = 0`, `m1_13[31:24] = 0x80`),
  fixes the sparse-bit message words (`m1_1, m1_4, m1_5, m1_8, m1_9, m1_12 = 1`;
  `m1_2, m1_6 = 0`) and Round-1/Round-2 register anchors, leaving 3 free words
  `(m1_13, q1_10, q0_27)` with 8 multi-word checks (`~2^{34.6}`, `1,681,139,979`
  counted work operations in `469.64 s`).
