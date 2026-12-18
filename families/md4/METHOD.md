# Method: Step-Reduced MD4 Preimages (N17–N40)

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

where all additions are modulo $2^{32}$, and:
- Round 1 (`0 <= i < 16`): `f_i(x, y, z) = (x & y) | (~x & z)` (`IF`), `K_i = 0x00000000`, `g(i) = i`.
- Round 2 (`16 <= i < 32`): `f_i(x, y, z) = (x & y) | (x & z) | (y & z)` (`MAJ`), `K_i = 0x5a827999`, `g(i) = 4*(i % 4) + (i - 16)//4`.
- Round 3 (`32 <= i < 48`): `f_i(x, y, z) = x ^ y ^ z` (`XOR3`), `K_i = 0x6ed9eba1`, `g(i)` is the 4-bit reversal of `i - 32`.

Because `ROTL(..., s_i)` is invertible (`ROTR(..., s_i)`), each step can be inverted for the
message word `W_{g(i)}`:

```text
W_{g(i)} = ROTR(Q_i, s_i) - Q_{i-4} - f_i(Q_{i-1}, Q_{i-2}, Q_{i-3}) - K_i   (mod 2^32)
```

- Notice that unlike MD5, MD4 has **no outer addition of `Q_{i-1}`** after the rotation,
  which makes individual steps algebraically simpler to invert for `Q_{i-4}` or `W_{g(i)}`.
- Any assignment to `(Q_0, ..., Q_{N-1})` whose last four registers match the target state
  defines `W_0, ..., W_{15}` at their first use (steps `0..15`), and imposes `N - 16`
  word-consistency equations for `i = 16..N-1`:
  `W_{g(i)}(Q_{i-4..i}) == W_{g(i)}(Q_{first(g(i))-4 .. first(g(i))})`.

## 2. Target Conventions

For `N < 48`, truncating the MD4 compression loop leaves two choices for how the final 4-word
state is read:

1. **`physical_no_feedforward`** (`preimages.json`):
   Physical slots `(A, B, C, D)` are updated in place according to `i % 4`:
   `0 -> A`, `1 -> D`, `2 -> C`, `3 -> B`. No IV feed-forward is added.
   Hence after `N` steps:
   - `N = 32` (`32 % 4 == 0`): `(A, B, C, D) = (Q_{28}, Q_{31}, Q_{30}, Q_{29})`
   - `N = 33` (`33 % 4 == 1`): `(A, B, C, D) = (Q_{32}, Q_{31}, Q_{30}, Q_{29})`
   - `N = 34` (`34 % 4 == 2`): `(A, B, C, D) = (Q_{32}, Q_{31}, Q_{30}, Q_{33})`
   - `N = 35` (`35 % 4 == 3`): `(A, B, C, D) = (Q_{32}, Q_{31}, Q_{34}, Q_{33})`
   - `N = 36` (`36 % 4 == 0`): `(A, B, C, D) = (Q_{32}, Q_{35}, Q_{34}, Q_{33})`
   - `N = 37` (`37 % 4 == 1`): `(A, B, C, D) = (Q_{36}, Q_{35}, Q_{34}, Q_{33})`
   - `N = 38` (`38 % 4 == 2`): `(A, B, C, D) = (Q_{36}, Q_{35}, Q_{34}, Q_{37})`
   - `N = 39` (`39 % 4 == 3`): `(A, B, C, D) = (Q_{36}, Q_{35}, Q_{38}, Q_{37})`
   - `N = 40` (`40 % 4 == 0`): `(A, B, C, D) = (Q_{36}, Q_{39}, Q_{38}, Q_{37})`

2. **`rolling_with_feedforward`** (`padded_preimages.json`):
   Every step rotates `(a, d, c, b) <- (d, c, b, Q_i)`, and after `N` steps the chaining value
   is added wordwise mod $2^{32}$. The pre-feed-forward rolling tuple is always
   `(Q_{N-4}, Q_{N-1}, Q_{N-2}, Q_{N-3})`. When `N % 4 == 0` (including full 48-step MD4),
   both register layouts are identical.

## 3. Methods by Step Range

### N17–N30: Bit-Exact SAT (E198 / E202)
Direct bit-level Tseitin CNF encoding of steps `0..N-1` with all 512 message bits free,
solved via `python-sat` (`CaDiCaL153` for N17–N29, `CaDiCaL103` for N30) on reachable targets
generated from a `seed=20260830` source block. Every verified solution is bytewise distinct
from the source block.

### N31: 15-Pivot Q-State AIG Bit-Lift (E275)
The 15 free 32-bit pivot words `(Q_{12}..Q_{15}, r_0..r_{10})` determine all 16 message words,
leaving 3 exact 32-bit consistency equations. Bit-blasting those 3 equations via Z3 AIG
produced a 9,366-variable, 62,055-clause DIMACS CNF, solved by `Kissat 4.0.4` (seed 186,
838,235 conflicts).

### N32–N35 Compression: Automated Periodic Register Groups & Exact Elimination
An automated structural group search discovered the periodic 12-register binding family:

```text
M = {Q12, Q13, Q14, Q16, Q17, Q18, Q20, Q21, Q22, Q24, Q25, Q26}
```

Setting all 12 registers in `M` equal to a single target-side register (or to constants)
collapses `IF` and `MAJ` multiplexers across Round 1 and Round 2, allowing exact word-level
back-substitution (total pivots):

- **N32** (`genomes/n32_outputgroup_12_27_28.toml`): Bind `M = Q28` (a target register).
  Total elimination solves `Q0..Q10` directly from IV and target, leaving a single-word
  32-bit residual in `Q27` (53 IR operations; `Q11, Q23, Q19, Q15` follow sequentially from
  `Q27`). An exhaustive $2^{32}$ native word sweep solved **3/3 independent uniform 128-bit
  targets** (5 blocks total).
- **N33** (`genomes/n33_anchor_q29.toml`): Bind `M = Q29` (a target register).
  Total elimination solves `Q0..Q6, Q28`, leaving a single-word 32-bit residual in `Q27`
  (80 IR operations; `Q7..Q11, Q23, Q19, Q15` follow from `Q27`). An exhaustive $2^{32}$
  sweep found 5 verified blocks for the uniform target `Random(202609270833)`.
- **N34** (`genomes/n34_anchor_q31.toml`): Bind `M = Q31` (a target register).
  Explicit pivot elimination leaves 4 residual words `(Q15, Q19, Q23, Q27)`, encoded as a
  4,673-variable, 18,093-clause bit-exact CNF and solved by `CaDiCaL` for the uniform target
  `Random(202609270834)`.
- **N35** (`genomes/n35_single_anchor_v01.toml`): Break the 12-register group into 11 zero
  bindings `Q12..14, Q16..18, Q20..22, Q24..25 = 0` plus a single constant anchor
  `Q26 = 0x729b05a0` (selected from a pre-registered 4-constant draw `Random(202609270815)`).
  Explicit elimination again yields a single-word 32-bit residual in `Q27` (94 IR ops),
  exhaustively swept over $2^{32}$ values to yield a verified preimage for
  `Random(202609270835)`.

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
   `16, 17, 18` reduce `(Q15, Q13)` to the coupled 32-bit bit-level system
   `Q13 = A - MAJ(c, Q15, Y) (mod 2^32)` and `MAJ(Q15, Y, Q13) = B` where `Y = Q14`
   follows from step `18`. Because both choices of `Q15_i` (when uncommitted) induce the
   same next borrow `bor_{i+1} = G_i | (K_i & bor_i)`, feasibility reduces to a
   deterministic 1-bit borrow chain evaluated branchlessly in 5 Kogge–Stone prefix steps.
3. **Candidate enumeration:** Surviving `Q31` values enumerate `(Q13, Q15)` solutions (solving
   `W13, W14, W15` and `Q19, Q23, Q27`) against the closing check
   `Q27 + W15 == ROTR(Q31, 13) - c - K2 (mod 2^32)`.

**Boundary of `M+4 = c`:** Step `39` introduces `W14` (used in steps `14, 27, 39`), which
adds an independent 32-bit constraint under `M+4 = c` (`~2^64`). Advancing to `N = 40`
therefore switches from Round-2 bindings (`M+4 = c`) to a Round-1 binding family (`G40W`).

### N40 Compression & 2-Block Padded Full Hash: Round-1 Family `G40W` (`solver/md4_n40.c`)
Binding 10 registers inside Round 1 breaks past the Round-2 `M+4 = c` barrier for both
64-byte compression and 119-byte padded full-hash MD4 at **40 steps (83.33%)**:

```text
Q0 = b0 (= IV_B), Q2 = 0, Q3 = ~0, Q4 = ~0, Q6 = 0, Q7 = ~0, Q8 = ~0, Q11 = ~0, Q12 = ~0, Q14 = ~0
```

1. **Deterministic Round-3 peeling (`Q35..Q28`):** These 10 bindings fix all 8 even message
   words `{W0, W2, W4, W6, W8, W10, W12, W14}` — the exact 8 words consumed by Round-3
   steps `32..39` — as well as `{W3, W7}`. Hence every Round-3 step peels backwards
   deterministically from the 4-word target `(Q36, Q39, Q38, Q37)` with zero checks.
2. **64-byte compression (`2^{32.0}` work):** Picking `Q27` determines `W15` and peels
   `Q26..Q20` backwards; sweeping `Q15` then recovers `Q13 -> Q16..Q19 -> W1, W5, W9, W13 -> Q9, Q5, Q1`
   and checks only a single 32-bit closing equation at step `1`:
   `Q1 == ROTL(d0 + (b0 | c0) + W1, 7)`. This yields a `$2^{32.0}$` exact sweep with no
   subsolvers (`0.025–4.740 s` on Apple M1 Max 8T).
3. **2-block 119-byte padded full hash (`2^{40}` work):** Replacing `Q14 = ~0` with
   `Q1_10 = 0` and `Q1_14 = ROTL(951, 11) = 0x001db800` in Block 1 enforces the RFC 1320
   bit-length word `W14 = 952` identically while keeping `IF(Q10, Q9, ~0) = ~0` so `W11 = 1`
   holds independently of `Q9`. Enforcing `W15 = 0` solves `Q27` deterministically, peeling
   `Q35..Q20` backwards as constants for any random Block 0 `m0`. The 4-lane ARM64 NEON inner
   loop sweeps `Q13` through only 5 steps (`Q15..Q19 -> W13`), early-filters
   `(W13 >> 24) == 0x80` (`1/256`), and verifies step `1` (`35.645 s` at `6.15B/s` on 8T;
   `82.314 s` at `5.40B/s` on 6T).

### N40–N44 1-Block Unpadded Compression: Round-1 Family `G44W` (`solver/md4_g44w.c`, `91.67%`)
Shifting the free message column from `{W1, W5, W9, W13}` (`G40W`) to `{W3, W7, W11, W15}`
via 11 Round-1 bindings yields exact `$2^{32.0}$` compression preimages up to
**44 steps (91.67% of 48-step MD4)**:

```text
Q0 = ~0, Q1 = Q2 = 0,
Q4 = 0,  Q5 = ~0, Q6 = ~0,
Q8 = 0,  Q9 = ~0, Q10 = ~0,
Q12 = 0, Q13 = ~0
```

1. **11 fixed message words:** Independent of `Q3, Q7, Q11`, these bindings fix
   `{W0, W1, W2, W4, W5, W6, W8, W9, W10, W12, W13}` as constants (`W0 = 0`, `W1 = 1`,
   `W2 = 0x77777779`, `W4 = 1`, `W5 = ~0`, `W6 = ~0`, `W8 = 1`, `W9 = 1`, `W10 = 0`,
   `W12 = 1`, `W13 = 1`).
2. **Deterministic Round-3 backward peel across steps `43..40`:** Because Round-3 steps
   `40, 41, 42, 43` consume `{W1, W9, W5, W13}` — all four already fixed — any target for
   `N in {40, 41, 42, 43, 44}` peels backward deterministically to `(Q36, Q37, Q38, Q39)`.
3. **Outer `Q14` + inner 4-lane NEON `Q15` sweep (`$2^{32.0}$` work, zero subsolvers):**
   - Picking `Q14` fixes `W14 = ROTR(Q14, 11) + 1` (since `Q10 = ~0` and `IF(~0, 0, Q11) = 0`)
     and peels steps `39..32` backward to `Q35..Q28`.
   - Sweeping `Q15` evaluates Round-2 steps `16..27` forward to `Q16..Q27`, solves
     `(W3, W7, W11, W15_31)` from steps `28..31`, recovers `(Q3, Q7, Q11)` from Round-1 steps
     `3, 7, 11`, and checks the single 32-bit closing equation
     `W15_31 == ROTR(Q15, 19) - Q11 - Q14`.
   - On Apple M1 Max (8T, 4-lane ARM64 NEON), `solver/md4_g44w.c` runs at `1.02–1.40 B/s`
     and solves `N = 44` random targets in **`0.356–3.325 s`** (`physical_no_feedforward`)
     and **`0.997–7.041 s`** (`rolling_with_feedforward`).
   - Step `44` (`N = 45`) introduces `W3`, which first touches the free column `{3, 7, 11, 15}`.

### N45 1-Block Unpadded Compression: Step-28 Decoupled Meet-in-the-Middle `G45W-MITM` (`solver/md4_g45w.c`, `93.75%`)
At **45 steps (93.75% of 48-step MD4)**, the construction retains the 11 Round-1 bindings of `G44W`, fixes outer `Q14` (`W14 = ROTR(Q14, 11) + 1`), and decouples Round 2 and Round 3 across step `28`:

1. **Backward side (`W3 in [0, 2^32)`, zero `Q15` dependence):** Step `44` uses `W3`, giving
   `Q40 = C40_base - W3` (where `C40_base = ROTR(Q44, 3) - H(Q43, Q42, Q41) - K3`). Because all 12
   words consumed by steps `43..32` are already fixed constants, peeling backward yields `(Q31, Q30, Q29, Q28)`
   and the backward MITM key `LHS(W3) = ROTR(Q28(W3), 3) - W3`.
2. **Forward side (`Q15 in [0, 2^32)`, zero `W3` / zero target dependence):** Steps `16..27` depend
   only on fixed words and `Q15`, yielding `(Q24, Q25, Q26, Q27)` and the forward MITM key
   `RHS(Q15) = Q24(Q15) + MAJ(Q27(Q15), Q26(Q15), Q25(Q15)) + K2`.
3. **Exact step-28 join & closing check:** Step `28` (`W3_28 == W3`) decouples with zero cross terms
   as `LHS(W3) == RHS(Q15)`. A pre-allocated flat-slab L2-resident bucketed MITM (`8` slices, `~10.0 GB` RAM)
   joins `LHS(W3) == RHS(Q15)` (`~2^32` exact matches per `Q14` round = `~1.0` expected preimage/round,
   `~27.5 M` matches/s on 8T M1 Max NEON), solves `(W7, W11, W15)` from steps `29..31`, recovers `(Q3, Q7, Q11)`
   from Round-1 steps `3, 7, 11`, and checks the single 32-bit closing equation `W15 == ROTR(Q15, 19) - Q11 - Q14`.
   Works identically for both `physical_no_feedforward` and `rolling_with_feedforward` conventions.
   Step `45` (`N = 46`) introduces `W11` alongside `W3`, coupling two free words into Round 3.

### N40 1-Block Padded Full Hash (55 bytes): `G40W-1BLK-PAD` (`solver/md4_1blk_padded_n40.c`, `83.33%`)
For a **single 64-byte block (55-byte RFC 1320 padded message)** starting directly from the fixed standard `MD4_IV = (a0, b0, c0, d0)`:

1. **Near-constant `Q12 = c12` binding with exact length words:** Setting `Q0 = b0, Q2 = 0, Q3 = ~0, Q4 = ~0, Q6 = 0, Q7 = ~0, Q8 = ~0, Q10 = 0, Q11 = ~0, Q12 = c12` (with `popc(~c12) in {0..4}` restricted to bits `8..31` so the low 8 bits of `Q13` stay contiguous for 4-lane NEON), `Q14 = ROTL(439, 11)`, and `Q15 = ROTL(~0 + F(Q14, Q13, c12), 19)` fixes `W14 = 440` (`55 * 8` bit length), `W15 = 0`, and all 12 message words outside `{W1, W5, W9, W13}` as exact constants for every `Q13` satisfying `(Q13 & ~c12) == 0`.
2. **Deterministic backward peel + 5-step NEON inner loop (`< 1 KB` RAM):** Because steps `24..31` and Round 3 (`steps 32..39`, even words only) depend exclusively on fixed constants, `Target - MD4_IV` peels backward deterministically to `(Q23, Q22, Q21, Q20)`. Sweeping contiguous low-byte `Q13` blocks through steps `15..19` recovers `W13` in 4-lane NEON (`6.14–6.21 B/s` on 8T M1 Max), early-filters `(W13 >> 24) == 0x80` (`1/256`, exact RFC 1320 `0x80` byte at `M[55]`), recovers `(W9, W5, W1)`, peels steps `13, 9, 5`, and checks the single 32-bit step-1 closing equation for `Q1`. Since `40 % 4 == 0`, every recovered 55-byte preimage satisfies both `rolling_with_feedforward` and `physical_with_feedforward` identically.

### N40–N44 2-Block Padded Full Hash (119 bytes): `G44W-PAD` (`solver/md4_padded_n44.c`, `91.67%`)
Adapting `G44W` to **119-byte two-block RFC 1320 padded full-hash MD4 up to 44 steps (91.67%)**:

1. **Single-bit `Q13` shift for exact RFC 1320 padding:** In Block 2 (`M2`), replacing `Q13 = ~0` with
   `Q13 = ROTL(0x7FFFFFFF, 7) = 0xFFFFFFBF` (`~Q13 = 0x00000040`, single zero bit 6) and
   `Q14 = ROTL(951, 11) = 0x001db800` fixes 10 message words identically:
   `W4=1, W5=~0, W6=~0, W8=1, W9=1, W10=0, W12=1`, `W13 = 0x80000001` (exact `0x80` byte at `M2[55]`),
   `W14 = 952` (exact `119 * 8` bit length), and `W15 = 0`, holding identically whenever `(Q11 & 0x40) == 0`
   (`50%` density, pre-filtered directly when enumerating `Q15`).
2. **1-parameter FreeCV + bucketed MITM at `Q27` (Phase 1, Block 2):** Fixing `(w0, w1, w2)` parameterizes
   `CV1(b0) = (a0, b0, c0, d0)` by a single 32-bit word `b0`: `d0 = -w1 - b0`, `c0 = -w2 - b0`,
   `a0 = ~0 - w0 - F(b0, c0, d0)`. The forward chain `Q15 -> Q16..Q27_fwd` (`2^31` valid `Q15`) and the
   backward chain `b0 -> Q43..Q28 -> Q27_bwd` (`2^32` values of `b0`, using `W15 = 0` at step `31`)
   decouple completely at `Q27`. Bucketed L2-resident MITM joins `Q27_fwd == Q27_bwd`, reconstructs
   `(W11, W7, W3)` from steps `30, 29, 28`, and verifies the single closing equation `Q3 -> Q7 -> Q11 == Q11(Q15)`.
3. **Block 1 inversion (Phase 2, `IV -> CV1`):** Standard `G44W` (`2^{32.0}` 4-lane NEON sweep, `1.6–11.3 s` on 8T)
   solves unpadded 44-step `MD4_44_rolling(IV, M1) == CV1`, yielding a complete 119-byte RFC 1320 preimage.

### N45 2-Block Padded Full Hash (119 bytes): `G45W-PAD` + `G45W-MITM` (`solver/md4_padded_n45.c`, `93.75%`)
Combining a constrained chaining value (`d0 = c0`) with the `G44W-PAD` single-bit `Q13` padding shift yields two independent `$2^{32.0}$` meet-in-the-middle phases for **119-byte two-block RFC 1320 padded full-hash MD4 at 45 steps (93.75%)**:

1. **Phase 1 (Block 2 `M2`, 119-byte padded, `FreeCV -> target`):** Setting `d0 = c0` (arbitrary constants `a0, c0`; only `b0` free) and imposing `Q0=0, Q1=~0, Q2=~0, Q4=0, Q5=~0, Q6=~0, Q8=0, Q9=~0, Q10=~0, Q12=0, Q13 = ROTL(0x7FFFFFFF, 7) = 0xFFFFFFBF, Q14 = ROTL(951, 11)` fixes all 13 message words outside `{W3, W7, W11}` as constants whenever `(Q11 & 0x40) == 0` (`50%` density): `W0 = -a0 - c0`, `W1 = ~0 - 2*c0`, `W2 = ~0 - c0`, `W4=1, W5=1, W6=0, W8=1, W9=1, W10=0, W12=1`, `W13 = 0x80000001` (exact `0x80` byte at `M2[55]`), `W14 = 952` (exact `119*8` bit length), and `W15 = 0`. Under `N = 45` `rolling_with_feedforward`, `Q41 = Ta - a0`, `Q42 = Td - c0`, and `Q43 = Tc - c0` are constants while only `Q44 = Tb - b0` depends on `b0`.
   - **Forward arm (`2^31` valid `Q15` with `Q11[6] = 0`):** evaluates steps `16..27` to `Q27_fwd`.
   - **Backward arm (`2^32` values of `Q40`):** peels steps `43..32` and step `31` (`W15 = 0`) to `Q27_bwd`.
   - Flat-slab L2-resident bucketed MITM (`16` slices) joins `Q27_fwd == Q27_bwd` (`~2^31` matches per `(a0, c0)` round), recovers `(W11, W7, W3)` from steps `30..28`, solves `Q44` and `b0 = Tb - Q44` from step `44`, peels Round-1 steps `3, 7, 11`, and checks the single 32-bit closing equation `Q11 == ROTR(Q15, 19) - (Q14 & Q13)`.
2. **Phase 2 (Block 1 `M1`, 64-byte unpadded, `MD4_IV -> CV1`):** Embedded `G45W-MITM` (`2^{32.0}` step-28 bucketed NEON MITM, `rolling_with_feedforward`) solves `MD4_45_rolling(MD4_IV, M1) == (a0, b0, c0, c0)`, yielding a complete 119-byte RFC 1320 padded preimage for any arbitrary 128-bit target.

### N35 Padded Full Hash (119 bytes, 2 blocks)
Using a two-block Merkle–Damgård strategy (119-byte message so block 2 carries
`0x80`, zeros, and the 64-bit little-endian bit length `952 = 0x3b8`):
- Block 0 (`m0`) uses fixed zero bindings on `q0_13..q0_28` and shared constants
  `m0_1..m0_6, m0_8..m0_10 = 0xa57d8667`, with free `q0_27` to hit a controlled intermediate
  chaining value `CV1 = (0x129e7126, cv1_1, 0xffffffff, 0xffffffff)`.
- Block 1 (`m1`) enforces RFC 1320 padding (`m1_14 = 952`, `m1_15 = 0`, `m1_13[31:24] = 0x80`),
  fixes the sparse-bit message words (`m1_1, m1_4, m1_5, m1_8, m1_9, m1_12 = 1`;
  `m1_2, m1_6 = 0`) and Round-1/Round-2 register anchors, leaving 3 free words
  `(m1_13, q1_10, q0_27)` with 8 multi-word checks (`cost ≈ 2^{34.6}`, `1,681,139,979`
  counted work operations in 469.64 s).
