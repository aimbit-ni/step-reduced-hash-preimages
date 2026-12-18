# Method: Pass-Reduced MD2 and Indirect-Matching MITM Model

This note documents the byte-grid model, the C solver generator used for the verified
`N = 2..5` compression preimages in [`preimages.json`](preimages.json), and the indirect
partial matching mechanism (`mitm_eval_sep`) for `N = 11..18`.

## 1. Byte-Grid Representation (`code/gitter.py`)

An `N`-pass MD2 compression of a 16-byte block `M` from chaining value `H` operates on a
`(N + 1) x 48` byte grid `x[r][k]` (`0 <= r <= N`, `0 <= k < 48`):

- Row `0`: `x[0][0..15] = H`, `x[0][16..31] = M`, `x[0][32..47] = H ^ M` (16 linear
  coupling relations `x[0][16+i] ^ x[0][32+i] = H[i]`).
- Each pass `r = 0..N-1` updates columns `k = 0..47` sequentially:
  ```text
  x[r+1][k] = x[r][k] ^ S[prev]
  ```
  where `prev = x[r+1][k-1]` for `k >= 1`, `prev = 0` for `(r, k) = (0, 0)`, and
  `prev = (x[r][47] + (r - 1)) mod 256` for `k = 0, r >= 1`.
- Because `S` is a bijection on `0..255`, knowing any two of the three cells in a relation
  uniquely determines the third (`derive_stmt` in `code/gen_c.py`); knowing all three yields
  a 1-byte check (`resid_expr`).
- Public cells are `x[0][0..15] = H` and `x[N][0..15] = target`.

For `N <= 16`, propagating the public cells determines the entire left `16`-column block
and the `t`-column (`k = 47`) without guessing, leaving `17 - N` public consistency checks
(so only a `2^{-8(17-N)}` fraction of targets is reachable). At `N = 17` every target is
reachable. At `N = 18` one byte of the `t`-column (`x[1][47]`) remains free and is iterated
as an outer `2^8` loop.

## 2. Measured Preimages (`N = 2..6`, `code/lauf.py` & `code/md2_n6.c`)

For `N = 2..5`, `code/lauf.py` fixes `17 - N` message bytes (`F = 0 .. 16 - N`) to random
values and runs a compiled depth-first search over the remaining `N - 1` message bytes
(`cost = 2^{8(N-1)}`), checking every candidate against the independent RFC 1319 reference
(`verifiers/md2.py`) and a 1-bit flip negative control in fresh subprocesses.

For **`N = 6` (`33.33%`, `2^{40}` domain)**, `code/md2_n6.c` replaces naive DFS over
`M[11..15]` (65 S-box lookups per candidate) with an exact **diagonal variable change**:
`u1 = x[1][42], u2 = x[2][41], u3 = x[3][40], u4 = x[4][39], v = x[5][27]`.
Walking left across the 11 fixed columns `42..32` hoists 44 of the 55 column lookups outside
the innermost loop (Row 1 once per `2^{32}`, Row 2 per `2^{24}`, Row 3 per `2^{16}`, Row 4 per
`2^8`). Inside the innermost loop over `v = x[5][27]`, `M[11] = v ^ const`, `M[12] = r4[28] ^ T_m12[v]`,
and the first two Row-1 right steps precompute into 256-byte tables, leaving only **9 S-box lookups
per candidate** (6 staircase + 3 Row-1 t-column check), vectorized 16-wide via ARM64 NEON
`vqtbl4q_u8` (`5.50–5.57 B/s` on 8T Apple M1 Max; solves 3/3 `seed=20261008` targets in
`4.92 s, 145.88 s, 170.52 s`).

## 3. Indirect Partial Matching (`mitm_eval_sep` / `sep_closure`)

In a meet-in-the-middle split (`L` guesses `GL`, `R` guesses `GR`):

1. **Direct matching (`mitm_eval`):** Only cells known purely by `L` (`kL`) or purely by `R`
   (`kR`), plus relations entirely inside `kL | kR`, enter the matching key.
2. **Indirect matching (`mitm_eval_sep`):** After `L` and `R` close separately, some cells
   are linear combinations `f_L ^ f_R` ("separable"):
   - Whenever a relation has two known cells (one possibly separable) and its **S-box input
     cell is pure** (entirely in `kL` or `kR` or public), the third cell is derived in
     separable form `f'_L ^ f'_R` (provided it is not itself used as an S-box input later).
   - Any relation whose S-box input is pure and whose three cells are all known (possibly
     separable) contributes an extra matching equation `expr_L = expr_R` to the MITM key.
   This follows the Aoki–Sasaki indirect partial matching principle.

### Cost Table in the Planning Model (`code/familie.py`, `log_256` bytes)

| `N` | Simple DFS | Direct MITM (`mitm_eval`) | Indirect MITM (`mitm_eval_sep`) |
|---:|---:|---:|---:|
| 2–10 | `2^{8(N-1)}` | `2^{8(N-1)}` | `2^{8(N-1)}` |
| 11 / 12 | `2^80` / `2^88` | `2^72` | `2^72` |
| 13 | `2^96` | `2^80` | `2^72` |
| 14 / 15 | `2^104` / `2^112` | `2^80` | `2^80` |
| 16 | `2^120` | `2^88` | `2^80` |
| 17 | `2^128` | `2^88` | `2^88` |
| **18 (full, fixed CV)** | — | `2^96` (Muller 2004: `2^95`) | **`2^88`** (`2^80` memory) |

### Full-MD2 Design `(6, 4, 0)`

- **Outer loop (`o = 1`):** `x[1][47]` (`2^8` iterations).
- **`L` list (`gL = 10`):** guesses `a_0..a_5` (`x[0][16..21]`) and row-1 cells `x[1][22..25]`.
- **`R` list (`gR = 10`):** guesses `a_6..a_{15}` (`x[0][22..31]`).
- **Matching:** Direct matching yields 9 matching equations (`eMatch = 11`, `2^96` total).
  Indirect matching derives 12 separable cells and gains **1 additional separable matching
  equation** (`match = 10`, `eMatch = 10`), giving `2^8 * (2^80 + 2^80 + 2^80) ≈ 2^{89.6}`
  work (`2^88` class) and `2^80` list memory.
- Local single-move search (`code/lokal18.py`) finds no cheaper design from `(6, 4, 0)`, and
  reducing memory via extra outer loops reverts to `2^96` (`code/sa18.py`).

## 4. Verification of the Counting Model

1. **Width-4 `MD2-4` (`N = 6`, `code/pruef_breite.py`):**
   Model predicts `eMatch = 3` (direct) vs `2` (indirect) for design `(2, 0, 0)`. Measured
   compiled-C hit rates are `3.000` (direct) vs `1.999–2.000` (indirect), and full outer
   enumeration solves 2/2 targets (recovering the source block plus a second solution).
2. **Planted `N = 18` sub-instances (`code/pruef18.py`):**
   With `3 + 3` free guess bytes and all other guess bytes planted to true values across 20
   source blocks: direct matching produces 24 false matches (predicted 1/run), while indirect
   matching produces 0 false matches (predicted `2^{-8}`/run), builds `2^16`-entry L-tables,
   and recovers 20/20 source blocks. `code/diag_rang.py` checked rank independence across
   `2^19` R-assignments.
