# Benchmarks: Portable C11 Step-Reduced MD4 Solvers (N32–N45)

Standalone C11 (`-O3 -Wall -Wextra -Wpedantic -std=c11 -pthread`, optional ARM64 NEON
acceleration for `N = 36..45`) solvers for `physical_no_feedforward`,
`rolling_with_feedforward`, and 119-byte 2-block `padded_full_hash` MD4 targets with standard IV.

## Algebraic Structure

All three solvers exploit the periodic 12-register binding family from `METHOD.md`,
leaving a single 32-bit free word `Q27` ($2^{32}$ domain, Poisson(1) expected hits per
fixed family/anchor, ~63.2% hit probability per $2^{32}$ sweep):

| Steps | Target registers | Binding family | Fixed before sweep | Swept word | Reconstructed words |
|---:|---|---|---|---|---|
| **32** | `(Q28, Q31, Q30, Q29)` | `Q12..14, Q16..18, Q20..22, Q24..26 = Q28` | `W0..W10`, `Q0..Q10` | `Q27` | `W11..W15`, `Q11, Q15, Q19, Q23` |
| **33** | `(Q32, Q31, Q30, Q29)` | `Q12..14, Q16..18, Q20..22, Q24..26 = Q29` | `W0..W6, W8..W10`, `Q0..Q6, Q28` | `Q27` | `W7, W11..W15`, `Q7..Q11, Q15, Q19, Q23` |
| **35** | `(Q32, Q31, Q34, Q33)` | `Q12..14, Q16..18, Q20..22, Q24..25 = 0`, `Q26 = anchor` | `W0..W2, W4..W6, W8..W10`, `Q0..Q2, Q28..Q30` | `Q27` | `W3, W7, W11..W15`, `Q3..Q11, Q15, Q19, Q23` |

For N35, `solve.py` defaults `--anchor` to `0x729b05a0` (`genomes/n35_single_anchor_v01.toml`)
and automatically tries deterministic fallback anchors (up to `--max-anchors 16`) if
the initial anchor has zero solutions in its $2^{32}$ domain.

## Measured Full-Domain Sweeps ($2^{32}$ Evaluations)

Measured on Apple M1 Max (10 CPUs: 8P + 2E, Apple clang 21.0.0, `-O3 -std=c11 -pthread`,
`--all` flag sweeping all `4,294,967,296` values of `Q27`):

| Steps | Target (`target_hex`) | Threads | Hits | Wall time (s) | Throughput |
|---:|---|---:|---:|---:|---:|
| 32 | `3758cdda792621e95566ba7ee1d2ca9c` | 1 | 1 | 4.383 | 980.02 M/s |
| 32 | `3758cdda792621e95566ba7ee1d2ca9c` | 8 | 1 | 0.889 | 4828.99 M/s |
| 32 | `3758cdda792621e95566ba7ee1d2ca9c` | 10 | 1 | 0.704 | 6104.61 M/s |
| 33 | `9aa0e6df37a5442955216c1136adf830` | 1 | 5 | 7.394 | 580.91 M/s |
| 33 | `9aa0e6df37a5442955216c1136adf830` | 8 | 5 | 1.442 | 2978.89 M/s |
| 33 | `9aa0e6df37a5442955216c1136adf830` | 10 | 5 | 1.404 | 3058.52 M/s |
| 35 | `3654c3f2f541d348b892b58fafbd8b52` | 1 | 1 | 11.653 | 368.58 M/s |
| 35 | `3654c3f2f541d348b892b58fafbd8b52` | 8 | 1 | 2.265 | 1896.10 M/s |
| 35 | `3654c3f2f541d348b892b58fafbd8b52` | 10 | 1 | 2.142 | 2005.13 M/s |

## First-Hit Solve Times (`solve.py`, 10 Threads)

Stopping on the first verified preimage (`evals` stops at the chunk containing the hit):

| Steps | Target (`target_hex`) | Origin | `q27` | Anchor | Evals | Wall time (s) |
|---:|---|---|---|---|---:|---:|
| 32 | `3758cdda792621e95566ba7ee1d2ca9c` | `Random(202609270432)` | `0xe0d98693` | — | 3,776,970,752 | 0.7076 |
| 33 | `9aa0e6df37a5442955216c1136adf830` | `Random(202609270833)` | `0x5ec6338e` | — | 1,593,835,520 | 0.4890 |
| 35 | `3654c3f2f541d348b892b58fafbd8b52` | `Random(202609270835)` | `0x07877b3d` | `0x729b05a0` | 130,023,424 | 0.0786 |
| 32 | `cca1881fcfc48d27b5d7a69528eccabf` | `Random(2026121520)` | — | — | 90,177,536 | 0.0199 |
| 33 | `7bba88411b31c20b02a31e549040e40e` | `Random(2026121530)` | — | — | 3,483,369,472 | 1.2262 |
| 35 | `574933abc097e063e0c16299d9d660db` | `Random(2026121550)` | — | `0x729b05a0` | 817,889,280 | 0.3565 |

All recovered blocks were independently verified with `verify.py --steps <N> --block <hex> --target <target>`
(including `N ± 1` step and 1-bit-flip negative controls).

## `N = 36..39` Algebraic + Bit-DP C11 / NEON Solver (`solver_n36_39.c`)

Uses the shifted periodic group `M+4 = c` (`Q16..18, Q20..22, Q24..26, Q28..30 = c`) with a
branchless 5-step Kogge–Stone borrow feasibility filter on `(Q15, Q13)` and vectorized
`Q27 + W15 == ROTR(Q31, 13) - c - K2` verification (`METHOD.md`). Each anchor `c` sweeps
`2^{32}` values of `Q31` (~63.2% hit probability per anchor); `solve.py` retries across
deterministic fallback anchors (`c = 0x00000000`, `0x3c6ef372`, `0x9e3779b9`, `0xdaa66d2b`,
`...`) until a target hits.

### 20-Target Random Benchmark (`N = 39`, `physical_no_feedforward`)

Measured on Apple M1 Max (`arm64`, 8 threads, uniform 128-bit targets `Random(202612130039 + i)`
for `i = 0..19`; run while background research tasks shared CPU headroom):

- **Solved:** **20 / 20 (100.0%)**
- **Min:** `0.5141 s`
- **Median:** `4.5565 s`
- **Mean:** `5.9612 s`
- **Max:** `28.5456 s` (longest multi-anchor tail at `anchor = 0xdaa66d2b`)
- **Throughput range:** `422.48 M` to `737.98 M Q31/s`

First 5 targets re-measured single-threaded (`1T`) on the same host:
- **Solved:** **5 / 5 (100.0%)**
- **Min:** `0.2472 s` · **Median:** `31.6207 s` · **Mean:** `40.3086 s` · **Max:** `104.1387 s` (`99.45 M–157.76 M Q31/s`)

### Reference Comparison at `N = 39` (`md4-compress`)

| Solver / Work | Hardware / Threads | Target Set | Solve Rate | Avg / Median | Max |
|---|---|---|---:|---:|---:|
| Semenov et al. (LMCS 2020, Table 8, `rho_1` / MiniSAT 2.2) | CPU | 500 random 128-bit | 65% | 12 s mean | 80 s |
| Semenov et al. (LMCS 2020, Table 8, `rho_2` / MiniSAT 2.2) | CPU | 500 random 128-bit | 75% | 46 s mean | 250 s |
| **This repo (`solver/solver_n36_39.c`, NEON, `M+4=c`)** | Apple M1 Max (8T) | 20 random 128-bit | **100% (20/20)** | **5.96 s mean / 4.56 s median** | **28.55 s** |

### Preimages Added to `preimages.json` (`N = 36..39`, 4 Threads, `Random(202609270800 + N)`)

| Steps | Target (`target_hex`) | `q31` | Anchor | Evals | Wall time (s, 4T) | Rate (`M Q31/s`) |
|---:|---|---|---|---|---:|---:|
| **36** | `c3070a15b6c5a03076121ebacafedbd4` | `0xa80b934e` | `0x00000001` | `2,634,650,440` | 6.2057 | 424.55 |
| **37** | `c2606667439fc9301e03a00c896cc7a1` | `0xeed2c277` | `0x00000001` | `3,134,964,336` | 17.1813 | 182.46 |
| **38** | `88d2aaeac1330309e7170693c26aab30` | `0x8d21e405` | `0x3c6ef373` | `9,503,106,048` | 56.0853 | 169.44 |
| **39** | `b72233e2e8acad8cfef6ea69f736b5e0` | `0x55e17c3f` | `0x00000001` | `1,475,116,088` | 7.1951 | 205.02 |

All 4 `preimages.json` blocks were verified with `verify.py` (including `N ± 1` and 1-bit-flip
negative controls). Four additional `rolling_with_feedforward` targets (`N = 36..39`) also
solved on 8T in `0.5038 s`–`7.4005 s` and passed `verify.py --convention rolling_with_feedforward`.

## `N = 40` Compression & 2-Block Padded Full Hash (`solver/md4_n40.c`, `G40W`)

Uses the 10-binding Round-1 family `G40W` (`METHOD.md`), fixing all 8 even message words
used in Round-3 steps `32..39` so `Q35..Q28` peel backwards deterministically from the target.

### `N = 40` Compression (`md4-compress`, `physical_no_feedforward`, Apple M1 Max 8T)

Random `SHA-256`-derived 128-bit targets (`md4-phys-n40-0..3`), `2^{32.0}` work per sweep:

| Target label | Target (`target_hex`) | Threads | Wall time (s) | Status |
|---|---|---:|---:|---|
| `md4-phys-n40-0` | `a079c1d444455fe6a260894a219779b4` | 8 | **0.025** | Verified (`preimages.json`) |
| `md4-phys-n40-1` | `ede0dcecfc67f9bbdf47e61017decbe4` | 8 | **1.699** | Verified (`preimages.json`) |
| `md4-phys-n40-2` | `fc6f6af9bc87c60cd89a63ee49c12d64` | 8 | **2.984** | Verified (`preimages.json`) |
| `md4-phys-n40-3` | `7abd2948b1764e4093ee2e60b1995d63` | 8 | **4.740** | Verified (`preimages.json`) |

- **Solved:** **4 / 4 (100%)** (`0.025 s` min, `2.342 s` median, `2.362 s` mean, `4.740 s` max).
- Under `rolling_with_feedforward` (same register layout at `N = 40`), 9 additional targets
  (4 blind + 1 canonical + 4 random) also solved on Apple M1 Max 4T in `1.2–15.9 s` (`4.26 s`
  median on the 4 blind targets).

### `N = 40` Padded Full Hash (`padded_full_hash`, 119 B 2-block, ARM64 NEON)

Adding `Q1_10 = 0`, `Q1_14 = ROTL(951, 11) = 0x001db800` (`W14 = 952`), and `W15 = 0` in
Block 1 reduces 119-byte 40-step padded MD4 to a 4-lane NEON inner sweep over `Q13` with
`(W13 >> 24) == 0x80` early filtering (`2^{40}` work):

| Target label | Target (`target_hex`) | Threads | Wall time (s) | Throughput | Status |
|---|---|---:|---:|---:|---|
| `md4-padded-n40-0` | `fa3784d9826a66a26675838b630fa423` | 8 | **35.645** | `6.15 B/s` | Verified (`padded_preimages.json`) |
| `md4-padded-n40-1` | `e8b031427b7a4a86dc504146c1a08360` | 6 | **82.314** | `5.40 B/s` | Verified (`padded_preimages.json`) |

## `N = 44` Compression (`solver/md4_g44w.c`, `G44W`, `91.67%`)

Uses the 11-binding Round-1 family `G44W` (`METHOD.md`), fixing `{W0, W1, W2, W4, W5, W6, W8, W9, W10, W12, W13}` so Round-3 steps `43..40` (`W13, W5, W9, W1`) peel backwards deterministically to `Q36..Q39` (`2^{32.0}` work, zero subsolvers). Measured on Apple M1 Max (8T, ARM64 NEON):

### `N = 44` `physical_no_feedforward` (`preimages.json`)

| Target label | Target (`target_hex`) | Threads | Wall time (s) | Throughput | Status |
|---|---|---:|---:|---:|---|
| `canonical_zero` | `00000000000000000000000000000000` | 8 (scalar) | **31.501** | `0.26 B/s` | Verified (`preimages.json`) |
| `md4_44_phys_target_1` | `7144f953125938380e55732998ce9713` | 8 (NEON) | **0.356** | `1.36 B/s` | Verified (`preimages.json`) |
| `md4_44_phys_target_2` | `c856ea442aef2096901d038c75b8ddf4` | 8 (NEON) | **2.216** | `1.40 B/s` | Verified (`preimages.json`) |
| `md4_44_phys_target_3` | `66ede5526e4a6e6d79f24fe7807026f0` | 8 (NEON) | **2.214** | `1.38 B/s` | Verified (`preimages.json`) |
| `md4_44_phys_target_4` | `0da2d9646fee75884d2f2bf0d0e239f9` | 8 (NEON) | **3.325** | `1.31 B/s` | Verified (`preimages.json`) |

- **Random `SHA-256` batch (`physical_no_feedforward`):** **4 / 4 (100%)**, `0.356 s` min, **`2.215 s` median**, `2.028 s` mean, `3.325 s` max.
- **Additional `rolling_with_feedforward` batch at `N = 44` (Apple M1 Max 8T, NEON):** **4 / 4** random `SHA-256` targets solved in **`0.997 s, 1.338 s, 3.080 s, 7.041 s`** (`2.209 s` median, `1.02–1.17 B/s`), plus canonical all-zero in `4.787 s` scalar (all `5/5` verified via `verify.py --convention rolling_with_feedforward`).

## `N = 44` 2-Block Padded Full Hash (`solver/md4_padded_n44.c`, `G44W-PAD`, `91.67%`)

Measured on Apple M1 Max (8T, ARM64 NEON, `slice_bits = 3` = 8 slices, 119-byte 2-block RFC 1320 padded messages, `rolling_with_feedforward`):

| Target label | Target (`target_hex`) | Phase 1 (`M2`, s) | Phase 2 (`M1`, s) | Total Wall Time (s) | Status |
|---|---|---:|---:|---:|---|
| `md4-padded-n44-20261218-0` | `979fa0778ba9c80c7c301b3ec3e57c60` | 146.752 | 11.279 | **158.031** | Verified (`padded_preimages.json`) |
| `md4-padded-n44-20261218-1` | `d55fa6dd2cb4beb03614b149a1806989` | 102.804 | 4.417 | **107.222** | Verified (`padded_preimages.json`) |
| `md4-padded-n44-20261218-2` | `81f707cc3776209ff3ccdec915f609cb` | 78.566 | 1.593 | **80.159** | Verified (`padded_preimages.json`) |

- **Random `SHA-256` batch (`N = 44`, 119 B padded):** **3 / 3 (100%)**, `80.16 s` min, **`107.22 s` median**, `115.14 s` mean, `158.03 s` max.

## `N = 45` Compression (`solver/md4_g45w.c`, `G45W-MITM`, `93.75%`)

Measured on Apple M1 Max (8T, ARM64 NEON, `slice_bits = 3` = 8 slices, `10.01 GB` pre-allocated flat slabs, `~27.5 M` exact step-28 matches/s):

| Target label | Convention | Target (`target_hex`) | Matches | Wall Time (s) | Status |
|---|---|---|---:|---:|---|
| `canonical_zero` | `physical_no_feedforward` | `00000000000000000000000000000000` | `3.674 B` | **132.920** | Verified (`preimages.json`) |
| `md4-g45w-phys-0` | `physical_no_feedforward` | `ef5f03abacb177b9a78404f6af40f1ac` | `0.482 B` | **18.064** | Verified (`preimages.json`) |
| `md4-g45w-phys-1` | `physical_no_feedforward` | `58f625861fc90a37ca4fb1de02631ce3` | `9.001 B` | **333.069** | Verified (`preimages.json`) |
| `md4-g45w-roll-0` | `rolling_with_feedforward` | `70e7ffe80d58d98056a743a82721fb28` | `0.812 B` | **33.399** | Verified (`preimages.json`) |
| `md4-g45w-roll-1` | `rolling_with_feedforward` | `867408a84b60e461f1dd1d7347de2564` | `8.557 B` | **319.976** | Verified (`preimages.json`) |

- **All `N = 45` targets (`1` canonical + `4` random across both conventions):** **5 / 5 (100%)**, `18.06 s` min, **`132.92 s` median**, `167.49 s` mean, `333.07 s` max.

## `N = 45` 2-Block Padded Full Hash (`solver/md4_padded_n45.c`, `G45W-PAD` + `G45W-MITM`, `93.75%`)

Measured on Apple M1 Max (8T, ARM64 NEON, `slice_bits = 4` = 16 slices, 119-byte 2-block RFC 1320 padded messages, `rolling_with_feedforward`):

| Target label | Target (`target_hex`) | Phase 1 (`M2`, s) | Phase 2 (`M1`, s) | Total Wall Time (s) | Status |
|---|---|---:|---:|---:|---|
| `md4-padded-n45-0` | `8b8b8866f5d96537f3149455eeba6518` | 45.219 | 252.904 | **298.123** | Verified (`padded_preimages.json`) |
| `md4-padded-n45-1` | `796c16df7f1e48288cad97add20cdfa7` | 173.313 | 14.292 | **187.605** | Verified (`padded_preimages.json`) |
| `md4-padded-n45-2` | `3f7b9cbf52a209777f706d7dd55748c5` | 293.865 | 286.299 | **580.164** | Verified (`padded_preimages.json`) |

- **Random `SHA-256` batch (`N = 45`, 119 B padded):** **3 / 3 (100%)**, `187.61 s` min, **`298.12 s` median**, `355.30 s` mean, `580.16 s` max.

## `N = 40` 1-Block Padded Full Hash (`solver/md4_1blk_padded_n40.c`, `G40W-1BLK-PAD`, `83.33%`)

Measured on Apple M1 Max (8T, ARM64 NEON, `< 1 KB` RAM, 55-byte 1-block RFC 1320 padded messages; `rolling_with_feedforward` and `physical_with_feedforward` coincide at `N = 40`):

| Target label | Target (`target_hex`) | `c12` | Throughput | Wall Time (s) | Status |
|---|---|---|---:|---:|---|
| `md4-1blk-padded-n40-0` | `60c9c6413732a5d56bae6f57d9a5e965` | `dffbfeff` | `6.14 B/s` | **72.274** | Verified (`padded_preimages.json`) |
| `md4-1blk-padded-n40-1` | `b0b4ac07cd807493a0b8659f72b300ef` | `ee7fffff` | `6.21 B/s` | **224.450** | Verified (`padded_preimages.json`) |
| `md4-1blk-padded-n40-2` | `2c4798b894fca899884245cc88bc84da` | `ffdbf7ff` | `6.17 B/s` | **126.006** | Verified (`padded_preimages.json`) |

- **Random `SHA-256` batch (`N = 40`, 55 B 1-block padded):** **3 / 3 (100%)**, `72.27 s` min, **`126.01 s` median**, `140.91 s` mean, `224.45 s` max.
