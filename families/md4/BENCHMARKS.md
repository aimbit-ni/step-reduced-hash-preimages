# Benchmarks: Portable C11 Step-Reduced MD4 Solvers (N32–N39)

Standalone C11 (`-O3 -Wall -Wextra -Wpedantic -std=c11 -pthread`, ARM64 NEON
acceleration for `N = 36..39`) solvers for `physical_no_feedforward` and
`rolling_with_feedforward` MD4 compression targets with standard IV.

## Algebraic Structure (`N = 32, 33, 35`)

These three solvers exploit the periodic 12-register binding family from [`METHOD.md`](METHOD.md),
leaving a single 32-bit free word `Q27` (`2^32` domain, Poisson(1) expected hits per
fixed family/anchor, ~63.2% hit probability per `2^32` sweep):

| Steps | Target registers | Binding family | Fixed before sweep | Swept word | Reconstructed words |
|---:|---|---|---|---|---|
| **32** | `(Q28, Q31, Q30, Q29)` | `Q12..14, Q16..18, Q20..22, Q24..26 = Q28` | `W0..W10`, `Q0..Q10` | `Q27` | `W11..W15`, `Q11, Q15, Q19, Q23` |
| **33** | `(Q32, Q31, Q30, Q29)` | `Q12..14, Q16..18, Q20..22, Q24..26 = Q29` | `W0..W6, W8..W10`, `Q0..Q6, Q28` | `Q27` | `W7, W11..W15`, `Q7..Q11, Q15, Q19, Q23` |
| **35** | `(Q32, Q31, Q34, Q33)` | `Q12..14, Q16..18, Q20..22, Q24..25 = 0`, `Q26 = anchor` | `W0..W2, W4..W6, W8..W10`, `Q0..Q2, Q28..Q30` | `Q27` | `W3, W7, W11..W15`, `Q3..Q11, Q15, Q19, Q23` |

For N35, `solve.py` defaults `--anchor` to `0x729b05a0` (`genomes/n35_single_anchor_v01.toml`)
and tries deterministic fallback anchors (up to `--max-anchors 16`) if the initial anchor
has zero solutions in its `2^32` domain.

## Measured Full-Domain Sweeps (`2^32` Evaluations, `N = 32, 33, 35`)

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

| Steps | Target (`target_hex`) | Origin | `q27` | Anchor | Evals | Wall time (s) |
|---:|---|---|---|---|---:|---:|
| 32 | `3758cdda792621e95566ba7ee1d2ca9c` | `Random(202609270432)` | `0xe0d98693` | — | 3,776,970,752 | 0.7076 |
| 33 | `9aa0e6df37a5442955216c1136adf830` | `Random(202609270833)` | `0x5ec6338e` | — | 1,593,835,520 | 0.4890 |
| 35 | `3654c3f2f541d348b892b58fafbd8b52` | `Random(202609270835)` | `0x07877b3d` | `0x729b05a0` | 130,023,424 | 0.0786 |
| 32 | `cca1881fcfc48d27b5d7a69528eccabf` | `Random(2026121520)` | — | — | 90,177,536 | 0.0199 |
| 33 | `7bba88411b31c20b02a31e549040e40e` | `Random(2026121530)` | — | — | 3,483,369,472 | 1.2262 |
| 35 | `574933abc097e063e0c16299d9d660db` | `Random(2026121550)` | — | `0x729b05a0` | 817,889,280 | 0.3565 |

## `N = 36..39` Algebraic + Bit-DP C11 / NEON Solver (`solver_n36_39.c`)

Uses the shifted periodic group `M+4 = c` (`Q16..18, Q20..22, Q24..26, Q28..30 = c`) with a
branchless 5-step Kogge–Stone borrow feasibility filter on `(Q15, Q13)` and vectorized
`Q27 + W15 == ROTR(Q31, 13) - c - K2` verification.

### 20-Target Random Benchmark (`N = 39`, `physical_no_feedforward`)

Measured on Apple M1 Max (`arm64`, 8 threads, uniform 128-bit targets `Random(202612130039 + i)`
for `i = 0..19`):

- **Solved:** **20 / 20 (100.0%)**
- **Min:** `0.5141 s`
- **Median:** `4.5565 s` (`4.56 s`)
- **Mean:** `5.9612 s` (`5.96 s`)
- **Max:** `28.5456 s` (`28.55 s`, multi-anchor tail at `anchor = 0xdaa66d2b`)
- **Throughput range:** `422.48 M` to `737.98 M Q31/s`

First 5 targets re-measured single-threaded (`1T`) on the same host:
- **Solved:** **5 / 5 (100.0%)**
- **Min:** `0.2472 s` · **Median:** `31.6207 s` (`31.62 s`) · **Mean:** `40.3086 s` · **Max:** `104.1387 s` (`99.45 M–157.76 M Q31/s`)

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

Four additional `rolling_with_feedforward` targets (`N = 36..39`) also solved on 8T in `0.5038 s`–`7.4005 s`.
