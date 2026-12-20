# Preimages for Step-Reduced MD4

Verified preimages for step-reduced MD4 across three distinct settings:
1. **1-block unpadded compression (`md4-compress`, 64 B):** 17–45 steps (93.75% of 48 steps).
2. **1-block padded full hash (`padded_full_hash`, 55 B, RFC 1320):** 40 steps (83.33% of 48 steps).
3. **2-block padded full hash (`padded_full_hash`, 119 B, RFC 1320):** 35, 40, 44, and 45 steps (93.75% of 48 steps).

Included are standalone portable C11/NEON solvers and zero-dependency verification:

```bash
python3 -B ../../verify.py --family md4   # RFC 1320 vectors + all 149 MD4 preimages + neg controls
python3 -B solve.py --self-test           # builds solver/md4_solve and runs self-tests
make -C solver test                       # runs md4_solve, md4_n40, md4_1blk_padded_n40, md4_g44w, md4_padded_n44, md4_g45w, and md4_padded_n45 self-tests
```

---

## Unified Apple M1 Max Benchmark (`5/5` Identical `SHA-256` Targets `iacr-2026-bench-0..4`)

| Setting | Steps | Primary C11 Solver | Threads | Solved | Median CPU Time (Min–Max) |
|---|---:|---|---:|---:|---|
| 1-block unpadded (`64 B`) | 39 / 48 | [`solver/solver_n36_39.c`](solver/solver_n36_39.c) | 8T | **5 / 5** | **`2.63 s` med** (`0.48–5.47 s`) |
| 1-block unpadded (`64 B`) | 40 / 48 | [`solver/md4_n40.c`](solver/md4_n40.c) (`G40W`) | 8T | **5 / 5** | **`1.17 s` med** (`0.04–8.12 s`) |
| 1-block unpadded (`64 B`) | 41–43 / 48 | [`solver/md4_g44w.c`](solver/md4_g44w.c) (`G44W`) | 8T | **15 / 15** | **`1.59 s`, `1.96 s`, `3.82 s` med** |
| 1-block unpadded (`64 B`) | **44 / 48** | [`solver/md4_g44w.c`](solver/md4_g44w.c) (`phys` / `roll`) | 8T | **5 / 5** + **5 / 5** | **`1.42 s` / `2.99 s` med** |
| 1-block unpadded (`64 B`) | **45 / 48** | [`solver/md4_g45w.c`](solver/md4_g45w.c) (`G45W-MITM`) | 8T | **5 / 5** | **`104.48 s` med** (`68.99–411.06 s`) |
| 1-block padded (`55 B`) | **40 / 48** | [`solver/md4_1blk_padded_n40.c`](solver/md4_1blk_padded_n40.c) | 8T | **5 / 5** | **`142.49 s` med** (`11.49–297.78 s`) |
| 2-block padded (`119 B`) | 40 / 48 | [`solver/md4_padded_n44.c`](solver/md4_padded_n44.c) | 8T | **5 / 5** | **`458.42 s` med** (`34.93–654.63 s`) |
| 2-block padded (`119 B`) | **44 / 48** | [`solver/md4_padded_n44.c`](solver/md4_padded_n44.c) | 8T | **5 / 5** | **`264.00 s` med** (`156.71–501.06 s`) |
| 2-block padded (`119 B`) | **45 / 48** | [`solver/md4_padded_n45.c`](solver/md4_padded_n45.c) | 8T | **5 / 5** | **`322.35 s` med** (`122.16–571.55 s`) |

---

## Summary of Results

### 1. 1-Block Unpadded Compression (`md4-compress`, 64 B, 17–45 Steps)

One raw 64-byte block, standard MD4 IV (`0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476`),
no padding, no feed-forward for `physical_no_feedforward` (plus `rolling_with_feedforward` witnesses at `N = 45`; see
[Target Conventions](#target-conventions) below; at `N = 40` and `N = 44`, `N % 4 == 0`, so physical and
rolling register layouts coincide).

| Steps | Targets solved | Blocks in `preimages.json` | Target origin | Method |
|---|---:|---:|---|---|
| 17–29 | 1 per step | 13 | Reachable (`seed=20260830`) | Bit-exact SAT (CaDiCaL 1.5.3) |
| 30 | 1 | 1 | Reachable (`seed=20260830`) | Bit-exact SAT (CaDiCaL 1.0.3) |
| 31 | 1 | 1 | Reachable (`seed=20260830`) | 15-pivot Q-state AIG bit-lift (Kissat 4.0.4) |
| **32** | **3 / 3** | 5 | Uniform 128-bit (`Random(202609270432 + 1000*t)`) | Register group `Q12..26 = Q28` + exact 1-word sweep (`Q27`) |
| **33** | 1 | 5 | Uniform 128-bit (`Random(202609270833)`) | Register group `Q12..26 = Q29` + exact 1-word sweep (`Q27`) |
| **34** | 1 | 1 | Uniform 128-bit (`Random(202609270834)`) | Register group `Q12..26 = Q31` + 4-word reduced CNF (CaDiCaL) |
| **35** | 1 | 1 | Uniform 128-bit (`Random(202609270835)`) | `Q12..25 = 0`, `Q26 = 0x729b05a0` + exact 1-word sweep (`Q27`) |
| **36** | 1 | 1 | Uniform 128-bit (`Random(202609270836)`) | Shifted group `M+4 = c` (`Q16..30 = 0x00000001`) + borrow bit-DP (`Q31` sweep) |
| **37** | 1 | 1 | Uniform 128-bit (`Random(202609270837)`) | Shifted group `M+4 = c` (`Q16..30 = 0x00000001`) + borrow bit-DP (`Q31` sweep) |
| **38** | 1 | 1 | Uniform 128-bit (`Random(202609270838)`) | Shifted group `M+4 = c` (`Q16..30 = 0x3c6ef373`) + borrow bit-DP (`Q31` sweep) |
| **39** | **20 / 20** (+1 seeded) | 1 | Uniform 128-bit (`Random(202609270839)`, 20 random `Random(202612130039 + i)`) | Shifted group `M+4 = c` + 5-step Kogge–Stone borrow bit-DP (`Q31` sweep, NEON) |
| **40** | **4 / 4** (+9 `rolling_with_feedforward`) | **4** | Random `SHA-256`-derived 128-bit (`md4-phys-n40-0..3`) | Round-1 10-binding family `G40W` (`solver/md4_n40.c`, `2^32.0` sweep, `0.025–4.740 s` 8T) |
| **44** | **5 / 5** (+5 `rolling_with_feedforward`) | **5** | Canonical zero + 4 random `SHA-256` (`md4_44_phys_target_1..4`) | Round-1 11-binding family `G44W` (`solver/md4_g44w.c`, NEON, `2^32.0` sweep, `0.356–3.325 s` 8T) |
| **45** | **5 / 5** (`3` phys + `2` roll) | **5** | Canonical zero + 4 random `SHA-256` (`md4-g45w-{phys,roll}-{0,1}`) | `G45W-MITM` step-28 bucketed MITM (`solver/md4_g45w.c`, NEON, `18.06–333.07 s` 8T) |

### Comparison at 39–45 Steps (`md4-compress`)

| Work | Steps | Method / Solver | Targets | Solve Rate | Avg / Median Time | Max Time |
|---|---:|---|---|---:|---:|---:|
| Semenov et al. (LMCS 2020, Table 8, `rho_1`) | 39 | MiniSAT 2.2 (SAT, CPU) | 500 random 128-bit | 65% | 12 s mean | 80 s |
| Semenov et al. (LMCS 2020, Table 8, `rho_2`) | 39 | MiniSAT 2.2 (SAT, CPU) | 500 random 128-bit | 75% | 46 s mean | 250 s |
| **This repository (`solver_n36_39.c`)** | 39 | Algebraic `M+4=c` + Kogge–Stone bit-DP (C11 + NEON, Apple M1 Max, 8T) | 20 random 128-bit | **100% (20/20)** | **5.96 s mean / 4.56 s median** | **28.55 s** |
| **This repository (`md4_n40.c`)** | **40** | Round-1 10-binding family `G40W` (`2^32.0` sweep, C11, Apple M1 Max, 8T) | 4 random 128-bit (`phys`) | **100% (4/4)** | **2.36 s mean / 2.34 s median** | **4.74 s** |
| **This repository (`md4_g44w.c`)** | **44** | Round-1 11-binding family `G44W` (`2^32.0` sweep, C11 + NEON, Apple M1 Max, 8T) | 4 random 128-bit (`phys`) | **100% (4/4)** | **2.03 s mean / 2.21 s median** | **3.33 s** |
| **This repository (`md4_g45w.c`)** | **45** | `G45W-MITM` step-28 bucketed MITM (C11 + NEON, Apple M1 Max, 8T) | 5 (`1` zero + `4` random) | **100% (5/5)** | **167.5 s mean / 132.9 s median** | **333.1 s** |

### Standalone C11 Solvers (`N = 32, 33, 35, 36..45`)

[`solve.py`](solve.py) compiles [`solver/`](solver/) automatically (`-O3 -Wall -Wextra -Wpedantic -std=c11 -pthread`, zero external dependencies) and verifies every recovered block against [`verifiers.md4`](../../verifiers/md4.py) (including `N +- 1` and 1-bit-flip negative controls; `--mode physical|rolling` is supported for `N = 36..39`):

```bash
python3 -B solve.py --threads 3 --steps 32 3758cdda792621e95566ba7ee1d2ca9c
python3 -B solve.py --threads 3 --steps 33 9aa0e6df37a5442955216c1136adf830
python3 -B solve.py --threads 3 --steps 35 3654c3f2f541d348b892b58fafbd8b52
python3 -B solve.py --threads 3 --steps 39 b72233e2e8acad8cfef6ea69f736b5e0 --mode physical
```

For **40–45-step MD4** (`solver/md4_g44w` for `N = 40..44` compression, `solver/md4_g45w` for `N = 45` compression, `solver/md4_1blk_padded_n40` for `N = 40` 55-byte 1-block padded full hash, `solver/md4_padded_n44` for `N = 40..44` 119-byte 2-block padded full hash, `solver/md4_padded_n45` for `N = 45` 119-byte 2-block padded full hash, and `solver/md4_n40` for `N = 40`):

```bash
make -C solver all test
./solver/md4_g44w 44 physical 7144f953125938380e55732998ce9713 8 1
./solver/md4_g45w physical ef5f03abacb177b9a78404f6af40f1ac 8 3 8
./solver/md4_g45w rolling  70e7ffe80d58d98056a743a82721fb28 8 3 8
./solver/md4_1blk_padded_n40 60c9c6413732a5d56bae6f57d9a5e965 8 0
./solver/md4_padded_n44 44 979fa0778ba9c80c7c301b3ec3e57c60 8 3 16
./solver/md4_padded_n45 8b8b8866f5d96537f3149455eeba6518 8 4 16
```

### 2. 1-Block Padded Full Hash (`padded_full_hash`, 55 B, 40 Steps)

| Steps | Message length | Target (`target_hex`) | Convention | Origin / measured time |
|---|---:|---|---|---|
| **40** | 55 bytes (1 block) | `60c9c6413732a5d56bae6f57d9a5e965` | `rolling_with_feedforward` (`= physical`) | Random `SHA-256` target `md4-1blk-padded-n40-0` (`md4_1blk_padded_n40.c` NEON, 8T: **`72.274 s`**, `6.14B/s`) |
| **40** | 55 bytes (1 block) | `b0b4ac07cd807493a0b8659f72b300ef` | `rolling_with_feedforward` (`= physical`) | Random `SHA-256` target `md4-1blk-padded-n40-1` (`md4_1blk_padded_n40.c` NEON, 8T: **`224.450 s`**, `6.21B/s`) |
| **40** | 55 bytes (1 block) | `2c4798b894fca899884245cc88bc84da` | `rolling_with_feedforward` (`= physical`) | Random `SHA-256` target `md4-1blk-padded-n40-2` (`md4_1blk_padded_n40.c` NEON, 8T: **`126.006 s`**, `6.17B/s`) |

### 3. 2-Block Padded Full Hash (`padded_full_hash`, 119 B, 35, 40, 44, and 45 Steps)

| Steps | Message length | Target (`target_hex`) | Convention | Origin / measured time |
|---|---:|---|---|---|
| **35** | 119 bytes (2 blocks) | `1b3369935496ee904dec4eed88dbd35b` | `rolling_with_feedforward` | Deterministic target 0 (`469.64 s`, `1.68e9` counted work) |
| **40** | 119 bytes (2 blocks) | `fa3784d9826a66a26675838b630fa423` | `rolling_with_feedforward` | Random `SHA-256` target `md4-padded-n40-0` (`md4_n40.c` NEON, 8T: **`35.645 s`**, `6.15B/s`) |
| **40** | 119 bytes (2 blocks) | `e8b031427b7a4a86dc504146c1a08360` | `rolling_with_feedforward` | Random `SHA-256` target `md4-padded-n40-1` (`md4_n40.c` NEON, 6T: **`82.314 s`**, `5.40B/s`) |
| **44** | 119 bytes (2 blocks) | `979fa0778ba9c80c7c301b3ec3e57c60` | `rolling_with_feedforward` | Random `SHA-256` target `md4-padded-n44-20261218-0` (`md4_padded_n44.c` NEON, 8T: **`158.031 s`**) |
| **44** | 119 bytes (2 blocks) | `d55fa6dd2cb4beb03614b149a1806989` | `rolling_with_feedforward` | Random `SHA-256` target `md4-padded-n44-20261218-1` (`md4_padded_n44.c` NEON, 8T: **`107.222 s`**) |
| **44** | 119 bytes (2 blocks) | `81f707cc3776209ff3ccdec915f609cb` | `rolling_with_feedforward` | Random `SHA-256` target `md4-padded-n44-20261218-2` (`md4_padded_n44.c` NEON, 8T: **`80.159 s`**) |
| **45** | 119 bytes (2 blocks) | `8b8b8866f5d96537f3149455eeba6518` | `rolling_with_feedforward` | Random `SHA-256` target `md4-padded-n45-0` (`md4_padded_n45.c` NEON, 8T: **`298.123 s`**) |
| **45** | 119 bytes (2 blocks) | `796c16df7f1e48288cad97add20cdfa7` | `rolling_with_feedforward` | Random `SHA-256` target `md4-padded-n45-1` (`md4_padded_n45.c` NEON, 8T: **`187.605 s`**) |
| **45** | 119 bytes (2 blocks) | `3f7b9cbf52a209777f706d7dd55748c5` | `rolling_with_feedforward` | Random `SHA-256` target `md4-padded-n45-2` (`md4_padded_n45.c` NEON, 8T: **`580.164 s`**) |

---

## Target Conventions

When MD4 is truncated to `N` steps (`N < 48`), two conventions exist depending on whether registers stay in their **physical RFC 1320 slots** or **rotate at every step**, and whether **feed-forward** is added. Both agree at `N = 48` (and whenever `N % 4 == 0` for register ordering, including `N = 40`):

1. **`physical_no_feedforward`** (`preimages.json`):
   - One raw 64-byte block, no padding, no feed-forward.
   - Step `i` (`0 <= i < N`) writes physical register `A` (`i % 4 == 0`), `D` (`1`), `C` (`2`), or `B` (`3`).
   - At `N = 35` (`35 % 4 == 3`), `(A, B, C, D) = (Q_{32}, Q_{31}, Q_{34}, Q_{33})`.
   - At `N = 39` (`39 % 4 == 3`), `(A, B, C, D) = (Q_{36}, Q_{35}, Q_{38}, Q_{37})`.
   - At `N = 40` (`40 % 4 == 0`), `(A, B, C, D) = (Q_{36}, Q_{39}, Q_{38}, Q_{37})`.
2. **`rolling_with_feedforward`** (`padded_preimages.json`):
   - Standard RFC 1320 Merkle–Damgård padding (`0x80`, zero bytes, 64-bit little-endian bit length) and standard IV.
   - Every compression uses rolling updates `(a, d, c, b) = (d, c, b, t)` and adds feed-forward after every block (`(Q_{N-4}, Q_{N-1}, Q_{N-2}, Q_{N-3})`).

---

## Files

- [`METHOD.md`](METHOD.md) — algebraic derivation (`M = anchor`, `M+4 = c` + Kogge–Stone borrow bit-DP, `G40W`, `G44W`, `G44W-PAD` 119B padded `N = 40..44`, `G45W-MITM` compression `N = 45`, `G45W-PAD` 119B padded `N = 45`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — reproducible timings, throughput, and `MD4-39`..`MD4-45` evaluations
- [`solve.py`](solve.py) — CLI wrapper for standalone N32/N33/N35 and N36–N39 C11 solvers
- [`solver/`](solver/) — standalone portable C11/NEON solvers (`Makefile`, `main.c`, `md4_ref.c`, `solver_n{32,33,35}.c`, `solver_n36_39.c`, `md4_n40.c`, `md4_g44w.c`, `md4_padded_n44.c`, `md4_g45w.c`, `md4_padded_n45.c`)
- [`genomes/`](genomes/) — binding definitions for N32–N35 compression
- [`preimages.json`](preimages.json) — 45 verified compression-function preimages (N17–N45)
- [`padded_preimages.json`](padded_preimages.json) — 9 verified 119-byte padded preimages (N35, N40, N44, N45)
