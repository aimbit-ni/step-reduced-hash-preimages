# Preimages for Step-Reduced MD4: 17 to 40 Steps

Verified preimages for the step-reduced MD4 compression function (**17–40 steps**, up to **83.33%**)
and for step-reduced **padded full-hash MD4 up to 40 steps** (two-block, 119-byte messages),
together with standalone portable C11/NEON solvers and zero-dependency verification:

```bash
python3 -B ../../verify.py --family md4   # RFC 1320 vectors + all 38 MD4 preimages + neg controls
python3 -B solve.py --self-test           # builds solver/md4_solve + md4_n40 and runs self-tests
make -C solver test                       # runs both md4_solve and md4_n40 self-tests
```

---

## Summary of Results

### Compression Function (`md4-compress`, 17–40 Steps)

One raw 64-byte block, standard MD4 IV (`0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476`),
no padding, no feed-forward, physical `(A, B, C, D)` register order (see
[Target Conventions](#target-conventions) below; at `N = 40`, `40 % 4 == 0`, so physical and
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

### Comparison at 39–40 Steps (`md4-compress`)

| Work | Steps | Method / Solver | Targets | Solve Rate | Avg / Median Time | Max Time |
|---|---:|---|---|---:|---:|---:|
| Semenov et al. (LMCS 2020, Table 8, `rho_1`) | 39 | MiniSAT 2.2 (SAT, CPU) | 500 random 128-bit | 65% | 12 s mean | 80 s |
| Semenov et al. (LMCS 2020, Table 8, `rho_2`) | 39 | MiniSAT 2.2 (SAT, CPU) | 500 random 128-bit | 75% | 46 s mean | 250 s |
| **This repository (`solver_n36_39.c`)** | 39 | Algebraic `M+4=c` + Kogge–Stone bit-DP (C11 + NEON, Apple M1 Max, 8T) | 20 random 128-bit | **100% (20/20)** | **5.96 s mean / 4.56 s median** | **28.55 s** |
| **This repository (`md4_n40.c`)** | **40** | Round-1 10-binding family `G40W` (`2^32.0` sweep, C11, Apple M1 Max, 8T) | 4 random 128-bit (`phys`) | **100% (4/4)** | **2.36 s mean / 2.34 s median** | **4.74 s** |

### Standalone C11 Solvers (`N = 32, 33, 35, 36..40`)

[`solve.py`](solve.py) compiles [`solver/`](solver/) automatically (`-O3 -Wall -Wextra -Wpedantic -std=c11 -pthread`, zero external dependencies) and verifies every recovered block against [`verifiers.md4`](../../verifiers/md4.py) (including `N +- 1` and 1-bit-flip negative controls; `--mode physical|rolling` is supported for `N = 36..39`):

```bash
python3 -B solve.py --threads 3 --steps 32 3758cdda792621e95566ba7ee1d2ca9c
python3 -B solve.py --threads 3 --steps 33 9aa0e6df37a5442955216c1136adf830
python3 -B solve.py --threads 3 --steps 35 3654c3f2f541d348b892b58fafbd8b52
python3 -B solve.py --threads 3 --steps 39 b72233e2e8acad8cfef6ea69f736b5e0 --mode physical
```

For **40-step MD4** (both 64-byte compression and 119-byte 2-block padded full hash):

```bash
make -C solver all test
./solver/md4_n40 compress_phys 40 a079c1d444455fe6a260894a219779b4 8 60 1
./solver/md4_n40 padded119     40 fa3784d9826a66a26675838b630fa423 8 180 1
```

### Padded Full Hash (`padded_full_hash`, 35 and 40 Steps)

| Steps | Message length | Target (`target_hex`) | Convention | Origin / measured time |
|---|---:|---|---|---|
| **35** | 119 bytes (2 blocks) | `1b3369935496ee904dec4eed88dbd35b` | `rolling_with_feedforward` | Deterministic target 0 (`469.64 s`, `1.68e9` counted work) |
| **40** | 119 bytes (2 blocks) | `fa3784d9826a66a26675838b630fa423` | `rolling_with_feedforward` | Random `SHA-256` target `md4-padded-n40-0` (`md4_n40.c` NEON, 8T: **`35.645 s`**, `6.15B/s`) |
| **40** | 119 bytes (2 blocks) | `e8b031427b7a4a86dc504146c1a08360` | `rolling_with_feedforward` | Random `SHA-256` target `md4-padded-n40-1` (`md4_n40.c` NEON, 6T: **`82.314 s`**, `5.40B/s`) |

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

- [`METHOD.md`](METHOD.md) — algebraic derivation (`M = anchor`, `M+4 = c` + Kogge–Stone borrow bit-DP, `G40W` 10-binding Round-1 family, 2-block padded N35/N40)
- [`BENCHMARKS.md`](BENCHMARKS.md) — reproducible timings, throughput, and `MD4-39`/`MD4-40` evaluations
- [`solve.py`](solve.py) — CLI wrapper for standalone N32/N33/N35 and N36–N39 C11 solvers
- [`solver/`](solver/) — standalone portable C11/NEON solvers (`Makefile`, `main.c`, `md4_ref.c`, `solver_n{32,33,35}.c`, `solver_n36_39.c`, `md4_n40.c`)
- [`genomes/`](genomes/) — binding definitions for N32–N35 compression
- [`preimages.json`](preimages.json) — 35 verified compression-function preimages (N17–N40)
- [`padded_preimages.json`](padded_preimages.json) — 3 verified 119-byte padded preimages (N35, N40)
