# Preimages for Step-Reduced MD5

Verified preimages and standalone arbitrary-target solvers for step-reduced MD5 across four distinct settings:

1. **1-block unpadded (`md5-compress`, 64 B):** 29–33 steps (`37` entries in [`preimages.json`](preimages.json) + `90` replication blocks in [`replication/`](replication/)).
2. **2-block unpadded (`two_block_unpadded_compress`, 128 B):** 32–33 steps (`4` entries in [`two_block_preimages.json`](two_block_preimages.json), standalone C11 NEON/SSE4.1 solvers in [`solver/n32_2blk/`](solver/n32_2blk/) and [`solver/n33_2blk/`](solver/n33_2blk/)).
3. **1-block padded (`padded_full_hash`, 55 B):** 29–30 steps (`14` entries in [`padded_preimages.json`](padded_preimages.json), standalone C11/NEON solver [`solver/md5_1blk_padded_n30.c`](solver/md5_1blk_padded_n30.c)).
4. **2-block padded (`padded_full_hash`, 119 B):** 29–31 steps (`14` entries in [`padded_preimages.json`](padded_preimages.json), standalone C11/NEON solver [`solver/md5_2blk_padded_n31.c`](solver/md5_2blk_padded_n31.c)).

```bash
python3 -B ../../verify.py --family md5   # verifies RFC 1321 + Zaikin N29 + all 159 MD5 preimages
python3 -B solve.py                       # compiles and runs a 1-core 31-step solver (128 one-bits)
```

---

## Unified Apple M1 Max Benchmark (`5/5` Identical `SHA-256` Targets `iacr-2026-bench-0..4`)

| Setting | Steps | Primary C11 Solver | Threads | Solved | Median CPU Time (Min–Max) |
|---|---:|---|---:|---:|---|
| 1-block unpadded (`64 B`) | 29 / 64 | [`solver/z29.c`](solver/z29.c) | 1T | **5 / 5** | **`0.029 s` med** (`0.028–0.030 s`) |
| 1-block unpadded (`64 B`) | 30 / 64 | [`solver/z30.c`](solver/z30.c) | 1T | **5 / 5** | **`0.38 s` med** (`0.25–0.62 s`) |
| 1-block unpadded (`64 B`) | **31 / 64** | [`solver/z31.c`](solver/z31.c) | 1T | **5 / 5** | **`1.64 s` med** (`0.30–2.43 s`) |
| 1-block unpadded (`64 B`) | **33 / 64** | [`solver/n33t/n33t_bitdp.c`](solver/n33t/n33t_bitdp.c) | 8T | **5 / 5** | **`241.68 s` med** (`29.55–2,607.36 s`) |
| 1-block padded (`55 B`) | **30 / 64** | [`solver/md5_1blk_padded_n30.c`](solver/md5_1blk_padded_n30.c) | 8T | **5 / 5** | **`16.00 s` med** (`5.78–42.72 s`) |
| 2-block padded (`119 B`) | **31 / 64** | [`solver/md5_2blk_padded_n31.c`](solver/md5_2blk_padded_n31.c) | 8T | **5 / 5** | **`117.21 s` med** (`32.90–560.67 s`) |

---

## Summary of Results

### 1. 1-Block Unpadded Compression (`md5-compress`, 64 B, 17–33 Steps)

One raw 64-byte block (512 free bits), standard MD5 IV (`67452301 efcdab89 98badcfe 10325476`), no padding, feed-forward included.

| Steps | Method / Solver | Targets Solved | Hardware | Measured Time / Cost |
|---:|---|---|---|---|
| 17–27 | Kernel-free algebraic plans *(benchmark)* | 110 / 110 (10 per `N`) | 1 CPU core (Xeon E5-2650 v2) | 2.4–5.8 ms median (`N=23`: 32.8 ms, max 6.41 s) |
| 28 | `2x2` core mod `2^32 - 1` *(benchmark)* | 10 / 10 | 1 CPU core (Xeon E5-2650 v2) | 45.1 ms median (max 59.3 ms) |
| 29 | Zero-residual ([`solver/z29.c`](solver/z29.c)) | 30 / 30 random + `ff..ff`, `00..00` | 1 CPU core | 0.032 s (compiled plan) / 0.14 s (`z29`) median on E5-2650 v2; 0.12 s `ff..ff` on E5-2697 v2 |
| 30 | Zero-residual ([`solver/z30.c`](solver/z30.c)) | 30 / 30 random + `ff..ff`, `00..00` | 1 CPU core | 0.088 s (compiled plan) / 1.42 s (`z30`) median on E5-2650 v2; 0.77 s `ff..ff` on E5-2697 v2 |
| **31** | Zero-residual ([`solver/z31.c`](solver/z31.c)) | 30 / 30 random + `ff..ff`, `00..00` | 1 CPU core | **3.47 s** (`z31`) / **3.55 s** median on E5-2650 v2 (~26x less CPU time than single-check sweep); 7.7 s `ff..ff` on E5-2697 v2 |
| 32 | Design `D1` ([`solver/gpu/d1n32.cu`](solver/gpu/d1n32.cu)), fixed target | 1 random benchmark target | 1 rented RTX 4090 | 38.6 min (~0.56 USD); 1-core CPU replay 73 s |
| 33 | Design `D1` ([`solver/gpu/d1n33.cu`](solver/gpu/d1n33.cu)), fixed target | 1 random benchmark target | 4 rented RTX 4090 | 48 min (~3.3 USD); 1-core CPU replay 184 s |
| **33** | **`N33-T`** + **Two-Stage Bit-DP** ([`solver/n33t/`](solver/n33t/)), **arbitrary random targets** | **4 / 4** (`z01`–`z03` via `n33t_portable.c`; `z04` via `n33t_bitdp.c`) | 11–12 Xeon cores / 8 M1 Max cores | `z01`–`z03`: 3.2–39.0 min on Xeon; **`z04`: 146.2 s (`2m 26s`) on 8T M1 Max** (`n33t_bitdp.c`: **5.42 M `C18/s`** default / **3.43 M `C18/s`** `z04`, `2.29×` faster than `n33t_portable.c` on same M1 Max) |
| 34 | Design `F1`, **prepared only** | Not run to a hit | 1 RTX 4090 (7-min rate run) | 115,000 `C18` trials/s (~10.4 GPU-hours expected per hit) |

Previously published practical baseline: O. Zaikin (CP 2024; Constraints 2026) reached 29 steps in 4 days 17 hours on 192 CPU cores (904 core-days) via parameterized SAT.

### 2. 2-Block Unpadded Compression (`two_block_unpadded_compress`, 128 B, 32–33 Steps)

Two raw 64-byte blocks `M1 || M2` (128 bytes total, no padding) chained via `CV1 = compress_N(M1, IV)` and `target = compress_N(M2, CV1)`:

| Steps | Method / Solver | Targets Solved | Hardware | Measured Time |
|---:|---|---|---|---|
| 32 | `D1 + Q28=Q29` ([`solver/n32_2blk/`](solver/n32_2blk/)) | 1 random target (`md5-n32-2blk-test-0`) | Apple M1 Max (3 CPU threads, NEON) | `7,689.87 s` (`M1`: 1.62 s; `M2`: 7,688.25 s at 1.633 M `C18/s`) |
| 32 | `D1 + Q28=Q29` + Two-Stage Bit-DP ([`n32_2blk_bitdp.c`](solver/n32_2blk/n32_2blk_bitdp.c)) | 1 random target (`md5-n32-2blk-bitdp-20261218`) | Apple M1 Max (8 CPU threads, NEON) | `546.57 s` (`M1`: 1.23 s; `M2`: 545.30 s at **15.10 M `C18/s`**, `11.28 guesses/tri`, `E[2^32] = 284.5 s` = 4.7 min) |
| **33** | **`N33-T` + `M1` `popc(~X)<=1` (`Q15=~0`) + Two-Stage Bit-DP** ([`n33_2blk_bitdp.c`](solver/n33_2blk/n33_2blk_bitdp.c)) | **2 / 2** random `SHA-256` targets (`md5-n33-2blk-bitdp-20261218-{1,2}`) | Apple M1 Max (8 CPU threads, NEON) | **`25.98 s`** (`230.5 M` trials, 12 `CV1`s) and **`547.26 s`** (`5.36 B` trials = `1.25× 2^32`, **`9.80–12.38 M C18/s`**, `12.8–13.5 guesses/tri`, `E[2^32] = 5.8–7.3 min`) |

### 3. 1-Block & 2-Block Padded Full Hash (`padded_full_hash`, 55 B and 119 B, 29–31 Steps)

Standard RFC 1321 IV and padding (`0x80 || 0...0 || 64-bit little-endian bit length`), every compression truncated to `N` steps with feed-forward after every block:

| Steps | Setting | Input Size | Targets Solved | Hardware |
|---:|---|---:|---|---|
| 29 | 1-block padded | 55 B | 3 / 3 random targets | CPU, 47.7–53.4 s on 36 cores |
| **30** | 1-block padded ([`solver/md5_1blk_padded_n30.c`](solver/md5_1blk_padded_n30.c)) | 55 B | **5 / 5** random `SHA-256` targets (plus 1 prior `e1_n30` hit) | CPU (3T Apple M1 Max, NEON): `9.64–107.02 s` (**`28.92 s` median**) |
| 29 | 2-block padded | 119 B | 1 challenge + 3 / 3 random targets | CPU, < 1 min |
| 30 | 2-block padded | 119 B | 1 challenge + 6 / 6 random targets | CPU, 80.5–173.1 s on 36 cores |
| **31** | 2-block padded ([`solver/md5_2blk_padded_n31.c`](solver/md5_2blk_padded_n31.c), Design `J`) | 119 B | **7 / 7** targets (1 challenge + **6 / 6** random `SHA-256` targets) | CPU (NEON): target #6 solved in `393.6 s` on 1T M1 Max (`block2 383.1 s` + `block1 5.4 s`); prior targets 1–5 in `30–1,425 s` on 8–16T |

---

## Directory Layout

- [`METHOD.md`](METHOD.md) — algebraic constructions (`z29`–`z31`, `D1`, `N33-T`, `n32_2blk`, padded `J`, `F1`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — detailed per-target timings, throughput measurements, and hardware notes
- [`solve.py`](solve.py) — compiles and runs `solver/z29.c`–`z31.c` and verifies against `verifiers.md5`
- [`solver/`](solver/) — standalone solvers (`z29.c`, `z30.c`, `z31.c`, `md5_1blk_padded_n30.c`, `md5_2blk_padded_n31.c`, `n33t/`, `n32_2blk/`, `n33_2blk/`, `gpu/`)
- [`preimages.json`](preimages.json) — 37 single-block compression preimages (N29–N33)
- [`two_block_preimages.json`](two_block_preimages.json) — 4 verified 2-block unpadded N32–N33 preimages (128 B)
- [`padded_preimages.json`](padded_preimages.json) — 28 verified padded full-hash preimages (N29–N31)
- [`replication/`](replication/) — 90 verified compression preimages (30 random targets each for N29, N30, N31)
