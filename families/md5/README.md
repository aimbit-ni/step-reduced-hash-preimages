# Preimages for Step-Reduced MD5: Compression (17–33 Steps), 2-Block Unpadded (32 Steps), and Padded Full Hash (29–31 Steps)

Verified preimages and standalone solvers for step-reduced MD5 across three distinct problem definitions:

1. **Single-block compression (`md5-compress`):** 29–33 steps (`14` entries in [`preimages.json`](preimages.json) + `90` replication blocks in [`replication/`](replication/)).
2. **Two-block unpadded compression (`two_block_unpadded_compress`, 128 bytes):** 32 steps (`1` entry in [`two_block_preimages.json`](two_block_preimages.json), standalone C11 NEON/SSE4.1 solver in [`solver/n32_2blk/`](solver/n32_2blk/)).
3. **Full Merkle–Damgård padded MD5 (`padded_full_hash`):** 29–31 steps (`12` entries in [`padded_preimages.json`](padded_preimages.json): 1-block 55 B N29–N30 and 2-block 119 B N29–N31).

```bash
python3 -B ../../verify.py --family md5   # verifies RFC 1321 + Zaikin N29 + all 117 MD5 preimages
python3 -B solve.py                       # compiles and runs a 1-core 31-step solver (128 one-bits)
```

---

## Summary of Results

### 1. Single-Block Compression (`md5-compress`, 17–33 Steps)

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
| **33** | **`N33-T`** ([`solver/n33t/`](solver/n33t/)), **arbitrary random targets** | **3 / 4** (`z01`–`z03`; `z04` timed out at 20 min) | 11–12 CPU cores (Xeon E5-2697 v2) | **3.2–39.0 min** wall (`z02` 3.2 min, `z01` 17.4 min, `z03` 39.0 min); **6.0–6.4 core-hours** (~30 min mean on 12 cores), 0 USD |
| 34 | Design `F1`, **prepared only** | Not run to a hit | 1 RTX 4090 (7-min rate run) | 115,000 `C18` trials/s (~10.4 GPU-hours expected per hit) |

Previously published practical baseline: O. Zaikin (CP 2024; Constraints 2026) reached 29 steps in 4 days 17 hours on 192 CPU cores (904 core-days) via parameterized SAT.

### 2. Two-Block Unpadded Compression (`two_block_unpadded_compress`, 32 Steps)

Two raw 64-byte blocks `M1 || M2` (128 bytes total, no padding) chained via `CV1 = compress_32(M1, IV)` and `target = compress_32(M2, CV1)`:

| Steps | Method / Solver | Targets Solved | Hardware | Measured Time |
|---:|---|---|---|---|
| **32** | `D1 + Q28=Q29` ([`solver/n32_2blk/`](solver/n32_2blk/)) | 1 random target (`SHA-256("md5-n32-2blk-test-0")[:16]`) | Apple M1 Max (3 CPU threads, NEON) | **`7,689.87 s`** (`M1`: 1.62 s at 657.59 M evals/s; `M2`: 7,688.25 s at 1.633 M `C18/s`) |

### 3. Full Merkle–Damgård Padded MD5 (`padded_full_hash`, 29–31 Steps)

Standard RFC 1321 IV and padding (`0x80 || 0...0 || 64-bit little-endian bit length`), every compression truncated to `N` steps with feed-forward after every block:

| Steps | Variant | Message Length | Targets Solved | Hardware |
|---:|---|---:|---|---|
| 29 | 1-block padded | 55 bytes | 3 / 3 random targets | CPU, 47.7–53.4 s on 36 cores |
| **30** | 1-block padded | 55 bytes | **1 / 3** random targets (2 timed out at 600 s) | CPU, 522.5 s on 24 cores |
| 29 | 2-block padded | 119 bytes | 1 challenge + 3 / 3 random targets | CPU, < 1 min |
| 30 | 2-block padded | 119 bytes | 1 challenge + 6 / 6 random targets | CPU, 80.5–173.1 s on 36 cores |
| **31** | 2-block padded (Design `J`) | 119 bytes | **6 / 7** targets (1 challenge + 5 / 6 random `SHA-256` targets; 1 timed out at 60 min / 8T) | CPU, block 2 in 30–1,425 s on 8–16 threads + block 1 in ~6–30 s |

---

## Directory Layout

- [`METHOD.md`](METHOD.md) — algebraic constructions (`z29`–`z31`, `D1`, `N33-T`, `n32_2blk`, padded `J`, `F1`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — detailed per-target timings, throughput measurements, and hardware notes
- [`solve.py`](solve.py) — compiles and runs `solver/z29.c`–`z31.c` and verifies against `verifiers.md5`
- [`solver/`](solver/) — standalone solvers (`z29.c`, `z30.c`, `z31.c`, `n33t/`, `n32_2blk/`, `gpu/`)
- [`preimages.json`](preimages.json) — 14 single-block compression preimages (N29–N33)
- [`two_block_preimages.json`](two_block_preimages.json) — 1 verified 2-block unpadded N32 preimage (128 B)
- [`padded_preimages.json`](padded_preimages.json) — 12 verified padded full-hash preimages (N29–N31)
- [`replication/`](replication/) — 90 verified compression preimages (30 random targets each for N29, N30, N31)
