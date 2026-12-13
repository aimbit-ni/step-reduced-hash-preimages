# Benchmarks: Step-Reduced MD5 Solvers

All measurements below are directly observed local CPU or recorded GPU runs.

---

## 1. Single-Block Compression (`md5-compress`)

### 1.1 `N = 17..31` Single-Core CPU Benchmarks (Intel Xeon E5-2650 v2)

| Steps | Targets | Method / Solver | Median (1 core) | Notes |
|---:|---:|---|---:|---|
| 17–22 | 60 (10 per `N`) | Kernel-free algebraic plans | 2.4–3.2 ms | Zero linear core |
| 23–27 | 50 (10 per `N`) | Kernel-free + bindings | 2.4–5.8 ms (`N=23`: 32.8 ms) | `N=23` max 6.41 s |
| 28 | 10 / 10 | `2x2` core mod `2^32 - 1` | 45.1 ms | Max 59.3 ms |
| 29 | 30 / 30 random | `solver/z29.c` / compiled plan | 0.14 s / 0.032 s | `ff..ff` median 0.12 s on E5-2697 v2 |
| 30 | 30 / 30 random | `solver/z30.c` / compiled plan | 1.42 s / 0.088 s | `ff..ff` median 0.77 s on E5-2697 v2 |
| **31** | **30 / 30 random** | `solver/z31.c` / compiled plan | **3.47 s / 3.55 s** | 168.9–196.9 CPU-s total across 30 targets (~26x less CPU time than 14-thread single-check sweep at 4,726 CPU-s) |

All 90 single-check replication blocks (`30` each for `N = 29, 30, 31`) are archived in [`replication/`](replication/).

### 1.2 `N = 32..33` Fixed-Target GPU (`D1`) and 1-Core CPU Replay

- **Target:** `57c2f3a76010126e6e8a62ba38044d80` (digest of pre-feed-forward state `569fae40d764447e70ada721c2af1a70`).
- **N32 (`solver/gpu/d1n32.cu`):** 38.6 min on 1 rented RTX 4090 (~0.56 USD); `solver/gpu/replay.sh 32` replays the hit batch on 1 CPU core in `73 s`.
- **N33 (`solver/gpu/d1n33.cu`):** 48 min on 4 rented RTX 4090s (~3.3 USD); `solver/gpu/replay.sh 33` replays the hit batch on 1 CPU core in `184 s`.

### 1.3 `N = 33` Arbitrary-Target CPU (`solver/n33t/`, `N33-T`)

- **Pre-committed targets (`SHA-256("q8-n33t-ziel-20260929-i")[:16]` pre-feed-forward):**
  - `z01`: solved in **17.4 min** on 11 threads (Xeon E5-2697 v2, `1.69e9` `C18` trials).
  - `z02`: solved in **3.2 min** on 12 threads (Xeon E5-2697 v2, `0.46e9` `C18` trials).
  - `z03`: solved in **39.0 min** on 12 threads (Xeon E5-2697 v2, `5.26e9` `C18` trials).
  - `z04`: timed out at **20 min** on 12 threads (`2.82e9` `C18` trials, no hit).
- **Throughput (`n33t_portable.c`, `W0=8, K=16, K3=64`):**
  - Xeon E5-2697 v2: `187,200–199,800 C18/s` per core (`2.25–2.40 M/s` on 12 cores; 6.0–6.4 core-hours mean per hit).
  - Apple M1 Max (ARM64 NEON): `292,161 C18/s` on 1 thread (~4.08 core-hours mean), `1,312,780 C18/s` on 8 threads (~54.5 min mean).

---

## 2. Two-Block Unpadded Compression (`two_block_unpadded_compress`, `N = 32`, `solver/n32_2blk/`)

Measured on Apple M1 Max (`arm64`, Apple clang 21.0.0, `-O3 -Wall -Wextra -Werror -std=c11 -pthread -mcpu=apple-m1`), strictly capped at `--threads 3`:

- **M1 forward NEON sweep (`m1bench 400000000`):** `402,653,184` evals in `0.5205 s` = **`773.59 M evals/s`** (`2^32` mean `5.55 s` on 3 threads).
- **M2 Pareto peak (`m2bench`, `W0=8, K=4, K3=64, KLB=3`):** **`1,502,019 C18/s`** wall (`589,035 C18/CPU-s`, `2.55x` scaling, `2^32` mean `47.66 min`).
- **Live Witness Solve (`SHA-256("md5-n32-2blk-test-0")[:16] = d7a8682c9b1f09428e8d45c525f7f8bf`):**
  - `M1`: **`1.6211 s`** (`1,066,007,452` evals, `657.59 M evals/s`, `m1[14]=0`, `m1[15]=0x3f89fb9b`) -> `CV1 = 897d4857caf656520451ec58d7cbd8ea`.
  - `M2`: **`7,688.25 s`** (`20,571.93 s` CPU = `2.68x` cores, **`1,633,120 C18/s`**, `12,555,830,589` `C18` checks).
  - Total wall time: **`7,689.87 s`** (`2h 08m 10s`), verified in [`two_block_preimages.json`](two_block_preimages.json).

---

## 3. Full Padded MD5 (`padded_full_hash`, `N = 29..31`)

- **1-block (`55` bytes):** `N=29` solved `3/3` random targets in `47.7–53.4 s` on 36 CPU cores; `N=30` solved `1/3` in `522.5 s` on 24 CPU cores (2/3 timed out at 600 s).
- **2-block (`119` bytes):** `N=29` solved `1 + 3/3` in `< 1 min`; `N=30` solved `1 + 6/6` in `80.5–173.1 s` on 36 CPU cores; `N=31` (Design `J`) solved `6/7` targets (1 challenge + 5/6 random `SHA-256` targets; 1 timed out at 60 min on 8 threads) with block 2 in `30–1,425 s` on 8–16 threads + block 1 in `~6–30 s`.
