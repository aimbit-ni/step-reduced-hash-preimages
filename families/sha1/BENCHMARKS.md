# Benchmarks: Step-Reduced FIPS 180-4 SHA-1

All entries below are directly observed local CPU runs on Apple M1 Max (`padded_full_hash`, 119-byte 2-block messages) recorded in [`preimages.json`](preimages.json).

| Steps (`N`) | Mode & Length | Qualification | Measured Wall Times (`s`) | Notes |
|---:|---|---|---|---|
| **21** | `padded_full_hash` (119 B) | **1 canonical + 20 / 20 pre-committed random (`sha1-n21-0..19`)** | **8T M1 Max:** canonical `0.786`; random **min `0.155` / median `3.243` / mean `4.378` / max `15.577`** (`0` timeouts) | Standalone C11 solver [`solver/sha1_n21.c`](solver/sha1_n21.c): two independent `2^32.0` linear-peel phases (`Block 2` `~2.7 B/s` + `Block 1` `~2.2 B/s`, `< 1 KB` RAM) |
| **20** | `padded_full_hash` (119 B) | **1 canonical + 4 / 4 random** | **4T M1 Max:** canonical `23.16` (cold); random `0.2, 0.9, 4.9, 5.4` | **`2.9 s` median** on 4/4 random targets (`2^32.0` two-block register-binding family) |

## Pre-Committed `N = 21` Uniform Random Benchmark (`20 / 20`, Apple M1 Max 8T)

Targets were generated deterministically prior to execution as `SHA-256(f"sha1-n21-{i}")[:20]` (`i = 0..19`) and solved with `./solver/sha1_n21 <target> --threads 8 --seed <base+idx>` (`base = 0x2026121800000021`):

- **Solve rate:** `20 / 20` (`100%`, `0` timeouts)
- **Min / Median / Mean / Max:** `0.155 s` / `3.243 s` / `4.378 s` / `15.577 s`
- **Canonical zero target (`0000...0000`):** `0.786 s`
- **Verification:** `21 / 21` independently verified against [`verifiers/sha1.py`](../../verifiers/sha1.py) including `N - 1 = 20`, `N + 1 = 22`, and 1-bit input flip negative controls.
