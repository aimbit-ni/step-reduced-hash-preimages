# Benchmarks: Step-Reduced FIPS 180-4 SHA-1

All entries below are directly observed local CPU runs on Apple M1 Max (`4` threads, `padded_full_hash`, 119-byte 2-block messages) recorded in [`preimages.json`](preimages.json). Exploratory runs establish constructive feasibility on unseen targets; a standalone C solver and 100-target statistical benchmark suite are pending.

| Steps (`N`) | Mode & Length | Qualification | Measured Wall Times (`s`, 4T) | Notes |
|---:|---|---|---|---|
| **20** | `padded_full_hash` (119 B) | **1 canonical + 4 / 4 random** | **Canonical `23.16` (cold); random `0.2, 0.9, 4.9, 5.4`** | **`2.9 s` median** on 4/4 random targets (`2^32.0` two-block register-binding family) |
