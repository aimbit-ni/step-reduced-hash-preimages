# Benchmarks: Step-Reduced HAVAL-128/4

All entries below are directly observed local CPU runs on Apple M1 Max (`padded_full_hash`, 117-byte single-block messages; 3 threads for `N = 41..45`, 4 threads canonical / 2 threads random batch for `N = 46`) recorded in [`preimages.json`](preimages.json). Exploratory runs demonstrate constructive feasibility on unseen targets; a standalone C solver and 100-target statistical benchmark suite are pending.

| Steps (`N`) | Mode | Qualification | Measured Wall Times (`s`) | Total / Notes |
|---:|---|---|---|---|
| 41 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `10.73, 0.30, 0.40, 0.35` | Canonical `10.73 s` (3T) |
| 42 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `7.59, 8.42, 8.68, 30.08` | `54.76 s` total (warm-resumed); canonical `7.59 s` (3T) |
| 43 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `15.18, 0.29, 0.42, 0.61` | `16.51 s` total; canonical `15.18 s` (3T) |
| 44 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `0.75, 0.48, 0.74, 0.77` | `2.74 s` total; canonical `0.75 s` (3T) |
| 45 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `5.44, 5.98, 6.99, 18.59` | `36.99 s` total; canonical `5.44 s` (3T) |
| **46** | `padded_full_hash` (117 B) | **1 canonical + 4 / 4 random** | **Canonical `21.47` (4T); random `4.4, 5.6, 7.9, 14.3` (2T)** | `6.75 s` median on 4/4 random targets (2T) |
