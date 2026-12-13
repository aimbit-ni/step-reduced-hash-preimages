# Benchmarks: Step-Reduced HAVAL-128/4

All entries below are directly observed local CPU runs (Apple M1 Max, `--threads 3`, `padded_full_hash`, 117-byte single-block messages) recorded in [`preimages.json`](preimages.json) and run logs. Exploratory `4/4` dynamic qualification demonstrates constructive feasibility on unseen targets; a standalone C solver and 100-target statistical benchmark suite are pending.

| Steps (`N`) | Mode | Qualification | Dynamic Goal Wall Times (`s`) | Total / Notes |
|---:|---|---|---|---|
| 41 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `10.73, 0.30, 0.40, 0.35` | Canonical `10.73 s` |
| 42 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `7.59, 8.42, 8.68, 30.08` | `54.76 s` total (warm-resumed); canonical `7.59 s` |
| 43 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `15.18, 0.29, 0.42, 0.61` | `16.51 s` total; canonical `15.18 s` |
| 44 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `0.75, 0.48, 0.74, 0.77` | `2.74 s` total; canonical `0.75 s` |
| **45** | `padded_full_hash` (117 B) | **4 / 4 dynamic** | **`5.44, 5.98, 6.99, 18.59`** | `36.99 s` total; canonical `5.44 s` |
| 46 | `padded_full_hash` (117 B) | Open (`0 / 4`) | — | Probed `45 s` (3 threads) and `180.68 s` (2 threads) without a hit |
