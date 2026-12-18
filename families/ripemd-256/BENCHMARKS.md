# Benchmarks: Step-Reduced RIPEMD-256

All entries below are directly observed local CPU runs on Apple M1 Max (`3` threads for `N = 9..11` and `N = 13`; `2` threads for `N = 12`; `4` threads and `2` threads for `N = 14`) recorded in [`preimages.json`](preimages.json). Exploratory runs demonstrate constructive feasibility; a standalone C solver and 100-target statistical benchmark suite are pending.

| Steps / Branch (`N`) | Mode & Length | Qualification | Measured Wall Times (`s`) | Notes |
|---:|---|---|---|---|
| 9 | `padded_full_hash` (55 B) | 4 / 4 dynamic | `26.53, 45.27, 46.12, 46.21` | Canonical `26.53 s` (3T) |
| 10 | `padded_full_hash` (55 B) | 4 / 4 dynamic | `2.60, 7.04, 41.35, 3.03` | `54.02 s` total; canonical `2.60 s` (3T) |
| 11 | `padded_full_hash` (55 B) | 4 / 4 dynamic | `18.02, 18.98, 2.78, 2.08` | `41.86 s` total; canonical `18.02 s` (3T) |
| 12 | `padded_full_hash` (119 B) | 4 / 4 dynamic + 4 / 4 blind | Dynamic: `7.01, 0.29, 0.28, 0.37` (`8.04 s`); canonical `43.77 s` | Blind search (2T): `4/4` solved, `27.98 s` median (`155.09 s` total) |
| 13 | `padded_full_hash` (119 B) | 4 / 4 dynamic | `100.83, 4.88, 4.75, 4.75` | `115.31 s` total wall (3T) |
| **14** | `padded_full_hash` (119 B) | **5 verified targets** | **`17.2` (4T); `27.2, 40.8, 44.6, 46.8` (2T)** | Two-block register-binding family (`2^33.7` work) |
