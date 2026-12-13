# Benchmarks: Step-Reduced HAVAL-256/4

All entries below are directly observed local CPU runs (Apple M1 Max, `--threads 3`, `padded_full_hash`, 117-byte single-block messages) recorded in [`preimages.json`](preimages.json) and run logs. Exploratory `4/4` dynamic qualification demonstrates constructive feasibility on unseen targets; a standalone C solver and 100-target statistical benchmark suite are pending.

| Steps (`N`) | Mode | Qualification | Dynamic Goal Wall Times (`s`) | Total / Notes |
|---:|---|---|---|---|
| 45 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `14.12, 7.11, 8.10, 1.19` | Canonical `14.12 s` |
| 46 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `2.77, 1.41, 1.92, 0.99` | `7.09 s` total; canonical `2.77 s` |
| 47 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `19.35, 1.46, 0.90, 1.00` | `22.71 s` total; canonical `19.35 s` |
| 48 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `12.08, 27.66, 29.83, 19.63` | `89.20 s` total; canonical `12.08 s` replay (`5.29 s` initial) |
| 49 | `padded_full_hash` (117 B) | 4 / 4 dynamic | `3.97, 10.65, 5.79, 6.78` | Controls 1–3 solved in `23.3 s` resumed (`897,213` / `911,831` / `2,005,917` candidates) |
| **50** | `padded_full_hash` (117 B) | **4 / 4 dynamic** | **`9.61, 35.28, 40.58, 26.28`** | Candidates: `313,009` / `402,152` / `207,893,539` / `298,653` |
| 51 | `padded_full_hash` (117 B) | Open (`0 / 4`) | — | Probed for `300.6 s` (`838` plan evaluations) without a hit |
