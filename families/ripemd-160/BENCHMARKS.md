# Benchmarks: Step-Reduced RIPEMD-160

All entries below are directly observed local CPU runs (Apple M1 Max, `padded_full_hash`, 55-byte single-block messages). Exploratory `4/4` dynamic qualification demonstrates constructive feasibility; a standalone C solver and 100-target statistical benchmark suite are pending.

| Steps / Branch (`N`) | Mode & Length | Qualification | Dynamic Goal Wall Times (`s`) | Total / Notes |
|---:|---|---|---|---|
| **9** | `padded_full_hash` (55 B) | **4 / 4 dynamic** | `0.34, 0.07, 0.08, 0.06` (`0.3350, 0.0651, 0.0758, 0.0645`) | `0.54 s` total (`--threads 3`); canonical `0.34 s` |
| 10 | `padded_full_hash` (55 B) | Open (`0 / 4`) | — | Probed `45 s` (3 threads) and `180.43 s` (2 threads) without a hit |
