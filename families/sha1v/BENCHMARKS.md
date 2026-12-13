# Benchmarks: Step-Reduced SHA1v

All entries below are directly observed local CPU runs (Apple M1 Max, `--threads 3`, `padded_full_hash`, 55-byte single-block messages). Exploratory `4/4` dynamic qualification demonstrates constructive feasibility; a standalone C solver and 100-target statistical benchmark suite are pending.

| Steps (`N`) | Mode & Length | Qualification | Dynamic Goal Wall Times (`s`) | Total / Notes |
|---:|---|---|---|---|
| **20** | `padded_full_hash` (55 B) | **4 / 4 dynamic** | `39.98, 9.74, 17.21, 16.18` | `83.11 s` total; canonical `39.98 s` |
| 21 | `padded_full_hash` (55 B) | Open (`0 / 4`) | — | Probed `60 s` (`--threads 3`) without a hit |
