# Benchmarks: Step-Reduced RIPEMD-160

All entries below are directly observed runs for **1-block padded** (`padded_full_hash`, 55-byte messages), separating local CPU runs (Apple M1 Max) from GPU-accelerated sweep runs (Tesla T4). A standalone C/NEON solver release and larger pre-committed benchmark suite are pending.

| Steps / Branch (`N`) | Setting | Input Size | Qualification | Measured Wall Times (`s`) | Hardware & Notes |
|---:|---|---:|---|---|---|
| 9 | 1-block padded | 55 B | 4 / 4 unseen targets | `0.34, 0.07, 0.08, 0.06` | Local Apple M1 Max CPU (3T, `0.54 s` total) |
| 10 | 1-block padded | 55 B | 2 verified (`1` canonical + `1` random `SHA-256`) | `0.185` (`8.97 B` cands), `15.07` (`82.25 B` cands) | Tesla T4 GPU (`2^40.0` sweep) |
| 11 | 1-block padded | 55 B | 4 / 4 random (`SHA-256`) | `32, 37, 52, 121` (median `44.5 s`) | Tesla T4 GPU (`19.24 B/s` peak, `2^40.0` additive-binding sweep); same sweep runs at `0.532 B/s` on 8T M1 Max CPU |
| 12 | 1-block padded | 55 B | Open | — | Shared left/right message words increase from `7` to `9` |
