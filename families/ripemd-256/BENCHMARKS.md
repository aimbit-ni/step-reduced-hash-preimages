# Benchmarks: Step-Reduced RIPEMD-256

All entries below are directly observed local CPU runs on Apple M1 Max (`3` threads for `N = 9..11` and `N = 13`; `2` threads for `N = 12`; `4` threads and `2` threads for `N = 14`) recorded in [`preimages.json`](preimages.json). Results are separated by block structure (`1-block padded` 55 B vs. `2-block padded` 119 B). A standalone C solver release and larger pre-committed benchmark suite are pending.

| Steps / Branch (`N`) | Setting | Input Size | Qualification | Measured Wall Times (`s`) | Notes |
|---:|---|---:|---|---|---|
| 9 | 1-block padded | 55 B | 4 / 4 unseen targets | `26.53, 45.27, 46.12, 46.21` | Canonical `26.53 s` (3T) |
| 10 | 1-block padded | 55 B | 4 / 4 unseen targets | `2.60, 7.04, 41.35, 3.03` | `54.02 s` total; canonical `2.60 s` (3T) |
| 11 | 1-block padded | 55 B | 4 / 4 unseen targets | `18.02, 18.98, 2.78, 2.08` | `41.86 s` total; canonical `18.02 s` (3T) |
| 12 | 2-block padded | 119 B | 4 / 4 unseen + 4 / 4 blind | Unseen: `7.01, 0.29, 0.28, 0.37` (`8.04 s`); canonical `43.77 s` | Blind runs (2T): `4/4` solved, `27.98 s` median (`155.09 s` total) |
| 13 | 2-block padded | 119 B | 4 / 4 unseen targets | `100.83, 4.88, 4.75, 4.75` | `115.31 s` total wall (3T) |
| 14 | 2-block padded | 119 B | 5 verified targets | `17.2` (4T); `27.2, 40.8, 44.6, 46.8` (2T) | Two-block register-binding construction (`~2^33.7` work) |
