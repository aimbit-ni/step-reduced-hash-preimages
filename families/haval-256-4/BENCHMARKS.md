# Benchmarks: Step-Reduced HAVAL-256/4

All entries below are directly observed local CPU runs on Apple M1 Max for **1-block padded** (`padded_full_hash`, 117-byte messages in one 128-byte block) recorded in [`preimages.json`](preimages.json). A standalone C solver release and larger pre-committed uniform random benchmark suite are pending.

| Steps (`N`) | Setting | Input Size | Qualification | Measured Wall Times (`s`) | Notes |
|---:|---|---:|---|---|---|
| 45 | 1-block padded (128-B blk) | 117 B | 4 / 4 unseen targets | `14.12, 7.11, 8.10, 1.19` (3T) | Canonical `14.12 s` |
| 46 | 1-block padded (128-B blk) | 117 B | 4 / 4 unseen targets | `2.77, 1.41, 1.92, 0.99` (3T) | `7.09 s` total; canonical `2.77 s` |
| 47 | 1-block padded (128-B blk) | 117 B | 4 / 4 unseen targets | `19.35, 1.46, 0.90, 1.00` (3T) | `22.71 s` total; canonical `19.35 s` |
| 48 | 1-block padded (128-B blk) | 117 B | 4 / 4 unseen targets | `12.08, 27.66, 29.83, 19.63` (3T) | `89.20 s` total; canonical `12.08 s` |
| 49 | 1-block padded (128-B blk) | 117 B | 4 / 4 unseen targets | `3.97, 10.65, 5.79, 6.78` (3T) | `897,213` / `911,831` / `2,005,917` candidates |
| 50 | 1-block padded (128-B blk) | 117 B | 4 / 4 unseen targets | `9.61, 35.28, 40.58, 26.28` (3T) | `313,009` / `402,152` / `207,893,539` / `298,653` candidates |
| 51 | 1-block padded (128-B blk) | 117 B | 1 canonical + 2 random (`SHA-256`) | Canonical `47.7` (4T); random `31.2, 150.9` (6T) | Zero-binding Bit-DP + XOR elimination (`19,187 -> 5,348` residual vars) |
| 52 | 1-block padded (128-B blk) | 117 B | Open | — | Residual check bits increase from `141` to `173` |
