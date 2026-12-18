# Benchmarks: Step-Reduced HAVAL-128/4

All entries below are directly observed local CPU runs on Apple M1 Max for **1-block padded** (`padded_full_hash`, 117-byte messages in one 128-byte block) recorded in [`preimages.json`](preimages.json). A standalone C solver release and larger pre-committed uniform random benchmark suite are pending.

| Steps (`N`) | Setting | Input Size | Qualification | Measured Wall Times (`s`) | Notes |
|---:|---|---:|---|---|---|
| 41 | 1-block padded (128-B blk) | 117 B | 4 / 4 unseen targets | `10.73, 0.30, 0.40, 0.35` | Canonical `10.73 s` (3T) |
| 42 | 1-block padded (128-B blk) | 117 B | 4 / 4 unseen targets | `7.59, 8.42, 8.68, 30.08` | `54.76 s` total; canonical `7.59 s` (3T) |
| 43 | 1-block padded (128-B blk) | 117 B | 4 / 4 unseen targets | `15.18, 0.29, 0.42, 0.61` | `16.51 s` total; canonical `15.18 s` (3T) |
| 44 | 1-block padded (128-B blk) | 117 B | 4 / 4 unseen targets | `0.75, 0.48, 0.74, 0.77` | `2.74 s` total; canonical `0.75 s` (3T) |
| 45 | 1-block padded (128-B blk) | 117 B | 4 / 4 unseen targets | `5.44, 5.98, 6.99, 18.59` | `36.99 s` total; canonical `5.44 s` (3T) |
| 46 | 1-block padded (128-B blk) | 117 B | 1 canonical + 4 / 4 random | Canonical `21.47` (4T); random `4.4, 5.6, 7.9, 14.3` (2T) | `6.75 s` median on 4/4 random targets (2T) |
| 47 | 1-block padded (128-B blk) | 117 B | 4 / 4 unseen targets | `28.68, 1.85, 2.75, 3.24` (4T) | `3.00 s` median across 4 unseen targets |
| 48 | 1-block padded (128-B blk) | 117 B | 1 canonical | `3.3` (4T) | Single-binding Bit-DP + XOR elimination (`20,882 -> 5,813` residual vars) |
| 49 | 1-block padded (128-B blk) | 117 B | 1 canonical | `2.9` (4T) | `21,431 -> 5,955` residual vars |
| 50 | 1-block padded (128-B blk) | 117 B | 1 canonical | `5.4` (4T) | `22,018 -> 6,209` residual vars |
| 51 | 1-block padded (128-B blk) | 117 B | 1 canonical + 4 / 4 random (`SHA-256`) | Canonical `17.1`; random `18.3, 36.8, 40.2, 40.4` (4T) | `38.5 s` median on 4/4 random targets (`22,555 -> 6,552` residual vars) |
| 52 | 1-block padded (128-B blk) | 117 B | Open | — | Residual check bits increase from `141` to `173` |
