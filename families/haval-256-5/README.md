# Preimages for Step-Reduced HAVAL-256/5

Verified **1-block padded** (`padded_full_hash`, `117 B`, standard 128-byte HAVAL-5 padding `buf[118] = 0x29`, standard IV) preimages for step-reduced **HAVAL-256/5** (`N = 52 / 160` steps, `32.50%`).

```bash
python3 -B ../../verify.py --family haval-256-5   # sphlib 3.0 160-step vectors + 4/4 verified preimages + neg controls
```

## Method & Verified Preimages

- **Standalone C11 Solver ([`solver/haval5_n52_1block.c`](solver/haval5_n52_1block.c)):** Uses a cross-boundary Pass-1/Pass-2 `Q_25` 7-step Boolean kill that decouples `W[14]`, preserves `Q_29..Q_31` for exact `117 B` 5-pass padding, and freezes Pass 2 in the outer setup (`0 MB` RAM). Also supports `--variant 128` for HAVAL-128/5.
- **Verified Preimages ([`preimages.json`](preimages.json)):** `4 / 4` targets at `N = 52 / 160` on 3T M1 Max CPU (`0 MB` RAM):
  - `1` zero target (`12.053 s`) + `3 / 3` random `SHA-256` targets (`6.016–62.167 s`, `38.609 s` median).

```bash
make -C solver test
```
