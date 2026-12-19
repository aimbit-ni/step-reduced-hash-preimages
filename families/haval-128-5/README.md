# Preimages for Step-Reduced HAVAL-128/5

Verified **1-block padded** (`padded_full_hash`, `117 B`, standard 128-byte HAVAL-5 padding `buf[118] = 0x29`, standard IV) preimages for step-reduced **HAVAL-128/5** (`N = 52 / 160` steps, `32.50%`).

```bash
python3 -B ../../verify.py --family haval-128-5   # sphlib 3.0 160-step vectors + 4/4 verified preimages + neg controls
```

## Verified Preimages

- **1-block padded (`117 B`, [`preimages.json`](preimages.json)):** `4 / 4` targets at `N = 52 / 160` on 3T M1 Max CPU (`0 MB` RAM) via [`../haval-256-5/solver/haval5_n52_1block.c`](../haval-256-5/solver/haval5_n52_1block.c) (`--variant 128`):
  - `1` zero target (`27.727 s`) + `3 / 3` random `SHA-256` targets (`42.607–68.253 s`, `48.400 s` median).
