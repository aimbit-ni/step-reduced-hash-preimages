# Preimages for Step-Reduced HAVAL-128/5

Verified **2-block padded** (`padded_full_hash`, `245 B`, `N = 53 / 160`, `33.13%`) and **1-block padded** (`padded_full_hash`, `117 B`, `N = 52 / 160`, `32.50%`) preimages for step-reduced **HAVAL-128/5** (standard 128-byte HAVAL-5 v1 padding, standard IV).

```bash
python3 -B ../../verify.py --family haval-128-5   # sphlib 3.0 160-step vectors + 8/8 verified preimages + neg controls
```

## Verified Preimages

- **2-block padded (`245 B`, `N = 53 / 160`):** `4 / 4` targets (`1` zero + `3` random `SHA-256`, `6.18–176.55 s`, `63.36 s` mean, 3T CPU, `0 MB` RAM) via [`../haval-256-5/solver/haval5_n53_2block.c`](../haval-256-5/solver/haval5_n53_2block.c) (`--variant 128`).
- **1-block padded (`117 B`, `N = 52 / 160`):** `4 / 4` targets (`1` zero + `3` random `SHA-256`, `27.73–68.25 s`, `48.40 s` median, 3T CPU, `0 MB` RAM) via [`../haval-256-5/solver/haval5_n52_1block.c`](../haval-256-5/solver/haval5_n52_1block.c) (`--variant 128`).
