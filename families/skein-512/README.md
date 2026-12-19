# Preimages for Round-Reduced Skein-512-512 (SHA-3 Finalist, v1.3)

Verified **full UBI** (`CFG` official IV -> `MSG` -> `OUT`, `83,712–98,816 B`, full 512-bit digest) preimages for round-reduced **Skein-512-512** (`N = 3 / 72` rounds of Threefish-512, `4.17%`).

```bash
python3 -B ../../verify.py --family skein-512   # official 72-round v1.3 IV/KATs + 4/4 verified preimages + neg controls
```

## Verified Preimages

- **Full UBI (`83–99 KB`, [`preimages.json`](preimages.json)):** `1` zero + `3 / 3` random `SHA-512` targets (`1.642–4.320 ms`, 1T CPU) via [`../skein-256/solver/skein_n3_solver.c`](../skein-256/solver/skein_n3_solver.c) (`--bits 512`).
