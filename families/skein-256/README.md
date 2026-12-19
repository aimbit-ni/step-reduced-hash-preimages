# Preimages for Round-Reduced Skein-256-256 (SHA-3 Finalist, v1.3)

Verified **full UBI** (`CFG` official IV -> `MSG` -> `OUT`, `20,544 B`, full 256-bit digest) preimages for round-reduced **Skein-256-256** (`N = 3 / 72` rounds of Threefish-256, `4.17%`).

```bash
python3 -B ../../verify.py --family skein-256   # official 72-round v1.3 IV/KATs + 4/4 verified preimages + neg controls
make -C solver all test                         # compiles and self-tests skein_n3_solver (256 & 512)
```

## Verified Preimages

- **Full UBI (`20,544 B`, [`preimages.json`](preimages.json)):** `1` zero + `3 / 3` random `SHA-256` targets (`0.016–0.023 ms`, 1T CPU) via [`solver/skein_n3_solver.c`](solver/skein_n3_solver.c).
