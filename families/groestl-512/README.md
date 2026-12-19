# Preimages for Round-Reduced Grøstl-512 (SHA-3 Finalist)

Verified **1-block padded** (`padded_full_hash`, `119 B`, standard 2011 tweaked SHA-3 Finalist specification, standard IV, full 512-bit digest) preimages for round-reduced **Grøstl-512** (`N = 1 / 14` rounds, `7.14%`).

```bash
python3 -B ../../verify.py --family groestl-512   # official 14-round KAT vectors + 4/4 verified preimages + neg controls
```

## Verified Preimages

- **1-block padded (`119 B`, [`preimages.json`](preimages.json)):** `1` zero + `3 / 3` random `SHA-512` targets (`0.014–0.374 ms`, 1T CPU) via [`../groestl-256/solver/groestl_n1_solver.c`](../groestl-256/solver/groestl_n1_solver.c) (`--bits 512`).
