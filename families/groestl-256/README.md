# Preimages for Round-Reduced Grøstl-256 (SHA-3 Finalist)

Verified **1-block padded** (`padded_full_hash`, `55 B`, standard 2011 tweaked SHA-3 Finalist specification, standard IV, full 256-bit digest) preimages for round-reduced **Grøstl-256** (`N = 1 / 10` rounds, `10.00%`).

```bash
python3 -B ../../verify.py --family groestl-256   # official 10-round KAT vectors + 4/4 verified preimages + neg controls
make -C solver all test                           # compiles and self-tests groestl_n1_solver (256 & 512)
```

## Verified Preimages

- **1-block padded (`55 B`, [`preimages.json`](preimages.json)):** `1` zero + `3 / 3` random `SHA-256` targets (`14.11–142.93 ms`, 1T CPU) via [`solver/groestl_n1_solver.c`](solver/groestl_n1_solver.c).
