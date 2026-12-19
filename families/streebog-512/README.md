# Preimages for Round-Reduced Streebog-512 (RFC 6986 / GOST R 34.11-2012)

Verified **multi-block chaining** (`streebog-512-compress-n1`, `g_N` compression chaining from standard `IV_512 = 0^64`, `32,768 B` input) preimages for round-reduced **Streebog-512** (`N = 1 / 12` rounds, `8.33%`, full 512-bit output).

```bash
python3 -B ../../verify.py --family streebog-512   # 6/6 RFC 6986 12-round vectors + 4/4 verified preimages + neg controls
```

## Verified Preimages

- **Multi-block `g_N` chaining (`32,768 B`, [`preimages.json`](preimages.json)):** `1` zero (`0.601 ms`) + `3 / 3` random `SHA-256` targets (`0.574–0.709 ms`, `0.639 ms` median, deterministic `O(1)` 1T CPU) via [`../streebog-256/solver/streebog_n1_solver.c`](../streebog-256/solver/streebog_n1_solver.c) (`--mode 512`).
