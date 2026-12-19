# Preimages for Step-Reduced SHA-3 Finalist BLAKE-512

Verified **2-block padded** (`239 B`, `8G / 128G` = `1.000` round) preimages for step-reduced **SHA-3 Finalist BLAKE-512** (Aumasson–Henzen–Meier–Phan; `16` full rounds = `128 G` quarter-rounds, standard IV, salt = `0`, standard 128-bit counter `t` and `0x80..0x01 || >QQ` padding).

```bash
python3 -B ../../verify.py --family blake-512   # official 16R KAT vectors + 4/4 verified preimages + neg controls
make -C solver all test                         # compiles and self-tests 8G 2-block solver
```

## Summary of Results

| Mode | Steps (`G / 128G`) | Input Size | Solver | Targets Solved | Measured Time (1T Apple M1 Max) |
|---|---:|---:|---|---|---|
| **2-block padded** | **8G / 128G** (`1.000 R`, 6.25%) | 239 B | [`solver/blake512_g8_2blk_solver.c`](solver/blake512_g8_2blk_solver.c) | `1` zero + **3 / 3** random `SHA-256` | **`< 1 us`** (`O(1)` exact 2-core peel) |
