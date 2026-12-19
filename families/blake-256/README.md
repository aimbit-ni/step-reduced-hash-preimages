# Preimages for Step-Reduced SHA-3 Finalist BLAKE-256

Verified **1-block padded** (`55 B`, `8G / 112G` = `1.000` round) and **2-block padded** (`119 B`, `9G / 112G` = `1.125` rounds) preimages for step-reduced **SHA-3 Finalist BLAKE-256** (Aumasson–Henzen–Meier–Phan; `14` full rounds = `112 G` quarter-rounds, standard IV, salt = `0`, standard bit-counter `t` and `0x80..0x01 || >Q` padding).

```bash
python3 -B ../../verify.py --family blake-256   # 3/3 official 14R KAT vectors + 8/8 verified preimages + neg controls
make -C solver all test                         # compiles and self-tests 8G 1-block and 9G 2-block solvers
```

## Summary of Results

| Mode | Steps (`G / 112G`) | Input Size | Solver | Targets Solved | Measured Time (3T Apple M1 Max) |
|---|---:|---:|---|---|---|
| **2-block padded** | **9G / 112G** (`1.125 R`, 8.04%) | 119 B | [`solver/blake256_g9_2blk_solver.c`](solver/blake256_g9_2blk_solver.c) | `1` zero + **3 / 3** random `SHA-256` | `0.879–7.011 s` (**`3.851 s` median**) |
| **1-block padded** | **8G / 112G** (`1.000 R`, 7.14%) | 55 B | [`solver/blake256_g8_1blk_solver.c`](solver/blake256_g8_1blk_solver.c) | `1` zero + **3 / 3** random `SHA-256` | `2.037–16.000 s` (**`5.618 s` median**) |
