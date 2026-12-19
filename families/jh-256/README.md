# Preimages for Round-Reduced JH-256 (SHA-3 Finalist)

Verified preimages and standalone portable C11 CPU solver for round-reduced **JH-256** (`42` full rounds of `E_8`, standard `H^0` IV, full 256-bit output) across two distinct settings:

- **1-block compression (`jh256-compress`, `64 B`):** `N = 5 / 42` rounds (`11.90%`, `4` entries).
- **2-block padded full hash (`padded_full_hash`, `64 B`):** `N = 1 / 42` rounds (`2.38%`, `4` entries).

```bash
python3 -B ../../verify.py --family jh-256   # official 42-round KATs + 8/8 verified preimages + neg controls
make -C solver all test                      # compiles and self-tests jh256_solver
```

## Summary of Results

| Mode | Rounds (`N / 42`) | Input Size | Solver | Targets Solved | Measured Time (Apple M1 Max) |
|---|---:|---:|---|---|---|
| **1-block compression** (`jh256-compress`) | **5 / 42** (11.90%) | 64 B | [`solver/jh256_solver.c`](solver/jh256_solver.c) | `1` zero + **3 / 3** random `SHA-256` | `103.5–768.7 ms` (3T CPU, `768 KB`/thread MITM) |
| **2-block padded** (`padded_full_hash`) | **1 / 42** (2.38%) | 64 B | [`solver/jh256_solver.c`](solver/jh256_solver.c) | `1` zero + **3 / 3** random `SHA-256` | `0.082–0.088 ms` (1T CPU) |
