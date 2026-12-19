# Preimages for Step-Reduced Original RIPEMD (RIPE 1992)

Verified **1-block unpadded** (`ripemd0-compress`, `64 B`, standard IV) preimages for step-reduced **Original RIPEMD** (RIPE 1992; `48` steps per parallel branch = `96` total steps), reaching `N = 18 / 48` per branch (`36 / 96` total steps, `37.50%`) on CPU.

```bash
python3 -B ../../verify.py --family ripemd-0   # official 48-step vectors + 4/4 verified preimages + neg controls
make -C solver all test                        # compiles and self-tests rmd0_unpadded_n18
```

## Summary of Results

| Setting | Steps (`N / 48` per branch) | Input Size | Solver | Targets Solved | Measured Time (3T Apple M1 Max) |
|---|---:|---:|---|---|---|
| **1-block unpadded** (`ripemd0-compress`) | **18 / 48** (`36 / 96`, 37.50%) | 64 B | [`solver/rmd0_unpadded_n18.c`](solver/rmd0_unpadded_n18.c) | `1` zero + **3 / 3** random `SHA-256` | `2.465–25.338 s` (**`4.579 s` median**) |
