# Preimages for Step-Reduced HAVAL-256/5

Verified **2-block padded** (`padded_full_hash`, `245 B`, `N = 53 / 160`, `33.13%`) and **1-block padded** (`padded_full_hash`, `117 B`, `N = 52 / 160`, `32.50%`) preimages for step-reduced **HAVAL-256/5** (standard 128-byte HAVAL-5 v1 padding, standard IV).

```bash
python3 -B ../../verify.py --family haval-256-5   # sphlib 3.0 160-step vectors + 8/8 verified preimages + neg controls
make -C solver all test                           # compiles and self-tests N=52 1-block and N=53 2-block solvers
```

## Summary of Results

| Mode | Steps (`N / 160`) | Input Size | Solver | Targets Solved | Measured Time (3T Apple M1 Max, `0 MB` RAM) |
|---|---:|---:|---|---|---|
| **2-block padded** | **53 / 160** (33.13%) | 245 B | [`solver/haval5_n53_2block.c`](solver/haval5_n53_2block.c) | `1` zero + **3 / 3** random `SHA-256` | `24.68–56.52 s` (**`34.86 s` mean**) |
| **1-block padded** | **52 / 160** (32.50%) | 117 B | [`solver/haval5_n52_1block.c`](solver/haval5_n52_1block.c) | `1` zero + **3 / 3** random `SHA-256` | `6.02–62.17 s` (**`38.61 s` median**) |
