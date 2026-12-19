# Preimages for Step-Reduced HAVAL-128/3

Verified full-hash preimages for step-reduced **3-pass HAVAL-128/3** (`96` full steps, 128-byte blocks, standard IV, standard HAVAL tail/length padding and 128-bit output folding):

- **1-block padded (`padded_full_hash`, 117 B):** 53 steps (`4` entries in [`preimages.json`](preimages.json)).
- **Shared C11 solver:** [`../haval-256-3/solver/haval3_n53_1block.c`](../haval-256-3/solver/haval3_n53_1block.c) (`--mode 128`).

```bash
python3 -B ../../verify.py --family haval-128-3   # sphlib 3.0 vectors + all 4 preimages + neg controls
```

---

## Summary of Results

| Mode | Steps (`N / 96`) | Input Size | Solver | Targets Solved | Hardware | Measured Time (3T Apple M1 Max) |
|---|---:|---:|---|---|---|---|
| **1-block padded** | **53 / 96** (55.21%) | 117 B | [`haval3_n53_1block.c`](../haval-256-3/solver/haval3_n53_1block.c) (`--mode 128`) | 1 canonical zero + **3 / 3** random `SHA-256` targets | 3 CPU threads, `< 1 KB` RAM | `55.187 s` (zero); `15.432–17.683 s` (**`17.152 s` median**) |
