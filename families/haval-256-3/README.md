# Preimages for Step-Reduced HAVAL-256/3

Verified full-hash preimages and standalone portable C11 CPU solver for step-reduced **3-pass HAVAL-256/3** (`96` full steps, 128-byte blocks, standard IV, standard HAVAL tail/length padding, full 256-bit targets):

- **1-block padded (`padded_full_hash`, 117 B):** 53 steps (`4` entries in [`preimages.json`](preimages.json)).

```bash
python3 -B ../../verify.py --family haval-256-3   # sphlib 3.0 vectors + all 4 preimages + neg controls
make -C solver all                                # compiles haval3_n53_1block (supports --mode 256 and --mode 128)
```

---

## Summary of Results

| Mode | Steps (`N / 96`) | Input Size | Solver | Targets Solved | Hardware | Measured Time (3T Apple M1 Max) |
|---|---:|---:|---|---|---|---|
| **1-block padded** | **53 / 96** (55.21%) | 117 B | [`solver/haval3_n53_1block.c`](solver/haval3_n53_1block.c) | 1 canonical zero + **3 / 3** random `SHA-256` targets | 3 CPU threads, `< 1 KB` RAM | `3.957 s` (zero); `9.522–13.601 s` (**`9.729 s` median**) |

---

## Method Summary

1. **7-step Pass-2 kill template for `Q_35`:** Fixing `Q_30 = Q_33 = Q_34 = Q_37 = 0` and `Q_32 = Q_36 = Q_38 = Q_39 = ~0` decouples `Q_35` so it appears solely in `W[18]` (`+Q_35`) and `W[22]` (`-ROTR(Q_35, 11)`).
2. **Closed-form boundary & padding:** A universal precomputed padding-valid boundary `(Q_24..Q_31)` fixes the 117-byte HAVAL-3 tail (`W[29]`, `W[30] = 936`, `W[31] = 0`); `Q_40` forces `Q_0 = 0, Q_2 = ~0`, allowing an exact `O(1)` solve for `Q_6` (`Q_8 = 0`) across all `2^32` values of `Q_44` while `Q_43` is solved analytically from step 48 (`W[30] = 936`).
3. **Single 32-bit check:** Only `step 22` (`W[22]`) remains unchecked (`~255M` candidates/s on 3 CPU threads, `< 1 KB` RAM).
