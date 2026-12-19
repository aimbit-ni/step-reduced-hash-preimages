# Preimages for Round-Reduced SHA3-384 (FIPS 202)

Verified **2-block padded** (`207 B`, standard zero IV, standard FIPS 202 `0x06` + `pad10*1` padding, **full 384-bit digest**) preimages for round-reduced **FIPS 202 SHA3-384** (`N = 2 / 24` rounds, `8.33%`).

```bash
python3 -B ../../verify.py --family sha3-384   # hashlib.sha3_384 24-round self-tests + 4/4 verified preimages + neg controls
make -C solver all test                        # compiles and self-tests sha3_384_n2
```

## Method & Verified Preimages

- **Standalone C11 Solver ([`solver/sha3_384_n2.c`](solver/sha3_384_n2.c)):** Combines a 64-dimensional Block-1 affine family stepped by Gray-code with a constant full-rank circulant `64 x 64` Block-2 inverse (`16 KB` L1 LUT) and a 3-instruction `B0[2][2] == 0` pre-filter (`~220 M/s` on 3T CPU).
- **Verified Preimages ([`preimages.json`](preimages.json)):** `4 / 4` targets (`1` zero `16.94 s` + `3` random `SHA-256` targets `22.23–223.70 s`, `87.00 s` mean on 3T M1 Max CPU).
