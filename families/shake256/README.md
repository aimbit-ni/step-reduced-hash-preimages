# Preimages for Round-Reduced SHAKE256 (FIPS 202, 128-Bit XOF)

Verified **4-block padded** (`543 B`, standard zero IV, standard FIPS 202 `0x1F` + `pad10*1` padding, **128-bit XOF output**) preimages for round-reduced **FIPS 202 SHAKE256** (`N = 3 / 24` rounds, `12.50%`).

```bash
python3 -B ../../verify.py --family shake256   # hashlib.shake_256 24-round self-tests + 4/4 verified preimages + neg controls
make -C solver all test                        # compiles and self-tests shake256_n3_128bit
```

## Method & Verified Preimages

- **Standalone C11 Solver ([`solver/shake256_n3_128bit.c`](solver/shake256_n3_128bit.c)):** Uses 3-block target-independent capacity-parity bootstrapping (`D = 163` free 2-round affine bits with exact `0x9F` padding alignment) plus exact Round-2 `chi` linearization (`108 / 128` bits linear, `20` residual bits checked via Gray-code).
- **Verified Preimages ([`preimages.json`](preimages.json)):** `4 / 4` targets (`1` zero + `3` random `SHA-256`, `0.04–0.16 s`, `0.08 s` mean on 3T M1 Max CPU).
