# Preimages for Step-Reduced SHA-512/256 (FIPS 180-4)

Verified **1-block padded** (`padded_full_hash`, `111 B`, standard FIPS 180-4 IV and 128-bit big-endian bit-length padding) preimages for step-reduced **SHA-512/256** (`N = 19 / 80` steps, `23.75%`).

```bash
python3 -B ../../verify.py --family sha512-256   # hashlib.new("sha512_256") self-tests + 4/4 verified preimages + neg controls
```

## Method & Verified Preimages

- **Standalone C11 Solver ([`solver/sha512_256_n19_1block.c`](solver/sha512_256_n19_1block.c)):** Exploits truncation of `H[4..7]` together with a dual cancellation gadget (`A[5]=A[6]=A[8]=A[9]=0, A[10]=~0`) so `W[15] = 888` and `W[14] = 0` peel linearly in `< 1 ms`, followed by a `0 MB` RAM bit-sliced `H_64` inner search.
- **Verified Preimages ([`preimages.json`](preimages.json)):** `4 / 4` targets at `N = 19 / 80` on 3T M1 Max CPU (`0 MB` RAM):
  - `1` zero target (`1.477 s`) + `3 / 3` random `SHA-256` targets (`0.138–27.986 s`, `1.029 s` median).

```bash
make -C solver test
```
