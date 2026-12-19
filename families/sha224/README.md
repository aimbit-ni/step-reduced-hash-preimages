# Preimages for Step-Reduced SHA-224 (FIPS 180-4)

Verified **1-block padded** (`padded_full_hash`, `55 B`, standard FIPS 180-4 IV and 64-bit big-endian bit-length padding) preimages for step-reduced **SHA-224** (`N = 19 / 64` steps, `29.69%`).

```bash
python3 -B ../../verify.py --family sha224   # hashlib.sha224 self-tests + 4/4 verified preimages + neg controls
```

## Method & Verified Preimages

- **Standalone C11 Solver ([`solver/sha224_n19_1block.c`](solver/sha224_n19_1block.c)):** Exploits truncation of `H[7]` (`A[12]` unconstrained) to peel padding at `w = 2` (`popcount(A[5] ^ A[6]) <= 2`) in `< 0.2 s`, followed by indexed table-assisted inner solve (`512 MB` RAM).
- **Verified Preimages ([`preimages.json`](preimages.json)):** `4 / 4` targets at `N = 19 / 64` on 3T M1 Max CPU:
  - `1` zero target (`5.388 s` solve / `6.962 s` total) + `3 / 3` random `SHA-256` targets (`4.843–9.813 s`, `7.764 s` solve median).

```bash
make -C solver test
```
