# Preimages for Step-Reduced SHA-384 (FIPS 180-4)

Verified **2-block padded** (`padded_full_hash`, `239 B`, standard FIPS 180-4 IV and 128-bit big-endian bit-length padding) preimages for step-reduced **SHA-384** (`N = 19 / 80` steps, `23.75%`).

```bash
python3 -B ../../verify.py --family sha384   # hashlib.sha384 self-tests + 4/4 verified preimages + neg controls
```

## Method & Verified Preimages

- **Standalone C11 Solver ([`solver/sha384_n19_2block.c`](solver/sha384_n19_2block.c)):** Uses `0 MB` RAM bit-sliced `H_64` inversion over two 128-byte blocks (`239 B` message).
- **Verified Preimages ([`preimages.json`](preimages.json)):** `4 / 4` targets at `N = 19 / 80` on 3T M1 Max CPU (`0 MB` RAM):
  - `1` zero target (`10.719 s`) + `3 / 3` random `SHA-256` targets (`47.158–76.327 s`, `63.358 s` median).

```bash
make -C solver test
```
