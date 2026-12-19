# Preimages for Step-Reduced SHA-384 (FIPS 180-4)

Verified **1-block padded** (`111 B`) and **2-block padded** (`239 B`) full-hash preimages (`padded_full_hash`, standard FIPS 180-4 IV and 128-bit big-endian bit-length padding) for step-reduced **SHA-384** (`N = 19 / 80` steps, `23.75%`).

```bash
python3 -B ../../verify.py --family sha384   # hashlib.sha384 self-tests + 8/8 verified preimages + neg controls
```

## Method & Verified Preimages

- **1-Block Padded (`111 B`, [`solver/sha384_n19_1block.c`](solver/sha384_n19_1block.c)):** Uses a dual exact cancellation gadget (`E[9] = 0`, `E[10] = ~0`), a `0 MB` RAM 2-state borrow Carry-DP outer padding solver (`W[15] = 888`, `W[14] = 0`, `W[13] & 0xFF = 0x80`), and 256-branch bit-sliced `H_64` inversion (`4 / 4` targets on 3T M1 Max CPU: `4.657 s` zero; `42.209–125.944 s` random, `57.54 s` median).
- **2-Block Padded (`239 B`, [`solver/sha384_n19_2block.c`](solver/sha384_n19_2block.c)):** Uses `0 MB` RAM bit-sliced `H_64` inversion over two 128-byte blocks (`4 / 4` targets on 3T M1 Max CPU: `10.719 s` zero; `47.158–76.327 s` random, `63.36 s` median).

```bash
make -C solver test
```
