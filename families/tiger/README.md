# Preimages for Step-Reduced Tiger (Anderson–Biham 1995)

Verified **1-block padded** (`padded_full_hash`, `55 B`, standard `0x01` padding, standard 192-bit IV) preimages for step-reduced **Tiger** (`N = 9 / 24` steps, `37.50%`, entering Pass 2 through the full 64-bit key schedule).

```bash
python3 -B ../../verify.py --family tiger   # Anderson-Biham 24-step vectors + 4/4 verified preimages + neg controls
```

## Specification

- **Standard:** Tiger (Anderson & Biham, 1995; 3 passes × 8 steps = 24 steps, 64-byte blocks, 192-bit digest `<3Q`).
- **Padding:** Standard Tiger `0x01` padding (`0x01 || 0...0 || <Q` 64-bit little-endian bit length) over a single 64-byte block (`55`-byte message).
- **Feed-Forward:** Standard Tiger feed-forward `(cv0 ^ a, (b - cv1) mod 2^64, (c + cv2) mod 2^64)`.

## Method & Verified Preimages

- **Standalone C11 Solver ([`solver/tiger_n9_1block.c`](solver/tiger_n9_1block.c)):** Fixes the middle interface `B_3 = 0, C_4 = 0` to split the 9-step compression + key schedule into a single 64-bit claw `L(U_1) == R(B_6)`, enforces `X_6[63:56] = 0x01` with zero overhead via the `T1` top-byte bijection on `B_6`, inverts the key-schedule step `(X_5 + U_4) ^ (~U_4 >> 23)` in `O(1)` via a 3-chunk MSB-to-LSB carry solver, and solves the claw with distinguished-point parallel collision search (`6 MB` RAM).
- **Verified Preimages ([`preimages.json`](preimages.json)):** `4 / 4` targets at `N = 9 / 24` on 3T M1 Max CPU:
  - `1` zero target (`17.703 s`) + `3 / 3` random `SHA-256` targets (`19.203–31.490 s`, `29.568 s` median).

## Standalone C11 Solver

```bash
make -C solver test
./solver/tiger_n9_1block --target 000000000000000000000000000000000000000000000000 --threads 3
```
