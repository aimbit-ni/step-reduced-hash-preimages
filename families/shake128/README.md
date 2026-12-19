# Preimages for Round-Reduced SHAKE128 (FIPS 202)

Verified preimages and standalone portable C11 CPU solver for round-reduced **FIPS 202 SHAKE128** (`24` full Keccak-f[1600] rounds, rate `168 B`, domain suffix `0x1F..0x80`, 128-bit XOF output):

- **1-block padded (167 B), `N = 3 / 24` rounds:** `4` entries in [`preimages.json`](preimages.json) (`0.131–0.144 ms` on 1T CPU, `shake128_n3.c`).

```bash
python3 -B ../../verify.py --family shake128   # FIPS 202 vectors + all 4 preimages + neg controls
make -C solver all test                        # compiles and self-tests shake128_n3
```
