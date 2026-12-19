# Preimages for Round-Reduced SHA3-256 (FIPS 202)

Verified full-hash preimages and standalone portable C11 CPU solver for round-reduced **FIPS 202 SHA3-256** (`24` full Keccak-f[1600] rounds, rate `136 B`, domain suffix `0x06..0x80`, full 256-bit targets):

- **1-block padded (135 B), `N = 2 / 24` rounds:** `4` entries in [`preimages.json`](preimages.json) (`0.211–0.243 ms` on 1T CPU, `sha3_256_n2.c`).

```bash
python3 -B ../../verify.py --family sha3-256   # FIPS 202 vectors + all 4 preimages + neg controls
make -C solver all test                        # compiles and self-tests sha3_256_n2
```
