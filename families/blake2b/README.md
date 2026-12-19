# Preimages for Step-Reduced BLAKE2b-512 (RFC 7693)

Verified full-hash preimages and standalone portable C11 CPU solver for step-reduced **RFC 7693 BLAKE2b-512** (`12` full rounds = `96` `G`-steps, 64-bit words, unkeyed, standard IV and finalization, full 512-bit targets):

- **1-block (128 B), `1.0` round (`8G / 96G`):** `4` entries in [`preimages.json`](preimages.json) (`O(1)`, `< 1 us` on 1T CPU, `blake2b_n1.c`).

```bash
python3 -B ../../verify.py --family blake2b   # RFC 7693 vectors + all 4 preimages + neg controls
make -C solver all test                       # compiles and self-tests blake2b_n1
```
