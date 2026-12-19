# Preimages for Step-Reduced BLAKE3

Verified full-hash preimages and standalone portable C11 CPU solvers for step-reduced single-block **BLAKE3** (`7` full rounds = `56` `G`-steps, 32-bit words, standard IV, flags `CHUNK_START | CHUNK_END | ROOT = 0x0B`, full 256-bit targets):

- **1-block (64 B), `1.0` round (`8G / 56G`):** `4` entries in [`preimages.json`](preimages.json) (`O(1)`, `< 1 us` on 1T CPU, `blake3_n1.c`).
- **1-block (64 B), `1.125` rounds (`9G / 56G`):** `4` entries in [`preimages.json`](preimages.json) (`O(1)`, `< 1 us` on 1T CPU, `blake3_g9.c`).

```bash
python3 -B ../../verify.py --family blake3    # official BLAKE3 vectors + all 8 preimages + neg controls
make -C solver all test                       # compiles and self-tests blake3_n1 and blake3_g9
```
