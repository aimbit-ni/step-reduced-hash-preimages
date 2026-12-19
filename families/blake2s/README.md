# Preimages for Step-Reduced BLAKE2s-256 (RFC 7693)

Verified full-hash preimages and standalone portable C11 CPU solvers for step-reduced **RFC 7693 BLAKE2s-256** (`10` full rounds = `80` `G`-steps, 32-bit words, unkeyed, standard IV and finalization, full 256-bit targets):

- **1-block (64 B), `1.0` round (`8G / 80G`):** `4` entries in [`preimages.json`](preimages.json) (`O(1)`, `< 1 us` on 1T CPU, `blake2s_n1.c`).
- **1-block (64 B), `1.125` rounds (`9G / 80G`):** `4` entries in [`preimages.json`](preimages.json) (`0.57–5.25 s` on 3T CPU, `blake2s_g9.c`).

```bash
python3 -B ../../verify.py --family blake2s   # RFC 7693 vectors + all 8 preimages + neg controls
make -C solver all test                       # compiles and self-tests blake2s_n1 and blake2s_g9
```
