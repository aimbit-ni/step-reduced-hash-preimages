# Preimages for Round-Reduced Ascon-XOF128 (NIST SP 800-232)

Verified preimages and standalone portable C11 CPU solver for round-reduced **NIST SP 800-232 Ascon-XOF128** (`12` full Ascon-p[12] rounds, little-endian, `0x01` padding, `p^N` applied to every permutation call, 64-bit XOF output):

- **Padded XOF (23 B), `N = 1 / 12` round:** `4` entries in [`preimages.json`](preimages.json) (`1–2 us` on 1T CPU, `ascon_xof64_n2.c`).
- **Padded XOF (15 B), `N = 2 / 12` rounds:** `4` entries in [`preimages.json`](preimages.json) (`1.04–16.51 s`, `2.49 s` median on 3T CPU, `ascon_xof64_n2.c`).

```bash
python3 -B ../../verify.py --family ascon-xof128   # NIST SP 800-232 vectors + all 8 preimages + neg controls
make -C solver all                                 # compiles ascon_xof64_n2
```
