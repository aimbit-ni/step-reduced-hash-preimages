# Preimages for Round-Reduced Whirlpool (ISO/IEC 10118-3)

Verified **padded full-hash** (`whirlpool-padded`, standard IV `0^{512}`, official ISO/IEC 10118-3 256-bit big-endian bit-length padding) preimages for round-reduced **Whirlpool** (`N = 1 / 10` rounds, `10.00%`, full 512-bit digest).

```bash
python3 -B ../../verify.py --family whirlpool   # 8/8 ISO/IEC 10118-3 full-round vectors + 4/4 verified preimages + neg controls
```

## Specification

- **Standard:** ISO/IEC 10118-3 (10 full rounds, 64-byte state and block size, 512-bit digest).
- **IV & Feed-Forward:** Standard all-zero 64-byte IV, Miyaguchi–Preneel feed-forward `H' = E_H(M) ^ H ^ M`.
- **Padding:** Standard ISO/IEC 10118-3 padding (`0x80 || 0...0 || 256-bit big-endian bit length`).
- **Round Counting (`N / 10`):** `N = 1` applies the initial whitening `M ^ H` followed by 1 full key-schedule round and 1 full state round (`SubBytes`, `ShiftColumns`, `MixRows`, `AddRoundKey`) plus Miyaguchi–Preneel feed-forward.

## Method & Verified Preimages

- **Exact `O(1)` Row-Commutator Construction ([`solver/whirlpool_n1_solver.c`](solver/whirlpool_n1_solver.c)):**
  - In 1-round Whirlpool, changing a single row of `H` via a message block perturbs multiple rows through `ShiftColumns` and `MixRows`.
  - Four-block commutator sandwiches `(A, M_k, A, M_k)` cancel off-target perturbations algebraically, yielding deterministic `O(1)` preimages (`5121 B`, 81 compression blocks after padding) for arbitrary 512-bit digests in `~0.13 ms` on a single CPU core.
- **Verified Preimages ([`preimages.json`](preimages.json)):** `4 / 4` targets at `N = 1 / 10`:
  - `1` zero target (`0.121 ms`, 1T CPU) + `3 / 3` random `SHA-256`-derived 512-bit targets (`0.128–0.141 ms`, `0.129 ms` median, 1T CPU).

## Standalone C11 Solver

```bash
make -C solver test
./solver/whirlpool_n1_solver --target 00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000
```

## Files

- [`preimages.json`](preimages.json) — 4 verified padded full-hash preimages (`N = 1 / 10`, `5121 B`)
- [`solver/whirlpool_n1_solver.c`](solver/whirlpool_n1_solver.c) — standalone C11 solver (`O(1)` deterministic, arbitrary 512-bit targets)
- [`solver/Makefile`](solver/Makefile) — build, self-test, and clean rules
