# Preimages for Round-Reduced Streebog-256 (RFC 6986 / GOST R 34.11-2012)

Verified **full RFC 6986 padded-hash** (`streebog-256-rfc6986-n1`, standard `IV_256 = 0x01^64`, RFC 6986 `0x01 || 0...0` padding, `g_N`, `g_0(N)`, and `g_0(Sigma)`) preimages for round-reduced **Streebog-256** (`N = 1 / 12` rounds, `8.33%`, full 256-bit digest).

```bash
python3 -B ../../verify.py --family streebog-256   # 6/6 RFC 6986 12-round vectors + 4/4 verified preimages + neg controls
make -C solver all test                            # compiles and self-tests streebog_n1_solver
```

## Method & Summary of Results

- **Standalone C11 Solver ([`solver/streebog_n1_solver.c`](solver/streebog_n1_solver.c)):** Combines `64`-byte decoupled 4-block `Sigma`-invariant zero-sum gadgets (`m_1[r,c]=x, m_2[r,c]=255-x`, constant 512-bit modular sum) with full-rank `32 x 32` GF(2) half-state inversion of `g_0^{(1)}(0, h_N, Sigma*)[4..7] == Target_256` to solve full RFC 6986 Streebog-256 deterministically in `O(1)` (`< 1 ms`, `32,832 B` message). Also supports `--mode 512` for Streebog-512 multi-block chaining.
- **Verified Preimages ([`preimages.json`](preimages.json)):** `1` zero (`0.531 ms`) + `3 / 3` random `SHA-256` targets (`0.683–0.793 ms`, `0.713 ms` median, 1T CPU).
