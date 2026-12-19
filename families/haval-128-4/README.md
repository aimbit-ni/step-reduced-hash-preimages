# Preimages for Step-Reduced HAVAL-128/4

Verified **1-block padded** (`padded_full_hash`, 117 bytes in a single 128-byte block) preimages and standalone portable C11 solver for step-reduced **HAVAL-128/4** (4 passes, 128 full steps), covering `N = 41..52` steps (up to 40.63%).

```bash
python3 -B ../../verify.py --family haval-128-4   # self-tests + 25/25 verified preimages + neg controls
```

## Specification

- **Variant:** HAVAL v1, 4 passes (`128` steps total; truncated to steps `0..N-1`).
- **Block & Padding:** 128-byte blocks; padding appends `0x01`, zero bytes to byte `118`, version/pass byte `0x01 | (4 << 3) = 0x21` at byte `118`, output-bit byte `4 << 3 = 0x20` at byte `119`, and 64-bit little-endian bit length at bytes `120..127` (`117`-byte messages fit in a single block).
- **IV & Feed-Forward:** Standard 8-word HAVAL IV, wordwise feed-forward modulo `2^32` after the block.
- **Output Folding (`_mix128`):** After the final block, the 8 state words `s0..s7` are folded into 4 words via `s0 + _mix128(s7, s4, s5, s6, 24)`, `s1 + _mix128(s6, s7, s4, s5, 16)`, `s2 + _mix128(s5, s6, s7, s4, 8)`, `s3 + _mix128(s4, s5, s6, s7, 0)` (mod `2^32`) and encoded as little-endian `<4I` (16 bytes / 128 bits).

## Verified Preimages & Scope

- **1-block padded (117 B, [`preimages.json`](preimages.json)):** `25` entries:
  - `N = 41..45`: `1` canonical witness per step (each qualified on `4/4` unseen targets on CPU).
  - `N = 46`: `5` witnesses (`1` canonical + `4/4` random targets).
  - `N = 47`: `4` unseen-target witnesses (`1.85–28.68 s`, 4T).
  - `N = 48..50`: `1` witness per step (`2.9–5.4 s`, 4T).
  - `N = 51`: `5` witnesses (`1` canonical `17.1 s` + `4/4` random `SHA-256` targets in `18.3–40.4 s`, median `38.5 s` on 4T Apple M1 Max).
  - **`N = 52`:** `3/3` random `SHA-256` targets solved in **`12.477 s`, `33.556 s`, `42.461 s`** (`33.556 s` median, 3T Apple M1 Max, [`solver/haval4_n52_solver.c`](solver/haval4_n52_solver.c) with `--mode 128`).

## Files

- [`preimages.json`](preimages.json) — 25 verified 1-block padded (117 B) preimages (`N = 41..52`)
- [`solver/haval4_n52_solver.c`](solver/haval4_n52_solver.c) — standalone portable C11 arbitrary-target CPU solver for `N = 52` (`--mode 128`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed CPU solve timings
