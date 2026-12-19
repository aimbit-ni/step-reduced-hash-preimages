# Preimages for Step-Reduced HAVAL-256/4

Verified **1-block padded** (`padded_full_hash`, 117 bytes in a single 128-byte block) preimages and standalone portable C11 solver for step-reduced **HAVAL-256/4** (4 passes, 128 full steps), covering `N = 45..52` steps (up to 40.63%).

```bash
python3 -B ../../verify.py --family haval-256-4   # self-tests + 18/18 verified preimages + neg controls
```

## Specification

- **Variant:** HAVAL v1, 4 passes (`128` steps total; truncated to steps `0..N-1`).
- **Block & Padding:** 128-byte blocks; padding appends `0x01`, zero bytes to byte `118`, version/pass byte `0x01 | (4 << 3) = 0x21` at byte `118`, output-bit byte `8 << 3 = 0x40` at byte `119`, and 64-bit little-endian bit length at bytes `120..127` (`117`-byte messages fit in a single block).
- **IV & Feed-Forward:** Standard 8-word HAVAL IV (`0x243F6A88, 0x85A308D3, 0x13198A2E, 0x03707344, 0xA4093822, 0x299F31D0, 0x082EFA98, 0xEC4E6C89`), wordwise feed-forward modulo `2^32` after the block.
- **Output Encoding:** Little-endian `<8I` (32 bytes / 256 bits).

## Verified Preimages & Scope

- **1-block padded (117 B, [`preimages.json`](preimages.json)):** `18` entries:
  - `N = 45..48`: `1` canonical witness per step (each qualified on `4/4` unseen targets on CPU).
  - `N = 49..50`: `4` unseen-target witnesses per step (`N = 50`: `9.61–40.58 s`, 3T).
  - `N = 51`: `3` witnesses (`1` canonical `47.7 s` on 4T + `2` random `SHA-256` targets in `31.2 s` and `150.9 s` on 6T Apple M1 Max).
  - **`N = 52`:** `3/3` random `SHA-256` targets solved in **`7.690 s`, `9.149 s`, `13.998 s`** (`9.149 s` median, 3T Apple M1 Max, [`solver/haval4_n52_solver.c`](solver/haval4_n52_solver.c)).

## Files

- [`preimages.json`](preimages.json) — 18 verified 1-block padded (117 B) preimages (`N = 45..52`)
- [`solver/haval4_n52_solver.c`](solver/haval4_n52_solver.c) — standalone portable C11 arbitrary-target CPU solver for `N = 52`
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed CPU solve timings
