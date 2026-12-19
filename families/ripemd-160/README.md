# Preimages for Step-Reduced RIPEMD-160

Verified **1-block unpadded** (`ripemd160-compress`, `64 B`) and **1-block padded** (`padded_full_hash`, `55 B`) preimages for step-reduced **RIPEMD-160** (`80` steps per parallel branch), reaching `N = 13 / 80` per branch (`26 / 160` total branch steps, `16.25%`) on CPU and `N = 11 / 80` (`13.75%`) for 1-block padded full hash.

```bash
python3 -B ../../verify.py --family ripemd-160   # Bosselaers self-tests + 11/11 verified preimages + neg controls
```

## Specification

- **Step Counting (`N / 80` per branch):** `N` counts compression steps per parallel branch (`left` and `right` each execute steps `0..N-1`).
- **Modes:**
  - `ripemd160-compress`: single raw 64-byte block, standard IV, no Merkle–Damgård padding.
  - `padded_full_hash`: standard Merkle–Damgård little-endian padding (`0x80 || 0...0 || <Q` 64-bit bit length) over a single 64-byte block (`55`-byte message).
- **IV & Feed-Forward:** Standard 5-word RIPEMD-160 IV (`0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0`), combined shifted feed-forward `(h[1]+cl+dr, h[2]+dl+er, h[3]+el+ar, h[4]+al+br, h[0]+bl+cr) mod 2^32`.
- **Output Encoding:** Little-endian `<5I` (20 bytes / 160 bits).

## Verified Preimages & Scope

- **1-block unpadded (`64 B`, [`preimages.json`](preimages.json)):** `4` entries at `N = 13 / 80` per branch (`26 / 160` total steps):
  - `1` zero target (`1.301 s`, 3T M1 Max) + `3 / 3` random `SHA-256` targets (`4.584–12.183 s`, `10.809 s` random median, `7.697 s` overall median, 3T M1 Max at `~571 M/s` via [`solver/ripemd160_n13_compress_solver.c`](solver/ripemd160_n13_compress_solver.c)).
  - Uses zero register bindings and reduces the full 160-bit target to a single 32-bit consistency check on `M8` at `R11`.
- **1-block padded (`55 B`, [`preimages.json`](preimages.json)):** `7` entries:
  - `N = 9`: `1` canonical witness (qualified `4/4` on unseen targets on CPU in `0.54 s` total, 3T M1 Max).
  - `N = 10`: `2` witnesses (`2^40.0` sweep on Tesla T4 GPU).
  - `N = 11`: `4 / 4` random `SHA-256` targets via a `2^40.0` additive-register-binding sweep (`32–121 s`, median `44.5 s` on Tesla T4 GPU at `19.24 B/s`; same construction runs at `0.532 B/s` on 8T Apple M1 Max CPU).

## Standalone C11 Solver (`N = 13`, 1-Block Unpadded)

```bash
make -C solver test
./solver/ripemd160_n13_compress_solver --target 0000000000000000000000000000000000000000 --threads 3
```

## Files

- [`preimages.json`](preimages.json) — 11 verified preimages (`4` unpadded `N = 13` + `7` 1-block padded `N = 9..11`)
- [`solver/ripemd160_n13_compress_solver.c`](solver/ripemd160_n13_compress_solver.c) — standalone C11 CPU solver for arbitrary 160-bit targets at `N = 13` (`ripemd160-compress`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed CPU and GPU solve timings
