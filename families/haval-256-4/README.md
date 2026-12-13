# Preimages for Step-Reduced HAVAL-256/4 (`N = 45..50`)

Verified `padded_full_hash` preimages for step-reduced **HAVAL-256/4** (4 passes, 128 full steps), reaching **`N = 50` steps (39.06%)** on 117-byte single-block messages.

```bash
python3 -B ../../verify.py --family haval-256-4   # self-tests + 12/12 verified preimages + neg controls
```

## Specification

- **Variant:** HAVAL v1, 4 passes (`128` steps total; truncated to steps `0..N-1`).
- **Block & Padding:** 128-byte blocks; padding appends `0x01`, zero bytes to byte `118`, version/pass byte `0x01 | (4 << 3) = 0x21` at byte `118`, output-bit byte `8 << 3 = 0x40` at byte `119`, and 64-bit little-endian bit length at bytes `120..127` (so `117`-byte messages fit in a single block).
- **IV & Feed-Forward:** Standard 8-word HAVAL IV (`0x243F6A88, 0x85A308D3, 0x13198A2E, 0x03707344, 0xA4093822, 0x299F31D0, 0x082EFA98, 0xEC4E6C89`), wordwise feed-forward modulo `2^32` after every block.
- **Output Encoding:** Little-endian `<8I` (32 bytes / 256 bits).

## Verified Frontier & Current Scope

- **Verified preimages ([`preimages.json`](preimages.json)):** `12` entries (`N = 45..48` 1 canonical witness each; `N = 49` 4 witnesses; `N = 50` 4 witnesses), all qualified via `4/4` dynamic CPU runs.
- **Pending:** Standalone C solver release and a `>= 100`-target pre-committed uniform random benchmark suite are pending.

## Files

- [`preimages.json`](preimages.json) — 12 verified 117-byte `padded_full_hash` preimages (`N = 45..50`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed `4/4` dynamic solve timings and probe results
