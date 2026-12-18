# Preimages for Step-Reduced HAVAL-128/4 (`N = 41..46`)

Verified `padded_full_hash` preimages for step-reduced **HAVAL-128/4** (4 passes, 128 full steps), reaching **`N = 46` steps (35.94%)** on 117-byte single-block messages.

```bash
python3 -B ../../verify.py --family haval-128-4   # self-tests + 10/10 verified preimages + neg controls
```

## Specification

- **Variant:** HAVAL v1, 4 passes (`128` steps total; truncated to steps `0..N-1`).
- **Block & Padding:** 128-byte blocks; padding appends `0x01`, zero bytes to byte `118`, version/pass byte `0x01 | (4 << 3) = 0x21` at byte `118`, output-bit byte `4 << 3 = 0x20` at byte `119`, and 64-bit little-endian bit length at bytes `120..127` (`117`-byte messages fit in a single block).
- **IV & Feed-Forward:** Standard 8-word HAVAL IV, wordwise feed-forward modulo `2^32` after every block.
- **Output Folding (`_mix128`):** After the final block, the 8 state words `s0..s7` are folded into 4 words via `s0 + _mix128(s7, s4, s5, s6, 24)`, `s1 + _mix128(s6, s7, s4, s5, 16)`, `s2 + _mix128(s5, s6, s7, s4, 8)`, `s3 + _mix128(s4, s5, s6, s7, 0)` (mod `2^32`) and encoded as little-endian `<4I` (16 bytes / 128 bits).

## Verified Frontier & Current Scope

- **Verified preimages ([`preimages.json`](preimages.json)):** `10` entries (`N = 41..45` canonical entries qualified via `4/4` dynamic CPU runs; `N = 46` 5 entries: 1 canonical + `4/4` random targets in `4.4–14.3 s`, `6.75 s` median on 2T).
- **Pending:** Standalone C solver release and a `>= 100`-target pre-committed uniform random benchmark suite are pending.

## Files

- [`preimages.json`](preimages.json) — 10 verified 117-byte `padded_full_hash` preimages (`N = 41..46`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed CPU solve timings
