# Preimages for Step-Reduced RIPEMD-256 (`N = 9..14` Steps per Branch)

Verified `padded_full_hash` preimages for step-reduced **RIPEMD-256** (64 steps per parallel branch), reaching **`N = 14` steps/branch (21.88%)** on 119-byte two-block messages.

```bash
python3 -B ../../verify.py --family ripemd-256   # Bosselaers self-tests + 20/20 verified preimages + neg controls
```

## Specification

- **Step Counting (`N / 64` per branch):** `N` counts compression steps **per parallel branch** (`left` and `right` each execute steps `0..N-1`). Inter-branch word swaps occur every 16 steps (`step % 16 == 15`), so no swaps occur for `N < 16`.
- **Padding:** Standard Merkle–Damgård little-endian padding (`0x80 || 0...0 || <Q` 64-bit bit length) over 64-byte blocks (`55`-byte 1-block messages for `N = 9..11`; `119`-byte 2-block messages for `N = 12..14`).
- **IV & Feed-Forward:** Standard 8-word RIPEMD-256 IV (`0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0x76543210, 0xFEDCBA98, 0x89ABCDEF, 0x01234567`), wordwise feed-forward modulo `2^32` on both branches after every block.
- **Output Encoding:** Little-endian `<8I` (32 bytes / 256 bits).

## Verified Frontier & Current Scope

- **Verified preimages ([`preimages.json`](preimages.json)):** `20` entries (`N = 9..11` 1 canonical witness each at 55 B; `N = 12` 8 witnesses at 119 B: `4/4` dynamic + `4/4` blind search; `N = 13` 4 witnesses at 119 B: `4/4` dynamic; `N = 14` 5 witnesses at 119 B: 1 target at `17.2 s` on 4T + canonical and 3 random targets in `27.2–46.8 s` on 2T).
- **Pending:** Standalone C solver release and a `>= 100`-target pre-committed uniform random benchmark suite are pending.

## Files

- [`preimages.json`](preimages.json) — 20 verified `padded_full_hash` preimages (`N = 9..14`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed CPU solve timings
