# Preimages for Step-Reduced FIPS 180-4 SHA-1 (`N = 20`)

Verified `padded_full_hash` preimages for standard **FIPS 180-4 SHA-1** (80 full steps), reaching **`N = 20` steps (25.00%)** on 119-byte two-block messages.

```bash
python3 -B ../../verify.py --family sha1   # FIPS 180-4 + hashlib.sha1 self-tests + 5/5 verified preimages + neg controls
```

## Specification

- **Standard:** Exact **FIPS 180-4 SHA-1** (distinct from the synthetic `SHA1v` benchmark variant in [`families/sha1v/`](../sha1v/)):
  - Message schedule: `W[i] = ROTL(W[i-3] ^ W[i-8] ^ W[i-14] ^ W[i-16], 1)` for `i >= 16`.
  - Step update: `T = ROTL(A, 5) + f_i(B, C, D) + E + K_i + W[i] (mod 2^32)`, `(A, B, C, D, E) <- (T, A, ROTL(B, 30), C, D)`.
  - Round 1 (`0 <= i < 20`): `f_i(B, C, D) = (B & C) | (~B & D)`, `K_i = 0x5A827999`.
- **Padding:** Standard Merkle–Damgård big-endian padding (`0x80 || 0...0 || >Q` 64-bit bit length) over 64-byte blocks (`119`-byte 2-block messages).
- **IV & Feed-Forward:** Standard 5-word SHA-1 IV (`0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0`), wordwise feed-forward modulo `2^32` after every block.
- **Output Encoding:** Big-endian `>5I` (20 bytes / 160 bits).
- **Full-Round Self-Test:** [`verifiers/sha1.py`](../../verifiers/sha1.py) verifies official FIPS 180-4 test vectors and cross-checks 80-step output directly against Python's `hashlib.sha1`.

## Verified Frontier & Current Scope

- **Verified preimages ([`preimages.json`](preimages.json)):** `5` entries at `N = 20` (119-byte 2-block messages): 1 canonical target (`23.16 s` cold on 4T) + `4/4` random targets (`0.2 s, 0.9 s, 4.9 s, 5.4 s`, `2.9 s` median on 4T).
- **Pending:** Standalone C solver release and a `>= 100`-target pre-committed uniform random benchmark suite are pending.

## Files

- [`preimages.json`](preimages.json) — 5 verified 119-byte `padded_full_hash` preimages (`N = 20`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed CPU solve timings
