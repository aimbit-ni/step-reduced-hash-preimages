# Preimages for Step-Reduced FIPS 180-4 SHA-1 (`N = 20..21`)

Verified **2-block padded** (`padded_full_hash`, 119 bytes) preimages and a standalone C11 solver for arbitrary targets on standard **FIPS 180-4 SHA-1** (80 full steps), covering `N = 20..21` steps (up to 26.25%).

```bash
python3 -B ../../verify.py --family sha1   # FIPS 180-4 + hashlib.sha1 self-tests + 26/26 verified preimages + neg controls
cc -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread solver/sha1_n21.c -o solver/sha1_n21
./solver/sha1_n21 --self-test
./solver/sha1_n21 0000000000000000000000000000000000000000 --threads 8
```

## Specification

- **Standard:** Exact **FIPS 180-4 SHA-1** (distinct from the synthetic `SHA1v` benchmark variant in [`families/sha1v/`](../sha1v/)):
  - Message schedule: `W[i] = ROTL(W[i-3] ^ W[i-8] ^ W[i-14] ^ W[i-16], 1)` for `i >= 16`.
  - Step update: `T = ROTL(A, 5) + f_i(B, C, D) + E + K_i + W[i] (mod 2^32)`, `(A, B, C, D, E) <- (T, A, ROTL(B, 30), C, D)`.
  - Round 1 (`0 <= i < 20`): `f_i(B, C, D) = (B & C) | (~B & D)`, `K_i = 0x5A827999`.
  - Round 2 (`i = 20`): `f_20(B, C, D) = B ^ C ^ D`, `K_20 = 0x6ED9EBA1`.
- **Padding:** Standard Merkle–Damgård big-endian padding (`0x80 || 0...0 || >Q` 64-bit bit length) over 64-byte blocks (`119`-byte 2-block messages).
- **IV & Feed-Forward:** Standard 5-word SHA-1 IV (`0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0`), wordwise feed-forward modulo `2^32` after every block.
- **Output Encoding:** Big-endian `>5I` (20 bytes / 160 bits).
- **Full-Round Self-Test:** [`verifiers/sha1.py`](../../verifiers/sha1.py) verifies official FIPS 180-4 test vectors and cross-checks 80-step output directly against Python's `hashlib.sha1`.

## Verified Frontier & Current Scope

- **Verified preimages ([`preimages.json`](preimages.json)):** `26` entries (`2-block padded`, 119 bytes):
  - **`N = 21` (26.25%):** `21` entries — `1` canonical zero (`0.786 s`) and `20 / 20` pre-committed uniform random `SHA-256` targets (`sha1-n21-0..19`) solved on Apple M1 Max 8T CPU in `0.155–15.577 s` (`3.243 s` median, `4.378 s` mean, `0` timeouts) via the standalone arbitrary-target C11 solver [`solver/sha1_n21.c`](solver/sha1_n21.c) (`2^32.0` Block 2 + `2^32.0` Block 1, `< 1 KB` RAM, `2.2–2.7 B/s`).
  - **`N = 20` (25.00%):** `5` entries — `1` canonical target (`23.16 s`, 4T) and `4 / 4` random targets (`0.2–5.4 s`, `2.9 s` median, 4T).

## Files

- [`solver/sha1_n21.c`](solver/sha1_n21.c) — standalone zero-dependency C11 multi-threaded `N = 21` solver (`--self-test` clean under `-Wpedantic`)
- [`preimages.json`](preimages.json) — 26 verified 119-byte `padded_full_hash` preimages (`N = 20..21`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed CPU solve timings and `20/20` pre-committed random benchmark statistics
