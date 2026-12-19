# Preimages for Step-Reduced FIPS 180-4 SHA-1

Verified preimages and standalone portable C11 CPU solvers for arbitrary targets on standard **FIPS 180-4 SHA-1** (80 full steps) across three distinct settings:

- **1-block unpadded (`sha1-compress`, 64 B):** `N = 22 / 80` (`27.50%`, `4` entries).
- **1-block padded (`padded_full_hash`, 55 B):** `N = 21 / 80` (`26.25%`, `4` entries).
- **2-block padded (`padded_full_hash`, 119 B):** `N = 20..21 / 80` (`26.25%`, `26` entries).

```bash
python3 -B ../../verify.py --family sha1   # FIPS 180-4 + hashlib.sha1 self-tests + 34/34 verified preimages + neg controls
python3 -B ../../solve.py sha1-n21-1blk --target-text "test" --mini-verify
python3 -B ../../solve.py sha1-n22 --target-text "test" --mini-verify
```

## Specification

- **Standard:** Exact **FIPS 180-4 SHA-1** (distinct from the synthetic `SHA1v` benchmark variant in [`families/sha1v/`](../sha1v/)):
  - Message schedule: `W[i] = ROTL(W[i-3] ^ W[i-8] ^ W[i-14] ^ W[i-16], 1)` for `i >= 16`.
  - Step update: `T = ROTL(A, 5) + f_i(B, C, D) + E + K_i + W[i] (mod 2^32)`, `(A, B, C, D, E) <- (T, A, ROTL(B, 30), C, D)`.
  - Round 1 (`0 <= i < 20`): `f_i(B, C, D) = (B & C) | (~B & D)`, `K_i = 0x5A827999`.
  - Round 2 (`20 <= i < 40`): `f_i(B, C, D) = B ^ C ^ D`, `K_i = 0x6ED9EBA1`.
- **Padding:** Standard Merkle–Damgård big-endian padding (`0x80 || 0...0 || >Q` 64-bit bit length) over 64-byte blocks (`55`-byte 1-block and `119`-byte 2-block messages) for `padded_full_hash`; raw 64-byte single block with standard IV and feed-forward for `sha1-compress`.
- **IV & Feed-Forward:** Standard 5-word SHA-1 IV (`0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0`), wordwise feed-forward modulo `2^32` after every block.
- **Output Encoding:** Big-endian `>5I` (20 bytes / 160 bits).
- **Full-Round Self-Test:** [`verifiers/sha1.py`](../../verifiers/sha1.py) verifies official FIPS 180-4 test vectors and cross-checks 80-step output directly against Python's `hashlib.sha1`.

## Verified Frontier & Current Scope

- **Verified preimages ([`preimages.json`](preimages.json)):** `34` entries:
  - **`N = 22` (27.50%, 1-block unpadded, 64 B):** `4` entries — `1` canonical zero (`150.303 s`) and `3 / 3` random `SHA-256` targets (`36.832–161.570 s`, `150.28 s` median, 3T M1 Max, `< 1 KB` RAM) via [`solver/sha1_n22_unpad_solver.c`](solver/sha1_n22_unpad_solver.c) (triple zero-collapse + `3 x 3` `Z/(2^32 - 1)Z` ring lift).
  - **`N = 21` (26.25%, 1-block padded, 55 B):** `4` entries — `1` canonical zero (`13.944 s`) and `3 / 3` random `SHA-256` targets (`6.203–31.316 s`, `19.61 s` median, 3T M1 Max, `< 1 KB` RAM) via [`solver/sha1_n21_1blk_solver.c`](solver/sha1_n21_1blk_solver.c) (exact 55-B padding + zero-collapse of `eq18` + `Z/(2^32 - 1)Z` CRT lift mod 5).
  - **`N = 21` (26.25%, 2-block padded, 119 B):** `21` entries — `1` canonical zero (`0.786 s`) and `20 / 20` pre-committed uniform random `SHA-256` targets (`sha1-n21-0..19`) solved on Apple M1 Max 8T CPU in `0.155–15.577 s` (`3.243 s` median, `4.378 s` mean, `0` timeouts) via [`solver/sha1_n21.c`](solver/sha1_n21.c) (`2^32.0` Block 2 + `2^32.0` Block 1, `< 1 KB` RAM, `2.2–2.7 B/s`).
  - **`N = 20` (25.00%, 2-block padded, 119 B):** `5` entries — `1` canonical target (`23.16 s`, 4T) and `4 / 4` random targets (`0.2–5.4 s`, `2.9 s` median, 4T).

## Files

- [`solver/sha1_n22_unpad_solver.c`](solver/sha1_n22_unpad_solver.c) — standalone zero-dependency C11 `N = 22` 1-block unpadded compression solver
- [`solver/sha1_n21_1blk_solver.c`](solver/sha1_n21_1blk_solver.c) — standalone zero-dependency C11 `N = 21` 1-block padded (55 B) solver
- [`solver/sha1_n21.c`](solver/sha1_n21.c) — standalone zero-dependency C11 `N = 21` 2-block padded (119 B) solver
- [`preimages.json`](preimages.json) — 34 verified preimages (`4` unpadded `N = 22`, `4` 1-block padded `N = 21`, `26` 2-block padded `N = 20..21`)
- [`BENCHMARKS.md`](BENCHMARKS.md) — directly observed CPU solve timings and `20/20` pre-committed random benchmark statistics
