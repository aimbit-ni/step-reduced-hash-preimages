# Verification & Benchmark Protocol

This document defines the exact problem settings, input/padding conventions, and verification requirements used across all **44 cryptographic hash families** in this archive.

## 1. Problem Settings (Strict Separation by Block Structure & Padding)

Every result in [`README.md`](README.md) and under `families/` is categorized into one of four distinct settings. Results from different settings are never merged into a single row:

1. **1-block unpadded (`*-compress`):**
   - One raw input block with all bits free (`64 B` for MD4, MD5, RIPEMD-0/128/160/320, HAS-160, JH-256; `16 B` for MD2), standard IV, no Merkle–Damgård padding.
   - Every compression call executes steps `0..N-1` (or `N` full passes for MD2).
   - Feed-forward follows each family's standard compression definition (`md5-compress` retains feed-forward; `md4-compress` uses `physical_no_feedforward` by default with `rolling_with_feedforward` witnesses explicitly tagged; `md2-compress` has no feed-forward).
2. **2-block unpadded (`two_block_unpadded_compress`):**
   - Two raw blocks `M1 || M2` (`128 B` for MD5) chained directly via `CV1 = compress_N(M1, IV)` and `target = compress_N(M2, CV1)`, with no Merkle–Damgård padding.
3. **1-block padded (`padded_full_hash`, single block):**
   - Standard full hash (standard IV, full specification padding and length encoding, feed-forward after the block) where the message and padding fit in one compression block:
     - `48 B` for SM3 (`64`-byte block),
     - `55 B` for 64-byte Merkle–Damgård hashes (MD4, MD5, SHA-256, SHA-224, HAS-160, RIPEMD-128/160/256, BLAKE-256, Grøstl-256, Tiger, SHA1v),
     - `64 B` / `128 B` for 1-block BLAKE3, BLAKE2s, BLAKE2b,
     - `111 B` for 128-byte SHA-512 and SHA-512/256,
     - `117 B` for 128-byte HAVAL-128/256 (3/4/5-pass),
     - `119 B` for 128-byte Grøstl-512,
     - `135 B` / `143 B` / `167 B` for single-rate FIPS 202 sponges (SHA3-256, SHA3-224, SHAKE128), and `15–23 B` for Ascon-XOF128.
4. **2-block & multi-block padded (`padded_full_hash`, multi-block):**
   - Standard full hash spanning two or more compression/absorption blocks (`119 B` for 64-byte MD4, MD5, SHA-1, SHA-0, SHA-256, RIPEMD-128/256/320, BLAKE-256; `207 B` for SHA3-384; `239 B` for SHA-512, SHA-384, BLAKE-512; `245 B` for HAVAL-5; `543 B` for SHAKE256; `64 B` 2-block padded JH-256; multi-KB full-padded Whirlpool, Streebog, and full UBI Skein-256/512).

## 2. Per-Family Conventions

- **MD Family:**
  - **MD5 (`N / 64`, RFC 1321):** little-endian padding, rolling state, feed-forward, `<4I` output.
  - **MD4 (`N / 48`, RFC 1320):** little-endian padding, `<4I` output (`physical_no_feedforward` vs `rolling_with_feedforward` tagged explicitly; they agree on register order whenever `N % 4 == 0`).
  - **MD2 (`N / 18` passes, RFC 1319):** zero IV, `N` 48-byte passes, no feed-forward (`md2-compress`).
- **SHA-1 / SHA-2 / SM3 / HAS-160:**
  - **SHA-256 / SHA-224 (`N / 64`, FIPS 180-4)** and **SHA-512 / SHA-384 / SHA-512/256 (`N / 80`, FIPS 180-4):** big-endian padding, standard IV, feed-forward, standard truncated output words.
  - **SHA-1 (`N / 80`, FIPS 180-4)** & **SHA-0 (`N / 80`, FIPS 180):** big-endian padding, standard IV, feed-forward, `>5I` output (SHA-0 omits the 1-bit schedule rotation).
  - **SM3 (`N / 64`, GB/T 32905-2016):** big-endian padding, standard IV, XOR feed-forward.
  - **HAS-160 (`N / 80`, TTAS.KO-12.0011/R1):** little-endian padding, standard IV, feed-forward, `<5I` output.
  - **SHA1v (`N / 80`):** synthetic research variant (schedule rotation `3`, state shifts `7/25`), tracked separately from FIPS 180-4 SHA-1.
- **SHA-3, Finalists, BLAKE & Ascon:**
  - **SHA3-224/256/384 & SHAKE128/256 (`N / 24`, FIPS 202):** exact Keccak-`f[1600]` truncated to `N` rounds per permutation call, standard domain suffixes (`0x06` / `0x1F`) and `pad10*1`.
  - **BLAKE3 (`G / 56G`), BLAKE2s (`G / 80G`), BLAKE2b (`G / 96G`), BLAKE-256 (`G / 112G`), BLAKE-512 (`G / 128G`):** exact quarter-round `G`-step truncation (`8G = 1` full round), standard flags/counters/padding/salt.
  - **Ascon-XOF128 (`N / 12`, NIST SP 800-232):** standard IV, `0x01` padding, `N`-round permutation, 64-bit output prefix.
  - **Grøstl-256 (`N / 10`), Grøstl-512 (`N / 14`), Skein-256/512 (`N / 72`, full `CFG -> MSG -> OUT` UBI), JH-256 (`N / 42`):** official SHA-3 finalist specifications truncated to `N` rounds.
- **RIPEMD, HAVAL, Tiger, Whirlpool & Streebog:**
  - **RIPEMD-0 (`N / 48`), RIPEMD-128/256 (`N / 64`), RIPEMD-160/320 (`N / 80`):** `N` counts steps on each parallel branch (`0..N-1`), standard little-endian padding and branch-combining feed-forward.
  - **HAVAL-128/256 (3/4/5-pass, `N / 96, 128, 160`):** HAVAL v1 128-byte blocks, standard padding (`0x01 || 0..0 || version/passes || outbits || <Q`), feed-forward, and official `_mix128` folding.
  - **Tiger (`N / 24`):** original 1995 `0x01` padding, key schedule, and 3-pass S-box rounds truncated to `N` inner rounds.
  - **Whirlpool (`N / 10`, ISO/IEC 10118-3)** & **Streebog-256/512 (`N / 12`, RFC 6986):** standard Miyaguchi–Preneel / LPSX compression truncated to `N` rounds.

## 3. Verification & Benchmark Standards

1. **Zero-Dependency Verification (`verify.py` & `mini_verify.py`):**
   - Full-round implementations are self-tested against official test vectors (`RFC 1319/1320/1321`, `FIPS 180/180-4/202`, `GB/T 32905-2016`, `TTAS`, `RFC 7693`, `RFC 6986`, `ISO/IEC 10118-3`, `NIST SP 800-232`, `sphlib`, official SHA-3 finalist and BLAKE3 vectors, and Python/OpenSSL `hashlib`).
   - Every stored or live-recovered preimage must satisfy `H_N(x) == target` and fail all three negative controls:
     - `H_{N-1}(x) != target` (when `N > 1`),
     - `H_{N+1}(x) != target` (when `N < full_steps`),
     - `H_N(flip_bit0(x)) != target`.
2. **Live Arbitrary-Target Testing (`solve.py`):**
   - All live solvers compile into a temporary directory (`/tmp`) without writing binaries into the repository.
   - Users can pass any `--target-text` (mapped via `SHA-256`/`SHA-512` to an unbiased target digest), any `--target-hex`, or `--random` (`os.urandom`).
3. **Benchmark Reporting:**
   - Exploratory small batches (e.g. `3/3`–`5/5` targets) demonstrate constructive feasibility on unseen targets, not a 100% population solve-rate claim.
   - Pre-committed benchmark suites draw uniform random targets deterministically before running the frozen solver (via [`scripts/generate_targets.py`](scripts/generate_targets.py): `SHA-256(f"{prefix}-{i}")[:bytes]`), reporting solve rate, timeouts, min/median/mean/max wall times, hardware, and thread count.
