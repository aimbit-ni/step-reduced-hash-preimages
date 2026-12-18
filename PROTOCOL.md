# Verification & Benchmark Protocol

This document defines the exact problem settings, input/padding conventions, and verification requirements used across all hash families in this archive.

## 1. Problem Settings (Strict Separation by Block Structure & Padding)

Every result in [`README.md`](README.md) and under `families/` is categorized into one of four distinct settings. Results from different settings are never merged into a single row:

1. **1-block unpadded (`*-compress`):**
   - One raw input block with all bits free (`64 B` for MD4 and MD5; `16 B` for MD2), standard IV, no Merkle–Damgård padding (and no MD2 checksum block).
   - Every compression call executes steps `0..N-1`.
   - Feed-forward convention depends on the hash specification:
     - **MD5 (`md5-compress`):** standard RFC 1321 IV, rolling state, final feed-forward retained.
     - **MD4 (`md4-compress`):** standard RFC 1320 IV, physical register slots `(A, D, C, B)` with no feed-forward (`physical_no_feedforward`); `rolling_with_feedforward` witnesses are explicitly tagged where included.
     - **MD2 (`md2-compress`):** standard zero IV, `N` full 48-byte passes, no feed-forward.
2. **2-block unpadded (`two_block_unpadded_compress`):**
   - Two raw blocks `M1 || M2` (`128 B` for MD5) chained directly via `CV1 = compress_N(M1, IV)` and `target = compress_N(M2, CV1)`, with no Merkle–Damgård padding.
3. **1-block padded (`padded_full_hash`, single block):**
   - Standard full hash (standard IV, standard padding and length encoding, feed-forward after the block) where the message and padding fit in a single compression block:
     - `55 B` for 64-byte block hashes (MD5, RIPEMD-160, RIPEMD-256, SHA1v).
     - `117 B` for 128-byte block hashes (HAVAL-128/4, HAVAL-256/4).
4. **2-block padded (`padded_full_hash`, two blocks):**
   - Standard full hash spanning two compression blocks (`119 B` for 64-byte block hashes: MD4, MD5, RIPEMD-256, SHA-1), where block 1 maps `IV -> CV1` and block 2 carries the Merkle–Damgård padding and maps `CV1 -> target`.

## 2. Per-Family Conventions

- **MD5 (`N / 64`):** RFC 1321 little-endian padding and `<4I` output.
- **MD4 (`N / 48`):** RFC 1320 little-endian padding and `<4I` output.
- **MD2 (`N / 18` passes):** RFC 1319 (including checksum erratum); `md2-compress` only (padded full MD2 is not covered here).
- **RIPEMD-160 (`N / 80` per branch):** `N` counts steps on each parallel branch (`0..N-1`), standard little-endian MD padding, combined shifted feed-forward, `<5I` output.
- **RIPEMD-256 (`N / 64` per branch):** `N` counts steps on each parallel branch (`0..N-1`; inter-branch swaps occur at step `15, 31, 47, 63`, so none occur for `N < 16`), standard little-endian MD padding, wordwise feed-forward, `<8I` output.
- **HAVAL-256/4 & HAVAL-128/4 (`N / 128`):** Standard HAVAL v1, 4 passes (`128`-byte block, padding `0x01 || 0...0 || 0x21 || outbits || <Q`), standard IV, feed-forward, and official `_mix128` folding for HAVAL-128/4.
- **SHA-1 (FIPS 180-4, `N / 80`):** Standard FIPS 180-4 schedule (`rotl(..., 1)`), shifts `5/30`, big-endian MD padding, standard IV, feed-forward, `>5I` output.
- **SHA1v (`N / 80`):** Synthetic research variant (schedule rotation `3`, state shifts `7/25`), big-endian MD padding, feed-forward; tracked separately from FIPS 180-4 SHA-1.

## 3. Verification & Benchmark Standards

1. **Zero-Dependency Verification (`verify.py`):**
   - Self-tests against official full-round test vectors (`RFC 1319`, `RFC 1320`, `RFC 1321` / `hashlib.md5`, `FIPS 180-4` / `hashlib.sha1`, Bosselaers RIPEMD-160/256, `sphlib` HAVAL-128/4 & HAVAL-256/4).
   - Every stored preimage must satisfy `H_N(x) == target` and fail all three negative controls:
     - `H_{N-1}(x) != target` (when `N > 1`),
     - `H_{N+1}(x) != target` (when `N < full_steps`),
     - `H_N(flip_bit0(x)) != target`.
2. **Benchmark Reporting:**
   - Exploratory small batches (e.g. `3/3`–`5/5` targets) demonstrate constructive feasibility on unseen targets, not a 100% population solve-rate claim.
   - Pre-committed benchmark suites draw uniform random targets deterministically before running the frozen solver (e.g. via [`scripts/generate_targets.py`](scripts/generate_targets.py): `SHA-256(f"{prefix}-{i}")[:bytes]`), reporting solve rate, timeouts, min/median/mean/max wall times, hardware, and thread count.
