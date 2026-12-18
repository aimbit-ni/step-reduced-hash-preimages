# Benchmark & Verification Protocol

Every record listed in [`README.md`](README.md) must adhere to the following definitions and
reproducibility requirements before being elevated from exploratory runs to a full statistical
benchmark claim.

## 1. Exact Problem Definitions

1. **Full Padded Hash (`padded_full_hash` / `md*-padded`):**
   - Standard Merkle–Damgård padding, standard IV, and final feed-forward after every block.
   - Every compression call is truncated to its first `N` steps.
   - Output is encoded in the hash's native byte order (`little-endian` for MD5, MD4, RIPEMD-160/256,
     HAVAL-128/4, HAVAL-256/4; `big-endian` for SHA-1 and SHA1v).
2. **Compression Function (`*-compress` & `two_block_unpadded_compress`):**
   - **Single-block (`*-compress`):** One raw block with all input bits free (64 bytes for MD5/MD4, 16 bytes for MD2), standard IV.
   - **Multi-block unpadded (`two_block_unpadded_compress`):** Two raw 64-byte blocks `M1 || M2` (128 bytes total, no Merkle–Damgård padding) chained directly via `CV1 = compress_N(M1, IV)` and `target = compress_N(M2, CV1)`. Strictly distinguished in JSON schemas and leaderboards from single-block 64-byte compression and padded `padded_full_hash`.
   - **MD5 (`md5-compress`):** standard IV, rolling register state, feed-forward included.
   - **MD4 (`md4-compress`):** standard IV, physical RFC 1320 slots `(A, D, C, B)`, no feed-forward
     (`rolling_with_feedforward` is supported separately in the standalone MD4 solver).
   - **MD2 (`md2-compress`):** standard zero IV, `steps` full 48-byte passes, no feed-forward.
3. **Branch & Output Conventions:**
   - **RIPEMD-256 (`N / 64`):** `N` counts steps **per parallel branch** (`left` and `right`
     each execute steps `0..N-1`; no inter-branch swaps occur for `N < 16`), with standard MD
     little-endian padding and feed-forward.
   - **RIPEMD-160 (`N / 80`):** `N` counts steps per parallel branch (`left` and `right`), with
     standard MD little-endian padding and feed-forward.
   - **HAVAL-256-4 & HAVAL-128-4 (`N / 128`):** Standard HAVAL v1, 4 passes (`128`-byte blocks,
     tail byte padding `0x01`, version/pass byte `0x01 | (4 << 3)`, output-bit byte, 64-bit
     bit-length), standard IV, feed-forward, and the official `mix128` folding for HAVAL-128-4.
   - **SHA-1 (FIPS 180-4, `N / 80`):** Standard FIPS 180-4 message schedule (`rotl(..., 1)`),
     state shifts `5/30`, standard big-endian MD padding, standard 5-word IV, and feed-forward.
   - **SHA1v (`N / 80`):** Research benchmark variant (schedule rotation by 3, state shifts `7/25`),
     standard MD big-endian padding, feed-forward; distinct from FIPS 180-4 SHA-1.

## 2. Statistical & Verification Requirements

1. **Zero-Dependency Verification (`verify.py`):**
   - Self-tests against published full-round vectors (`RFC 1319`, `RFC 1320`, `RFC 1321` /
     `hashlib.md5`, `FIPS 180-4` / `hashlib.sha1`, Bosselaers RIPEMD-160/256, `sphlib` HAVAL-128/4
     & HAVAL-256/4).
   - Every stored witness must satisfy `H_N(x) == target` AND fail all three negative controls:
     - `H_{N-1}(x) != target` (when `N > 1`),
     - `H_{N+1}(x) != target` (when `N < full_steps`),
     - `H_N(flip_bit0(x)) != target`.
2. **Statistical Qualification Standard:**
   - Exploratory `4/4` dynamic runs establish constructive feasibility on unseen targets, **not**
     a 100% success-rate claim.
   - Full benchmark claims require `>= 100` (or `>= 20–30` for multi-second/minute targets)
     pre-committed uniform random targets drawn deterministically before running the frozen solver
     (e.g., via [`scripts/generate_targets.py`](scripts/generate_targets.py): `SHA-256(f"{prefix}-{i}")[:bytes]`),
     reporting **all runs** (solve rate, timeouts, min, median, mean, max/tail), exact CPU/GPU model,
     thread count, and precomputation time.
