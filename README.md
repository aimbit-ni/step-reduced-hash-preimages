# Practical Preimages for Step-Reduced Cryptographic Hash Functions

Standalone portable **C11 CPU solvers** (Linux `x86_64` / `arm64`, macOS `arm64` / `x86_64`, Windows WSL2), **696 verified preimages** across **44 cryptographic hash families**, and **zero-dependency Python verifiers**.

---

## Try It Yourself in 30 Seconds (Live on Your Own Input)

You do not need to trust any stored JSON file. Pick **any text you want** (`--target-text`), any raw hex digest (`--target-hex`), or fresh OS randomness (`--random`). `solve.py` compiles the standalone C11 solver into your system temp folder (`/tmp`, never writing binaries into the repo), finds a message whose `N`-step hash equals your target **live on your CPU**, and independently verifies the result in Python (including `N - 1`, `N + 1`, and 1-bit-flip negative controls).

**Requirements:** `python3` (standard library only) and any C11 compiler (`cc`, `gcc`, or `clang`).

```bash
# 1. Solve 10 hash families LIVE on your own string (~2–10 s on CPU)
python3 -B solve.py --demo --target-text "your-own-test-2026"

# 2. Solve 19-step FIPS 180-4 SHA-256 (55 B padded) LIVE + cross-check with standalone mini_verify.py
python3 -B solve.py sha256-n19-1blk --target-text "your-own-test-2026" --mini-verify

# 3. Solve 44-step MD4 LIVE on a fresh random target
python3 -B solve.py md4-n44 --random --threads 4 --mini-verify

# 4. List all 80 live arbitrary-target solver presets
python3 -B solve.py --list
```

Example live output (`sha1-n21`, 21/80-step FIPS 180-4 SHA-1, 119-byte padded full hash):

```text
solver     sha1-n21 (sha1, 2-block padded (119 B), steps 21/80)
platform   Darwin arm64 (cc, threads=8)
origin     SHA-256("hello-sha1-live")[:20]
target     badc676b1fcc76690e9b4cd063129ae4a20e5a37
preimage   183b3e1d8c1d30ac...7732827 (119 bytes, printed in full)
timing     solve=4.8469s (compile=0.231s)
verified   True | PASS (N-1, N+1, 1-bit flip) | mini_verify.py PASS
recheck    python3 -B mini_verify.py check --algo sha1 --steps 21 --message-hex <hex> --target-hex <hex>
```

---

## Verify Independently (No External Dependencies)

Two independent Python 3 standard-library verifiers are included:

```bash
# Single-file (~480 lines) textbook verifier: derives round constants from math,
# cross-checks full rounds vs OpenSSL hashlib + RFC 1320 + FIPS 180-4 + BLAKE3 vectors,
# and audits all 328 headline preimages (MD4, MD5, SHA-1, SHA-2, SHA-3/SHAKE, BLAKE3):
python3 -B mini_verify.py

# Check any single live preimage independently:
python3 -B mini_verify.py check --algo sha256 --steps 19 --message-hex <hex> --target-hex <hex>

# Full archive verifier: self-tests all official full-round vectors + checks all 696 preimages across 44 families:
python3 -B verify.py
python3 -B verify.py --family md5
```

Every verified preimage must satisfy `H_N(msg) == target` and **fail** all three negative controls: `H_{N-1}(msg) != target`, `H_{N+1}(msg) != target`, and `H_N(flip_bit0(msg)) != target`.

---

## Comparison with Published Literature

Direct comparison on identical task definitions (standard IV, full digest match, arbitrary targets):

| Hash Family | Setting | Published Baseline | This Repository (Unified Apple M1 Max Benchmark) |
|---|---|---|---|
| **MD5** | 1-block unpadded (`64 B`, `29/64`) | O. Zaikin (CP 2024; Constraints 2026, SAT): **4 days 17 h on 192 cores** (`904 core-days`) | **`0.029 s` med** (`z29.c`, `5/5`, 1T M1 Max; `0.032 s` `qcomp` / `0.14 s` `z29.c` on 1T Xeon, `30/30`) |
| **MD5** | Unpadded & padded (`30–33/64`) | Prior practical CPU preimages stopped at 29 steps | **`31/64`** unpad: `1.64 s` med (`5/5`, 1T); **`33/64` (51.6%)** unpad: **`241.68 s` med** (`5/5`, `n33t_bitdp.c`, 8T); **`30/64`** 1-blk pad (`55 B`): **`16.00 s` med** (`5/5`, 8T); **`31/64`** 2-blk pad (`119 B`): **`117.21 s` med** (`5/5`, 8T) |
| **MD4** | 1-block unpadded (`64 B`, `39/48`) | Semenov et al. (LMCS 2020, MiniSAT, 500 random): **65–75% solve rate**, **12–46 s mean** (`250 s` max) | **100% (`5/5`, `20/20`)**, **`2.63 s` med** (`4.56 s` on `20/20`, `solver_n36_39.c`, 8T M1 Max) |
| **MD4** | Unpadded & padded (`40–45/48`) | Practical CPU solvers stopped at 39 steps | **`44/48` (91.7%)** unpad: **`1.42 s` med** (`5/5`, 8T); **`45/48` (93.75%)**: **`104.48 s` med** unpadded (`5/5`, 8T) & **`322.35 s` med** 2-blk padded (`5/5`, 119 B, 8T); **`40/48`** 1-blk padded (`55 B`): **`142.49 s` med** (`5/5`, 8T) |
| **SHA-256** | 1- & 2-block padded (`55 B` / `119 B`) | FIPS 180-4 standard IV + full padding | **`19/64` (29.7%)**: `3.61 s` median (1-blk, 55 B) & `3.54 s` median (2-blk, 119 B) on 3T CPU; `18/64` in `16.5 ms` |
| **SHA-512 / 384** | 1- & 2-block padded (`111 B` / `239 B`) | FIPS 180-4 standard IV + full padding | **`19/80` (23.8%)**: SHA-512 `30.50 s` med (1-blk, `0 MB` RAM) & `23.09 s` med (2-blk); **SHA-384 `19/80`**: `57.54 s` med (1-blk) & `63.36 s` med (2-blk); **SHA-512/256 `19/80`**: `1.03 s` med (1-blk) |
| **SHA-1** | 1-blk unpadded, 1- & 2-blk padded | FIPS 180-4 standard IV | **`22/80` (27.5%)** 1-blk unpadded (`3.98 s` med, 3T); **`21/80` (26.3%)** 1-blk padded (`19.61 s` med, 3T) & 2-blk padded (`3.24 s` med, `20/20`, 8T) |
| **SHA-3 / BLAKE3** | Full padded sponge / 1-block | FIPS 202 / official BLAKE3 spec | **SHA3-256 `2/24`** (`0.22 ms`), **SHAKE128 `3/24`** (`0.14 ms`), **BLAKE3 `9G/56G`** (`≤ 1 µs`, exact `O(1)`) |

---

## How It Works (4-Step Overview)

Instead of encoding the compression function as a generic SAT formula, our solvers exploit the algebraic structure directly (full per-family derivations are in `families/*/METHOD.md`):

1. **Register Parameterization & Bindings:** Parameterize each step by its internal register `Q_i` rather than message words `W_i`. Setting chosen registers to constants (`0`, `~0`) or equal neighbors collapses nonlinear multiplexers (`F`, `G`, `Maj`, `Ch`) into linear pass-throughs.
2. **Ring Arithmetic mod `2^32 - 1` + CRT:** Modulo `M = 2^32 - 1`, 32-bit rotations become exact multiplications by `2^s`, turning coupled ARX equations into linear congruences up to low-entropy carry noise `ν`, lifted via the Chinese Remainder Theorem when `gcd(λ, 2^32 - 1) > 1`.
3. **Carry-Noise Tables & Selector-Bit Guessing:** Precomputed carry-noise tables and Hamming-weight-filtered selector masks shrink residual coupled blocks from `2^32` down to a handful of exact candidates.
4. **Bit-by-Bit Carry Automata (Bit-DP):** Exact low-state dynamic programming over carry bits steers remaining soft constraints directly (`N33-T` MD5, `N36–N39` MD4) with kilobytes of RAM.

---

## Results Archive (44 Families, 696 Verified Preimages)

Results are strictly separated by block structure and padding mode (see [`PROTOCOL.md`](PROTOCOL.md)):
- **1-blk unpadded:** raw single block (`64 B` or `16 B`), standard IV, no padding.
- **2-blk unpadded:** two chained raw blocks (`128 B`), standard IV, no padding.
- **1-blk / 2-blk / multi-blk padded:** standard full hash (standard IV, full padding and length encoding, feed-forward after every block).

### 1. MD Family (3 Families — 323 Verified Preimages)

| Family | Setting (Input) | Best Steps (`%`) | Verified | Measured CPU Time (Unified Apple M1 Max `5/5`) | Live Preset (`solve.py`) |
|---|---|---:|---:|---|---|
| **MD4** | 1-blk unpadded (`64 B`) | **45 / 48** (`93.8%`) | 117 (`N=17..45`) | `N=45`: **`104.48 s` med** (`5/5`, 8T); `N=44`: **`1.42 s` med** (`5/5`, 8T); `N=39`: **`2.63 s` med** (`5/5`, 8T) | `md4-n44`, `md4-n45`, `md4-n39`, `md4-n34` |
| **MD4** | 1-blk padded (`55 B`) | **40 / 48** (`83.3%`) | 8 (`N=40`) | **`142.49 s` med** (`5/5`, `<1 KB` RAM, 8T M1 Max) | `md4-n40-1blk` |
| **MD4** | 2-blk padded (`119 B`) | **45 / 48** (`93.8%`) | 24 (`N=35..45`) | `N=45`: **`322.35 s` med** (`5/5`, 8T); `N=44`: **`264.00 s` med** (`5/5`, 8T) | `md4-n44-2blk`, `md4-n45-2blk` |
| **MD5** | 1-blk unpadded (`64 B`) | **33 / 64** (`51.6%`) | 127 (`N=29..33`) | `N=33`: **`241.68 s` med** (`5/5`, 8T); `N=31`: **`1.64 s` med** (`5/5`, 1T); `N=29`: **`0.029 s` med** (`5/5`, 1T) | `md5-n29`, `md5-n30`, `md5-n31`, `md5-n33` |
| **MD5** | 2-blk unpadded (`128 B`) | **33 / 64** (`51.6%`) | 4 (`N=32..33`) | `N=33`: `25.98 s` & `547.26 s` (8T Bit-DP); `N=32`: `546.57 s` (8T Bit-DP) | `md5-n32-2blk`, `md5-n33-2blk` |
| **MD5** | 1-blk padded (`55 B`) | **30 / 64** (`46.9%`) | 14 (`N=29..30`) | **`16.00 s` med** (`5/5`, 8T M1 Max) | `md5-n30-1blk` |
| **MD5** | 2-blk padded (`119 B`) | **31 / 64** (`48.4%`) | 14 (`N=29..31`) | **`117.21 s` med** (`5/5`, 8T M1 Max) | `md5-n31-2blk` |
| **MD2** | 1-blk unpadded (`16 B`) | **6 / 18** passes (`33.3%`) | 15 (`N=2..6`) | `4.92–170.52 s` (`3/3`, 8T M1 Max); `N=2..4`: `<0.7 s` 1T | see [`families/md2/`](families/md2/) |

### 2. SHA-1, SHA-2, SM3 & HAS-160 (10 Families — 122 Verified Preimages)

| Family | Setting (Input) | Best Steps (`%`) | Verified | Measured CPU Time (Highest `N`) | Live Preset (`solve.py`) |
|---|---|---:|---:|---|---|
| **SHA-256** | 1-blk padded (`55 B`) | **19 / 64** (`29.7%`) | 8 (`N=18..19`) | `3.61 s` med (`4/4`, 3T M1 Max); `N=18`: `16.5 ms` | `sha256-n18`, `sha256-n19-1blk` |
| **SHA-256** | 2-blk padded (`119 B`) | **19 / 64** (`29.7%`) | 4 (`N=19`) | `3.54 s` med (`4/4`, 3T M1 Max) | `sha256-n19-2blk` |
| **SHA-224** | 1-blk padded (`55 B`) | **19 / 64** (`29.7%`) | 4 (`N=19`) | `7.76 s` med (`4/4`, 3T M1 Max) | `sha224-n19` |
| **SHA-512** | 1-blk padded (`111 B`) | **19 / 80** (`23.8%`) | 12 (`N=17..19`) | `30.50 s` med (`4/4`, 3T M1 Max, `0 MB` RAM); `N=18`: `2 µs` | `sha512-n18`, `sha512-n19-1blk` |
| **SHA-512** | 2-blk padded (`239 B`) | **19 / 80** (`23.8%`) | 4 (`N=19`) | `23.09 s` med (`4/4`, 3T M1 Max, `0 MB` RAM) | `sha512-n19-2blk` |
| **SHA-512/256** | 1-blk padded (`111 B`) | **19 / 80** (`23.8%`) | 4 (`N=19`) | `1.03 s` med (`4/4`, 3T M1 Max, `0 MB` RAM) | `sha512-256-n19` |
| **SHA-384** | 1-blk padded (`111 B`) | **19 / 80** (`23.8%`) | 4 (`N=19`) | `57.54 s` med (`4/4`, 3T M1 Max, `0 MB` RAM) | `sha384-n19-1blk` |
| **SHA-384** | 2-blk padded (`239 B`) | **19 / 80** (`23.8%`) | 4 (`N=19`) | `63.36 s` med (`4/4`, 3T M1 Max, `0 MB` RAM) | `sha384-n19` |
| **SHA-1** | 1-blk unpadded (`64 B`) | **22 / 80** (`27.5%`) | 8 (`N=22`) | `3.98 s` med (`4/4`, 3T M1 Max, `<1 KB` RAM; `38×` speedup) | `sha1-n22` |
| **SHA-1** | 1-blk padded (`55 B`) | **21 / 80** (`26.3%`) | 4 (`N=21`) | `19.61 s` med (`4/4`, 3T M1 Max, `<1 KB` RAM) | `sha1-n21-1blk` |
| **SHA-1** | 2-blk padded (`119 B`) | **21 / 80** (`26.3%`) | 26 (`N=20..21`) | `3.24 s` med (`20/20` random + 1 canonical, 8T M1 Max) | `sha1-n21` |
| **SHA-0** | 1-blk unpadded (`64 B`) | **22 / 80** (`27.5%`) | 8 (`N=22`) | `1.60 s` med (`4/4`, 3T M1 Max, `<1 KB` RAM; `326×` speedup) | `sha0-n22` |
| **SHA-0** | 1-blk padded (`55 B`) | **21 / 80** (`26.3%`) | 4 (`N=21`) | `18.34 s` med (`4/4`, 3T M1 Max, `<1 KB` RAM) | `sha0-n21-1blk` |
| **SHA-0** | 2-blk padded (`119 B`) | **21 / 80** (`26.3%`) | 4 (`N=21`) | `7.58 s` med (`4/4`, 3T M1 Max) | `sha0-n21` |
| **SM3** | 1-blk padded (`48 B`) | **8 / 64** (`12.5%`) | 4 (`N=8`) | `2.43 s` med (`4/4`, 3T M1 Max) | `sm3-n8` |
| **HAS-160** | 1- & 2-blk unpadded (`64 B` / `128 B`) | **24 / 80** (`30.0%`) | 12 (`N=23..24`) | `2.18 s` med (1-blk `N=24`) & `8.07 s` med (2-blk `N=24`, 3T) | `has160-n24`, `has160-n24-2blk`, `has160-n23` |
| **HAS-160** | 1-blk padded (`55 B`) | **22 / 80** (`27.5%`) | 3 (`N=22`) | `4.55 s` med (`3/3`, 3T M1 Max) | `has160-n22` |
| **HAS-160** | 2-blk padded (`119 B`) | **23 / 80** (`28.8%`) | 4 (`N=23`) | `42.59 s` med (`4/4`, 3T M1 Max, `<1 KB` RAM) | `has160-n23-2blk` |
| **SHA1v** *(variant)* | 1-blk padded (`55 B`) | **20 / 80** (`25.0%`) | 1 (`N=20`) | `83.11 s` total (`4/4` dynamic CPU; synthetic variant) | see [`families/sha1v/`](families/sha1v/) |

### 3. SHA-3, Finalists, BLAKE & Ascon (16 Families — 88 Verified Preimages)

| Family | Setting (Input) | Best Steps (`%`) | Verified | Measured CPU Time (Highest `N`) | Live Preset (`solve.py`) |
|---|---|---:|---:|---|---|
| **SHA3-256** | 1-blk padded (`135 B`) | **2 / 24** (`8.3%`) | 4 (`N=2`) | `0.22 ms` avg (`4/4`, 1T) | `sha3-256-n2` |
| **SHA3-224** | 1-blk padded (`143 B`) | **2 / 24** (`8.3%`) | 4 (`N=2`) | `0.22 ms` avg (`4/4`, 1T) | `sha3-224-n2` |
| **SHA3-384** | 2-blk padded (`207 B`) | **2 / 24** (`8.3%`) | 4 (`N=2`) | `87.00 s` mean (`4/4`, 3T M1 Max) | `sha3-384-n2` |
| **SHAKE128** | 1-blk XOF (`167 B`, 128b) | **3 / 24** (`12.5%`) | 4 (`N=3`) | `0.14 ms` avg (`4/4`, 1T) | `shake128-n3` |
| **SHAKE256** | 4-blk XOF (`543 B`, 128b) | **3 / 24** (`12.5%`) | 4 (`N=3`) | `0.08 s` mean (`4/4`, 3T M1 Max) | `shake256-n3` |
| **BLAKE3** | 1-blk (`64 B`) | **9G / 56G** (`16.1%`) | 8 (`8G, 9G`) | `≤ 1 µs` exact `O(1)` (`4/4`, 1T) | `blake3-9g` |
| **BLAKE2s-256** | 1-blk (`64 B`) | **9G / 80G** (`11.3%`) | 8 (`8G, 9G`) | `2.88 s` med (`4/4`, 3T M1 Max); `8G`: `≤ 1 µs` | `blake2s-9g` |
| **BLAKE2b-512** | 1-blk (`128 B`) | **8G / 96G** (`8.3%`) | 4 (`8G`) | `≤ 1 µs` exact `O(1)` (`4/4`, 1T) | `blake2b-8g` |
| **BLAKE-256** | 1- & 2-blk padded (`55 B` / `119 B`) | **9G / 112G** (`8.0%`) | 8 (`8G, 9G`) | `9G` 2-blk: `3.85 s` med; `8G` 1-blk: `5.62 s` med (3T) | `blake-256-8g`, `blake-256-9g` |
| **BLAKE-512** | 1- & 2-blk padded (`111 B` / `239 B`) | **8G / 128G** (`6.3%`) | 8 (`8G`) | `< 1 µs` exact `O(1)` (`8/8` across 1-blk & 2-blk, 1T) | `blake-512-8g-1blk`, `blake-512-8g` |
| **Ascon-XOF128** | padded XOF (`15–23 B`, 64b) | **2 / 12** (`16.7%`) | 8 (`N=1..2`) | `2.49 s` med (`4/4`, 3T M1 Max); `N=1`: `1–2 µs` | `ascon-n2` |
| **Grøstl-256 / 512** | 1-blk padded (`55 B` / `119 B`) | **1 / 10**, **1 / 14** | 4 + 4 | `14–143 ms` (`256`), `0.01–0.37 ms` (`512`, 1T) | `groestl256-n1`, `groestl512-n1` |
| **Skein-256 / 512** | full UBI (`20.5 KB` / `83–99 KB`) | **3 / 72** (`4.2%`) | 4 + 4 | `0.02 ms` (`256`), `1.6–4.3 ms` (`512`, 1T) | `skein256-n3`, `skein512-n3` |
| **JH-256** | 1-blk compress / 2-blk padded (`64 B`) | **5 / 42** (`11.9%`), **1 / 42** | 4 + 4 | `N=5` compress: `104–769 ms` (3T); `N=1` padded: `0.08 ms` (1T) | `jh256-n5`, `jh256-n1` |

### 4. RIPEMD, HAVAL, Tiger, Whirlpool & Streebog (15 Families — 163 Verified Preimages)

| Family | Setting (Input) | Best Steps (`%`) | Verified | Measured CPU Time (Highest `N`) | Live Preset (`solve.py`) |
|---|---|---:|---:|---|---|
| **RIPEMD-0** | 1-blk unpadded (`64 B`) | **18 / 48** (`37.5%`) | 4 (`N=18`) | `4.58 s` med (`4/4`, 3T M1 Max) | `ripemd0-n18` |
| **RIPEMD-128** | unpad / 2-blk / 1-blk pad | **17 / 64** (`26.6%`) | 22 (`N=14..17`) | `N=17` unpad (R2): `216.4 s` med (3T); `N=16` unpad: `73 µs`; `N=15` 2-blk: `3.36 s`; `N=14` 1-blk: `0.15 s` | `ripemd128-n17`, `ripemd128-n16`, `ripemd128-n15-2blk`, `ripemd128-n14` |
| **RIPEMD-256** | 1- & 2-blk padded (`55 B` / `119 B`) | **15 / 64** (`23.4%`) | 29 (`N=9..15`) | `N=15` 2-blk: `7.95 s` med; `N=13` 1-blk: `0.50 s` med (3T) | `ripemd256-n15-2blk`, `ripemd256-n13` |
| **RIPEMD-160** | 1-blk unpadded / 1-blk padded | **13 / 80** (`16.3%`) | 11 (`N=9..13`) | `N=13` unpad: `7.70 s` med (3T CPU); `N=11` pad: `44.5 s` med (T4 GPU); `N=9` pad: `0.54 s` CPU | `ripemd160-n13` |
| **RIPEMD-320** | 1-blk unpadded / 2-blk padded | **11 / 80** (`13.8%`) | 6 (`N=11`) | unpad: `4.30 s` med; 2-blk pad: `62.37 s` med (3T) | `ripemd320-n11-unpad`, `ripemd320-n11-2blk` |
| **HAVAL-256/3 & 128/3** | 1-blk padded (`117 B`) | **53 / 96** (`55.2%`) | 4 + 4 | `9.73 s` med (`256/3`), `17.15 s` med (`128/3`, 3T) | `haval256-3-n53`, `haval128-3-n53` |
| **HAVAL-256/4 & 128/4** | 1- & 2-blk padded (`117 B` / `245 B`) | **53 / 128** (`41.4%`) | 22 + 29 | `N=53` 2-blk: `159.4 s` / `79.6 s` med (`0 MB` RAM); `N=52` 1-blk: `9.15 s` / `33.56 s` med (3T) | `haval256-4-n53`, `haval128-4-n53`, `haval256-4-n52`, `haval128-4-n52` |
| **HAVAL-256/5 & 128/5** | 1- & 2-blk padded (`117 B` / `245 B`) | **53 / 160** (`33.1%`) | 8 + 8 | `N=53` 2-blk: `34.86 s` / `63.36 s` mean; `N=52` 1-blk: `38.6 s` / `48.4 s` med (`0 MB` RAM) | `haval256-5-n53`, `haval256-5-n52`, `haval128-5-n52` |
| **Tiger (1995)** | 1-blk padded (`55 B`, `0x01`) | **9 / 24** (`37.5%`) | 4 (`N=9`) | `29.57 s` med (`4/4`, 3T M1 Max, `6 MB` RAM) | `tiger-n9` |
| **Whirlpool** | multi-blk padded (`5121 B`) | **1 / 10** (`10.0%`) | 4 (`N=1`) | `0.13 ms` med exact `O(1)` (`4/4`, 1T) | `whirlpool-n1` |
| **Streebog-256 / 512** | multi-blk (`32.8 KB` / `32.7 KB`) | **1 / 12** (`8.3%`) | 4 + 4 | `0.71 ms` (`256`), `0.64 ms` (`512`, exact `O(1)`, 1T) | `streebog256-n1`, `streebog512-n1` |

---

## Makefile Shortcuts & Directory Layout

```bash
make demo            # live 10-family arbitrary-target showcase (compiles in /tmp)
make verify          # full-round self-tests + all 696 preimages across all 44 families
make mini-verify     # independent ~480-line verifier vs OpenSSL hashlib (328 headline preimages)
make selftest        # full-round official test vectors only
make test-solvers    # compiles and self-tests standalone C11 solvers
make clean           # removes any manual make build artifacts and __pycache__
```

- [`solve.py`](solve.py) — unified live arbitrary-target solver CLI (80 presets, compiles into `/tmp`, supports `--target-text` / `--target-hex` / `--random` / `--mini-verify`)
- [`mini_verify.py`](mini_verify.py) — standalone ~480-line zero-dependency textbook verifier (cross-checked against OpenSSL `hashlib` + RFC 1320 + FIPS 180-4 + BLAKE3 vectors; imports nothing from `verifiers/`)
- [`verify.py`](verify.py) & [`verifiers/`](verifiers/) — zero-dependency CLI verifier for all 44 families
- [`PROTOCOL.md`](PROTOCOL.md) — exact problem taxonomy, padding/feed-forward conventions, and benchmark standards
- [`scripts/generate_targets.py`](scripts/generate_targets.py) — deterministic `SHA-256(f"{prefix}-{i}")[:bytes]` benchmark target generator
- [`families/`](families/) — per-family `preimages.json`, standalone C11 solvers, `METHOD.md`, and `BENCHMARKS.md`
- [`Makefile`](Makefile) — `demo`, `verify`, `mini-verify`, `selftest`, `test-solvers`, and `clean` targets
- [`CITATION.cff`](CITATION.cff) & [`LICENSE`](LICENSE) — citation metadata and MIT License

## Standalone Companion Repositories

- [`aimbit-ni/md5-step-reduced-preimages`](https://github.com/aimbit-ni/md5-step-reduced-preimages) — MD5 compression (up to 33/64) and padded (up to 31/64) solvers and archive
- [`aimbit-ni/md4-step-reduced-preimages`](https://github.com/aimbit-ni/md4-step-reduced-preimages) — MD4 compression and padded solvers up to 45/48 (93.75%)
- [`aimbit-ni/md2-preimages`](https://github.com/aimbit-ni/md2-preimages) — MD2 pass-reduced compression preimages (2–6 passes) and 18-pass MITM model
- [`aimbit-ni/qcomp`](https://github.com/aimbit-ni/qcomp) — automated algebraic preimage solver compiler for step-reduced MD5 and MD4

## Citation

See [`CITATION.cff`](CITATION.cff) (or GitHub's *Cite this repository* button). To reference a specific result, cite the commit SHA:

```bibtex
@misc{ioannidis2026hashpreimages,
  title={Practical Preimages for Step-Reduced Cryptographic Hash Functions},
  author={Ioannidis, Nikolaos},
  year={2026},
  publisher={GitHub},
  howpublished={\url{https://github.com/aimbit-ni/step-reduced-hash-preimages}}
}
```
