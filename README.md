# Practical Preimages for Step-Reduced Cryptographic Hash Functions

Self-contained archive, standalone C11/NEON/Python solvers, and zero-dependency verifier for step-reduced preimages across **44 cryptographic hash families** (**512 verified preimages**).

## Quickstart

```bash
make verify          # runs full-round self-tests + verifies all 512 preimages across all 44 families
make selftest        # runs full-round official test vectors only
make test-solvers    # compiles and self-tests standalone C11 solvers
make clean           # removes build artifacts and __pycache__
```

Or invoke the Python verifier directly:

```bash
python3 -B verify.py                # verifies full-round vectors + all 512 preimages
python3 -B verify.py --family md4   # verify a single family
python3 -B verify.py --family shake128 # verify FIPS 202 SHAKE128 preimages
python3 -B scripts/generate_targets.py --prefix bench --count 20 --bytes 16
```

All entries are checked against full-round reference vectors (`RFC 1319`, `RFC 1320`, `RFC 1321` / `hashlib.md5`, `FIPS 180` SHA-0, `FIPS 180-4` / `hashlib.sha1`, `sha256`, `sha224`, `sha512`, `sha384` & `sha512_256`, `GB/T 32905-2016` SM3, `TTAS.KO-12.0011/R1` HAS-160, DBP RIPEMD-320/256/160/128 & Original RIPEMD-1992, `sphlib` HAVAL-128/256 3/4/5-pass, `RFC 7693` BLAKE2s/BLAKE2b, BLAKE3, all 5 SHA-3 Finalists (`FIPS 202` Keccak/SHA-3/SHAKE, BLAKE-256/512, Grøstl-256/512, Skein-256/512 v1.3, JH-256), `NIST SP 800-232` Ascon, `ISO/IEC 10118-3` Whirlpool, `RFC 6986` Streebog-256/512, Anderson–Biham Tiger) and must pass `N - 1`, `N + 1`, and 1-bit input-flip negative controls; see [`PROTOCOL.md`](PROTOCOL.md).

---

## Summary of Verified Preimages

Results are separated strictly by block structure and padding mode (see [`PROTOCOL.md`](PROTOCOL.md)):
- **1-block unpadded:** single raw block (`64 B` or `16 B`), standard IV, no Merkle–Damgård padding.
- **2-block unpadded:** two raw 64-byte blocks (`128 B`), chained via standard IV, no padding.
- **1-block padded:** standard full hash fitting in one compression block (`55 B` for 64-byte blocks; `117 B` for 128-byte HAVAL blocks).
- **2-block padded:** standard full hash spanning two 64-byte blocks (`119 B`).

| Family | Setting | Input Size | Steps (`N / Full`) | Fraction | Verified Preimages | Highest-`N` Measured Summary |
|---|---|---:|---:|---:|---:|---|
| **MD4** | 1-block unpadded (`md4-compress`) | 64 B | 45 / 48 | 93.75% | 45 (`N = 17..45`) | `N = 45`: 5/5 (`1` zero + `2` random `phys` + `2` random `roll`), `18.1–333.1 s` (`132.9 s` median, 8T M1 Max, `md4_g45w.c`); `N = 44`: 10/10 (`2.21 s` median, `md4_g44w.c`) |
| **MD4** | 1-block padded (`padded_full_hash`) | 55 B | 40 / 48 | 83.33% | 3 (`N = 40`) | `N = 40`: 3/3 random `SHA-256` targets, `72.3–224.5 s` (`126.0 s` median, `< 1 KB` RAM, 8T M1 Max, `md4_1blk_padded_n40.c`) |
| **MD4** | 2-block padded (`padded_full_hash`) | 119 B | 45 / 48 | 93.75% | 9 (`N = 35, 40, 44, 45`) | `N = 45`: 3/3 random `SHA-256` targets, `187.6–580.2 s` (`298.1 s` median, 8T M1 Max, `md4_padded_n45.c`) |
| **MD5** | 1-block unpadded (`md5-compress`) | 64 B | 33 / 64 | 51.56% | 105 (`15` + `90` repl., `N = 29..33`) | `N = 33`: 4/4 random targets (`z01–z03` `3.2–39.0 min` Xeon 11–12T; `z04` `146.2 s` 8T M1 Max, `n33t_bitdp.c`); `N = 31`: 30/30 (`3.47 s` median, 1C Xeon, `z31.c`) |
| **MD5** | 2-block unpadded (`two_block_unpadded_compress`) | 128 B | 33 / 64 | 51.56% | 4 (`N = 32..33`) | `N = 33`: 2/2 random `SHA-256` targets, `25.98 s` and `547.26 s` (8T M1 Max, `n33_2blk_bitdp.c`) |
| **MD5** | 1-block padded (`padded_full_hash`) | 55 B | 30 / 64 | 46.88% | 9 (`N = 29..30`) | `N = 30`: 5/5 random `SHA-256` targets, `9.64–107.02 s` (`28.92 s` median, 3T M1 Max, `md5_1blk_padded_n30.c`) + 1 prior hit; `N = 29`: 3/3 (`47.7–53.4 s`, 36T CPU) |
| **MD5** | 2-block padded (`padded_full_hash`) | 119 B | 31 / 64 | 48.44% | 9 (`N = 29..31`) | `N = 31`: **7/7** targets (`1` challenge + `6/6` random `SHA-256`; target #6 in `393.6 s` 1T M1 Max NEON via `md5_2blk_padded_n31.c`, prior 1–5 in `30–1,425 s` on 8–16T) |
| **HAVAL-256/3** | 1-block padded (`padded_full_hash`, 128-B blk) | 117 B | 53 / 96 | 55.21% | 4 (`N = 53`) | `N = 53`: 1 zero (`3.96 s`) + 3/3 random `SHA-256` targets (`9.52–13.60 s`, `9.73 s` median, 3T M1 Max, `haval3_n53_1block.c`) |
| **HAVAL-128/3** | 1-block padded (`padded_full_hash`, 128-B blk) | 117 B | 53 / 96 | 55.21% | 4 (`N = 53`) | `N = 53`: 1 zero (`55.19 s`) + 3/3 random `SHA-256` targets (`15.43–17.68 s`, `17.15 s` median, 3T M1 Max, `haval3_n53_1block.c`) |
| **HAVAL-256/4** | 1-block padded (`padded_full_hash`, 128-B blk) | 117 B | 52 / 128 | 40.63% | 18 (`N = 45..52`) | `N = 52`: 3/3 random `SHA-256` targets, `7.69–14.00 s` (`9.15 s` median, 3T M1 Max, `haval4_n52_solver.c`) |
| **HAVAL-128/4** | 1-block padded (`padded_full_hash`, 128-B blk) | 117 B | 52 / 128 | 40.63% | 25 (`N = 41..52`) | `N = 52`: 3/3 random `SHA-256` targets, `12.48–42.46 s` (`33.56 s` median, 3T M1 Max, `haval4_n52_solver.c`) |
| **HAVAL-256/5** | 2-block padded (`padded_full_hash`, 128-B blk) | 245 B | 53 / 160 | 33.13% | 4 (`N = 53`) | `N = 53`: 1 zero (`24.68 s`) + 3/3 random `SHA-256` targets (`25.92–56.52 s`, `34.86 s` mean, 3T M1 Max, `0 MB` RAM, `haval5_n53_2block.c`) |
| **HAVAL-256/5** | 1-block padded (`padded_full_hash`, 128-B blk) | 117 B | 52 / 160 | 32.50% | 4 (`N = 52`) | `N = 52`: 1 zero (`12.05 s`) + 3/3 random `SHA-256` targets (`6.02–62.17 s`, `38.61 s` median, 3T M1 Max, `0 MB` RAM, `haval5_n52_1block.c`) |
| **HAVAL-128/5** | 2-block padded (`padded_full_hash`, 128-B blk) | 245 B | 53 / 160 | 33.13% | 4 (`N = 53`) | `N = 53`: 1 zero + 3/3 random `SHA-256` targets (`6.18–176.55 s`, `63.36 s` mean, 3T M1 Max, `0 MB` RAM, `haval5_n53_2block.c`) |
| **HAVAL-128/5** | 1-block padded (`padded_full_hash`, 128-B blk) | 117 B | 52 / 160 | 32.50% | 4 (`N = 52`) | `N = 52`: 1 zero (`27.73 s`) + 3/3 random `SHA-256` targets (`42.61–68.25 s`, `48.40 s` median, 3T M1 Max, `0 MB` RAM, `haval5_n52_1block.c`) |
| **Tiger (1995)** | 1-block padded (`0x01` pad) | 55 B | 9 / 24 | 37.50% | 4 (`N = 9`) | `N = 9`: 1 zero (`17.70 s`) + 3/3 random `SHA-256` targets (`19.20–31.49 s`, `29.57 s` median, 3T M1 Max, `6 MB` RAM, `tiger_n9_1block.c`) |
| **MD2** | 1-block unpadded (`md2-compress`) | 16 B | 6 / 18 passes | 33.33% | 15 (`N = 2..6`) | `N = 6`: 3/3 seeded targets (`4.92 s`, `145.88 s`, `170.52 s` on 8T M1 Max, `md2_n6.c`; all distinct from source blocks) |
| **SHA-256 (FIPS 180-4)** | 1-block padded (`padded_full_hash`) | 55 B | 19 / 64 | 29.69% | 8 (`N = 18..19`) | `N = 19`: 1 zero (`2.91 s`) + 3/3 random `SHA-256` targets (`2.93–4.81 s`, `3.61 s` median, 3T M1 Max, `sha256_n19_1block.c`); `N = 18`: 4/4 (`0.0165 s` median, `sha256_n18.c`) |
| **SHA-256 (FIPS 180-4)** | 2-block padded (`padded_full_hash`) | 119 B | 19 / 64 | 29.69% | 4 (`N = 19`) | `N = 19`: 1 zero (`3.84 s`) + 3/3 random `SHA-256` targets (`3.29–10.45 s`, `3.54 s` median, 3T M1 Max, `sha256_n19.c`) |
| **SHA-224 (FIPS 180-4)** | 1-block padded (`padded_full_hash`) | 55 B | 19 / 64 | 29.69% | 4 (`N = 19`) | `N = 19`: 1 zero (`5.39 s` solve) + 3/3 random `SHA-256` targets (`4.84–9.81 s`, `7.76 s` median, 3T M1 Max, `sha224_n19_1block.c`) |
| **SHA-512 (FIPS 180-4)** | 1-block padded (`padded_full_hash`, 128-B blk) | 111 B | 18 / 80 | 22.50% | 8 (`N = 17..18`) | `N = 18`: 4/4 (`2 us` median, 1T, `0 MB` RAM, `sha512_n18_1block.c`); `N = 17`: 4/4 (`1 us` median, `sha512_n17_1block.c`) |
| **SHA-512 (FIPS 180-4)** | 2-block padded (`padded_full_hash`, 128-B blk) | 239 B | 19 / 80 | 23.75% | 4 (`N = 19`) | `N = 19`: 1 zero (`46.94 s`) + 3/3 random `SHA-256` targets (`16.62–27.57 s`, `23.09 s` median, 3T M1 Max, `0 MB` RAM, `sha512_n19_2block.c`) |
| **SHA-512/256 (FIPS 180-4)** | 1-block padded (`padded_full_hash`, 128-B blk) | 111 B | 19 / 80 | 23.75% | 4 (`N = 19`) | `N = 19`: 1 zero (`1.48 s`) + 3/3 random `SHA-256` targets (`0.14–27.99 s`, `1.03 s` median, 3T M1 Max, `0 MB` RAM, `sha512_256_n19_1block.c`) |
| **SHA-384 (FIPS 180-4)** | 2-block padded (`padded_full_hash`, 128-B blk) | 239 B | 19 / 80 | 23.75% | 4 (`N = 19`) | `N = 19`: 1 zero (`10.72 s`) + 3/3 random `SHA-256` targets (`47.16–76.33 s`, `63.36 s` median, 3T M1 Max, `0 MB` RAM, `sha384_n19_2block.c`) |
| **HAS-160 (TTAS)** | 1-block unpadded (`has160-compress`) | 64 B | 23 / 80 | 28.75% | 4 (`N = 23`) | `N = 23`: 1 zero (`67.79 s`) + 3/3 random `SHA-256` targets (`0.41–95.40 s`, `1.49 s` random median, 3T M1 Max, `has160_n23_unpad_solver.c`) |
| **HAS-160 (TTAS)** | 1-block padded (`padded_full_hash`) | 55 B | 22 / 80 | 27.50% | 3 (`N = 22`) | `N = 22`: 3/3 random `SHA-256` targets (`1.94–5.26 s`, `4.55 s` median, 3T M1 Max, `has160_n22_1blk_solver.c`) |
| **SHA-1 (FIPS 180-4)** | 2-block padded (`padded_full_hash`) | 119 B | 21 / 80 | 26.25% | 26 (`N = 20..21`) | `N = 21`: 1 canonical (`0.786 s`) + 20/20 pre-committed random `SHA-256` targets (`0.155–15.577 s`, `3.243 s` median, 8T M1 Max, `sha1_n21.c`) |
| **SHA-0 (FIPS 180)** | 2-block padded (`padded_full_hash`) | 119 B | 21 / 80 | 26.25% | 4 (`N = 21`) | `N = 21`: 1 zero (`3.081 s`) + 3/3 random `SHA-256` targets (`5.371–9.778 s`, `7.583 s` median, 3T M1 Max, `sha0_n21.c`) |
| **SHA1v** *(variant)* | 1-block padded (`padded_full_hash`) | 55 B | 20 / 80 | 25.00% | 1 (`N = 20`) | `N = 20`: 4/4 dynamic CPU targets (`83.11 s` total); synthetic variant, distinct from FIPS 180-4 SHA-1 |
| **RIPEMD-0 (RIPE 1992)** | 1-block unpadded (`ripemd0-compress`) | 64 B | 18 / 48 per branch | 37.50% | 4 (`N = 18`) | `N = 18`: 1 zero (`4.02 s`) + 3/3 random `SHA-256` targets (`2.47–25.34 s`, `4.58 s` median, 3T M1 Max, `rmd0_unpadded_n18.c`) |
| **RIPEMD-128** | 1-block unpadded (`ripemd128-compress`) | 64 B | 16 / 64 per branch | 25.00% | 9 (`N = 15..16`) | `N = 16`: 1 zero + 3/3 random `SHA-256` targets (`25–91 us`, `73 us` median, `O(1)` 1T CPU, `ripemd128_n16_compress_solver.c`); `N = 15`: 5/5 (`3.49 s` med) |
| **RIPEMD-128** | 2-block padded (`padded_full_hash`) | 119 B | 15 / 64 per branch | 23.44% | 4 (`N = 15`) | `N = 15`: 1 zero (`0.018 s`) + 3/3 random `SHA-256` targets (`0.93–13.96 s`, `3.36 s` median, 3T M1 Max, `ripemd128_n15_2blk_solver.c`) |
| **RIPEMD-128** | 1-block padded (`padded_full_hash`) | 55 B | 14 / 64 per branch | 21.88% | 5 (`N = 14`) | `N = 14`: 5/5 random `SHA-256` targets (`0.017–0.621 s`, `0.154 s` median, 3T M1 Max, `ripemd128_1blk_padded_n14.c`) |
| **RIPEMD-256** | 1-block padded (`padded_full_hash`) | 55 B | 13 / 64 per branch | 20.31% | 9 (`N = 9..13`) | `N = 13`: 3/3 random `SHA-256` targets (`0.31–2.73 s`, `0.503 s` median, 3T M1 Max, `ripemd256_n13_1blk_solver.c`); `N = 12`: 3/3 (`51.18 s` median) |
| **RIPEMD-256** | 2-block padded (`padded_full_hash`) | 119 B | 15 / 64 per branch | 23.44% | 20 (`N = 12..15`) | `N = 15`: 3/3 random `SHA-256` targets (`2.61–27.68 s`, `7.95 s` median, 3T M1 Max, `ripemd256_n15_2blk_solver.c`) |
| **RIPEMD-320** | 1-block unpadded (`ripemd320-compress`) | 64 B | 11 / 80 per branch | 13.75% | 3 (`N = 11`) | `N = 11`: 3/3 random `SHA-256` targets (`0.97–7.42 s`, `4.30 s` median, 3T M1 Max, `ripemd320_n11_2blk_solver.c`) |
| **RIPEMD-320** | 2-block padded (`padded_full_hash`) | 119 B | 11 / 80 per branch | 13.75% | 3 (`N = 11`) | `N = 11`: 3/3 random `SHA-256` targets (`13.27–198.66 s`, `62.37 s` median, 3T M1 Max, `ripemd320_n11_2blk_solver.c`) |
| **RIPEMD-160** | 1-block unpadded (`ripemd160-compress`) | 64 B | 13 / 80 per branch | 16.25% | 4 (`N = 13`) | `N = 13`: 1 zero (`1.30 s`) + 3/3 random `SHA-256` targets (`4.58–12.18 s`, `7.70 s` overall / `10.81 s` random median, 3T M1 Max, `ripemd160_n13_compress_solver.c`) |
| **RIPEMD-160** | 1-block padded (`padded_full_hash`) | 55 B | 11 / 80 per branch | 13.75% | 7 (`N = 9..11`) | `N = 11`: 4/4 random `SHA-256` targets (`32–121 s`, `44.5 s` median on Tesla T4 GPU, `2^40.0` sweep); `N = 9`: 4/4 CPU (`0.54 s` total, 3T M1 Max) |
| **SM3 (GB/T 32905-2016)** | 1-block padded (`padded_full_hash`) | 48 B | 8 / 64 | 12.50% | 4 (`N = 8`) | `N = 8`: 1 zero (`0.644 s`) + 3/3 random `SHA-256` targets (`0.328–9.463 s`, `2.428 s` median, 3T M1 Max, `sm3_n8.c`) |
| **BLAKE3** | 1-block (`padded_full_hash`) | 64 B | 9G / 56G (`1.125 R`) | 16.07% | 8 (`8G, 9G`) | `9G` & `8G`: 4/4 each (`<= 1 us`, exact `O(1)`, 1T CPU, `blake3_n1.c`, `blake3_g9.c`) |
| **BLAKE2s-256 (RFC 7693)** | 1-block (`padded_full_hash`) | 64 B | 9G / 80G (`1.125 R`) | 11.25% | 8 (`8G, 9G`) | `9G`: 4/4 (`0.57–5.25 s`, `2.88 s` med, 3T M1 Max, `blake2s_g9.c`); `8G`: 4/4 (`<= 1 us`, `blake2s_n1.c`) |
| **BLAKE2b-512 (RFC 7693)** | 1-block (`padded_full_hash`) | 128 B | 8G / 96G (`1.0 R`) | 8.33% | 4 (`8G`) | `8G`: 4/4 (`<= 1 us`, exact `O(1)`, 1T CPU, `blake2b_n1.c`) |
| **BLAKE-256 (SHA-3 Finalist)** | 2-block padded (`padded_full_hash`) | 119 B | 9G / 112G (`1.125 R`) | 8.04% | 4 (`9G`) | `9G`: 1 zero (`7.01 s`) + 3/3 random `SHA-256` targets (`0.88–6.19 s`, `3.85 s` median, 3T M1 Max, `blake256_g9_2blk_solver.c`) |
| **BLAKE-256 (SHA-3 Finalist)** | 1-block padded (`padded_full_hash`) | 55 B | 8G / 112G (`1.0 R`) | 7.14% | 4 (`8G`) | `8G`: 1 zero (`2.04 s`) + 3/3 random `SHA-256` targets (`2.79–16.00 s`, `5.62 s` median, 3T M1 Max, `blake256_g8_1blk_solver.c`) |
| **BLAKE-512 (SHA-3 Finalist)** | 2-block padded (`padded_full_hash`) | 239 B | 8G / 128G (`1.0 R`) | 6.25% | 4 (`8G`) | `8G`: 4/4 (`< 1 us`, exact `O(1)` 2-core peel, 1T CPU, `blake512_g8_2blk_solver.c`) |
| **Ascon-XOF128 (SP 800-232)** | padded XOF (64-bit output) | 15–23 B | 2 / 12 rounds | 16.67% | 8 (`N = 1..2`) | `N = 2`: 4/4 (`1.04–16.51 s`, `2.49 s` med, 3T M1 Max, `ascon_xof64_n2.c`); `N = 1`: 4/4 (`1–2 us`, 1T) |
| **SHAKE128 (FIPS 202)** | 1-block padded (128-bit XOF) | 167 B | 3 / 24 rounds | 12.50% | 4 (`N = 3`) | `N = 3`: 4/4 (`0.131–0.144 ms`, `0.136 ms` avg, 1T CPU, `shake128_n3.c`) |
| **SHAKE256 (FIPS 202)** | 4-block padded (128-bit XOF) | 543 B | 3 / 24 rounds | 12.50% | 4 (`N = 3`) | `N = 3`: 4/4 (`0.04–0.16 s`, `0.08 s` mean, 3T M1 Max, `shake256_n3_128bit.c`) |
| **SHA3-256 (FIPS 202)** | 1-block padded (`padded_full_hash`) | 135 B | 2 / 24 rounds | 8.33% | 4 (`N = 2`) | `N = 2`: 4/4 (`0.211–0.243 ms`, `0.224 ms` avg, 1T CPU, `sha3_256_n2.c`) |
| **SHA3-224 (FIPS 202)** | 1-block padded (`padded_full_hash`) | 143 B | 2 / 24 rounds | 8.33% | 4 (`N = 2`) | `N = 2`: 4/4 (`0.208–0.229 ms`, `0.220 ms` avg, 1T CPU, `sha3_224_n2.c`) |
| **SHA3-384 (FIPS 202)** | 2-block padded (`padded_full_hash`) | 207 B | 2 / 24 rounds | 8.33% | 4 (`N = 2`) | `N = 2`: 1 zero (`16.94 s`) + 3/3 random targets (`22.23–223.70 s`, `87.00 s` mean, 3T M1 Max, `sha3_384_n2.c`) |
| **Whirlpool (ISO/IEC 10118-3)** | multi-block padded (`whirlpool-padded`) | 5121 B | 1 / 10 rounds | 10.00% | 4 (`N = 1`) | `N = 1`: 1 zero (`0.121 ms`) + 3/3 random targets (`0.128–0.141 ms`, `0.129 ms` median, exact `O(1)` 1T CPU, `whirlpool_n1_solver.c`) |
| **Streebog-256 (RFC 6986)** | multi-block padded (`streebog-256-rfc6986-n1`) | 32832 B | 1 / 12 rounds | 8.33% | 4 (`N = 1`) | `N = 1`: 1 zero (`0.531 ms`) + 3/3 random `SHA-256` targets (`0.683–0.793 ms`, `0.713 ms` median, exact `O(1)` 1T CPU, `streebog_n1_solver.c`) |
| **Streebog-512 (RFC 6986)** | multi-block chaining (`streebog-512-compress-n1`) | 32768 B | 1 / 12 rounds | 8.33% | 4 (`N = 1`) | `N = 1`: 1 zero (`0.601 ms`) + 3/3 random `SHA-256` targets (`0.574–0.709 ms`, `0.639 ms` median, exact `O(1)` 1T CPU, `streebog_n1_solver.c`) |
| **Grøstl-256 (SHA-3 Finalist)** | 1-block padded (`padded_full_hash`) | 55 B | 1 / 10 rounds | 10.00% | 4 (`N = 1`) | `N = 1`: 1 zero + 3/3 random `SHA-256` targets (`14.11–142.93 ms`, 1T CPU, `groestl_n1_solver.c`) |
| **Grøstl-512 (SHA-3 Finalist)** | 1-block padded (`padded_full_hash`) | 119 B | 1 / 14 rounds | 7.14% | 4 (`N = 1`) | `N = 1`: 1 zero + 3/3 random `SHA-512` targets (`0.014–0.374 ms`, 1T CPU, `groestl_n1_solver.c`) |
| **Skein-256 (SHA-3 Finalist)** | full UBI (`CFG -> MSG -> OUT`) | 20544 B | 3 / 72 rounds | 4.17% | 4 (`N = 3`) | `N = 3`: 1 zero + 3/3 random `SHA-256` targets (`0.016–0.023 ms`, 1T CPU, `skein_n3_solver.c`) |
| **Skein-512 (SHA-3 Finalist)** | full UBI (`CFG -> MSG -> OUT`) | 83–99 KB | 3 / 72 rounds | 4.17% | 4 (`N = 3`) | `N = 3`: 1 zero + 3/3 random `SHA-512` targets (`1.64–4.32 ms`, 1T CPU, `skein_n3_solver.c`) |
| **JH-256 (SHA-3 Finalist)** | 1-block compression (`jh256-compress`) | 64 B | 5 / 42 rounds | 11.90% | 4 (`N = 5`) | `N = 5`: 1 zero + 3/3 random `SHA-256` targets (`103.5–768.7 ms`, 3T CPU, `jh256_solver.c`) |
| **JH-256 (SHA-3 Finalist)** | 2-block padded (`padded_full_hash`) | 64 B | 1 / 42 rounds | 2.38% | 4 (`N = 1`) | `N = 1`: 1 zero + 3/3 random `SHA-256` targets (`0.082–0.088 ms`, 1T CPU, `jh256_solver.c`) |

---

## Directory Layout

- [`verify.py`](verify.py) — zero-dependency CLI verifier (`--family`, `--selftest`)
- [`verifiers/`](verifiers/) — Python 3 stdlib verifier modules (`common.py`, `md5.py`, `md4.py`, `md2.py`, `has160.py`, `ripemd.py`, `haval.py`, `sha1.py`, `sha0.py`, `sha1v.py`, `sha256.py`, `sha512.py`, `sm3.py`, `blake.py`, `sha3.py`, `sha3_finalists.py`, `ascon.py`, `whirlpool.py`, `streebog.py`, `tiger.py`)
- [`scripts/generate_targets.py`](scripts/generate_targets.py) — deterministic `SHA-256(f"{prefix}-{i}")[:bytes]` benchmark target generator
- [`PROTOCOL.md`](PROTOCOL.md) — exact problem taxonomy, padding/feed-forward conventions, and benchmark standards
- [`Makefile`](Makefile) — `verify`, `selftest`, `test-solvers`, and `clean` targets
- [`CITATION.cff`](CITATION.cff) — repository citation metadata
- [`families/`](families/) — per-family preimages, documentation (`README.md`, `METHOD.md`, `BENCHMARKS.md`), and standalone solvers:
  - [`families/md5/`](families/md5/) — `solve.py`, `solver/` (`z29.c`–`z31.c`, `md5_1blk_padded_n30.c`, `md5_2blk_padded_n31.c`, `n33t/`, `n32_2blk/`, `n33_2blk/`, `gpu/`), `preimages.json`, `two_block_preimages.json`, `padded_preimages.json`, `replication/`
  - [`families/md4/`](families/md4/) — `solve.py`, `solver/` (`md4_solve` N32–N39, `md4_n40.c`, `md4_1blk_padded_n40.c`, `md4_g44w.c`, `md4_padded_n44.c`, `md4_g45w.c`, `md4_padded_n45.c`), `genomes/`, `preimages.json`, `padded_preimages.json`
  - [`families/md2/`](families/md2/) — `code/` (byte-grid model, C generator, `md2_n6.c`, counting-model scripts), `preimages.json`
  - [`families/sha256/`](families/sha256/), [`families/sha224/`](families/sha224/) — `solver/` (`sha256_n18.c`, `sha256_n19_1block.c`, `sha256_n19.c`, `sha224_n19_1block.c`), `preimages.json`
  - [`families/sha512/`](families/sha512/), [`families/sha384/`](families/sha384/), [`families/sha512-256/`](families/sha512-256/) — `solver/` (`sha512_n17_1block.c`, `sha512_n18_1block.c`, `sha512_n19_2block.c`, `sha384_n19_2block.c`, `sha512_256_n19_1block.c`), `preimages.json`
  - [`families/sha1/`](families/sha1/) — `solver/sha1_n21.c`, `preimages.json`, `BENCHMARKS.md`
  - [`families/sha0/`](families/sha0/) — `solver/sha0_n21.c`, `preimages.json`
  - [`families/sm3/`](families/sm3/) — `solver/sm3_n8.c`, `preimages.json`
  - [`families/blake2s/`](families/blake2s/), [`families/blake2b/`](families/blake2b/), [`families/blake3/`](families/blake3/), [`families/blake-256/`](families/blake-256/), [`families/blake-512/`](families/blake-512/) — `solver/` (`blake2s_n1.c`, `blake2s_g9.c`, `blake2b_n1.c`, `blake3_n1.c`, `blake3_g9.c`, `blake256_g8_1blk_solver.c`, `blake256_g9_2blk_solver.c`, `blake512_g8_2blk_solver.c`), `preimages.json`
  - [`families/sha3-256/`](families/sha3-256/), [`families/sha3-224/`](families/sha3-224/), [`families/sha3-384/`](families/sha3-384/), [`families/shake128/`](families/shake128/), [`families/shake256/`](families/shake256/), [`families/ascon-xof128/`](families/ascon-xof128/) — `solver/` (`sha3_256_n2.c`, `sha3_224_n2.c`, `sha3_384_n2.c`, `shake128_n3.c`, `shake256_n3_128bit.c`, `ascon_xof64_n2.c`), `preimages.json`
  - [`families/haval-256-3/`](families/haval-256-3/), [`families/haval-128-3/`](families/haval-128-3/) — `solver/haval3_n53_1block.c`, `preimages.json`
  - [`families/haval-256-4/`](families/haval-256-4/), [`families/haval-128-4/`](families/haval-128-4/), [`families/haval-256-5/`](families/haval-256-5/), [`families/haval-128-5/`](families/haval-128-5/) — `solver/` (`haval4_n52_solver.c`, `haval5_n52_1block.c`, `haval5_n53_2block.c`), `preimages.json`, `BENCHMARKS.md`
  - [`families/has160/`](families/has160/) — `solver/` (`has160_n22_1blk_solver.c`, `has160_n23_unpad_solver.c`), `preimages.json`
  - [`families/ripemd-320/`](families/ripemd-320/), [`families/ripemd-256/`](families/ripemd-256/), [`families/ripemd-128/`](families/ripemd-128/), [`families/ripemd-160/`](families/ripemd-160/), [`families/ripemd-0/`](families/ripemd-0/), [`families/sha1v/`](families/sha1v/), [`families/whirlpool/`](families/whirlpool/), [`families/streebog-256/`](families/streebog-256/), [`families/streebog-512/`](families/streebog-512/), [`families/groestl-256/`](families/groestl-256/), [`families/groestl-512/`](families/groestl-512/), [`families/skein-256/`](families/skein-256/), [`families/skein-512/`](families/skein-512/), [`families/jh-256/`](families/jh-256/), [`families/tiger/`](families/tiger/) — per-family specifications, standalone C11 solvers, benchmarks, and `preimages.json`
- [`LICENSE`](LICENSE) — MIT License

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
