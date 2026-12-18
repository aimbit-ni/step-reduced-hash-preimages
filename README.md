# Practical Preimages for Step-Reduced Cryptographic Hash Functions

Self-contained archive, standalone C11/NEON/Python solvers, and zero-dependency verifier for step-reduced preimages across **9 cryptographic hash families** (**284 verified preimages**).

## Quickstart

```bash
make verify          # runs full-round self-tests + verifies all 284 preimages across all 9 families
make selftest        # runs full-round official test vectors only
make test-solvers    # compiles and self-tests standalone C11 solvers (MD4, MD5, SHA-1)
make clean           # removes build artifacts and __pycache__
```

Or invoke the Python verifier directly:

```bash
python3 -B verify.py                # verifies full-round vectors + all 284 preimages
python3 -B verify.py --family md4   # verify a single family
python3 -B verify.py --family sha1  # verify FIPS 180-4 SHA-1 preimages
python3 -B scripts/generate_targets.py --prefix bench --count 20 --bytes 16
```

All entries are checked against full-round reference vectors (`RFC 1319`, `RFC 1320`, `RFC 1321` / `hashlib.md5`, `FIPS 180-4` / `hashlib.sha1`, Bosselaers RIPEMD-160/256, `sphlib` HAVAL-128/4 & HAVAL-256/4) and must pass `N - 1`, `N + 1`, and 1-bit input-flip negative controls; see [`PROTOCOL.md`](PROTOCOL.md).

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
| **MD5** | 1-block padded (`padded_full_hash`) | 55 B | 30 / 64 | 46.88% | 4 (`N = 29..30`) | `N = 30`: 1/3 random targets solved (`522.5 s`, 24T CPU; 2 timed out at `600 s`); `N = 29`: 3/3 (`47.7–53.4 s`, 36T CPU) |
| **MD5** | 2-block padded (`padded_full_hash`) | 119 B | 31 / 64 | 48.44% | 8 (`N = 29..31`) | `N = 31`: 6/7 targets (`1` challenge + `5/6` random `SHA-256`, 1 timed out at `60 min` / 8T; block 2 `30–1,425 s` on 8–16T CPU) |
| **HAVAL-256/4** | 1-block padded (`padded_full_hash`, 128-B blk) | 117 B | 51 / 128 | 39.84% | 15 (`N = 45..51`) | `N = 51`: 3/3 CPU targets (`1` canonical `47.7 s` 4T + `2` random `SHA-256` `31.2 s`, `150.9 s` 6T M1 Max) |
| **HAVAL-128/4** | 1-block padded (`padded_full_hash`, 128-B blk) | 117 B | 51 / 128 | 39.84% | 22 (`N = 41..51`) | `N = 51`: 5/5 CPU targets (`1` canonical `17.1 s` + `4/4` random `SHA-256` `18.3–40.4 s`, `38.5 s` median, 4T M1 Max) |
| **MD2** | 1-block unpadded (`md2-compress`) | 16 B | 6 / 18 passes | 33.33% | 15 (`N = 2..6`) | `N = 6`: 3/3 seeded targets (`4.92 s`, `145.88 s`, `170.52 s` on 8T M1 Max, `md2_n6.c`; all distinct from source blocks) |
| **SHA-1 (FIPS 180-4)** | 2-block padded (`padded_full_hash`) | 119 B | 21 / 80 | 26.25% | 26 (`N = 20..21`) | `N = 21`: 1 canonical (`0.786 s`) + 20/20 pre-committed random `SHA-256` targets (`0.155–15.577 s`, `3.243 s` median, 8T M1 Max, `sha1_n21.c`) |
| **SHA1v** *(variant)* | 1-block padded (`padded_full_hash`) | 55 B | 20 / 80 | 25.00% | 1 (`N = 20`) | `N = 20`: 4/4 dynamic CPU targets (`83.11 s` total); synthetic variant, distinct from FIPS 180-4 SHA-1 |
| **RIPEMD-256** | 1-block padded (`padded_full_hash`) | 55 B | 11 / 64 per branch | 17.19% | 3 (`N = 9..11`) | `N = 11`: 4/4 dynamic CPU targets (`2.08–18.98 s`, 3T M1 Max) |
| **RIPEMD-256** | 2-block padded (`padded_full_hash`) | 119 B | 14 / 64 per branch | 21.88% | 17 (`N = 12..14`) | `N = 14`: 5 verified targets (`17.2 s` 4T; `27.2–46.8 s` 2T M1 Max) |
| **RIPEMD-160** | 1-block padded (`padded_full_hash`) | 55 B | 11 / 80 per branch | 13.75% | 7 (`N = 9..11`) | `N = 11`: 4/4 random `SHA-256` targets (`32–121 s`, `44.5 s` median on Tesla T4 GPU, `2^40.0` sweep); `N = 9`: 4/4 CPU (`0.54 s` total, 3T M1 Max) |

---

## Directory Layout

- [`verify.py`](verify.py) — zero-dependency CLI verifier (`--family`, `--selftest`)
- [`verifiers/`](verifiers/) — Python 3 stdlib verifier modules (`common.py`, `md5.py`, `md4.py`, `md2.py`, `ripemd.py`, `haval.py`, `sha1.py`, `sha1v.py`)
- [`scripts/generate_targets.py`](scripts/generate_targets.py) — deterministic `SHA-256(f"{prefix}-{i}")[:bytes]` benchmark target generator
- [`PROTOCOL.md`](PROTOCOL.md) — exact problem taxonomy, padding/feed-forward conventions, and benchmark standards
- [`Makefile`](Makefile) — `verify`, `selftest`, `test-solvers`, and `clean` targets
- [`CITATION.cff`](CITATION.cff) — repository citation metadata
- [`families/`](families/) — per-family preimages, documentation (`README.md`, `METHOD.md`, `BENCHMARKS.md`), and standalone solvers:
  - [`families/md5/`](families/md5/) — `solve.py`, `solver/` (`z29.c`–`z31.c`, `n33t/`, `n32_2blk/`, `n33_2blk/`, `gpu/`), `preimages.json`, `two_block_preimages.json`, `padded_preimages.json`, `replication/`
  - [`families/md4/`](families/md4/) — `solve.py`, `solver/` (`md4_solve` N32–N39, `md4_n40.c`, `md4_1blk_padded_n40.c`, `md4_g44w.c`, `md4_padded_n44.c`, `md4_g45w.c`, `md4_padded_n45.c`), `genomes/`, `preimages.json`, `padded_preimages.json`
  - [`families/md2/`](families/md2/) — `code/` (byte-grid model, C generator, `md2_n6.c`, counting-model scripts), `preimages.json`
  - [`families/sha1/`](families/sha1/) — `solver/sha1_n21.c`, `preimages.json`, `BENCHMARKS.md`
  - [`families/haval-256-4/`](families/haval-256-4/), [`families/haval-128-4/`](families/haval-128-4/), [`families/ripemd-256/`](families/ripemd-256/), [`families/ripemd-160/`](families/ripemd-160/), [`families/sha1v/`](families/sha1v/) — per-family specifications, benchmarks, and `preimages.json`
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
