# Practical Preimages for Step-Reduced Cryptographic Hash Functions

Self-contained archive, standalone C11/NEON/Python solvers, and zero-dependency verifier
for practical step-reduced preimages across **8 cryptographic hash families** (**195 verified preimages**).

## Quickstart

```bash
make verify          # runs self-tests + verifies all 195 preimages across all 8 families
make selftest        # runs full-round official test vectors only
make test-solvers    # compiles & self-tests MD4 (N32-39), MD5 N33-T, MD5 N32 2-blk, and MD5 z31
make clean           # removes build artifacts and __pycache__
```

Or invoke the Python CLI directly:

```bash
python3 -B verify.py                # verifies full-round vectors + all 195 preimages
python3 -B verify.py --family md5   # verify a single family
python3 -B scripts/generate_targets.py --prefix bench --count 20 --bytes 16
```

All entries are checked against full-round reference test vectors (`RFC 1319`, `RFC 1320`,
`RFC 1321` / `hashlib.md5`, Bosselaers RIPEMD-160/256, HAVAL-128/4 & HAVAL-256/4) and must pass
**`N - 1`**, **`N + 1`**, and **1-bit input flip** negative controls; see [`PROTOCOL.md`](PROTOCOL.md).

---

## Leaderboard Summary

| Family | Mode | Full Steps | Max Solved `N` | Fraction | Preimages | Benchmark Status & Notes |
|---|---|---:|---:|---:|---:|---|
| **MD4** | `md4-compress` | 48 | **39** | **81.25%** | 31 (`N=17..39`) | **20/20** random targets at `N=39` on M1 Max CPU (8T: `4.56 s` median, `5.96 s` mean, `28.55 s` max; `5/5` 1T in `31.62 s` median) |
| **MD4** | `padded_full_hash` (119 B) | 48 | **35** | **72.92%** | 1 (`N=35`) | 1 deterministic target (`469.64 s`, `rolling_with_feedforward`) |
| **MD5** | `md5-compress` | 64 | **33** | **51.56%** | 104 (`14` + `90` rep.) | `N=31`: **30/30** (`3.47 s` 1C Xeon); `N=33`: **3/4** random targets on Xeon CPU (`3.2–39.0 min`, `N33-T`) |
| **MD5** | `two_block_unpadded_compress` (128 B) | 64 | **32** | **50.00%** | 1 (`N=32`) | Distinct from 1-block 64B compression and padded MD5; 1 random target on M1 Max 3T CPU (`7,689.87 s`, `D1 + Q28=Q29`) |
| **MD5** | `padded_full_hash` (119 B) | 64 | **31** | **48.44%** | 12 (`N=29..31`) | 2-block `N=31`: **6/7** CPU targets; 1-block `N=30`: **1/3** CPU targets |
| **HAVAL-256/4** | `padded_full_hash` (117 B) | 128 | **50** | **39.06%** | 12 (`N=45..50`) | `N=45..50`: **4/4** dynamic CPU targets (`N=49`: `3.97–10.65 s`, `N=50`: `9.61–40.58 s`), 100-target suite pending |
| **HAVAL-128/4** | `padded_full_hash` (117 B) | 128 | **45** | **35.16%** | 5 (`N=41..45`) | `N=41..45`: **4/4** dynamic CPU targets (`2.74–54.76 s`), 100-target suite pending |
| **MD2** | `md2-compress` | 18 passes | **5 passes** | **27.78%** | 12 (`N=2..5`) | **3/3** per pass (`N=2..5`, distinct from source block) |
| **SHA1v** *(variant)* | `padded_full_hash` (55 B) | 80 | **20** | **25.00%** | 1 (`N=20`) | `4/4` dynamic CPU targets (`83.11 s`); synthetic SHA-1 variant (not FIPS 180-4) |
| **RIPEMD-256** | `padded_full_hash` (55–119 B) | 64 / branch | **13** | **20.31%** | 15 (`N=9..13`) | `N=9..11`: **4/4** dynamic (`55 B`); `N=12` (`119 B`): **4/4** dynamic + **4/4** blind; `N=13` (`119 B`): **4/4** dynamic (`4.75–100.83 s`), 100-target suite pending |
| **RIPEMD-160** | `padded_full_hash` (55 B) | 80 / branch | **9** | **11.25%** | 1 (`N=9`) | `4/4` dynamic CPU targets (`0.54 s`) |

---

## Directory Layout

- [`verify.py`](verify.py) — slim zero-dependency CLI entrypoint (`--family`, `--selftest`)
- [`verifiers/`](verifiers/) — modular Python 3 stdlib verifier package (`common.py`, `md5.py`, `md4.py`, `md2.py`, `ripemd.py`, `haval.py`, `sha1v.py`)
- [`scripts/generate_targets.py`](scripts/generate_targets.py) — deterministic `SHA-256(f"{prefix}-{i}")[:bytes]` benchmark target generator
- [`PROTOCOL.md`](PROTOCOL.md) — exact compression/padding definitions and statistical benchmark standards
- [`Makefile`](Makefile) — `verify`, `selftest`, `test-solvers`, and `clean` targets
- [`CITATION.cff`](CITATION.cff) — standardized repository citation metadata
- [`families/`](families/) — per-family preimages, documentation (`README.md`, `METHOD.md`, `BENCHMARKS.md`), and standalone solvers:
  - [`families/md5/`](families/md5/) — `solve.py`, `solver/` (`z29.c`–`z31.c`, `n33t/`, `n32_2blk/`, `gpu/`), `preimages.json`, `two_block_preimages.json`, `padded_preimages.json`, `replication/`
  - [`families/md4/`](families/md4/) — `solve.py`, `solver/` (`md4_solve` C11/NEON N32–N39), `genomes/`, `preimages.json`, `padded_preimages.json`
  - [`families/md2/`](families/md2/) — `code/` (byte-grid model, C generator, counting-model scripts), `preimages.json`
  - [`families/haval-256-4/`](families/haval-256-4/), [`families/haval-128-4/`](families/haval-128-4/), [`families/ripemd-256/`](families/ripemd-256/), [`families/ripemd-160/`](families/ripemd-160/), [`families/sha1v/`](families/sha1v/) — per-family specifications, benchmarks, and `preimages.json`
- [`LICENSE`](LICENSE) — MIT License

## Citation

See [`CITATION.cff`](CITATION.cff) or:

```bibtex
@misc{ioannidis2026hashpreimages,
  title={Practical Preimages for Step-Reduced Cryptographic Hash Functions},
  author={Ioannidis, Nikolaos},
  year={2026},
  publisher={GitHub}
}
```
