# Practical Preimages for Step-Reduced Cryptographic Hash Functions

Unified local archive and single-command zero-dependency verifier for practical step-reduced
preimages across **8 cryptographic hash families** (**184 verified preimages**).

```bash
python3 verify.py                # verifies full-round vectors + all 184 preimages (all 8 families)
python3 verify.py --family md5   # verify a single family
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
| **HAVAL-256/4** | `padded_full_hash` (117 B) | 128 | **49** (`48` dyn.) | **38.28%** (`37.50%`) | 5 (`N=45..49`) | `N=45..48`: **4/4** dynamic CPU targets (`7.09–89.20 s`); `N=49`: 1 canonical target (`3.97 s`), 100-target suite pending |
| **HAVAL-128/4** | `padded_full_hash` (117 B) | 128 | **45** | **35.16%** | 5 (`N=41..45`) | `N=41..45`: **4/4** dynamic CPU targets (`2.74–54.76 s`), 100-target suite pending |
| **MD2** | `md2-compress` | 18 passes | **5 passes** | **27.78%** | 12 (`N=2..5`) | **3/3** per pass (`N=2..5`, distinct from source block) |
| **SHA1v** *(variant)* | `padded_full_hash` (55 B) | 80 | **20** | **25.00%** | 1 (`N=20`) | `4/4` dynamic CPU targets (`83.11 s`); synthetic SHA-1 variant (not FIPS 180-4) |
| **RIPEMD-256** | `padded_full_hash` (55–119 B) | 64 / branch | **12** | **18.75%** | 11 (`N=9..12`) | `N=9..11`: **4/4** dynamic (`55 B`); `N=12` (`119 B`): **4/4** dynamic (`0.28–7.01 s`, canonical `43.77 s`) + **4/4** blind targets, 100-target suite pending |
| **RIPEMD-160** | `padded_full_hash` (55 B) | 80 / branch | **9** | **11.25%** | 1 (`N=9`) | `4/4` dynamic CPU targets (`0.54 s`) |

---

## Standalone Solver Repositories

For standalone per-record C11/CUDA/Python solvers, algebraic proofs (`METHOD.md`), and benchmark logs:

- **MD5:** `aimbit-ni/md5-step-reduced-preimages`
- **MD4:** `aimbit-ni/md4-step-reduced-preimages`
- **MD2:** `aimbit-ni/md2-preimages`
- **Algebraic Compiler (`qcomp`):** `aimbit-ni/qcomp`

---

## Directory Layout

- [`verify.py`](verify.py) — zero-dependency verifier for all 8 hash families and negative controls
- [`PROTOCOL.md`](PROTOCOL.md) — exact compression/padding definitions and 100-target benchmark standards
- [`families/`](families/) — verified preimage JSON files per hash family (`md5/`, `md4/`, `md2/`, `haval-256-4/`, `haval-128-4/`, `ripemd-256/`, `ripemd-160/`, `sha1v/`)
- [`LICENSE`](LICENSE) — MIT License

## Citation

```bibtex
@misc{ioannidis2026hashpreimages,
  title={Practical Preimages for Step-Reduced Cryptographic Hash Functions},
  author={Ioannidis, Nikolaos},
  year={2026},
  publisher={GitHub}
}
```
