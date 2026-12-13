# Benchmarks: Pass-Reduced MD2 (`md2-compress`)

## Concrete Preimage Runs (`N = 2..5`, 1 CPU Core)

All targets generated from seeded source blocks (`seed=20261008`) with standard zero IV (`00..00`). Every recovered block in [`preimages.json`](preimages.json) is bytewise distinct from its source block and passes `N +- 1` and 1-bit-flip negative controls.

| Passes (`N`) | Targets Solved | Measured 1-Core Wall Time |
|---:|---|---|
| **2** | 3 / 3 | `< 0.2 s` per target |
| **3** | 3 / 3 | `< 0.2 s` per target |
| **4** | 3 / 3 | `< 0.7 s` per target |
| **5** | 3 / 3 | `17.4–56.4 s` on Apple Silicon (1 core); `1/3` in `48.5 s` on 2013 Xeon E5-2650 v2 (120 s budget) |

## Counting-Model & Planted `N = 18` Verification

- **Width-4 toy `MD2-4` (`N = 6`, `code/pruef_breite.py`):**
  - Direct matching: predicted `eMatch = 3`, measured `3.000`.
  - Indirect matching: predicted `eMatch = 2`, measured `1.999–2.000`; full outer enumeration solves `2/2` targets.
- **Planted `N = 18` sub-instances (`code/pruef18.py`, 20 source blocks, `3 + 3` free guess bytes):**
  - Direct matching: `24` false matches across `20` runs (predicted `1/run`).
  - Indirect matching: `0` false matches across `20` runs (predicted `2^{-8}/run`), `20/20` source blocks recovered (`2^16` L-table entries).
- **Rank check (`code/diag_rang.py`):** Verified rank independence across `2^19` R-assignments.
- Full-size `2^88`-time / `2^80`-memory `N = 18` attack is a complexity-model result only (no full-size run executed).
