# N33-T: Arbitrary-Target 33-Step MD5 Compression CPU Solver

`N33-T` is a multi-threaded CPU solver for the **33-step MD5 compression function** (steps 0..32, standard IV, raw 64-byte block without padding) that works for **arbitrary 128-bit targets**:

- **`n33t_portable.c`** *(recommended)*: standalone portable C solver supporting **ARM64 NEON** (`__aarch64__`) and **x86-64 SSE4.1** (`__SSE4_1__`) with POSIX pthreads (`-pthread`), runtime `--target <32-hex>`, `--threads N`, and `selftest`.
- **`n33t_laeufer.c`**: original x86-64 SSE4.1 + OpenMP runner with compile-time target headers (`n33t_ziel.h` / `ziele_erzeugen.py` + `bau_ziel.sh`).

## Requirements

- **Architecture:** ARM64 with NEON (Apple Silicon / Linux `aarch64`) or x86-64 with **SSE4.1** (`-msse4.1` or `-march=native`)
- **Compiler:** `cc` (`clang` on macOS, `gcc` or `clang` on Linux) with `-pthread` and `-lm` (plus `-fopenmp` only for `n33t_laeufer.c`)
- **Python 3** (standard library only) for `../../../../verifiers/` and `../../../../verify.py` (and `ziele_erzeugen.py` if using `n33t_laeufer.c`)

## How N33-T Works

In the 32- and 33-step GPU solver (`D1`), the soft binding `Q7 = Q6` is enforced through `C30`, splitting `C30` into a steered part `(A)` and a target-dependent mask filter `(K)` of weight `wt(T29 ^ T28)` (or `wt(T29 ^ Q28)` at 33 steps), creating a target-mask wall.

`N33-T` eliminates the target mask `(K)` wall by replacing the soft binding with:

```
Q11 = 0,  Q12 = Q13 = ~0,  Q16 = Q15,
Q19 = Q20 = Q22 = Q23 = Q25 = Q26 = ~0,
Q28 = Q29 (= target word A)
```

Because `Q28 = Q29`, the step-30 multiplexer `G(Q29, Q28, Q27)` collapses to the constant `Q29`, so `C30` directly solves `Q7` with **no target-dependent mask filter `(K)`**:

1. **Outer DFS (`Q0`, `Q18`, `Q17`):** Bitwise DFS enumerates `(Q18, Q17)` solutions to `C19` with a backward reachability table, deriving `Q15` from `C32` and `Q1..Q7` along the explicit chain (`n33t_chain.h` or parameterized at runtime in `n33t_portable.c`).
2. **SIMD Popcount Filter (NEON / SSE4.1):** Free `Q17` bits are scanned in 4-lane vectors for small `wt(Q6 ^ Q7) <= W0` (default `W0 = 8`).
3. **4-Word Block `{C24, C27, C28, C31}` -> `{Q8, Q9, Q24, Q27}`:** Guesses `G = Q8 & (Q7 ^ Q6)` using Gray-code stepping and class-conditioned carry-noise tables mod `2^32 - 1` (`8`-lane SIMD inner check).
4. **3-Word Block `{C21, C22, C25}` -> `{Q10, Q14, Q21}` + Residual `C18`:** Solved mod `2^32 - 1` via analytical linearization and class-conditioned noise tables, followed by exact forward verification against all 33 steps.

## Target Convention (Pre-Feed-Forward vs. Post-Feed-Forward)

Both `n33t_portable.c` (`--target` / `ZIEL`) and `n33t_laeufer.c` (`TZ29..TZ32`) expect the **pre-feed-forward** working state `(Q29, Q32, Q31, Q30) = (A, B, C, D)` after step 32 in little-endian `<4I` hex (`state_le_hex`).

By contrast, the `target_hex` fields in `../../preimages.json` and `verifiers.md5.md5_compress` expect the **post-feed-forward** 128-bit MD5 digest (`(A + IV0, B + IV1, C + IV2, D + IV3) mod 2^32`).

To convert a post-feed-forward digest `target_hex` to pre-feed-forward `state_le_hex`:

```python
import struct
IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476)
target_hex = "c5f1ec5e6651d2c7b53b640e04e524b4"  # z02 post-feed-forward digest
state = [(w - v) & 0xFFFFFFFF for w, v in zip(struct.unpack("<4I", bytes.fromhex(target_hex)), IV)]
state_le_hex = struct.pack("<4I", *state).hex()  # "c4cea7f7dda504d8b75ea9758e90f2a3"
# For n33t_ziel.h: TZ29, TZ32, TZ31, TZ30 = state
```

## Portable Build & Usage (`n33t_portable.c`)

### Build and Self-Test

Using the included `Makefile` (automatically adds `-msse4.1` on `x86_64`/`amd64` and compiles cleanly with `-O3 -Wall -Wextra -pthread` on both macOS ARM64 and Linux x86-64):

```bash
make
./n33t_portable selftest
```

Equivalent direct compiler commands:

```bash
# macOS ARM64 (Apple Silicon, NEON)
clang -O3 -Wall -Wextra -pthread -o n33t_portable n33t_portable.c -lm

# Linux x86-64 (SSE4.1)
gcc -O3 -Wall -Wextra -pthread -msse4.1 -o n33t_portable n33t_portable.c -lm
```

Expected `selftest` output ends with `blatt/tri_bad=0 blk_diff=0 (...) tri_diff=0 (...)`.

### Solve for Any Target

```bash
# Run on 8 threads until first hit (seed 1, units 0..9999999, W0=8, K=16, K3=64, 3600s limit, 60s progress)
STOPP_BEI_TREFFER=1 ./n33t_portable --threads 8 --target <32-hex-pre-ff-state> \
    lauf 1 0 10000000 8 16 64 3600 60
```

When a solution is found, `n33t_portable` prints a `TREFFER lauf block=<128-hex-block> md5_q-Abweichung=-1 ziel_le=<32-hex-pre-ff-state>` line.

### Replay & Verify `z02`

```bash
STOPP_BEI_TREFFER=1 ./n33t_portable --threads 8 --target c4cea7f7dda504d8b75ea9758e90f2a3 \
    lauf 1002 152350 60 8 16 64 30 30

# Verify the recovered 128-hex block against z02's post-feed-forward digest:
python3 -B -c "import sys; sys.path.insert(0, '../../../..'); from verifiers.md5 import md5_compress; assert md5_compress(bytes.fromhex('<128-hex-block>'), 33).hex() == 'c5f1ec5e6651d2c7b53b640e04e524b4'"
```

(Or run `make test`, which executes `selftest`, the `z02` replay on 3 threads, and independent reference + negative-control verification.)

## Original OpenMP / Per-Target Build (`n33t_laeufer.c`, Linux x86-64)

### Option 1: Build with the included default target (`n33t_ziel.h`)

```bash
gcc -O2 -march=native -fopenmp -Wno-misleading-indentation -I. \
    -DCHAIN_H="\"n33t_chain.h\"" -DZIEL_H="\"n33t_ziel.h\"" \
    -o n33t_laeufer n33t_laeufer.c -lm

STOPP_BEI_TREFFER=1 OMP_NUM_THREADS=12 ./n33t_laeufer lauf 1003 0 1000000000 8 16 64 3600 60
```

### Option 2: Build for arbitrary targets (`ziele_erzeugen.py` + `bau_ziel.sh`)

```bash
# Generate z01..z06 headers (state_le_hex = SHA-256("q8-n33t-ziel-20260929-i")[:16])
python3 ziele_erzeugen.py 6

# Compile emit_c (once) and build target-specific binary ziele/n33t_laeufer_z03
./bau_ziel.sh z03

# Run on 12 OpenMP threads until first hit (time limit 3600 s, progress every 60 s)
STOPP_BEI_TREFFER=1 OMP_NUM_THREADS=12 \
    ziele/n33t_laeufer_z03 lauf 1003 0 1000000000 8 16 64 3600 60
```

For any custom target `(TZ29, TZ30, TZ31, TZ32)`, create `ziele/ziel_custom.h` with `#define TZ29 0x...u`..`#define TZ32 0x...u` and run `./bau_ziel.sh custom`.

## Measured Benchmarks

- **Apple M1 Max (`n33t_portable`, ARM64 NEON, `W0=8, K=16, K3=64`):**
  - **1 thread:** **292,161 `C18` trials/s** (`~4.08` core-hours = `245.0` min mean per hit)
  - **8 threads:** **1,312,780 `C18` trials/s** at 12 s (`164,098/core/s`, `~54.5` min mean wall time per hit; `1,252,297 C18/s` over full 12.99 s run = `57.2` min mean)
- **Xeon E5-2697 v2 (2013, `n33t_laeufer`, x86-64 SSE4.1 + OpenMP):**
  - **Throughput:** ~187,000–200,000 `C18` trials/s per core (~2.25–2.40M trials/s on 12 threads), corresponding to **6.0–6.4 core-hours** (~30–32 min mean on 12 cores) per solution.
  - **Random targets (`SHA-256("q8-n33t-ziel-20260929-i")[:16]`):**
    - `z01`: solved in **17.4 min** on 11 threads (`1.69e9` C18 trials, pre-class build)
    - `z02`: solved in **3.2 min** on 12 threads (`0.46e9` C18 trials)
    - `z03`: solved in **39.0 min** on 12 threads (`5.26e9` C18 trials)
    - `z04`: timed out at the **20 min** (1,200 s × 12 cores) budget (`2.82e9` C18 trials, no hit)
  - Note: `z01`, `z02`, and `z03` are included in `../../preimages.json` (converted to post-feed-forward digest `target_hex`).
