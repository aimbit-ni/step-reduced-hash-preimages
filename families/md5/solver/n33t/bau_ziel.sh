#!/bin/bash
# Build n33t_laeufer for a target header ziele/ziel_<tag>.h (generate via ziele_erzeugen.py).
# Usage: ./bau_ziel.sh <tag>   (e.g. ./bau_ziel.sh z01)
set -euo pipefail
cd "$(dirname "$0")"

if [ "$#" -lt 1 ]; then
    echo "Usage: $0 <tag>   (expects ziele/ziel_<tag>.h)" >&2
    exit 2
fi

TAG="$1"
H="ziele/ziel_${TAG}.h"
if [ ! -f "$H" ]; then
    echo "Missing target header: $H (run: python3 ziele_erzeugen.py)" >&2
    exit 1
fi

CC_BIN="${CC:-gcc}"
if [ ! -x ./emit_c ]; then
    "$CC_BIN" -O2 -o emit_c emit_c.c -lm
fi

T29=$(grep TZ29 "$H" | awk '{print $3}' | sed 's/0x//;s/u//')
T30=$(grep TZ30 "$H" | awk '{print $3}' | sed 's/0x//;s/u//')
T31=$(grep TZ31 "$H" | awk '{print $3}' | sed 's/0x//;s/u//')
T32=$(grep TZ32 "$H" | awk '{print $3}' | sed 's/0x//;s/u//')

./emit_c "${T29},${T30},${T31},${T32}" > "ziele/chain_${TAG}.h"
"$CC_BIN" -O2 -march=native -fopenmp -Wno-misleading-indentation -I. -Iziele \
    -DCHAIN_H="\"chain_${TAG}.h\"" -DZIEL_H="\"ziel_${TAG}.h\"" \
    -o "ziele/n33t_laeufer_${TAG}" n33t_laeufer.c -lm

echo "Built: ziele/n33t_laeufer_${TAG} (Q29..Q32 = ${T29} ${T30} ${T31} ${T32})"
