#!/usr/bin/env bash
# Re-run, on one CPU core, exactly the GPU batch that contained the 32- or 33-step hit.
# The original CUDA code is compiled in host emulation (-DEMU). Only change, made here with sed:
# emulation buffers 2^24 -> 2^28 entries, the size used on the GPU (with 2^24 the emulation
# overflows and drops the hit). Needs g++ and about 1.1 GB (N32) / 1.8 GB (N33) RAM.
#   ./replay.sh 32   (~1 min)        ./replay.sh 33   (~3 min)
set -euo pipefail
cd "$(dirname "$0")"
N=${1:?usage: replay.sh 32|33}
case "$N" in
  32) SRC=d1n32.cu; SHA=c7dc4eaa0bd41a5e148100599a3ffcf5ccdd2588ba174d7090082323f4664033
      ARGS="20260923 33761 1 256 1024 128 5 5 48" ;;
  33) SRC=d1n33.cu; SHA=8772601ad248ebca3461151a22c656ff30096a02ac6ca0fba6f09bc793dc7387
      ARGS="33204 68168 1 256 1024 128 6 6 48 1e18 13" ;;
  *) echo "usage: replay.sh 32|33"; exit 2 ;;
esac
echo "$SHA  $SRC" | sha256sum -c -
sed -e 's/pcap=1u<<24;/pcap=1u<<28;/' -e 's/qcap=1u<<24;/qcap=1u<<28;/' "$SRC" > "replay_n$N.cu"
g++ -O3 -march=native -x c++ -DEMU -o "replay_n$N" "replay_n$N.cu"
start=$(date +%s)
./"replay_n$N" $ARGS | tee "replay_n$N.log"
echo "wall: $(( $(date +%s) - start )) s"
BLOCK=$(grep -m1 '^HIT' "replay_n$N.log" | sed 's/.*block=//; s/ .*//')
cd ../../../..
python3 -B -c "
from verifiers.common import check_neg_controls
from verifiers.md5 import md5_compress
ok, out = check_neg_controls(md5_compress, bytes.fromhex('$BLOCK'), int('$N'), 64, '57c2f3a76010126e6e8a62ba38044d80')
assert ok, f'verification failed: {out}'
print(f'verified N=$N target={out} (neg controls N+-1, 1-bit flip OK)')
"
