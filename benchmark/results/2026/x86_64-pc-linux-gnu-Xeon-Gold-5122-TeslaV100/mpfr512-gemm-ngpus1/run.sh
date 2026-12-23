#!/bin/bash
# MPFR 512 kernel-only Rgemm NN/NT/TN/TT on ONE V100 (MPLAPACK_MPFR_CUDA_NGPUS=1).
# ../mpfr512-sweep-2 ran the same sweep without that variable, and the MPFR
# library then splits every call over all visible devices: those results are
# two-GPU numbers. Sizes and repeats as run_gemm_sweep.sh (multiples of 7 and
# 31 and powers of two up to 4096; best of 3 after one warm-up for n <= 2000).
# Output: mpfr512_<FORM>.csv (n,seconds,gflops), log run.log.
set -u
R=$(cd "$(dirname "$0")/../../../../.." && pwd)
O=$(cd "$(dirname "$0")" && pwd)
H=/opt/nvidia/hpc_sdk/Linux_x86_64/24.11
export LD_LIBRARY_PATH=$H/cuda/12.6/lib64:$H/math_libs/12.6/targets/x86_64-linux/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export MPLAPACK_MPFR_CUDA_NGPUS=1
log() { echo "$(date +%FT%T) $* load=$(cut -d' ' -f1-3 /proc/loadavg) gpu_procs=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" >> $O/run.log; }
git -C $R rev-parse HEAD > $O/commit.txt
nvidia-smi --query-gpu=index,name,driver_version,clocks.max.sm,memory.total --format=csv > $O/gpu-info.txt
errors=0
for f in ${FORMS:-NN NT TN TT}; do
  log "mpfr512 gemm $f ngpus=1 start"
  $R/benchmark/run_gemm_sweep.sh $O mpfr512 4096 $f 2> $O/mpfr512_$f.err; rc=$?
  [ $rc = 0 ] || ((errors+=1))
  log "mpfr512 gemm $f ngpus=1 end rc=$rc rows=$(($(wc -l < $O/mpfr512_$f.csv)-1))"
done
log "done errors=$errors"
exit $((errors > 0))
