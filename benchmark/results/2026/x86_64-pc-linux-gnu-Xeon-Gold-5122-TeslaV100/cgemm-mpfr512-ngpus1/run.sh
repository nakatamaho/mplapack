#!/bin/bash
# Kernel-only MPFR 512 Cgemm(TRANSA,TRANSB,n,n,n) on ONE V100 (MPLAPACK_MPFR_CUDA_NGPUS=1;
# ../cgemm-sweep ran mpfr512 without it, i.e. on both GPUs) (data on the GPU, CUDA
# events; MPFR: span of the call's kernels from CUPTI), as ../gemm-sweep and
# ../mpfr512-sweep-2 for Rgemm. Forms NN, NC, CN (those Rkernel_bench has).
# n = multiples of 7 and 31 and powers of two up to NMAX; one warm-up, best of
# 3 for n <= 2000, one run above. GFLOPS = 8 n^3 / t.
# Output: <t>_<FORM>.csv (n,seconds,gflops), log run.log.
#   TYPES (default "dd td qd mpfr512"), FORMS (default "NN NC CN"), NMAX (default 4096)
set -u
R=$(cd "$(dirname "$0")/../../../../.." && pwd)
O=$(cd "$(dirname "$0")" && pwd)
H=/opt/nvidia/hpc_sdk/Linux_x86_64/24.11
export LD_LIBRARY_PATH=$R/external/i/QD/lib:$R/external/i/MPFR/lib:$R/external/i/GMP/lib:$R/external/i/MPC/lib:$H/cuda/12.6/lib64:$H/math_libs/12.6/targets/x86_64-linux/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
NMAX=${NMAX:-4096}
export MPLAPACK_MPFR_CUDA_NGPUS=1
errors=0
log() { echo "$(date +%FT%T) $* load=$(cut -d' ' -f1-3 /proc/loadavg) gpu_procs=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" >> $O/run.log; }
git -C $R rev-parse HEAD > $O/commit.txt
git -C $R diff --stat -- mpblas mplapack benchmark/Rkernel_bench.cpp >> $O/commit.txt
nvidia-smi --query-gpu=index,name,driver_version,clocks.max.sm,memory.total --format=csv > $O/gpu-info.txt
nvidia-smi --query-compute-apps=pid,process_name --format=csv > $O/gpu-processes-at-start.txt
sizes=$( (seq 7 7 $NMAX; seq 31 31 $NMAX; p=1; while [ $p -le $NMAX ]; do echo $p; p=$((p*2)); done) | sort -nu)
small=$(echo "$sizes" | awk '$1<=2000' | paste -sd,)
large=$(echo "$sizes" | awk '$1>2000' | paste -sd,)
for t in ${TYPES:-mpfr512}; do
  case $t in
    mpfr*) bin=$R/benchmark/Rkernel_bench.mpfr_cuda_kernel; export MPFRXX_DEFAULT_PRECISION_BITS=${t#mpfr} ;;
    *) bin=$R/benchmark/Rkernel_bench.${t}_cuda_kernel ;;
  esac
  for f in ${FORMS:-NN NC CN}; do
    csv=$O/${t}_$f.csv
    log "$t cgemm $f ngpus=1 start"
    { echo "n,seconds,gflops"
      $bin cgemm $f $small --label $t --reps 3 --warmup 1 2>>$O/${t}_$f.err | grep -v '^#' | cut -d, -f4,6,7
      [ -n "$large" ] && $bin cgemm $f $large --label $t --reps 1 --warmup 1 2>>$O/${t}_$f.err | grep -v '^#' | cut -d, -f4,6,7
    } > $csv.tmp
    rows=$(($(wc -l < $csv.tmp)-1)); want=$(echo "$sizes" | wc -l)
    mv $csv.tmp $csv
    [ $rows = $want ] || ((errors+=1))
    log "$t cgemm $f ngpus=1 end rows=$rows/$want"
  done
done
nvidia-smi --query-compute-apps=pid,process_name --format=csv > $O/gpu-processes-at-end.txt
log "done errors=$errors"
exit $((errors > 0))
