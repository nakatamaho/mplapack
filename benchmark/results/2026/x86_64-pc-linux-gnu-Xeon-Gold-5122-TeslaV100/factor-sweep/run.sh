#!/bin/bash
# Rgetrf / Rpotrf L / Rpotrf U (and Cgetrf / Cpotrf L / U) of
# libmplapack_<t>_opt_cuda through the GPU entry points on one and on two
# V100s: whole call incl. packing and transfers (Rfactor.<t>_cuda_total
# --entry, MPLAPACK_<T>_LAPACK_CUDA_MIN=1 so every n runs on the GPU,
# MPLAPACK_<T>_CUDA_NGPUS=1|2). n = powers of two and multiples of 13 up to
# NMAX; one warm-up for every n, then best of 3 for n <= 2000 and one run above
# (Rfactor's default). Every run checks its residual.
# Output: <t>_<routine>_ngpus<g>.csv (routine,n,repeats,seconds,gflops), log run.log.
#   TYPES (default "dd td qd mpfr512"), KINDS (default "R C"), NGPUS_LIST
#   (default "1 2"), NMAX (default 4096)
set -u
R=$(cd "$(dirname "$0")/../../../../.." && pwd)
O=$(cd "$(dirname "$0")" && pwd)
H=/opt/nvidia/hpc_sdk/Linux_x86_64/24.11
export LD_LIBRARY_PATH=$R/external/i/QD/lib:$R/external/i/MPFR/lib:$R/external/i/GMP/lib:$R/external/i/MPC/lib:$H/cuda/12.6/lib64:$H/math_libs/12.6/targets/x86_64-linux/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
NMAX=${NMAX:-4096}
errors=0
log() { echo "$(date +%FT%T) $* load=$(cut -d' ' -f1-3 /proc/loadavg) gpu_procs=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" >> $O/run.log; }
git -C $R rev-parse HEAD > $O/commit.txt
git -C $R diff --stat -- mpblas mplapack benchmark/Rfactor.cpp >> $O/commit.txt
nvidia-smi --query-gpu=index,name,driver_version,clocks.max.sm,memory.total --format=csv > $O/gpu-info.txt
nvidia-smi --query-compute-apps=pid,process_name --format=csv > $O/gpu-processes-at-start.txt
for t in ${TYPES:-dd td qd mpfr512}; do
  case $t in
    mpfr*) b=mpfr; P=MPFR; export MPFRXX_DEFAULT_PRECISION_BITS=${t#mpfr} ;;
    *) b=$t; P=$(echo $t | tr a-z A-Z) ;;
  esac
  bin=$R/benchmark/Rfactor.${b}_cuda_total
  for k in ${KINDS:-R C}; do
    [ $k = C ] && cx=--complex || cx=
    for rt in getrf potrf_L potrf_U; do
      case $rt in getrf) a=;; potrf_L) a=--potrf;; potrf_U) a="--potrf --upper";; esac
      name=${rt%%_*}_${k}${rt#getrf}; name=${name/potrf_${k}potrf/potrf_${k}}
      for g in ${NGPUS_LIST:-1 2}; do
        f=$O/${t}_${name}_ngpus$g
        log "$t $name ngpus=$g start"
        env MPLAPACK_${P}_CUDA_NGPUS=$g MPLAPACK_${P}_LAPACK_CUDA_MIN=1 \
          $bin $a $cx --entry --warmup 1 --max $NMAX > $f.csv.tmp 2> $f.err; rc=$?
        mv $f.csv.tmp $f.csv
        [ $rc = 0 ] || ((errors+=1))
        log "$t $name ngpus=$g end rc=$rc rows=$(($(wc -l < $f.csv)-1))"
      done
    done
  done
done
nvidia-smi --query-compute-apps=pid,process_name --format=csv > $O/gpu-processes-at-end.txt
log "done errors=$errors"
exit $((errors > 0))
