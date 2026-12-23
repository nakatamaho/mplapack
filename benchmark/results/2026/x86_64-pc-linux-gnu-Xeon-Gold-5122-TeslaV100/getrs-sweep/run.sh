#!/bin/bash
# Rgetrs / Cgetrs with trans N and T (op(A) = A, A^T) through the GPU entry
# point on one and on two V100s: whole call incl. transfers (Rfactor.<t>_cuda_total
# --getrs --trans N|T --entry, MPLAPACK_<T>_LAPACK_CUDA_MIN=1 and, for MPFR, whose
# standalone solve also requires nrhs >= 2048, MPLAPACK_<T>_LAPACK_SOLVE_CUDA_MIN_RHS=1, so every n runs on
# the GPU, MPLAPACK_<T>_CUDA_NGPUS=1|2). Synthetic LU factors (pivots, U with a
# dominant diagonal, unit L scaled by 1/(2n)), nrhs = NRHS (default 0 = n, a
# square solve, 2 n^2 nrhs flops, 4x for complex). n = powers of two and
# multiples of 13 up to NMAX; one warm-up for every n, then best of 3 for
# n <= 2000 and one run above. Every run checks op(A) x = b.
# Output: <t>_getrs_<R|C>_<trans>_ngpus<g>.csv (routine,n,nrhs,repeats,seconds,gflops), log run.log.
#   TYPES (default "dd td qd mpfr512"), KINDS (default "R C"), TRANS_LIST (default "N T"),
#   NGPUS_LIST (default "1 2"), NRHS (default 0), NMAX (default 4096; 2048 when
#   TYPES=mpfr512, decided 2026-12-11: at 4096 the mpfr 512 sets would take ~8 days)
set -u
R=$(cd "$(dirname "$0")/../../../../.." && pwd)
O=$(cd "$(dirname "$0")" && pwd)
H=/opt/nvidia/hpc_sdk/Linux_x86_64/24.11
export LD_LIBRARY_PATH=$R/external/i/QD/lib:$R/external/i/MPFR/lib:$R/external/i/GMP/lib:$R/external/i/MPC/lib:$H/cuda/12.6/lib64:$H/math_libs/12.6/targets/x86_64-linux/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
if [ "${TYPES:-}" = mpfr512 ]; then NMAX=${NMAX:-2048}; else NMAX=${NMAX:-4096}; fi; NRHS=${NRHS:-0}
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
    for tr in ${TRANS_LIST:-N T}; do
      for g in ${NGPUS_LIST:-1 2}; do
        f=$O/${t}_getrs_${k}_${tr}_ngpus$g
        log "$t getrs $k $tr ngpus=$g start"
        env MPLAPACK_${P}_CUDA_NGPUS=$g MPLAPACK_${P}_LAPACK_CUDA_MIN=1 MPLAPACK_${P}_LAPACK_SOLVE_CUDA_MIN_RHS=1 \
          $bin --getrs --trans $tr --nrhs $NRHS $cx --entry --warmup 1 --max $NMAX > $f.csv.tmp 2> $f.err; rc=$?
        mv $f.csv.tmp $f.csv
        [ $rc = 0 ] || ((errors+=1))
        log "$t getrs $k $tr ngpus=$g end rc=$rc rows=$(($(wc -l < $f.csv)-1))"
      done
    done
  done
done
nvidia-smi --query-compute-apps=pid,process_name --format=csv > $O/gpu-processes-at-end.txt
log "done errors=$errors"
exit $((errors > 0))
