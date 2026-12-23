#!/bin/bash
# Rlauum / Rpotri (and C versions) on one V100 with the LAUUM kernels of #122; whole
# call incl. transfers through the GPU entries (Rfactor.<t>_cuda_total --<op> --entry
# with MPLAPACK_<T>_LAPACK_INVERSE_CUDA_MIN=1, so every n runs on the GPU).
# Recorded run: SIDE=<directory with the relinked libraries> OPS="lauum potri" MODES=g1 ./run.sh
# n = powers of two and multiples of 13 up to NMAX (2048), uplo L; one warm-up for
# every n, then best of 3 for n <= 2000 and one run above. Every run checks its residual.
# Output: <t>_<op>_<R|C>_ngpus1.csv (routine,n,repeats,seconds,gflops), log run.log.
set -u
R=$(cd "$(dirname "$0")/../../../../.." && pwd)
O=$(cd "$(dirname "$0")" && pwd)
H=/opt/nvidia/hpc_sdk/Linux_x86_64/24.11
export LD_LIBRARY_PATH=${SIDE:?}:$R/external/i/QD/lib:$R/external/i/MPFR/lib:$R/external/i/GMP/lib:$R/external/i/MPC/lib:$H/cuda/12.6/lib64:$H/math_libs/12.6/targets/x86_64-linux/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
NMAX=${NMAX:-2048}
errors=0
log() { echo "$(date +%FT%T) $* load=$(cut -d' ' -f1-3 /proc/loadavg) gpu_procs=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" >> $O/run.log; }
git -C $R rev-parse HEAD > $O/commit.txt
git -C $R diff --stat -- mpblas mplapack benchmark/Rfactor.cpp >> $O/commit.txt
echo "GPU libraries: M8 step 1 object relinked (pi/m8/link.sh)" >> $O/commit.txt
nvidia-smi --query-gpu=index,name,driver_version,clocks.max.sm,memory.total --format=csv > $O/gpu-info.txt
lscpu > $O/cpu-info.txt
for t in ${TYPES:-dd td qd}; do
  case $t in
    mpfr*) b=mpfr; P=MPFR; export MPFRXX_DEFAULT_PRECISION_BITS=${t#mpfr} ;;
    *) b=$t; P=$(echo $t | tr a-z A-Z) ;;
  esac
  for k in ${KINDS:-R C}; do
    [ $k = C ] && cx=--complex || cx=
    for op in ${OPS:-trtri lauum potri getri}; do
      for m in ${MODES:-g1 g2}; do
        case $m in
          g1|g2) g=${m#g}; s=ngpus$g; L="ngpus=$g"
                 cmd=(env MPLAPACK_${P}_CUDA_NGPUS=$g MPLAPACK_${P}_LAPACK_CUDA_MIN=1 MPLAPACK_${P}_LAPACK_INVERSE_CUDA_MIN=1 $R/benchmark/.libs/Rfactor.${b}_cuda_total --$op $cx --entry) ;;
          cpu)   s=cpu; L=cpu; cmd=($R/benchmark/Rfactor.${b}_opt --$op $cx) ;;
        esac
        f=$O/${t}_${op}_${k}_$s
        if [ -f $f.csv ] && [ "${REDO:-0}" != 1 ]; then log "$t ${op}_$k $L skip (exists)"; continue; fi
        # Wait while another user's GPU process runs (added 2026-12-22): a set measured beside it is re-measured anyway.
        # A 1-GPU set runs on GPU 0 only: wait only when that GPU is taken (overlap.py uses the same rule).
        ids=; [ $m = g1 ] && ids="-i 0"
        while ( for q in $(nvidia-smi $ids --query-compute-apps=pid --format=csv,noheader 2>/dev/null); do u=$(ps -o user= -p $q 2>/dev/null); [ -n "$u" ] && [ "$u" != "$USER" ] && exit 0; done; exit 1 ); do log "$t ${op}_$k $L waiting (foreign GPU process)"; sleep 600; done
        log "$t ${op}_$k $L start"
        "${cmd[@]}" --warmup 1 --max $NMAX > $f.csv.tmp 2> $f.err; rc=$?
        mv $f.csv.tmp $f.csv
        [ $rc = 0 ] || ((errors+=1))
        log "$t ${op}_$k $L end rc=$rc rows=$(($(wc -l < $f.csv)-1))"
      done
    done
  done
done
log "done errors=$errors"
exit $((errors > 0))
