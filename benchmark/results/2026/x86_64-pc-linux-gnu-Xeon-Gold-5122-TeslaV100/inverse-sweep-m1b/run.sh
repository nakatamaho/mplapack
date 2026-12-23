#!/bin/bash
# M1c copy (2026-12-22): GPU sets re-measured with the M1b TRTRI (9d40ea791, PR #113), via the side libraries
# /data/mahonakata/v100-queue/pi/m1c/lib (main objects + new Rinverse_gpu_cuda.o). CPU sets stay in ../inverse-sweep.
# Rtrtri / Rlauum / Rpotri / Rgetri (and C versions), whole call incl. transfers,
# through the resident GPU entry points on one and on two V100s
# (Rfactor.<t>_cuda_total --<op> [--complex] --entry; the inverses are opt-in, so
# MPLAPACK_<T>_LAPACK_CUDA_MIN=1 and MPLAPACK_<T>_LAPACK_INVERSE_CUDA_MIN=1 make
# every n run on the GPU; MPLAPACK_<T>_CUDA_NGPUS=1|2), and on the CPU
# (Rfactor.<t>_opt, OpenMP on all 4 cores) for the GPU/CPU crossover.
# uplo L, non-unit (Rfactor's defaults). n = powers of two and multiples of 13
# up to NMAX; one warm-up for every n, then best of 3 for n <= 2000 and one run
# above. Every run checks its residual.
# Output: <t>_<op>_<R|C>_<ngpus1|ngpus2|cpu>.csv (routine,n,repeats,seconds,gflops), log run.log.
#   TYPES (default "dd td qd"), KINDS ("R C"), OPS ("trtri lauum potri getri"),
#   MODES ("g1 g2 cpu"), NMAX (2048; decided 2026-12-20: the first set, dd trtri R
#   on 1 GPU to n=4096, took 3 h and the GPU rate is flat (0.36 GFLOPS) from n=1024 on,
#   so dd/td/qd at 4096 would take over a week; dd_trtri_R_ngpus1/2 were taken to 4096)
set -u
R=$(cd "$(dirname "$0")/../../../../.." && pwd)
O=$(cd "$(dirname "$0")" && pwd)
H=/opt/nvidia/hpc_sdk/Linux_x86_64/24.11
export LD_LIBRARY_PATH=/data/mahonakata/v100-queue/pi/m1c/lib:$R/external/i/QD/lib:$R/external/i/MPFR/lib:$R/external/i/GMP/lib:$R/external/i/MPC/lib:$H/cuda/12.6/lib64:$H/math_libs/12.6/targets/x86_64-linux/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
NMAX=${NMAX:-2048}
errors=0
log() { echo "$(date +%FT%T) $* load=$(cut -d' ' -f1-3 /proc/loadavg) gpu_procs=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" >> $O/run.log; }
git -C $R rev-parse HEAD > $O/commit.txt
git -C $R diff --stat -- mpblas mplapack benchmark/Rfactor.cpp >> $O/commit.txt
echo "GPU libraries: M1b object from 9d40ea791 relinked (pi/m1c/link.sh)" >> $O/commit.txt
nvidia-smi --query-gpu=index,name,driver_version,clocks.max.sm,memory.total --format=csv > $O/gpu-info.txt
lscpu > $O/cpu-info.txt
# one-off checks in the gap before the td stage (2026-12-20; see /data/mahonakata/v100-queue/m0test/hook.sh)
K=/data/mahonakata/v100-queue/m0test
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
