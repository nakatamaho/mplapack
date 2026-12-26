#!/bin/bash
# R/C getrs (trans N), potrs (L), gesv, posv (L): resident GPU entry on one V100 (--entry, all minimum sizes 1) against the optimized
# CPU library (4 threads), nrhs = 1, 16, 128, n; whole call incl. transfers. One process per n, one warm-up, best of 3 (n <= 2000).
# A set stops after the first n whose process takes longer than LIMIT seconds. Every run checks its residual.
# BIN = directory with Rfactor.<t>_opt and Rfactor.<t>_cuda_total. Output <t>_<op>_<R|C>_<nrhs>_<gpu|cpu>.csv, log run.log.
set -u
O=$(cd "$(dirname "$0")" && pwd); LIMIT=${LIMIT:-60}; errors=0
export OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE CUDA_VISIBLE_DEVICES=0
log() { echo "$(date +%FT%T) $*" >> $O/run.log; }
for t in ${TYPES:-dd td qd mpfr512}; do case $t in mpfr*) b=mpfr; export MPFRXX_DEFAULT_PRECISION_BITS=${t#mpfr};; *) b=$t;; esac; P=MPLAPACK_$(echo $b | tr a-z A-Z)
 for k in R C; do [ $k = C ] && cx=--complex || cx=
 for op in getrs potrs gesv posv; do for r in 1 16 128 n; do [ $r = n ] && nr=0 || nr=$r
 for d in gpu cpu; do f=$O/${t}_${op}_${k}_${r}_$d; [ -f $f.csv ] && continue; : > $f.tmp
  for n in 32 64 96 128 192 256 384 512 768 1024 1536 2048; do s=$SECONDS
   if [ $d = gpu ]; then out=$(env ${P}_CUDA_NGPUS=1 ${P}_LAPACK_CUDA_MIN=1 ${P}_LAPACK_SOLVE_CUDA_MIN=1 ${P}_LAPACK_SOLVE_CUDA_MIN_RHS=1 $BIN/Rfactor.${b}_cuda_total --$op --nrhs $nr $cx --entry --warmup 1 --n $n 2>> $f.err)
   else out=$($BIN/Rfactor.${b}_opt --$op --nrhs $nr $cx --warmup 1 --n $n 2>> $f.err); fi; rc=$?
   [ $rc = 0 ] || { errors=$((errors+1)); log "$t $op $k nrhs=$r $d n=$n rc=$rc"; break; }
   [ -s $f.tmp ] && echo "$out" | tail -n +2 >> $f.tmp || echo "$out" >> $f.tmp
   [ $((SECONDS-s)) -gt $LIMIT ] && { log "$t $op $k nrhs=$r $d stopped after n=$n"; break; }
  done; mv $f.tmp $f.csv; [ -s $f.err ] || rm -f $f.err
 done; done; log "$t $op $k end"; done; done; done
log "done errors=$errors"; exit $((errors>0))
