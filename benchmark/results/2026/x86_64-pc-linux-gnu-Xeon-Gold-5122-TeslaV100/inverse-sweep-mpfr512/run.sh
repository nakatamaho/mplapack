#!/bin/bash
# MPFR 512-bit Rtrtri / Rlauum / Rpotri / Rgetri (and C versions): resident GPU entry on one V100 (--entry, *_CUDA_MIN=1)
# against the optimized CPU library (4 threads), whole call incl. transfers, uplo L, non-unit. One process per n, one warm-up,
# best of 3 (n <= 2000). A set stops after the first n whose process takes longer than LIMIT seconds. Every run checks its residual.
# BIN = directory with Rfactor.mpfr_opt and Rfactor.mpfr_cuda_total. Output <op>_<R|C>_<gpu|cpu>.csv, log run.log.
set -u
O=$(cd "$(dirname "$0")" && pwd); LIMIT=${LIMIT:-600}; errors=0
export MPFRXX_DEFAULT_PRECISION_BITS=512 OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE MPLAPACK_MPFR_CUDA_NGPUS=1 CUDA_VISIBLE_DEVICES=0
log() { echo "$(date +%FT%T) $*" >> $O/run.log; }
for k in R C; do [ $k = C ] && cx=--complex || cx=
 for op in trtri lauum potri getri; do for d in gpu cpu; do f=$O/${op}_${k}_$d; [ -f $f.csv ] && continue; : > $f.tmp; log "$op $k $d start"
  for n in 16 32 64 96 128 192 256 384 512 768 1024 2048; do s=$SECONDS
   if [ $d = gpu ]; then out=$(MPLAPACK_MPFR_LAPACK_CUDA_MIN=1 MPLAPACK_MPFR_LAPACK_INVERSE_CUDA_MIN=1 $BIN/Rfactor.mpfr_cuda_total --$op $cx --entry --warmup 1 --n $n 2>> $f.err)
   else out=$($BIN/Rfactor.mpfr_opt --$op $cx --warmup 1 --n $n 2>> $f.err); fi; rc=$?
   [ $rc = 0 ] || { errors=$((errors+1)); log "$op $k $d n=$n rc=$rc"; break; }
   [ -s $f.tmp ] && echo "$out" | tail -n +2 >> $f.tmp || echo "$out" >> $f.tmp
   [ $((SECONDS-s)) -gt $LIMIT ] && { log "$op $k $d stopped after n=$n"; break; }
  done; mv $f.tmp $f.csv; [ -s $f.err ] || rm -f $f.err; log "$op $k $d end"
 done; done; done
log "done errors=$errors"; exit $((errors>0))
