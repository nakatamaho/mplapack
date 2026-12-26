#!/bin/bash
# Crossover of the opt-in GPU-resident eigenvalue, SVD and QR routines against the same CUDA library with them switched off
# (CUDA BLAS on, one V100, 4 CPU threads): Rsyev/Cheev V with phases (sytrd, steqr), Rgesvd/Cgesvd V with phases (gebrd, bdsqr),
# Rgeqrf/Cgeqrf, Rorgqr/Cungqr. "on": all of STEQR, BDSQR, SYTRD, GEBRD with minimum size 1; QR is on only in the QR sets.
# QR sets only, repeated on a quiet machine; one process per n, one warm-up, best of 3 for every n. A set ends after the first n that takes longer than LIMIT s.
# BIN = directory with Rfactor.<t>_cuda_total. Output <t>_<op>_<R|C>_<on|off>.csv, log run.log.
set -u
O=$(cd "$(dirname "$0")" && pwd); LIMIT=${LIMIT:-400}; errors=0
export OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE CUDA_VISIBLE_DEVICES=0
log() { echo "$(date +%FT%T) $*" >> $O/run.log; }
for t in ${TYPES:-dd td qd}; do case $t in mpfr*) b=mpfr; export MPFRXX_DEFAULT_PRECISION_BITS=${t#mpfr};; *) b=$t;; esac; P=MPLAPACK_$(echo $b | tr a-z A-Z)
 for op in ${OPS:-syev gesvd geqrf orgqr}; do for k in R C; do [ $k = C ] && cx=--complex || cx=
  case $op in syev|gesvd) args="--$op --jobz V --phases"; q=0;; *) args="--$op"; q=1;; esac
  for m in on off; do [ $m = on ] && s=1 || s=0; f=$O/${t}_${op}_${k}_$m; [ -f $f.csv ] && continue; : > $f.tmp
   for n in ${NS:-32 48 64 96 129 160 192 224 256 320 384 512 768 1024}; do z=$SECONDS; rep=3
    out=$(env ${P}_CUDA_NGPUS=1 ${P}_STEQR_CUDA=$s ${P}_BDSQR_CUDA=$s ${P}_SYTRD_CUDA=$s ${P}_GEBRD_CUDA=$s ${P}_QR_CUDA=$((s*q)) \
      ${P}_STEQR_CUDA_MIN=1 ${P}_BDSQR_CUDA_MIN=1 ${P}_SYTRD_CUDA_MIN=1 ${P}_GEBRD_CUDA_MIN=1 ${P}_QR_CUDA_MIN=1 \
      $BIN/Rfactor.${b}_cuda_total $args $cx --warmup 1 --repeat $rep --n $n 2>> $f.err); rc=$?
    [ $rc = 0 ] || { errors=$((errors+1)); log "$t $op $k $m n=$n rc=$rc"; break; }
    [ -s $f.tmp ] && echo "$out" | tail -n +2 >> $f.tmp || echo "$out" >> $f.tmp
    [ $((SECONDS-z)) -gt $LIMIT ] && { log "$t $op $k $m stopped after n=$n"; break; }
   done; mv $f.tmp $f.csv; [ -s $f.err ] || rm -f $f.err; done; log "$t $op $k end"; done; done; done
log "done errors=$errors"; exit $((errors>0))
