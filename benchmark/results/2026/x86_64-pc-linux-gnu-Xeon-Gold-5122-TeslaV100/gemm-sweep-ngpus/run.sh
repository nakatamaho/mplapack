#!/bin/bash
# Public Rgemm(TRANSA,TRANSB,n,n,n) of libmplapack_<t>_opt_cuda on one and on two
# V100s: the whole call (host->device transfers, kernels, transfers back),
# MPLAPACK_<T>_CUDA_NGPUS=1 or 2, MPLAPACK_<T>_CUDA_MIN_MNK=1 so every n runs
# on the GPU. n = multiples of 7 and 31 and powers of two up to NMAX (as
# ../gemm-sweep). One warm-up call in the same process for every n (the first
# call pays CUDA context and buffer setup); then best of 3 for n <= 2000 and
# one timed run above.
# Output: <t>_<FORM>_ngpus<g>.csv (n,seconds,gflops), log run.log.
#   TYPES (default "dd td qd mpfr512"), FORMS (default NN NT TN TT),
#   MPFR_FORMS (default NN), NMAX (default 4096), NFROM (default 1: re-measure
#   only n >= NFROM and keep the rows below it from an existing CSV)
set -u
R=$(cd "$(dirname "$0")/../../../../.." && pwd)
O=$(cd "$(dirname "$0")" && pwd)
H=/opt/nvidia/hpc_sdk/Linux_x86_64/24.11
export LD_LIBRARY_PATH=$R/external/i/QD/lib:$R/external/i/MPFR/lib:$R/external/i/GMP/lib:$R/external/i/MPC/lib:$H/cuda/12.6/lib64:$H/math_libs/12.6/targets/x86_64-linux/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
NMAX=${NMAX:-4096}
NFROM=${NFROM:-1}
errors=0
log() { echo "$(date +%FT%T) $* load=$(cut -d' ' -f1-3 /proc/loadavg) gpu_procs=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" >> $O/run.log; }
git -C $R rev-parse HEAD > $O/commit.txt
git -C $R diff --stat -- mpblas mplapack benchmark/Rgemm.cpp >> $O/commit.txt
nvidia-smi --query-gpu=index,name,driver_version,clocks.max.sm,memory.total --format=csv > $O/gpu-info.txt
nvidia-smi --query-compute-apps=pid,process_name --format=csv > $O/gpu-processes-at-start.txt
sizes=$( (seq 7 7 $NMAX; seq 31 31 $NMAX; p=1; while [ $p -le $NMAX ]; do echo $p; p=$((p*2)); done) | sort -nu)
for t in ${TYPES:-dd td qd mpfr512}; do
  case $t in
    mpfr*) b=mpfr; P=MPFR; forms=${MPFR_FORMS:-NN}; export MPFRXX_DEFAULT_PRECISION_BITS=${t#mpfr} ;;
    *) b=$t; P=$(echo $t | tr a-z A-Z); forms=${FORMS:-NN NT TN TT} ;;
  esac
  bin=$R/benchmark/Rgemm.${b}_cuda_total
  for f in $forms; do
    for g in 1 2; do
      csv=$O/${t}_${f}_ngpus$g.csv
      echo "n,seconds,gflops" > $csv.tmp
      if [ $NFROM -gt 1 ] && [ -f $csv ]; then awk -F, -v m=$NFROM 'NR>1 && $1<m' $csv >> $csv.tmp; fi
      log "$t $f ngpus=$g start"
      for n in $sizes; do
        [ $n -lt $NFROM ] && continue
        if [ $n -le 2000 ]; then l=3; else l=1; fi; w=1
        line=$(env MPLAPACK_${P}_CUDA_NGPUS=$g MPLAPACK_${P}_CUDA_MIN_MNK=1 $bin -N $n -M $n -K $n \
          -TOTALSTEPS 1 -LOOPS $l -WARMUP $w -NOCHECK -$f -CSV -STATS 2>>$O/${t}_${f}_ngpus$g.err | grep -E '^[0-9]' | head -1); rc=$?
        # columns: m,n,k,transa,transb,loops,mean,median,min,max,... (MFLOPS); best run = max
        best=$(echo "$line" | awk -F, '{print $10}')
        if [ -z "$line" ] || [ -z "$best" ]; then log "$t $f ngpus=$g n=$n error"; ((errors+=1)); continue; fi
        awk -v n=$n -v mf=$best 'BEGIN{g=mf/1000; s=(g>0)?2*n*n*n/(g*1e9):0; printf "%d,%.6e,%.6g\n", n, s, g}' >> $csv.tmp
      done
      mv $csv.tmp $csv
      log "$t $f ngpus=$g end"
    done
  done
done
nvidia-smi --query-compute-apps=pid,process_name --format=csv > $O/gpu-processes-at-end.txt
log "done errors=$errors"
exit $((errors > 0))
