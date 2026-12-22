#!/bin/bash
# Rgetrf/Cgetrf, Rpotrf/Cpotrf (L, U), Rsyev/Cheev (jobz N, V x uplo L, U) for
# MPFR 512, dd, td, qd, on the GPU (PHASE=gpu) and on the CPU (PHASE=cpu).
#   gpu: benchmark/Rfactor.<t>_cuda_total. getrf/potrf through the GPU entry
#        points (--entry, MPLAPACK_<T>_LAPACK_CUDA_MIN=1, whole call incl.
#        packing and transfers); syev/heev through the public routine of the
#        CUDA library (its BLAS dispatches to the GPU, default thresholds).
#   cpu: benchmark/Rfactor.<t>_opt, OpenMP on all 4 cores.
# n = 512, 1024, 2048, 4096, ascending. n <= 1024: one warm-up, then
# Rfactor's default repeats (best of 3); n >= 2048: no warm-up, one run.
# A size is skipped (and every larger one) when 8x the time of the previous
# size exceeds MAXSEC (default 1800 s): logged as "skip" in run_<phase>.log.
# APPEND=1 keeps existing CSV rows (logged as "have"), uses their timings for
# MAXSEC, and appends missing rows and stderr without discarding prior results.
# The sweep exits nonzero on errors; binary exit status 77 is a skip.
# NGPUS=1 PHASE=gpu: the single-GPU counterpart of the default (both V100s).
set -u
R=$(cd "$(dirname "$0")/../../../../.." && pwd)
O=$(cd "$(dirname "$0")" && pwd)
H=/opt/nvidia/hpc_sdk/Linux_x86_64/24.11
E=$R/external/i
export LD_LIBRARY_PATH=$E/QD/lib:$E/MPFR/lib:$E/GMP/lib:$E/MPC/lib:$H/cuda/12.6/lib64:$H/math_libs/12.6/targets/x86_64-linux/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export MPFRXX_DEFAULT_PRECISION_BITS=512
PHASE=${PHASE:?PHASE=gpu or PHASE=cpu}
# NGPUS=N limits every CUDA call (BLAS and the MPFR multi-GPU factorizations)
# to the first N devices (MPLAPACK_<T>_CUDA_NGPUS); the files get the tag
# <phase>_ngpu<N>. Unset: all visible devices, files tagged <phase>.
NGPUS=${NGPUS:-}
TAG=$PHASE${NGPUS:+_ngpu$NGPUS}
if [ -n "$NGPUS" ]; then
  for P in DD TD QD MPFR; do export MPLAPACK_${P}_CUDA_NGPUS=$NGPUS; done
fi
SIZES=${SIZES:-512 1024 2048 4096}
MAXSEC=${MAXSEC:-1800}
APPEND=${APPEND:-0}
errors=0
log() { echo "$(date +%FT%T) $* load=$(cut -d' ' -f1-3 /proc/loadavg) gpu_procs=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" >> $O/run_$TAG.log; }
git -C $R rev-parse HEAD > $O/commit_$TAG.txt
git -C $R diff --stat -- mpblas mplapack benchmark/Rfactor.cpp >> $O/commit_$TAG.txt
nvidia-smi --query-gpu=index,name,driver_version,clocks.max.sm,memory.total --format=csv > $O/gpu-info.txt
lscpu > $O/cpu-info.txt
nvidia-smi --query-compute-apps=pid,process_name --format=csv > $O/gpu-processes-at-start-$TAG.txt
# name|Rfactor options
CASES="getrf_R|
getrf_C|--complex
potrf_R_L|--potrf
potrf_R_U|--potrf --upper
potrf_C_L|--potrf --complex
potrf_C_U|--potrf --complex --upper
syev_R_N_L|--syev --jobz N
syev_R_N_U|--syev --jobz N --upper
syev_R_V_L|--syev --jobz V
syev_R_V_U|--syev --jobz V --upper
heev_C_N_L|--syev --complex --jobz N
heev_C_N_U|--syev --complex --jobz N --upper
heev_C_V_L|--syev --complex --jobz V
heev_C_V_U|--syev --complex --jobz V --upper"
header=routine,n,repeats,seconds,gflops
if ! output=$(mktemp); then
  log "error creating stdout capture file"
  log "done errors=1"
  exit 1
fi
trap 'rm -f -- "$output"' EXIT
for t in ${TYPES:-mpfr dd td qd}; do
  T=$(echo $t | tr a-z A-Z)
  while IFS='|' read -r name opts; do
    [ -n "${ONLY:-}" ] && ! echo "$name" | grep -qE "$ONLY" && continue
    extra=""; envs=""
    if [ $PHASE = gpu ]; then
      bin=$R/benchmark/Rfactor.${t}_cuda_total
      case $name in getrf*|potrf*) extra="--entry"; envs="MPLAPACK_${T}_LAPACK_CUDA_MIN=1";; esac
    else
      bin=$R/benchmark/Rfactor.${t}_opt
    fi
    f=$O/${TAG}_${t}_${name}.csv; e=$O/${TAG}_${t}_${name}.err
    if [[ ! -f $bin || ! -x $bin ]]; then
      log "$t $name error: missing or non-executable binary $bin"
      ((errors+=1))
      continue
    fi
    if [[ $APPEND != 1 ]]; then
      if ! printf '%s\n' "$header" > "$f" || ! : > "$e"; then
        log "$t $name error: cannot initialize result files"
        ((errors+=1))
        continue
      fi
    elif [[ ! -s $f ]] && ! printf '%s\n' "$header" >> "$f"; then
      log "$t $name error: cannot write CSV header"
      ((errors+=1))
      continue
    fi
    # e.g. syev_R_V_L -> Rsyev (the row can have a suffix).
    kind=${name#*_}
    routine=${kind%%_*}${name%%_*}
    prev=""
    added=0
    for n in $SIZES; do
      if [[ $APPEND == 1 ]]; then
        if ! row=$(awk -F, -v n="$n" 'NR > 1 && $2 == n {print; exit}' "$f"); then
          log "$t $name n=$n error: cannot read CSV"
          ((errors+=1))
          break
        fi
        if [[ -n $row ]]; then
          IFS=, read -r _ _ _ prev _ <<< "$row"
          log "$t $name n=$n have"
          continue
        fi
      fi
      if [ -n "$prev" ] && LC_ALL=C awk -v p="$prev" -v m="$MAXSEC" 'BEGIN{exit !(8*p>m)}'; then
        log "$t $name n=$n skip (previous ${prev}s)"; break
      fi
      if [ $n -le 1024 ]; then w="--warmup 1"; else w="--warmup 0 --repeat 1"; fi
      log "$t $name n=$n start"
      env $envs "$bin" $opts $extra $w --n "$n" 2>> "$e" | cat > "$output"
      status=("${PIPESTATUS[@]}")
      rc=${status[0]}
      log "$t $name n=$n end rc=$rc"
      if [[ ${status[1]} != 0 ]]; then
        log "$t $name n=$n error: stdout capture rc=${status[1]}"
      elif [[ $rc == 77 ]]; then
        log "$t $name n=$n skip rc=77"
        break
      elif [[ $rc != 0 ]]; then
        log "$t $name n=$n error: binary rc=$rc"
      elif ! row=$(LC_ALL=C awk -F, -v header="$header" -v r="$routine" -v n="$n" '
        $0 == header || /^[[:space:]]*$/ {next}
        {count++}
        NF == 5 && ($1 == r || index($1, r "_") == 1) && $2 ~ /^[0-9]+$/ && $2 == n &&
          $4 ~ /^[+]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$/ && $4+0 > 0 {row=$0}
        END {if (count != 1 || row == "") exit 1; print row}
      ' "$output"); then
        log "$t $name n=$n error: expected one valid $routine CSV row"
      elif ! printf '%s\n' "$row" >> "$f"; then
        log "$t $name n=$n error: cannot append CSV row"
      else
        IFS=, read -r _ _ _ prev _ <<< "$row"
        added=1
        continue
      fi
      ((errors+=1))
      break
    done
    # The header sorts first: its n key is nonnumeric, and data n is positive.
    if [[ $APPEND == 1 && $added == 1 ]] && ! LC_ALL=C sort -s -t, -k2,2n -o "$f" -- "$f"; then
      log "$t $name error: cannot sort CSV"
      ((errors+=1))
    fi
    [ -s "$e" ] || rm -f -- "$e"
  done <<< "$CASES"
done
nvidia-smi --query-compute-apps=pid,process_name --format=csv > $O/gpu-processes-at-end-$TAG.txt
log "done errors=$errors"
((errors == 0))
