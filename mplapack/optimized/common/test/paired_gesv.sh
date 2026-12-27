#!/usr/bin/env bash
# Run in a clean environment; pass the directory containing Rfactor.*_cuda_total.
set -euo pipefail
export OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE MPFRXX_DEFAULT_PRECISION_BITS=512
trace=$(mktemp)
trap 'rm -f "$trace"' EXIT
echo backend,path,routine,n,nrhs,call,temperature,seconds
for pair in dd:256 dd:384 dd:512 td:1024 qd:512 mpfr:1024; do
    b=${pair%:*}; n=${pair#*:}; p=MPLAPACK_${b^^}
    for rhs in 1 16 128 "$n"; do
        for path in Rgesv Rgetrf; do
            gate=never; if [[ $path == Rgesv ]]; then gate=0; fi
            env "${p}_RGESV_CUDA_MIN=$gate" "${p}_RGETRF_CUDA_MIN=0" "${p}_RGETRS_CUDA_MIN=never" \
                "${p}_CUDA_NGPUS=1" "${p}_CUDA_VERBOSE=1" "${1:-.}/Rfactor.${b}_cuda_total" \
                --gesv --n "$n" --nrhs "$rhs" --samples --warmup 1 --repeat 3 2>"$trace" |
                awk -v label="$b,$path" 'NR>1 {print label "," $0}' || { cat "$trace" >&2; exit 1; }
            if [[ $(grep -c "^$path $p CUDA " "$trace") != 4 ]]; then
                echo "Unexpected dispatch $pair rhs=$rhs $path" >&2; cat "$trace" >&2; exit 1
            fi
        done
    done
done
