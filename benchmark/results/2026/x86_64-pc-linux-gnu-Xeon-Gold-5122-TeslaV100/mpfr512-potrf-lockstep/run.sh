#!/bin/bash
# Rpotrf L, mpfr 512, one V100, with the Lockstep lower trailing update
# (branch claude/mpfr-potrf-lower-lockstep, commit in commit.txt). Same settings
# as factor-sweep/run.sh: Rfactor.mpfr_cuda_total --potrf --entry --warmup 1
# --max 4096, MPLAPACK_MPFR_LAPACK_CUDA_MIN=1, MPLAPACK_MPFR_CUDA_NGPUS=1.
# The library is libmplapack_mpfr_opt_cuda.so.3 of the main build with only
# Rfactor_device_cuda.o rebuilt from that branch (/data/mahonakata/v100-queue/lockstep/build.sh), picked up
# through LD_LIBRARY_PATH; the benchmark binary is unchanged.
set -u
O=/data/mahonakata/mplapack/benchmark/results/2026/x86_64-pc-linux-gnu-Xeon-Gold-5122-TeslaV100/mpfr512-potrf-lockstep
X=/data/mahonakata/v100-queue/lockstep
R=/data/mahonakata/mplapack
H=/opt/nvidia/hpc_sdk/Linux_x86_64/24.11
export LD_LIBRARY_PATH=$X:$R/external/i/MPFR/lib:$R/external/i/GMP/lib:$R/external/i/MPC/lib:$H/cuda/12.6/lib64:$H/math_libs/12.6/targets/x86_64-linux/lib
export MPFRXX_DEFAULT_PRECISION_BITS=512 MPLAPACK_MPFR_CUDA_NGPUS=1 MPLAPACK_MPFR_LAPACK_CUDA_MIN=1
log() { echo "$(date +%FT%T) $* load=$(cut -d' ' -f1-3 /proc/loadavg) gpu_procs=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" >> $O/run.log; }
cp $X/commit.txt $O/commit.txt
nvidia-smi --query-gpu=index,name,driver_version,clocks.max.sm,memory.total --format=csv > $O/gpu-info.txt
f=$O/mpfr512_potrf_R_L_ngpus1
log "mpfr512 potrf_R_L ngpus=1 start"
$R/benchmark/.libs/Rfactor.mpfr_cuda_total --potrf --entry --warmup 1 --max 4096 > $f.csv.tmp 2> $f.err; rc=$?
mv $f.csv.tmp $f.csv
log "mpfr512 potrf_R_L ngpus=1 end rc=$rc rows=$(($(wc -l < $f.csv)-1))"
log "done errors=$((rc != 0))"
exit $rc
