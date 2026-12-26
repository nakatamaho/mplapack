# MPFR at 512 bits: inverses and triangular products

Xeon Gold 5122 (4 cores, 4 OpenMP threads), one Tesla V100, `0ca83d80f`
(`commit.txt`). Optimized CPU library against the forced resident GPU entry
(`--entry`, minimum sizes set to unity). Whole call including transfers,
lower triangle and non-unit diagonal where applicable. One warm-up per size,
best of 3 through n=1024, single timing at n=2048. Each run checks the residual.

Speedup (CPU seconds / GPU seconds):

| n | Rtrtri | Rlauum | Rpotri | Rgetri | Ctrtri | Clauum | Cpotri | Cgetri |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | 0.20 | 0.12 | 0.16 | 0.57 | 0.37 | 0.29 | 0.27 | 1.26 |
| 1024 | 0.34 | 0.46 | 0.38 | 0.71 | 0.65 | 1.30 | 0.72 | 1.60 |
| 2048 | 0.32 | 0.96 | 0.41 | 0.67 | 0.64 | 3.09 | 0.85 | 1.56 |

Only Cgetri and Clauum beat the CPU at any sampled size, first at n=512
and n=1024 respectively. These are sampled crossings, not dispatch defaults.

Copy `run.sh` to an empty directory, export `BIN` pointing to `Rfactor.mpfr_opt`
and `Rfactor.mpfr_cuda_total`, then run `bash run.sh`.
