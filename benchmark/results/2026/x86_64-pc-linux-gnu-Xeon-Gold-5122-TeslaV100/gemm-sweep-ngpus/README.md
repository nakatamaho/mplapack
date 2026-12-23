# Public Rgemm on one and two V100s (2026-12-03..05)

Two Tesla V100-PCIE-32GB (sm_70, driver and clocks in `gpu-info.txt`) and a Xeon
Gold 5122 (4 cores), CUDA 12.6 of the NVIDIA HPC SDK 24.11, GCC 11. Built as in
`../mpfr512-sweep-2/README.md`; source in `commit.txt`.

Whole call including transfers; GFLOPS = 2 n^3 / t. Not comparable with the
kernel-only numbers of `../gemm-sweep`. `run.sh` holds the exact settings, `run.log` the start and end of every set with
the machine load and the number of other GPU processes at that moment.

| type | form | n=2048, 1 GPU | n=2048, 2 GPU | n=4096, 1 GPU | n=4096, 2 GPU |
|---|---|---|---|---|---|
| dd | NN | 156.66 | 273.98 | 189.41 | 356.24 |
| dd | TT | 157.88 | 273.92 | 189.77 | 357.59 |
| td | NN | 58.53 | 109.73 | 64.81 | 125.82 |
| td | TT | 58.99 | 110.06 | 65.40 | 126.46 |
| qd | NN | 29.25 | 56.49 | 31.30 | 61.44 |
| qd | TT | 29.41 | 41.77 | 31.38 | 61.39 |
| mpfr512 | NN | 6.96 | 9.06 | 8.56 | 14.34 |
