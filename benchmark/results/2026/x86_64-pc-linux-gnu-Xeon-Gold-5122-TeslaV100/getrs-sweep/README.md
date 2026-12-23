# Rgetrs and Cgetrs on one and two V100s (2026-12-11..19)

Two Tesla V100-PCIE-32GB (sm_70, driver and clocks in `gpu-info.txt`) and a Xeon
Gold 5122 (4 cores), CUDA 12.6 of the NVIDIA HPC SDK 24.11, GCC 11. Built as in
`../mpfr512-sweep-2/README.md`; source in `commit.txt`.

Whole call through the GPU entry point with n right-hand sides, synthetic LU
factors; GFLOPS = 2 n^3 / t, x4 for complex. Every run checks op(A) x = b.
mpfr512 stops at n=2048. `run.sh` holds the exact settings, `run.log` the start and end of every set with
the machine load and the number of other GPU processes at that moment.

GFLOPS at n=2048:

| type | kind | trans | 1 GPU | 2 GPUs |
|---|---|---|---|---|
| dd | R | N | 44.25 | 43.82 |
| dd | R | T | 13.68 | 13.66 |
| dd | C | N | 68.32 | 68.10 |
| dd | C | T | 17.80 | 17.80 |
| td | R | N | 19.92 | 19.94 |
| td | R | T | 5.70 | 5.71 |
| td | C | N | 35.08 | 34.96 |
| td | C | T | 9.02 | 9.02 |
| qd | R | N | 15.10 | 15.10 |
| qd | R | T | 3.83 | 3.83 |
| qd | C | N | 19.93 | 19.98 |
| qd | C | T | 4.26 | 4.27 |
| mpfr512 | R | N | 0.74 | 0.75 |
| mpfr512 | R | T | 0.84 | 0.84 |
| mpfr512 | C | N | 1.70 | 1.70 |
| mpfr512 | C | T | 0.76 | 0.76 |
