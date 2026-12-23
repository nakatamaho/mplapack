# LU and Cholesky on one and two V100s (2026-12-05..13)

Two Tesla V100-PCIE-32GB (sm_70, driver and clocks in `gpu-info.txt`) and a Xeon
Gold 5122 (4 cores), CUDA 12.6 of the NVIDIA HPC SDK 24.11, GCC 11. Built as in
`../mpfr512-sweep-2/README.md`; source in `commit.txt`.

Whole call through the GPU entry points, including packing and transfers. Flops:
getrf 2n^3/3, potrf n^3/3, x4 for complex. Every run checks its residual.
`run.sh` holds the exact settings, `run.log` the start and end of every set with
the machine load and the number of other GPU processes at that moment.

The complex mpfr512 two-GPU sets that ran beside another user's GPU job on
2026-12-07/08 were measured again on 2026-12-12/13; the CSV files hold the second
run. Measured before the Lockstep layouts of Rpotrf L (#112, see
`../mpfr512-potrf-lockstep`) and Cpotrf (#115).

GFLOPS at n=4096:

| routine | dd, 1 GPU | dd, 2 GPU | td, 1 GPU | td, 2 GPU | qd, 1 GPU | qd, 2 GPU | mpfr512, 1 GPU | mpfr512, 2 GPU |
|---|---|---|---|---|---|---|---|---|
| Rgetrf | 66.73 | 75.69 | 35.19 | 45.29 | 20.74 | 29.44 | 6.72 | 9.86 |
| Rpotrf L | 55.03 | 62.23 | 27.45 | 35.54 | 16.00 | 22.11 | 4.19 | 5.81 |
| Rpotrf U | 48.41 | 51.43 | 23.71 | 27.49 | 14.00 | 17.84 | 3.62 | 4.66 |
| Cgetrf | 88.92 | 124.42 | 33.34 | 53.19 | 16.27 | 27.47 | 1.06 | 1.73 |
| Cpotrf L | 91.91 | 113.75 | 40.28 | 56.65 | 21.68 | 32.41 | 2.27 | 3.70 |
| Cpotrf U | 82.94 | 103.40 | 35.79 | 48.82 | 18.63 | 26.43 | 1.49 | 1.49 |

Cpotrf U in mpfr512 runs at the same speed on one and two GPUs at every size.
