# Inverses: four CPU cores, and the GPU before #113 (2026-12-20..23)

Two Tesla V100-PCIE-32GB (sm_70, driver and clocks in `gpu-info.txt`) and a Xeon
Gold 5122 (4 cores), CUDA 12.6 of the NVIDIA HPC SDK 24.11, GCC 11. Built as in
`../mpfr512-sweep-2/README.md`; source in `commit.txt`.

Rtrtri, Rlauum, Rpotri, Rgetri and the complex versions, whole call, n <= 2048
(dd Rtrtri on the GPU to 4096). `*_cpu.csv`: `Rfactor.<t>_opt` on four cores.
`*_ngpus1/2.csv`: GPU entries **before** the TRTRI speedup of #113; the current GPU
numbers are in `../inverse-sweep-m1b`. `run.sh` holds the exact settings, `run.log` the start and end of every set with
the machine load and the number of other GPU processes at that moment.

CPU sets that ran beside another user's job (2026-12-21/22) were measured again and
replaced. The two-GPU td and qd sets affected by it are left out, and most qd GPU
sets were not run with the old kernel.

CPU GFLOPS at n=2048:

| type | R trtri | R lauum | R potri | R getri | C trtri | C lauum | C potri | C getri |
|---|---|---|---|---|---|---|---|---|
| dd | 2.14 | 1.20 | 1.54 | 1.50 | 2.53 | 4.51 | 3.23 | 4.00 |
| td | 0.77 | 0.31 | 0.45 | 0.40 | 0.75 | 1.06 | 0.85 | 1.16 |
| qd | 0.42 | 0.15 | 0.22 | 0.19 | 0.47 | 0.64 | 0.54 | 0.76 |
