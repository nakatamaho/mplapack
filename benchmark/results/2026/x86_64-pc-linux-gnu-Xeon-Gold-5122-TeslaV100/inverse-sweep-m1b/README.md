# Inverses on one and two V100s after the TRTRI speedup #113 (2026-12-22..23)

Two Tesla V100-PCIE-32GB (sm_70, driver and clocks in `gpu-info.txt`) and a Xeon
Gold 5122 (4 cores), CUDA 12.6 of the NVIDIA HPC SDK 24.11, GCC 11. Built as in
`../mpfr512-sweep-2/README.md`; source in `commit.txt`.

Whole call through the GPU entries, n <= 2048. The libraries are those of
`commit.txt` with the inverse kernels of 9d40ea791 linked in. A second GPU changes
nothing: these routines use one device. The one-GPU sets ran on GPU 0 while another
user's job was running on GPU 1. `run.sh` holds the exact settings, `run.log` the start and end of every set with
the machine load and the number of other GPU processes at that moment.

GFLOPS at n=2048, one GPU:

| type | R trtri | R lauum | R potri | R getri | C trtri | C lauum | C potri | C getri |
|---|---|---|---|---|---|---|---|---|
| dd | 19.10 | 4.20 | 7.48 | 37.34 | 35.87 | 5.22 | 9.59 | 50.96 |
| td | 10.70 | 1.50 | 2.75 | 18.75 | 17.44 | 2.16 | 3.97 | 26.71 |
| qd | 6.66 | 0.90 | 1.64 | 10.94 | 9.57 | 1.05 | 1.93 | 12.81 |

Last size where the CPU (`../inverse-sweep`) was at least as fast; the defaults of
#118 are the next multiple of 64:

| type | R trtri | R lauum | R potri | R getri | C trtri | C lauum | C potri | C getri |
|---|---|---|---|---|---|---|---|---|
| dd | 585 | 650 | 624 | 130 | 299 | 1768 | 832 | 195 |
| td | 338 | 572 | 520 | 65 | 65 | 923 | 624 | 64 |
| qd | 260 | 512 | 455 | 65 | 91 | 1274 | 767 | 64 |
