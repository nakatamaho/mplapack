# Cgemm kernels on the V100 (2026-12-08..11)

Two Tesla V100-PCIE-32GB (sm_70, driver and clocks in `gpu-info.txt`) and a Xeon
Gold 5122 (4 cores), CUDA 12.6 of the NVIDIA HPC SDK 24.11, GCC 11. Built as in
`../mpfr512-sweep-2/README.md`; source in `commit.txt`.

Kernel only (data on the GPU); GFLOPS = 8 n^3 / t. `run.sh` holds the exact settings, `run.log` the start and end of every set with
the machine load and the number of other GPU processes at that moment.

**The mpfr512 files here are two-GPU numbers**: `MPLAPACK_MPFR_CUDA_NGPUS` was not
set and the MPFR library then uses every visible device. One-GPU values:
`../cgemm-mpfr512-ngpus1`. dd, td and qd ran on one GPU.

| type | form | n=1024 | n=2048 | n=4096 |
|---|---|---|---|---|
| dd | NN | 72.89 | 73.26 | 73.35 |
| dd | NC | 73.05 | 73.15 | 73.46 |
| dd | CN | 128.82 | 55.59 | 49.83 |
| td | NN | 39.46 | 39.86 | 39.78 |
| td | NC | 39.41 | 39.64 | 39.77 |
| td | CN | 63.96 | 51.50 | 47.93 |
| qd | NN | 18.27 | 18.45 | 18.43 |
| qd | NC | 18.15 | 18.35 | 18.31 |
| qd | CN | 33.21 | 33.66 | 33.76 |
