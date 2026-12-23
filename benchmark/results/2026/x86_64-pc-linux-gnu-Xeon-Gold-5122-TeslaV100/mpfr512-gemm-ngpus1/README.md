# MPFR 512 Rgemm kernels on one V100 (2026-12-15)

Two Tesla V100-PCIE-32GB (sm_70, driver and clocks in `gpu-info.txt`) and a Xeon
Gold 5122 (4 cores), CUDA 12.6 of the NVIDIA HPC SDK 24.11, GCC 11. Built as in
`../mpfr512-sweep-2/README.md`; source in `commit.txt`.

Kernel only, `MPLAPACK_MPFR_CUDA_NGPUS=1`; GFLOPS = 2 n^3 / t. `../mpfr512-sweep-2`
is the same sweep on two GPUs. `run.sh` holds the exact settings, `run.log` the start and end of every set with
the machine load and the number of other GPU processes at that moment.

| type | form | n=1024 | n=2048 | n=4096 |
|---|---|---|---|---|
| mpfr512 | NN | 10.32 | 10.72 | 10.97 |
| mpfr512 | NT | 10.30 | 10.71 | 10.98 |
| mpfr512 | TN | 10.83 | 11.22 | 11.37 |
| mpfr512 | TT | 10.82 | 11.21 | 11.42 |
