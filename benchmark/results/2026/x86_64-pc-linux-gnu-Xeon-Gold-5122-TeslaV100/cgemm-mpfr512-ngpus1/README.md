# MPFR 512 Cgemm kernels on one V100 (2026-12-15..18)

Two Tesla V100-PCIE-32GB (sm_70, driver and clocks in `gpu-info.txt`) and a Xeon
Gold 5122 (4 cores), CUDA 12.6 of the NVIDIA HPC SDK 24.11, GCC 11. Built as in
`../mpfr512-sweep-2/README.md`; source in `commit.txt`.

Kernel only, `MPLAPACK_MPFR_CUDA_NGPUS=1`; GFLOPS = 8 n^3 / t. Measured before the
complex Lockstep layout (#115). `run.sh` holds the exact settings, `run.log` the start and end of every set with
the machine load and the number of other GPU processes at that moment.

| type | form | n=1024 | n=2048 | n=4096 |
|---|---|---|---|---|
| mpfr512 | NN | 2.00 | 2.04 | 2.09 |
| mpfr512 | NC | 1.95 | 1.99 | 2.04 |
| mpfr512 | CN | 2.86 | 2.92 | 2.99 |
