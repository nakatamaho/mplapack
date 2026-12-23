# MPFR 512 Rpotrf L with the Lockstep trailing update, one V100 (2026-12-19)

Two Tesla V100-PCIE-32GB (sm_70, driver and clocks in `gpu-info.txt`) and a Xeon
Gold 5122 (4 cores), CUDA 12.6 of the NVIDIA HPC SDK 24.11, GCC 11. Built as in
`../mpfr512-sweep-2/README.md`; source in `commit.txt`.

Settings of `../factor-sweep`; only `Rfactor_device_cuda.o` was rebuilt from the
Lockstep branch (merged as #112). The factors are bit-identical to the previous
version. `run.sh` holds the exact settings, `run.log` the start and end of every set with
the machine load and the number of other GPU processes at that moment.

| version | n=1024 | n=2048 | n=4096 |
|---|---|---|---|
| before (`../factor-sweep`) | 0.92 | 2.30 | 4.19 |
| Lockstep | 0.95 | 2.50 | 4.90 |
