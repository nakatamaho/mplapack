# Rgetrf, Rpotrf, Rsyev (and complex) on the V100s and the CPU (2026-11-25..30)

Two Tesla V100-PCIE-32GB (sm_70, 1380 MHz, driver 580.196.07, PCIe only) +
Xeon Gold 5122 (4 cores), CUDA 12.6 from NVIDIA HPC SDK 24.11, GCC 11.
Built as in `../mpfr512-sweep-2/README.md`. Master 01b31b930 plus the
`benchmark/Rfactor.cpp` of this commit (`commit_*.txt`). Nothing else ran
on the machine; GPU process lists in `gpu-processes-at-*.txt`.

Types: MPFR 512 bits, dd, td, qd. Routines (`Rfactor` options):

| case | routine |
|---|---|
| getrf_R / getrf_C | Rgetrf / Cgetrf |
| potrf_{R,C}_{L,U} | Rpotrf / Cpotrf, uplo L or U |
| syev_R_{N,V}_{L,U} | Rsyev, jobz N or V, uplo L or U |
| heev_C_{N,V}_{L,U} | Cheev, jobz N or V, uplo L or U |

## Method

`./run.sh` (header comment for details); one CSV per phase, type and case
(`routine,n,repeats,seconds,gflops`), logs `run_<phase>.log`.

* `PHASE=cpu`: `benchmark/Rfactor.<t>_opt`, OpenMP on the 4 cores
  (`cpu_*.csv`, run 2026-11-26).
* `PHASE=gpu`: `benchmark/Rfactor.<t>_cuda_total`, both V100s visible,
  default device count (`gpu_*.csv`, run 2026-11-25).
* `NGPUS=1 PHASE=gpu`: the same binaries, limited to one V100 with
  `MPLAPACK_<T>_CUDA_NGPUS=1` (`gpu_ngpu1_*.csv`, run 2026-11-26..27).
  This is the single-GPU counterpart of `gpu_*.csv`; the only difference is
  the device count.
* getrf/potrf on the GPU go through the GPU entry points (`--entry`,
  `MPLAPACK_<T>_LAPACK_CUDA_MIN=1`): whole call, including packing and
  host-device transfers. syev/heev on the GPU call the public routine of the
  CUDA library, whose BLAS dispatches to the GPU by the default thresholds:
  these are **CUDA-linked hybrid** timings, with no per-run proof of which
  calls were offloaded.
* n = 512, 1024, 2048, 4096. n <= 1024: one warm-up, best of 3; n >= 2048:
  one run, no warm-up (more noise). A size and all larger ones are skipped
  when 8x the previous size's time exceeds a cap ("skip" in the logs, "-"
  below).
* First pass (2026-11-25..27): cap 1800 s. Fill-in pass (2026-11-27..30,
  `APPEND=1 MAXSEC=14400 ./run.sh`, same binaries, in the order gpu,
  gpu_ngpu1, cpu): cap 4 h; sizes already in a CSV are kept ("have" in the
  logs) and only the skipped ones are run, appended to the same CSV and log.
  The fill-in records are `commit_*-fill.txt` and
  `gpu-processes-at-*-fill.txt`.
* Flops are nominal: getrf 2n^3/3, potrf n^3/3, syev jobz N 4n^3/3, jobz V
  9n^3, x4 for complex.
* Every run checks its result (residual for getrf/potrf; eigenvalue order and
  trace, and for the CPU binaries also sampled eigenvector residual and
  orthogonality for jobz V).
* The GPU binaries were built from the first version of the syev support
  in `Rfactor.cpp` (no eigenvector check, no device synchronisation at the
  end of the timed interval; the host-output BLAS bridges copy results back
  before returning). The `gpu_ngpu1` run reused those binaries unchanged
  (checksums compared), so `gpu` and `gpu_ngpu1` are like for like;
  `commit_gpu_ngpu1.txt` lists the later source.

Points: 216 in each of cpu, gpu and gpu_ngpu1, all rc=0, every run with a
result check that passed. The same 8 points are missing in all three: n=4096
of td heev_C_V, qd syev_R_V, qd heev_C_V and MPFR heev_C_V (L and U each),
estimated above 4 h from the n=2048 time (30 min to 1 h 25 min).

## Update: jobz V re-measured after #111 (2026-12-01..03)

The dd, td and qd jobz V files (`*_syev_R_V_*.csv`, `*_heev_C_V_*.csv`) were measured
again at commit afa998384, which has the OpenMP Rlasr/Clasr of #111 (`commit_*-lasr.txt`).
**The tables and notes below still describe the first run for these cases**; the CSV
files hold the new one. Seconds at n=2048, uplo L:

| type | routine | CPU, 4 cores | 1 GPU | 2 GPUs |
|---|---|---:|---:|---:|
| dd | Rsyev | 89.7 | 83.0 | 83.0 |
| dd | Cheev | 171.8 | 134.5 | 134.5 |
| td | Rsyev | 389.5 | 350.9 | 347.9 |
| td | Cheev | 711.9 | 568.3 | 569.2 |
| qd | Rsyev | 855.1 | 776.3 | 766.9 |
| qd | Cheev | 1663.6 | 1427.5 | 1413.5 |

## Results

### mpfr

GFLOPS: CPU (4 cores) / GPU, 1 V100 / GPU, 2 V100s. '-' = skipped.

| case | n=512 | n=1024 | n=2048 | n=4096 |
|---|---|---|---|---|
| getrf_R | 0.104 / 0.881 / 0.844 | 0.112 / 2.08 / 2.32 | 0.118 / 3.96 / 4.47 | 0.121 / 6.62 / 9.47 |
| getrf_C | 0.0905 / 0.184 / 0.191 | 0.0907 / 0.484 / 0.579 | 0.0949 / 0.842 / 1.22 | 0.0964 / 1.06 / 1.72 |
| potrf_R_L | 0.0792 / 0.314 / 0.31 | 0.0945 / 0.923 / 0.966 | 0.104 / 2.13 / 2.31 | 0.109 / 4.17 / 5.55 |
| potrf_R_U | 0.0946 / 0.284 / 0.288 | 0.108 / 0.776 / 0.827 | 0.115 / 1.73 / 1.89 | 0.12 / 3.58 / 4.53 |
| potrf_C_L | 0.0901 / 0.406 / 0.422 | 0.0925 / 1.04 / 1.2 | 0.0929 / 1.74 / 2.34 | 0.0942 / 2.26 / 3.66 |
| potrf_C_U | 0.086 / 0.256 / 0.256 | 0.0896 / 0.57 / 0.57 | 0.0911 / 1.01 / 0.999 | 0.0921 / 1.48 / 1.48 |
| syev_R_N_L | 0.0319 / 0.043 / 0.0423 | 0.0331 / 0.0395 / 0.039 | 0.0328 / 0.0398 / 0.0396 | 0.034 / 0.0412 / 0.041 |
| syev_R_N_U | 0.0319 / 0.0426 / 0.0426 | 0.0333 / 0.0395 / 0.0397 | 0.0329 / 0.04 / 0.04 | 0.0341 / 0.0411 / 0.0411 |
| syev_R_V_L | 0.0454 / 0.0509 / 0.0525 | 0.0506 / 0.0565 / 0.0575 | 0.0539 / 0.0601 / 0.0612 | 0.0565 / 0.0646 / 0.065 |
| syev_R_V_U | 0.0458 / 0.0514 / 0.0522 | 0.051 / 0.0577 / 0.0577 | 0.0538 / 0.061 / 0.0614 | 0.0572 / 0.0646 / 0.0647 |
| heev_C_N_L | 0.0512 / 0.0478 / 0.0472 | 0.0542 / 0.0587 / 0.0589 | 0.0575 / 0.0685 / 0.0678 | 0.0605 / 0.0771 / 0.0774 |
| heev_C_N_U | 0.0489 / 0.0486 / 0.0481 | 0.0516 / 0.059 / 0.059 | 0.0546 / 0.0686 / 0.0686 | 0.0574 / 0.0777 / 0.0778 |
| heev_C_V_L | 0.0784 / 0.0854 / 0.0864 | 0.0833 / 0.0959 / 0.0969 | 0.0881 / 0.106 / 0.106 | - / - / - |
| heev_C_V_U | 0.0774 / 0.0858 / 0.087 | 0.0834 / 0.0962 / 0.098 | 0.0873 / 0.105 / 0.106 | - / - / - |

### dd

GFLOPS: CPU (4 cores) / GPU, 1 V100 / GPU, 2 V100s. '-' = skipped.

| case | n=512 | n=1024 | n=2048 | n=4096 |
|---|---|---|---|---|
| getrf_R | 0.975 / 3.57 / 3.88 | 1.3 / 11.7 / 12.7 | 1.34 / 22 / 15.4 | 1.37 / 61.2 / 61.2 |
| getrf_C | 3.9 / 11.5 / 11.4 | 5.37 / 27.5 / 27.5 | 5.71 / 48.1 / 47.6 | 6.24 / 86.1 / 114 |
| potrf_R_L | 0.943 / 4.54 / 4.55 | 1.16 / 15 / 14.5 | 1.25 / 16.6 / 11.7 | 1.3 / 46.2 / 43.1 |
| potrf_R_U | 0.864 / 4.38 / 4.28 | 1.14 / 13 / 12.5 | 1.23 / 14.6 / 10.3 | 1.26 / 41.3 / 39 |
| potrf_C_L | 4.15 / 10.9 / 11 | 5.14 / 24.2 / 23.8 | 5 / 38.5 / 31.7 | 4.86 / 86.2 / 96.1 |
| potrf_C_U | 3.51 / 9.71 / 9.79 | 4.97 / 21.6 / 21.5 | 5.9 / 35.5 / 30.2 | 6.55 / 78.6 / 89 |
| syev_R_N_L | 0.418 / 0.416 / 0.434 | 0.555 / 0.562 / 0.562 | 0.499 / 0.46 / 0.463 | 0.326 / 0.298 / 0.314 |
| syev_R_N_U | 0.431 / 0.431 / 0.422 | 0.548 / 0.558 / 0.551 | 0.507 / 0.476 / 0.462 | 0.324 / 0.309 / 0.32 |
| syev_R_V_L | 0.298 / 0.305 / 0.302 | 0.323 / 0.335 / 0.334 | 0.335 / 0.344 / 0.343 | 0.334 / 0.339 / 0.342 |
| syev_R_V_U | 0.296 / 0.303 / 0.302 | 0.323 / 0.333 / 0.333 | 0.34 / 0.346 / 0.347 | 0.33 / 0.339 / 0.339 |
| heev_C_N_L | 0.539 / 0.668 / 0.665 | 0.696 / 1.03 / 1.01 | 0.761 / 1.29 / 1.27 | 0.789 / 1.46 / 1.44 |
| heev_C_N_U | 0.511 / 0.671 / 0.662 | 0.651 / 1.05 / 1.03 | 0.707 / 1.31 / 1.29 | 0.661 / 1.48 / 1.45 |
| heev_C_V_L | 0.631 / 0.656 / 0.655 | 0.688 / 0.733 / 0.733 | 0.719 / 0.781 / 0.779 | 0.734 / 0.803 / 0.802 |
| heev_C_V_U | 0.518 / 0.537 / 0.536 | 0.678 / 0.727 / 0.727 | 0.584 / 0.628 / 0.628 | 0.596 / 0.647 / 0.65 |

### td

GFLOPS: CPU (4 cores) / GPU, 1 V100 / GPU, 2 V100s. '-' = skipped.

| case | n=512 | n=1024 | n=2048 | n=4096 |
|---|---|---|---|---|
| getrf_R | 0.254 / 2.92 / 2.91 | 0.33 / 9.59 / 9.71 | 0.342 / 15.6 / 13.6 | 0.345 / 33.4 / 39.5 |
| getrf_C | 1.14 / 6.52 / 6.58 | 1.51 / 14.3 / 14.3 | 1.68 / 23.2 / 27.2 | 1.79 / 32.9 / 50.7 |
| potrf_R_L | 0.252 / 2.37 / 2.38 | 0.295 / 7.72 / 7.52 | 0.318 / 10.7 / 8.83 | 0.332 / 25.4 / 28.7 |
| potrf_R_U | 0.241 / 2.26 / 2.25 | 0.288 / 6.51 / 6.51 | 0.306 / 9.54 / 7.87 | 0.309 / 22.3 / 23.5 |
| potrf_C_L | 0.661 / 5.28 / 5.26 | 1.06 / 12.1 / 12.2 | 1.29 / 21.8 / 21.9 | 1.46 / 38.8 / 51.9 |
| potrf_C_U | 0.587 / 4.6 / 4.63 | 0.997 / 10.7 / 10.6 | 1.35 / 19.3 / 19.8 | 1.63 / 34.7 / 45.4 |
| syev_R_N_L | 0.119 / 0.122 / 0.122 | 0.157 / 0.16 / 0.161 | 0.155 / 0.13 / 0.152 | 0.127 / 0.136 / 0.136 |
| syev_R_N_U | 0.119 / 0.121 / 0.121 | 0.16 / 0.162 / 0.163 | 0.162 / 0.159 / 0.158 | 0.135 / 0.124 / 0.14 |
| syev_R_V_L | 0.0554 / 0.0564 / 0.0563 | 0.0656 / 0.0678 / 0.0678 | 0.0687 / 0.0708 / 0.0709 | 0.0636 / 0.0647 / 0.0647 |
| syev_R_V_U | 0.0609 / 0.0629 / 0.0627 | 0.0665 / 0.0688 / 0.0687 | 0.0623 / 0.0633 / 0.0633 | 0.07 / 0.0725 / 0.0721 |
| heev_C_N_L | 0.144 / 0.19 / 0.188 | 0.185 / 0.297 / 0.29 | 0.202 / 0.361 / 0.356 | 0.209 / 0.402 / 0.394 |
| heev_C_N_U | 0.138 / 0.189 / 0.191 | 0.173 / 0.294 / 0.291 | 0.188 / 0.36 / 0.356 | 0.193 / 0.399 / 0.395 |
| heev_C_V_L | 0.141 / 0.147 / 0.148 | 0.153 / 0.163 / 0.163 | 0.16 / 0.171 / 0.171 | - / - / - |
| heev_C_V_U | 0.14 / 0.148 / 0.148 | 0.152 / 0.163 / 0.162 | 0.158 / 0.171 / 0.171 | - / - / - |

### qd

GFLOPS: CPU (4 cores) / GPU, 1 V100 / GPU, 2 V100s. '-' = skipped.

| case | n=512 | n=1024 | n=2048 | n=4096 |
|---|---|---|---|---|
| getrf_R | 0.118 / 2.36 / 2.59 | 0.155 / 6.24 / 6.24 | 0.16 / 11.2 / 10.9 | 0.162 / 19.9 / 26.8 |
| getrf_C | 0.636 / 3.84 / 3.85 | 0.865 / 8.19 / 8.19 | 0.964 / 12.6 / 16.8 | 1.02 / 16.1 / 26.9 |
| potrf_R_L | 0.121 / 1.35 / 1.37 | 0.14 / 3.76 / 3.73 | 0.151 / 7.11 / 6.61 | 0.156 / 15 / 19.1 |
| potrf_R_U | 0.114 / 1.22 / 1.25 | 0.136 / 3.29 / 3.27 | 0.144 / 6.12 / 5.71 | 0.145 / 13 / 15.5 |
| potrf_C_L | 0.683 / 2.97 / 3.02 | 0.86 / 7.22 / 7.24 | 0.886 / 13.1 / 15 | 0.929 / 21.2 / 30.4 |
| potrf_C_U | 0.543 / 2.47 / 2.52 | 0.761 / 6.05 / 6.03 | 0.901 / 11.1 / 12.2 | 0.991 / 18.3 / 25.4 |
| syev_R_N_L | 0.0626 / 0.0637 / 0.0639 | 0.0844 / 0.0881 / 0.0884 | 0.0904 / 0.0828 / 0.0892 | 0.0831 / 0.0833 / 0.0851 |
| syev_R_N_U | 0.0623 / 0.0638 / 0.0636 | 0.0849 / 0.0877 / 0.0876 | 0.0913 / 0.0911 / 0.0909 | 0.0826 / 0.0835 / 0.0857 |
| syev_R_V_L | 0.0262 / 0.027 / 0.027 | 0.0287 / 0.0296 / 0.0296 | 0.03 / 0.031 / 0.031 | - / - / - |
| syev_R_V_U | 0.0263 / 0.0271 / 0.0271 | 0.0288 / 0.0297 / 0.0297 | 0.0301 / 0.0311 / 0.031 | - / - / - |
| heev_C_N_L | 0.0812 / 0.103 / 0.102 | 0.105 / 0.162 / 0.16 | 0.115 / 0.201 / 0.2 | 0.121 / 0.223 / 0.218 |
| heev_C_N_U | 0.0767 / 0.103 / 0.104 | 0.0978 / 0.164 / 0.165 | 0.107 / 0.204 / 0.205 | 0.112 / 0.227 / 0.227 |
| heev_C_V_L | 0.0557 / 0.0573 / 0.0573 | 0.0601 / 0.0624 / 0.0625 | 0.0626 / 0.0653 / 0.0653 | - / - / - |
| heev_C_V_U | 0.0551 / 0.0569 / 0.057 | 0.0591 / 0.0618 / 0.0619 | 0.0622 / 0.0653 / 0.0652 | - / - / - |


## Notes

* Two V100s help only getrf/potrf at n=4096: 1 GPU time / 2 GPU time is
  1.3-1.7 for complex and for MPFR/qd/td real (MPFR Cgetrf 1.61, qd Cgetrf
  1.67), about 1.0 for dd real. MPFR `Cpotrf` with uplo U shows no gain at
  any size. At n <= 1024 the ratio is about 1.0 everywhere.
* Some n=2048 dd/td real getrf/potrf points are slower with 2 GPUs (dd
  getrf_R 22.0 vs 15.4 GFLOPS); these are single runs.
* syev/heev: the device count does not matter (1 GPU / 2 GPUs within 5%,
  except three td/qd jobz N single runs at 8-17%, all slower with 1 GPU). GPU over CPU, by time:
  * complex jobz N: 1.7-2.2x for dd/td/qd at n >= 2048 (dd heev_C_N_U
    n=4096: 555 s CPU, 252 s GPU), 1.2-1.35x for MPFR.
  * real jobz N and both jobz V for dd/td/qd: within 10% (real jobz N
    n=2048 dd is 7-9% slower on the GPU).
  * MPFR real: 1.2x (jobz N), 1.15x (jobz V); MPFR complex jobz V: 1.2x.
* For dd/td/qd jobz V the load average stays near 1 during the run on both
  the CPU and the GPU binaries: most of the time is spent in a part that runs on
  one core (not the offloaded BLAS), so neither OpenMP nor the GPU helps much. MPFR jobz V
  keeps the load near 4.
* Longest single runs: td syev_R_V_L n=4096 (CPU 2 h 42 min, GPU 2 h 39
  min) and MPFR syev_R_V_L n=4096 (CPU 3 h 02 min, GPU 2 h 39 min).
