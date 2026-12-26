# Solve thresholds: forced GPU, CPU and CUDA defaults

Xeon Gold 5122 (4 cores, 4 OpenMP threads), one Tesla V100, `0ca83d80f`
(`commit.txt`). GETRS (N) and POTRS (L) solve from factors; GESV and
POSV (L) include factorization. Real and complex, nrhs = 1, 16, 128 or n.

* `gpu`: CUDA with `--entry` and the size and RHS minima forced to 1.
* `cpu`: optimized CPU library.
* `default`: CUDA library as shipped at this commit, no overrides or `--entry`.

Whole-call speedup including transfers at n=512. Each cell gives **forced / default**
(both relative to CPU: CPU seconds divided by the respective CUDA time).

| type | GETRS, 1 RHS | GETRS, n RHS | POTRS, 1 RHS | POTRS, n RHS | GESV, n RHS | POSV, n RHS |
|---|---:|---:|---:|---:|---:|---:|
| dd R | 0.26 / 0.98 | 3.40 / 0.99 | 0.15 / 0.96 | 1.43 / 0.99 | 4.21 / 0.99 | 2.44 / 0.98 |
| dd C | 0.31 / 1.00 | 7.82 / 1.03 | 0.08 / 0.99 | 1.75 / 1.00 | 4.71 / 1.05 | 1.81 / 1.02 |
| td R | 0.33 / 0.94 | 7.11 / 1.03 | 0.11 / 0.95 | 2.09 / 1.00 | 9.97 / 0.99 | 3.41 / 1.87 |
| td C | 0.41 / 1.01 | 15.43 / 1.00 | 0.10 / 0.96 | 8.53 / 1.00 | 9.44 / 0.96 | 8.35 / 0.98 |
| qd R | 0.33 / 0.98 | 8.75 / 1.01 | 0.11 / 1.00 | 2.34 / 0.98 | 18.08 / 3.20 | 4.10 / 1.93 |
| qd C | 0.40 / 1.00 | 16.12 / 1.00 | 0.09 / 1.00 | 2.41 / 1.00 | 10.32 / 1.39 | 2.58 / 1.00 |
| mpfr512 R | 0.03 / 1.01 | 2.29 / 1.00 | 0.03 / 1.00 | 2.33 / 0.99 | 2.77 / 1.01 | 2.51 / 0.97 |
| mpfr512 C | 0.53 / 1.00 | 18.30 / 1.01 | 0.07 / 0.99 | 5.28 / 1.00 | 4.98 / 1.00 | 3.56 / 1.00 |

At this size forced GETRS and POTRS lose with a single RHS but win with n RHS.
The per-set time limit leaves different upper sizes. Part of qd Cposv ran
alongside a short test. One warm-up, best of 3 through n=1536, single timing
at n=2048; each run checks the residual.

Copy both scripts to an empty directory. Export `BIN` pointing to
`Rfactor.<type>_opt` and `Rfactor.<type>_cuda_total` (`mpfr` for mpfr512).
Run `bash run.sh` for GPU and CPU, then `bash run_default.sh` for defaults.

`paired-gesv.csv`: Rgesv with fusion forced on (`path=Rgesv`) and with only the
factor on the GPU (`path=Rgetrf`), three warm calls each, from
`mplapack/optimized/common/test/paired_gesv.sh` of the branch that made the
defaults depend on the thread count. Results are summarized in
`mplapack/optimized/common/CUDA_DEFAULTS.md`.
