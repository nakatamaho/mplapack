# dd Rgeev: where the time goes

Xeon Gold 5122 (4 cores, 4 OpenMP threads), CPU or CUDA BLAS on one Tesla
V100. `geev_phases.cpp` times a single call on a fixed-seed random matrix
after the workspace query. Only outermost phase calls count.

* `before-kacc22.csv`: master of 2026-12-25 (`0ca83d80f`).
* `after-kacc22.csv`: iMparmq mixed-case fix `15a8a58b0`, merged via PR #133.
  Rlaqr5 can now accumulate reflectors and use matrix products.
* `simd-chase.csv`: SIMD bulge chase (`e50045d0d`, PR #136), CUDA BLAS.

Right eigenvectors (`NV`), **Rgeev total / Rhseqr** in seconds. For the
SIMD chase use the faster `simd=1` call at each size, keeping its phase time.

| n | BLAS | before | after | SIMD chase |
|---|---|---:|---:|---:|
| 1024 | CPU | 66.58 / 58.78 | 36.76 / 28.93 | — |
| 1024 | CUDA | 61.26 / 57.36 | 21.81 / 17.86 | 15.72 / 11.77 |
| 2048 | CPU | 428.93 / 377.58 | 179.20 / 127.66 | — |
| 2048 | CUDA | 391.34 / 372.28 | 69.75 / 50.90 | 52.25 / 33.10 |

Most of the saving is in Rhseqr. **`simd=0` disables all CPU BLAS SIMD**,
not just the chase. Use `after-kacc22.csv` for the pre-#136 comparison.
The hashes change across the iMparmq fix but agree between the fixed and
SIMD runs for matching jobs and sizes.

Headerless columns: `gpu=0/1` (CPU/CUDA) or `simd=0/1`, n, JOBVL+JOBVR,
INFO, total, Rgehrd, Rorghr, Rhseqr, Rtrevc3, remainder (times in seconds),
ILO, IHI, estimated Rgehrd block size, output hash.

To reproduce, link `geev_phases.cpp` with the corresponding optimized dd
LAPACK objects or static archive and BLAS. Pass `-Wl,--wrap=<symbol>` for
each mangled name in `S_HRD`, `S_GHR`, `S_HSQ`, `S_TRV`. Set `OMP_NUM_THREADS=4`
and run e.g. `./geev_phases 2048 N V`. Select CPU or CUDA BLAS for the
KACC22 comparison; for the chase alternate `MPLAPACK_BLAS_SIMD=0` and `=1`
with CUDA BLAS. Prefix stdout with the mode tag to match the files.
