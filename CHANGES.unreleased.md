# MPLAPACK – unreleased changes

## CPU LAPACK dispatch

- Use the fixed 512-bit MPFR iteration and STEQR rotation kernels for CPU `Rbdsqr` and `Cbdsqr` with vectors. Skip matrix copies below half the unsplit sweep estimate (excluding direct two-element solves), check index bounds at the configured integer width, and retry the original driver on range failure. Set `MPLAPACK_MPFR_CPU_BDSQR=0` to disable.

## CUDA LAPACK dispatch

- Enable resident MPFR-512 reduction panel overlap by default for `Chetrd`, `Rsytrd`, `Cgebrd` and `Rgebrd`. Set `MPLAPACK_MPFR_CUDA_PANEL_OVERLAP=0` to restore sequential order.

- Keep the growing orthogonal or unitary matrix on one GPU for MPFR-512 QR, LQ and QL vector formation. `MPLAPACK_MPFR_QR_CUDA` controls all six routines; default on from 255 reflectors with up to eight threads. CPU panel work overlaps resident block updates by default. Set `MPLAPACK_MPFR_QR_CUDA_PIPELINE=0` to restore sequential order.

- Add shared-memory rotation windows for dd, td and qd CUDA `Rsteqr`, `Csteqr`, `Rbdsqr` and `Cbdsqr`. Batch sweeps by default for dd STEQR and BDSQR and td STEQR. Set `MPLAPACK_<T>_{STEQR,BDSQR}_CUDA_WAVE=1` to opt in elsewhere or `0` to restore single sweeps.

- Limit new and outstanding CUDA LAPACK staging per backend to half of currently available host memory, including visible Linux cgroup v2/v1 limits. Use 2 GiB (DD/TD/QD) or 3 GiB (MPFR) only when availability is unknown. Device checks and `MPLAPACK_MPFR_BDSQR_CUDA_HOST_BYTES` still apply.

- Add a fixed 512-bit host QR iteration for MPFR CUDA `Rbdsqr` and `Cbdsqr` with vectors. `MPLAPACK_MPFR_BDSQR_CUDA_FIXED=1` is the default; `0` restores the general MPFR iteration. Scalar range failures discard private results and retry on CPU. The GPU path is now the default from n = 64 instead of 512 with up to 8 CPU threads.

- Add streaming rotation waves for MPFR-512 CUDA `Rsteqr` and `Csteqr` (`COMPZ=V`) and `Rbdsqr` and `Cbdsqr` (VT, U and C). `MPLAPACK_MPFR_STEQR_CUDA_WAVE` and `MPLAPACK_MPFR_BDSQR_CUDA_WAVE` default to `1` for real and complex; `0` restores single sweeps. Report packet waits separately.
- Use shared-memory windows for eligible MPFR CUDA rotation waves on sm_70. `MPLAPACK_MPFR_CUDA_ROTATION_WINDOW=1` requests windows for eligible waves; `0` keeps all waves global. Spans too long for signed ticks stay global.

- Allow narrower MPFR exponent ranges for fixed-precision CUDA `Rgetrf`, `Rpotrf`, `Rgetrs`, `Rpotrs`, `Rgesv` and `Rposv`, and for 512-bit `Rsteqr`, `Csteqr`, `Rbdsqr`, `Cbdsqr`, `Rsytrd`, `Chetrd`, `Rgebrd` and `Cgebrd`. Retry on CPU if any rounded intermediate leaves the host range.

- Add [`mplapack_cuda_calibrate`](benchmark/README.calibrate.md) for single-GPU DD, TD and QD factor, inverse, QR, reduction and rotation thresholds. Produces an optional shell profile; calibration changes no library defaults.
- Fix unnecessary CPU fallback for DD, TD, QD and MPFR CUDA users on Linux hosts with little free RAM but a large reclaimable page cache. Rotation and reduction routines (including MPFR `Cbdsqr`) and DD/TD/QD QR now budget staging against `MemAvailable`. Routine `VERBOSE` output reports the bytes needed and the limit on host-memory refusal.
- Add single-GPU bidiagonal reduction for 512-bit MPFR `Rgebrd` and `Cgebrd`, the default from min(m,n) = 192 with up to 8 CPU threads. `MPLAPACK_MPFR_GEBRD_CUDA=0` disables it, `1` requests it for every blocked size.

- Select [resident LAPACK defaults](mplapack/optimized/common/CUDA_DEFAULTS.md) per call for 1–8 versus 9+ OpenMP threads. Eligible 512-bit MPFR STEQR/BDSQR rotations are automatic with few threads. Add per-routine order and standalone RHS overrides, including `never`. BLAS gates are unchanged.
- Add single-GPU tridiagonal reduction for 512-bit MPFR `Rsytrd` and `Chetrd`, both triangles, the default from n = 128 with up to 8 CPU threads and optimal workspace. `MPLAPACK_MPFR_SYTRD_CUDA=0` disables it, `1` requests it from n = 33.

## BLAS

- Stage MPFR complex CUDA BLAS matrices without leading-dimension padding on host and device. Thin submatrices in `Cgemm` and `Ctrmm` now use storage proportional to their logical size.

- Fixed-precision MPFR GEMV and GER/GERC/GERU now split independent outputs by precision, work and OpenMP launch cost, including in LAPACK panels. Small panels can use fewer chunks without resizing the team. An explicit `MPLAPACK_BLAS_OMP_MIN` retains the prior policy.

- Speed up correctly rounded fixed-precision division and square root in the optimized MPFR CPU path using GMP integer quotients and remainders.

- Bound host fixed-precision vector staging of the optimized MPFR library to at most two slots per element regardless of stride, reducing allocation and first-touch costs for matrix rows in LQ and SVD on CPU and CUDA builds.

The blocked CPU kernels for SYRK, SYR2K, HERK, HER2K, HEMM, TRMM and TRSM no longer read the unstored triangle or an implicit unit diagonal.

MPFR CUDA factorization and inverse memory checks now count only stack growth, avoiding unnecessary CPU fallback when the GPU stack is already reserved.

## Eigenvalue solvers and QR

- Compute the scaling thresholds for `Rlartg` and `Clartg` once per fixed-precision backend. MPFR and GMP still derive them on each call.

- Fix MPFR and GMP eigenvalue bisection in `Rstebz`, `Rlarrd` and drivers that use them. Bisection could fail near zero even for a 2×2 matrix of ones, or at precisions above about 100,000 bits, sometimes leaving eigenvectors missing despite `INFO=0`. The search now narrows wide exponent gaps directly and uses iteration limits based on working precision and exponent range.

The dd, td and qd CUDA libraries now automatically use resident real and complex
STEQR and BDSQR with vectors from n = 64 (subject to vector width), and
SYTRD/HETRD and GEBRD from order 160 (the smaller dimension for GEBRD).
Blocked Rgeqrf/Cgeqrf and Rorgqr/Cungqr use resident QR automatically from
192 reflectors (min(m,n) for factorization, k for generation). `QR_CUDA=1`
under the same precision prefix retains the 129-reflector minimum.
These defaults come from one Tesla V100 and a Xeon Gold 5122. Set the
routine's `MPLAPACK_<T>_<routine>_CUDA=0` to disable it or use `_CUDA_MIN`
to tune the threshold. Use `QR` for all four QR routines. MPFR is unchanged.

`Rgghd3` and `Cgghd3` now update all rows of a supplied Z when `COMPQ='I'`
and `COMPZ='V'`, and no longer write past the end of `WORK` when `LWORK`
is short. Both defects come from LAPACK and are fixed in the Fortran
sources before conversion (submitted upstream: https://github.com/Reference-LAPACK/lapack/pull/1552).

`iMparmq` now recognizes mixed-case routine names. With default tuning,
`Rlaqr0`/`Claqr0` and `Rlaqr4`/`Claqr4` select accumulated QR updates
from active order 150. `Rgghd3`/`Cgghd3` select structured blocked updates
from active order 14 when blocking is possible.

The changed operation order can affect eigenvalues and vectors returned by
calling drivers, especially for sensitive nonnormal problems. Results need
not be bitwise identical to earlier releases.

`Rhgeqz` and `Chgeqz` now cap QZ iterations per active eigenvalue rather
than per call. The previous 1,000-pass limit could report nonconvergence
even for a diagonal pencil of order 1,001.
