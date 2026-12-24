# Resident blocked QR (real and complex qd, experimental)

- `MPLAPACK_QD_QR_CUDA=1` opts `Rgeqrf`, `Rorgqr`, `Cgeqrf` and `Cungqr` into a single-device
  path (off by default). Use the calling thread's current device;
  `MPLAPACK_QD_CUDA_NGPUS` and `MPLAPACK_QD_LAPACK_CUDA` must be unset or `1`.
- `MPLAPACK_QD_QR_CUDA_MIN=N` sets the minimum reflector count (default
  129; nonnegative). Only existing blocked plans with full panels and a
  nonempty tail qualify. This never changes NB, NX or workspace queries.
- `MPLAPACK_QD_QR_CUDA_VERBOSE=1` synchronizes phases and prints a commit
  line on stderr with dimensions, block size, panel count and seconds for
  panel, recursive T, upload, apply, download and tail. Disable for timing.

Use conventional BF arithmetic with `QD_FMS`, finite normalized qd inputs and round-to-nearest
without FTZ/DAZ. Fast reductions, sloppy CUDA GEMM, Ozaki and Winograd are
unsupported, as is forced blocking (`MPLAPACK_BLAS_BLOCK=2`). Both dimensions
are capped at 65535. Host panels and tail use
CPU BLAS; the full forward columnwise block update stays on device. No
public device API. On rejection or failure before commit the original driver
runs with its usual BLAS policy. Only A, factorization tau, INFO and WORK(1)
are specified outputs; padding and generation tau are preserved.

# Device-resident Cholesky (qd)

Resident R/C TRTRI/LAUUM/POTRI/GETRI (goal 09):
[API and CPU-library-speed fallback](../../../../mplapack/optimized/common/Rinverse_cuda.md).
Default minimum n in that order: R 320/128/128/128, C 128/128/128/128
(one V100 vs four Xeon Gold 5122 cores). On other machines set
`MPLAPACK_QD_LAPACK_INVERSE_CUDA_MIN` for all eight (0 allows small calls).
The [warm CPU-library retune](../../../../benchmark/results/2026/x86_64-pc-linux-gnu-Ryzen-Threadripper-3970X-TeslaA100/gate-retune/README.md)
lowers Rpotrf and R/Cgetrf to 512. Cpotrf becomes opt-in because Upper
loses through 4096; the existing gate is shared with Lower.

Resident getrs/potrs/gesv/posv (real and complex):
[API, controls, verification and timings](../../../../mplapack/optimized/common/Rsolver_cuda.md).

`Rpotrf_qd_cuda` / `Cpotrf_qd_cuda` are declared in `mpblas_qd_cuda.h`.
See [the dd implementation notes](../../dd/cuda/README.md) for the contract,
reference ordering, memory limits and timing definitions.

The variables are `MPLAPACK_QD_LAPACK_CUDA` (0 disables),
`MPLAPACK_QD_LAPACK_CUDA_MIN` (Rpotrf default 512, Cpotrf opt-in),
`MPLAPACK_QD_LAPACK_FAST` (currently the same reference-order path), and
`MPLAPACK_QD_CUDA_VERBOSE` (1 prints upload/factor/download seconds).
They are read on every call. No implicit sloppy arithmetic is used.
Warm comparisons now use the CPU library, not the historical per-call GPU
baseline: Rpotrf at 512 wins 1.62x/2.06x for L/U; Lower at 256 is only
parity. Cpotrf Upper at 4096 is 1.40x slower; its Lower win cannot safely
set the shared U/L constant. Explicit minimum overrides remain available.

`Rgetrf_qd_cuda` / `Cgetrf_qd_cuda` in the same header implement rectangular,
device-resident LU under the same variables (minimum applies to min(m,n),
LU default 512). Three alternating warm rounds at 512 measured speedups
of 1.48x real and 1.60x complex against the CPU library. The Cholesky defaults above are separate.
See the dd LU notes for reference ordering, pivot semantics, two-stream
scheduling and transactional A/ipiv/info publication. The dispatchers use
the optimized CPU LU when an entry returns false.

# Resident symmetric/Hermitian tridiagonalization (qd, experimental)

`MPLAPACK_QD_SYTRD_CUDA=1` opts `Rsytrd` and `Chetrd`
(including calls from `Rsyev` and `Cheev`)
into a one-device path for either triangle. Default off. Uses the current
CUDA device; `MPLAPACK_QD_CUDA_NGPUS` and `MPLAPACK_QD_LAPACK_CUDA` must
be unset or `1`. This switch is independent of GEMM and BLAS offload.
`MPLAPACK_QD_SYTRD_CUDA_MIN` is the minimum n (nonnegative, default 129).
Only full-workspace NB=NX=32 plans with 32 < n <= 32768 qualify.
Validation, queries, INFO and WORK(1) follow the original driver. Other
workspace contents are scratch, not outputs.

Use libQD3 BF add/multiply with `QD_FMS` (fused product residual) and
contraction disabled, finite qd data, round to nearest, no FTZ/DAZ and
consistent worker FP modes. MPBLAS/LAPACK FAST,
sloppy CUDA arithmetic, Winograd and Ozaki are unsupported. Successful
resident calls read and write only the selected triangle of the caller's
matrix. On fallback, the nondefault CPU block engine (`MPLAPACK_BLAS_BLOCK=2`)
may read the opposite triangle when staging diagonal tiles. Private
host and device storage each require approximately 32 n² real or 64 n² complex bytes plus linear
scratch. LATRD uses CPU helpers except for ordered one-output-per-thread
SYMV/HEMV. The remaining triangle is updated on device by ordered
SYR2K/HER2K. SYTD2/HETD2
runs on host. Rejection or failure before commit leaves the original driver
to run once under its usual BLAS policy.

`MPLAPACK_QD_SYTRD_CUDA_VERBOSE=1` logs a decline reason for attempted
calls or a `Rsytrd_qd_resident` or `Chetrd_qd_resident` commit with panel count and wall seconds:
`panel` excludes SYMV/HEMV calls; `exchange` includes the vector copies;
`symv`, `syr2k`, `upload`, `download` and `tail` are separate. Profiling
adds synchronization. Leave verbose off for end-to-end measurements.
Both CTest and make check run the device test with and without profiling.

# STEQR eigenvector rotations (qd)

`Rsteqr_qd_cuda` and `Csteqr_qd_cuda` keep Z on the calling thread's current CUDA device while
scalar iteration runs on the host. Neither selects a device or distributes
work across GPUs. Complex Z uses two independent real lanes per row. Controls are read on each call:

- `MPLAPACK_QD_STEQR_CUDA=1` opts in (disabled by default).
- `MPLAPACK_QD_LAPACK_CUDA=0` vetoes offload even when opted in.
- `MPLAPACK_QD_CUDA_NGPUS` must be unset or exactly `1`.
- `MPLAPACK_QD_STEQR_CUDA_MIN=N` sets a nonnegative minimum n (effective
  default and floor 2). Invalid values decline offload.
- `MPLAPACK_QD_STEQR_CUDA_VERBOSE=1` reports n, sweep and rotation counts
  and wall seconds on stderr. Upload includes host copies, validation,
  allocation, packing and transfer; apply includes host iteration through
  stream drain; download ends before final validation, swaps and commit.

Only `COMPZ='V'` (case insensitive), valid dimensions and buffers, finite
D/E/Z and at least one rotation sweep qualify. The build requires `QD_BF_ADD`
and `QD_BF_MUL`. Offload also requires `QD_FMS` and an x86/SSE host build with
`FLT_EVAL_METHOD == 0` (no excess precision), round-to-nearest in both
the host and MXCSR checks, and FTZ and DAZ off.

On ineligibility, allocation or CUDA failure, or nonfinite downloaded Z,
the entry returns false without changing D, E, Z, WORK or INFO. Public
`Rsteqr` or `Csteqr` then runs the CPU path. A completed offload can return true with
positive INFO and partial results if iteration did not converge.

# BDSQR singular-vector rotations (qd)

`MPLAPACK_QD_BDSQR_CUDA=1` opts `Rbdsqr` and `Cbdsqr` into resident VT/U/C updates
on the calling thread's current device. Complex vectors use real rotations
on both components, without conjugation. Controls are read per call:

- `MPLAPACK_QD_BDSQR_CUDA_MIN` sets a nonnegative order threshold (default 2).
- `MPLAPACK_QD_BDSQR_CUDA_VERBOSE=1` logs sweep, pair and ROT totals summed across VT, U and C,
  and seconds for pack, upload, host QR plus drain, download and replay including commit.
- `MPLAPACK_QD_LAPACK_CUDA=0` disables offload.
- `MPLAPACK_QD_CUDA_NGPUS` must be unset or exactly `1`.

Requires BF add/multiply with `QD_FMS`, x86 SSE nearest without FTZ/DAZ or excess precision,
finite limbs and disjoint active operands. Scalar QR and final scales/swaps stay
on the host. Values-only, no-update and ineligible calls or device failures
return false from `Rbdsqr_qd_cuda` or `Cbdsqr_qd_cuda` without modifying outputs; the public routine
then runs the CPU reference. Positive numerical INFO commits partial results.

### Resident real and complex bidiagonalization (experimental)

`MPLAPACK_QD_GEBRD_CUDA=1` opts the qd CUDA library's `Rgebrd` and `Cgebrd` into
single-device execution on the current device. Default off. Both shapes
are supported, including padded column-major arrays. The nonnegative
`MPLAPACK_QD_GEBRD_CUDA_MIN` threshold applies to min(m,n) (default 129).
Requires NB=32, NX=128, min(m,n)>128, max(m,n)<=32768 and the full
queried workspace. Queries, short workspaces and unblocked calls retain
the original driver. Use one GPU, libQD3 BF add/multiply and QD_FMS,
round-to-nearest without FTZ/DAZ, no excess precision, no contraction
outside explicit FMA, and consistent worker FP modes. Do not enable
MPBLAS/LAPACK FAST, sloppy arithmetic, Winograd or Ozaki. The bitwise
oracle is the optimized CPU library with those arithmetic settings.

A private packed copy of A plus linear scratch is needed on each side
(32 bytes real, twice that complex per element). Host LABRD exchanges two reflector vectors and
results per step with ordered N and T/C GEMVs. Each panel ends with two
ordered device GEMMs (NT/NC then NN); GEBD2 runs on the host. Only after
successful synchronization and finite-result checks are A, D, E, tauq
and taup published. Declines and failures before publication resume the
ordinary driver with its usual BLAS policy. The scratch beyond WORK(1)
is unspecified. `MPLAPACK_QD_GEBRD_CUDA_VERBOSE=1` adds synchronization
and reports `Rgebrd_resident` or `Cgebrd_resident` on success, including separate GEMV rates
and elapsed seconds. Leave off for normal use. Run the device test with
`--profile` for isolated ordered GEMV measurements or `--quiet` to verify
unprofiled dispatch. BDSQR acceleration remains separately controlled.
Complex tests also run with `MPLAPACK_BLAS_SIMD=0`.
