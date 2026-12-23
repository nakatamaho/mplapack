# Device-resident Cholesky (qd)

Resident R/C TRTRI/LAUUM/POTRI/GETRI (goal 09):
[API and CPU-library-speed fallback](../../../../mplapack/optimized/common/Rinverse_cuda.md).
Default minimum n in that order: R 320/576/512/128, C 128/1280/768/128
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
and `QD_BF_MUL`. Offload requires an x86/SSE host build with
`FLT_EVAL_METHOD == 0` (no excess precision), round-to-nearest in both
the host and MXCSR checks, and FTZ and DAZ off.

On ineligibility, allocation or CUDA failure, or nonfinite downloaded Z,
the entry returns false without changing D, E, Z, WORK or INFO. Public
`Rsteqr` or `Csteqr` then runs the CPU path. A completed offload can return true with
positive INFO and partial results if iteration did not converge.
