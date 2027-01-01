# Resident LAPACK CUDA dispatch

These are inclusive entry thresholds, **not** BLAS or multi-GPU thresholds.
Each call uses the calling task's `omp_get_max_threads()` (including changes by
`omp_set_num_threads`). Inside an active parallel region with no further active
level available, or without OpenMP, use 1. Set `OMP_NUM_THREADS` before startup;
changing the environment after OpenMP initialization is not a portable setter.
This is a host competitiveness heuristic, not GPU detection.

## Defaults

**1–8 → 9+ threads**, real/complex (one number means both); – means opt-in,
NA means no implementation. Order n except GETRF and GEBRD use min(m,n), QR
uses reflector count k. MPFR performance data are for 512 bits only; factors
and solves share the gates across supported precisions. MPFR rotations require
512 bits and the CPU FREAL plan, rounding, range, memory and device checks.

| Routine | dd | td | qd | MPFR | Source few → many |
|---|---|---|---|---|---|
| GETRF | 256/384 → 2048 | 128 → 1024 | 128 → 512 | 512 → 1024 | V* → A |
| POTRF | 384/512 → 4096/– | 256/512 → 512/– | 256/512 → 512/– | 512 → 2048/4096 | V* → A |
| GESV fused | 256/384 → – | 1024 → – | 512 → – | 1024/– → 1024/– | V (MPFR A) → A |
| POSV fused | 512 → – | 512/– → – | 512/– → – | – → – | V → A |
| GETRS | 192/128 → – | 128 → – | 128 → – | 384/128 → 2048 | V → A |
| POTRS | 512/384 → – | 384/128 → – | 256 → – | 384/192 → 2048 | V → A |
| TRTRI | 640/320 → 1024 | 384/128 → 1024/512 | 320/128 → 1024/512 | – → – | V → E |
| LAUUM | 128 → 256 | 128 → 256 | 128 → 256 | – → – | V → E |
| POTRI | 192/128 → 512 | 192/128 → 512 | 128 → 512 | – → – | V → E |
| GETRI | 192/256 → 512 | 128 → 512 | 128 → 512 | – → – | V → E |
| STEQR | 64 → 128 | 64 → 128 | 64 → 128 | 64 → – | V → E |
| BDSQR | 64 → 128 | 64 → 128 | 64 → 128 | 64 → – | V → E |
| SYTRD/HETRD | 160 → 512 | 160 → 512 | 160 → 512 | 128 → – | V → E |
| GEBRD | 160 → 512 | 160 → 512 | 160 → 512 | 192 → – | V → E |
| GEQRF | 192 → 1024 | 192 → 1024 | 192 → 1024 | NA | V → E |
| ORGQR/UNGQR | 192 → 1024 | 192 → 1024 | 192 → 1024 | 255 → – | V → E |

MPFR includes LQ and QL formation under the same QR switches and
RORGQR/CUNGQR minimum keys. The threshold counts reflectors, not the
parent order: BR and TR at 256 use 255 or 256. The 255 cutoff was
measured on square matrices with four threads and extrapolated to
other thread counts in the 1–8 range. One GPU, 512 bits,
optimal workspace and the fixed CPU plan are required.

MPFR SYTRD/HETRD and GEBRD require one GPU and the 512-bit BDSQR arithmetic
plan. SYTRD/HETRD also needs optimal workspace; GEBRD accepts smaller blocks,
but the default is measured with block size 32 only. Measured with 4 threads and one V100, the
GPU is 1.4 to 1.5 times faster than the CPU library at the SYTRD/HETRD
default, 1.3 (real) and 1.8 (complex) times at the GEBRD default, and 2.8
to 4 times at n = 512. The forced minimum of SYTRD/HETRD is 33 (one full
panel and a tail), not 129. No setting enables an unblocked GEBRD. There
is no measurement for 9 or more threads, hence no default.

* V: Xeon Gold 5122 (4 threads) + V100, factor-sweep, solve-thresholds,
  inverse-sweep, resident-defaults and resident-qr. V* orders below 512 are
  estimates from driver timings (POTRF extrapolates L to U). MPFR BDSQR with
  both vector sets is 9 (real) and 13 (complex) times faster than the CPU
  library at n = 64, and already 5 times at n = 32 (4 threads, one V100).
* A: Threadripper 3970X (32 threads) + A100, gate-retune and goal 08b.
* E: estimates, not A100 measurements. Inverses combine A CPU and newer V GPU
  times. Eigen/SVD/QR extrapolate V assuming faster host computation, with
  extra margin for host QR panels.

New few-thread solves require **N** for GETRS or **L** for POTRS/POSV.
Require nrhs ≥ 128 for expansion GETRS/GESV, td CPOTRS and MPFR CGETRS/CPOTRS;
otherwise require nrhs ≥ n. Few-thread automatic fusion also requires the factor
gate; standalone solve overrides do not tune drivers. Rejected drivers call the
public factor and then the CPU solve. Only many-thread MPFR Rgesv retains the
unconditional width gate. MPFR standalone solves retain n and nrhs ≥ 2048 for all orientations
and both thread classes, in addition to any new gates.

V shipped-default / forced ratios at 128 RHS for td and qd R/C GESV were
2.28/3.49 at 1024 and 2.39/3.21 at 512 respectively. Below those orders the
old comparison did not include the new resident factor. Similarly no shipped
resident complex POTRF comparison established a td/qd CPOSV win. RPOSV at 512
won 1.83×/2.12× at full width but lost at 128 RHS (0.67×/0.78×).
MPFR RGETRS/RPOTRS won 1.79×/1.81× at n=nrhs=384. With 128 RHS, MPFR
CGETRS won 5.76× at 128 and CPOTRS 1.41× at 192 (see
[solve-thresholds](../../../benchmark/results/2026/x86_64-pc-linux-gnu-Xeon-Gold-5122-TeslaV100/solve-thresholds/)).
These standalone gains do not establish a fusion win.

Fused Rgesv against resident factor + CPU solve, V, 4 threads, warm medians
(time of factor + CPU solve / time of fusion; above 1 fusion wins):

| type | n | 1 RHS | 16 RHS | 128 RHS | n RHS |
|---|---:|---:|---:|---:|---:|
| dd | 256 | 0.90 | 0.96 | 1.12 | 1.35 |
| dd | 384 | 0.91 | 0.96 | 1.35 | 1.63 |
| dd | 512 | 0.86 | 1.02 | 1.38 | 1.97 |
| td | 1024 | 0.85 | 1.11 | 2.20 | 7.00 |
| qd | 512 | 0.78 | 1.19 | 2.48 | 5.48 |
| MPFR 512 | 1024 | 0.13 | 0.17 | 0.65 | 4.33 |

Hence the width rules above. Complex drivers and many threads were not paired.
To repeat this in a clean environment run
`bash mplapack/optimized/common/test/paired_gesv.sh /path/to/benchmarks >pairs.csv`
with `Rfactor.<backend>_cuda_total` binaries of the same build. In its output
Rgetrf denotes the composed public driver, not the factor alone.

For DD, TD and QD, `<P>_STEQR_CUDA_WAVE` and `<P>_BDSQR_CUDA_WAVE` select
rotation batching independently of dispatch (`1` window, `0` single sweeps).
For both real and complex routines, STEQR defaults to `1` for DD and TD;
BDSQR defaults to `1` for DD only. All other expansion defaults are `0`
for these switches. QD windows are experimental: performance was measured
only at n = 2048 and is unverified at other sizes.
Each active matrix uses two pinned host packets and one device
packet in window mode, sized for 32 sweeps (DD) or 16 (TD/QD). Short batches
still use the single-sweep kernel.

STEQR requires COMPZ=V. Automatic BDSQR needs at least one active matrix and
each nonzero NCVT, NRU, NCC ≥ min(n,64). Existing argument, workspace,
precision, device, memory and disable checks always take precedence.
MPFR rotations preflight packed planes and packets against free device memory
and share half of currently available host memory with concurrent staging in
this library (3 GiB fallback if unknown), subject to BDSQR's optional local
limit. Linux clamps `MemAvailable` or free pages to the least headroom of
visible finite memory cgroups from the process to the mount root. For v2,
`inactive_file` estimates reclaimable cache; v1 uses charged usage without
credit. Unreadable limits are ignored. If the process's memory cgroup cannot
be located (e.g. a mount root containing `..`), availability is unknown and
the fixed 2/3 GiB fallback applies. Outstanding reservations count in full
even if already resident. These checks cannot guarantee allocations
under contention. Resident attempts decline on a pending CUDA error and clear
their own runtime last-error state after cleanup.

## Environment reference

Set overrides before concurrent calls; change them only while dispatch is
quiescent. Per-call environment reads do not synchronize concurrent mutation.
Use `P=MPLAPACK_DD`, `MPLAPACK_TD`, `MPLAPACK_QD` or `MPLAPACK_MPFR`.
Replace `<P>` and `<ROUTINE>` literally; use uppercase MPLAPACK names including
R or C, e.g. `MPLAPACK_DD_RGETRI_CUDA_MIN=192`,
`MPLAPACK_DD_CHETRD_CUDA_MIN=never`, `MPLAPACK_QD_CUNGQR_CUDA_MIN=512`.

1. `<P>_LAPACK_CUDA=0` disables resident LAPACK; existing backend and family
   vetoes still apply (including `<P>_CUDA=0` for MPFR and eigen paths).
2. `<P>_<ROUTINE>_CUDA_MIN` overrides the order; GETRS and POTRS additionally
   accept `<P>_<ROUTINE>_CUDA_MIN_RHS`. Use decimal digits only, `0` for no
   size floor, or `never` to veto this entry. Invalid/overflow values inherit.
3. Family overrides: `<P>_LAPACK_INVERSE_CUDA_MIN` for the four inverses,
   `<P>_LAPACK_DRIVER_CUDA_MIN` for GESV/POSV, `<P>_LAPACK_SOLVE_CUDA_MIN`
   and `<P>_LAPACK_SOLVE_CUDA_MIN_RHS` for GETRS/POTRS. For eigen/SVD/QR use
   `<P>_{STEQR,BDSQR,SYTRD,GEBRD,QR}_CUDA_MIN` (SYTRD includes HETRD, QR
   includes Q generation). Invalid legacy eigen minima decline. The corresponding
   `_CUDA` switches retain `0` disable and `1` explicit mode (minimum 2 for
   rotations; 129 for reductions and QR except MPFR SYTRD/HETRD 33; skips
   BDSQR width).
   At 9+ threads a legacy MPFR family minimum alone cannot enable rotations,
   reductions or QR formation;
   use the switch or an explicit real/complex routine override.
4. `<P>_LAPACK_CUDA_MIN` covers factors, drivers, solves and inverses only.
5. Otherwise use the table. Explicit solve order settings retain the original
   width default (0 for expansions, 2048 MPFR); explicit width replaces that
   or the automatic width. Explicit driver orders bypass automatic composition.

For diagnostics request `<P>_CUDA_VERBOSE=1` (factor/solve/inverse) or the
family `_CUDA_VERBOSE=1` (eigen/SVD/QR). Check the **successful** completion
line on stderr, not a decline or a nested factor trace. Direct bool CUDA
entries return true on publication. No tracing callback is required. The
`{dd,td,qd,mpfr}_cuda_dispatch_hash` CTests compare separate optimized CPU
and CUDA processes and verify automatic and forced completion traces at four threads.
With OpenMP, the corresponding `_many` tests cover the additional nine-thread
boundaries. Build both flavors with tests and Python 3; run on one idle device
with default arithmetic: `ctest -R '_cuda_dispatch_hash(_many)?$' --output-on-failure`.
