# Calibrating CUDA LAPACK dispatch

Run on an idle machine with the CPU placement, GPU and OpenMP thread count you
will use. Start in a clean shell (in particular, without a previous profile).
The library never runs calibration and never reads a profile itself.

```sh
mplapack_cuda_calibrate --types dd,td --routines getrf,potrf,getri \
    --threads 4 --device 0 --quick --output cuda-4t.sh
cat cuda-4t.sh
# Set threads and visibility separately, before starting your application.
export OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE CUDA_VISIBLE_DEVICES=0
. ./cuda-4t.sh
```

**Use one file per thread count.** Explicit exports remain in force even after
`omp_set_num_threads`. Use a subshell to limit their lifetime, a fresh shell to
switch profiles, or `unset MPLAPACK_DD_RGETRF_CUDA_MIN` etc. to undo them.
Sourcing another file will not remove previous exports it does not mention.
Profiles do not change visibility, threads or enable switches. Retest after
changing the hardware, build, affinity or other dispatch settings.

## Installation and options

Normal CMake or Automake installation of an expansion CUDA library installs
`bin/mplapack_cuda_calibrate` and the corresponding private `calibrate_dd`,
`calibrate_td` or `calibrate_qd` in `libexec/mplapack`. No benchmark build,
OpenBLAS or Python packages required. Use Python 3.7+ on a POSIX host. For
nonstandard install directories or the build tree, pass `--worker-dir DIR`
pointing at the worker executables. The dynamic loader must find the matching
libraries. Python handles search, timeouts and publication; separate C++ workers
keep incompatible backend types apart and share deterministic inputs with
Rfactor without parsing its best-time reports.

- `--types dd,td,qd` selects installed backends (default `dd`). `--threads` defaults
  to 1. `--device` selects one CUDA ordinal or UUID (first visible by default;
  use an actual entry of `CUDA_VISIBLE_DEVICES`, not a renumbered ordinal).
  Each worker sees only that device and uses `MPLAPACK_<TYPE>_CUDA_NGPUS=1`.
- `--routines` accepts comma-separated families (both domains) or individual
  public names, e.g. `rgetrf,cpotrf,chetrd,cungqr`. Default: `getrf,potrf,trtri,`
  `lauum,getri,potri,geqrf,orgqr,sytrd,gebrd,steqr,bdsqr`. `orgqr` includes
  Cungqr; `sytrd` includes Chetrd. No MPFR, BLAS, multi-device, solve or driver
  tuning yet. In particular there is no extrapolation from square to skinny RHS.
- `--max-n` and `--budget` (seconds per backend and public name) default to
  2048 and 120, or 512 and 30 with `--quick`. Explicit values override these
  limits. Quick uses 32, 64, 128, 256, 512 before refinement. It can miss
  reversals. If the GPU loses at every size it measures through 512 it writes
  1024, and the full grid may find a better value. Start with `--types dd --routines getrf,potrf` (four
  targets, up to two minutes of measurement). All 72 quick targets can still
  take 36 minutes plus probes and overhead. Each batch starts a fresh process
  and CUDA context; the budget includes startup, retries and verification.
- Without `--output PATH`, shell text goes to stdout. Progress is on stderr.
  Use `--output` for atomic publication (requires hard links for no-clobber).
  Existing paths, including dangling links, require `--force`; even then only
  a complete sweep may replace them. Shell `>` truncates before startup.

## Environment and recovery

The driver clears known LAPACK routine, family, common and RHS minima and
`_VERBOSE`, `_TRACE`, `_DEBUG` diagnostics. It preserves and records BLAS minima
such as `MPLAPACK_DD_BLAS_CUDA_MIN` and `MPLAPACK_DD_CUDA_MIN_MNK`.
For requested backends, unset `..._CUDA=0`,
`..._LAPACK_CUDA=0` and family disables before starting; these are rejected.
Explicit QR/reduction/rotation CUDA modes are removed. Other MPLAPACK settings
(including CPU/BLAS controls) and OpenMP placement are preserved. Inspect
`worker` comments for effective MPLAPACK, OMP, GOMP and KMP values before
sharing a profile or using it with a different environment. They are not exports.

The worker probes OpenMP maximum, team size and thread limit (20 s startup
limit); a mismatch fails, including requests above one without OpenMP. Linux
`affinity` lists the union of team CPU masks. A narrower mask fails; unknown
placement warns. Counts refer to logical CPUs, not physical cores or quotas.
On Linux the driver checks for contention at startup and around each batch:
`/proc/stat` user, nice and system time on the team mask minus driver and
reaped worker CPU time. More than 25% of one CPU plus two clock ticks is
considered busy. This is approximate: short bursts can escape detection,
particularly if worker threads also run outside the probed mask. Other OSes
or unknown masks warn instead. `--allow-cpu-load` explicitly disables the
CPU check and records a warning in the profile. Results can be badly biased
by even one busy CPU with active OpenMP waiting.

`nvidia-smi` checks compute PIDs before launch and after worker exit, not
utilization history. Missing `nvidia-smi` warns; failed queries abort.
Snapshots cannot guarantee exclusivity. Busy startup checks (250 ms) and
contaminated batches get two retries one second apart, then no recommendation
for that backend or target, respectively.

Exit 0 can mean **no exports**: budget exhaustion, load and insufficient
evidence omit targets. New files can be partial. Worker, numerical, probe or
publication failure returns nonzero. A hard measurement failure stops the
sweep; Ctrl-C during measurement exits 130. In either case, or if replacement
is refused for an incomplete sweep, completed assignments and comments go to
stdout instead of the destination. Capture with `--output new.sh >recovery.sh`
using a separate fresh recovery path. There is no checkpoint/resume.

## Reading a profile

For example, `export MPLAPACK_DD_RGETRF_CUDA_MIN=256` means allow resident
real DD GETRF at `min(m,n) >= 256` (illustrative only). GEBRD also uses the
smaller dimension, QR uses reflector count, other measured gates use order n.
`0` removes the size gate; `never` disables that routine's resident path even
above the explored range. Neither setting controls subordinate BLAS. Explicit
routine settings override family minima, common minima and thread-dependent
defaults, but not disables, argument, algorithm or resource checks. See
[dispatch policy](../mplapack/optimized/common/CUDA_DEFAULTS.md).

Each point uses square inputs, lower storage where applicable, prepared
synthetic inverse inputs (GETRI: unit L with small multipliers, dominant U,
identity pivots), STEQR(V), and upper BDSQR with VT only. Reductions
and QR are standalone calls, not timings of entire eigen/SVD drivers. The
worker warms up both public paths in the same CUDA library, changing just the
target minimum (`never` versus `0`). Accepted subordinate settings are passed
on. `ON only:` quotes the target's successful CUDA diagnostic, required on the
ON warmup and ON recheck after timing and forbidden on both OFF checks.
Two ON declines give no evidence; a change is a failure. Diagnostics are off
during timed calls, so a transient fallback confined to timing can escape
detection. Input restoration and bitwise comparisons are outside timing,
synchronization inside. GETRF/POTRF also check sampled entries of PA=LU or
A=LL* on the reference (absolute tolerance n × 10⁻²⁴). Other routines check
equivalence only. Nonzero INFO, nonfinite or differing outputs and runtime
failures abort the sweep.

The driver alternates call order, takes the median of three paired OFF/ON
ratios (seven near close or uncertain decisions). A median ≥1.03 wins or
≤0.97 loses if all but at most one pair agree on the side of 1. Spread alone
does not veto a decision. It doubles from 32 with intermediate sizes outside
quick mode (32, 48, 64, 96, ...), rechecks reversals,
requires a final winning streak spanning at least 25% growth and bisects toward
the crossover. Extra checks above the refined gate must win. Only losses at
five or more verified grid sizes through the maximum (at least 512) and all
intervening midpoints yield twice the maximum: the GPU then starts at the next
size of the grid, which was not measured. The program never writes `never`; use
it by hand if you know that a path always loses. Finite sampling can miss narrow
reversals, so inspect the curve in the log.

CPU tests: `python3 benchmark/test_calibrate.py`. With CMake tests and DD CUDA
built, run `ctest -R cuda_calibrate --output-on-failure` in the build tree.
