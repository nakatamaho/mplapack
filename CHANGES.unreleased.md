# MPLAPACK – unreleased changes

## BLAS

The blocked CPU kernels for SYRK, SYR2K, HERK, HER2K, HEMM, TRMM and TRSM no longer read the unstored triangle or an implicit unit diagonal.

## Eigenvalue solvers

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
