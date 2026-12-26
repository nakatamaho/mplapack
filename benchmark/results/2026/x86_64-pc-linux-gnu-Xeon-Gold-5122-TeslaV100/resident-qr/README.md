# GPU-resident QR: quiet rerun

Xeon Gold 5122 (4 cores, 4 OpenMP threads), one Tesla V100. This supersedes
QR in [resident-defaults](../resident-defaults/) on a quiet machine and uses
the same programs (`0ca83d80f`, `commit.txt`).

Square QR factorization and explicit formation of Q, n=32 to 1024. Both
runs use CUDA BLAS; only `on` enables resident QR. One warm-up per size,
best of 3 throughout, including the largest sizes.

Speedup (`off` seconds / `on` seconds):

| type | n | Rgeqrf | Cgeqrf | Rorgqr | Cungqr |
|---|---:|---:|---:|---:|---:|
| dd | 256 | 1.24 | 1.34 | 1.26 | 1.40 |
| dd | 1024 | 1.57 | 1.77 | 1.61 | 1.85 |
| td | 256 | 1.13 | 1.14 | 1.13 | 1.12 |
| td | 1024 | 1.20 | 1.31 | 1.20 | 1.34 |
| qd | 256 | 1.07 | 1.13 | 1.08 | 1.14 |
| qd | 1024 | 1.07 | 1.26 | 1.07 | 1.28 |

The largest gains here are for complex dd. These are not speedups over a CPU library.

Copy `run.sh` to an empty directory, export `BIN` pointing to the
`Rfactor.<type>_cuda_total` executables and run `OPS='geqrf orgqr' bash run.sh`.
Without `OPS` the script also runs the eigensolver and SVD.
