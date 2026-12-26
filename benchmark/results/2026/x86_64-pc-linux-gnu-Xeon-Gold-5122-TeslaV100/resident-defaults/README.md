# GPU-resident eigensolver and SVD phases

Xeon Gold 5122 (4 cores, 4 OpenMP threads), one Tesla V100, `0ca83d80f` (`commit.txt`).
Same CUDA library and CUDA BLAS in both runs. `on` enables resident reduction
and iteration (SYTRD/HETRD and STEQR, or GEBRD and BDSQR) at the minimum
size; `off` disables them. QR stays off in these drivers. Both compute vectors.

Whole-driver speedup at n=512 (`off` seconds / `on` seconds, not the sum of
phase rows):

| type | Rsyev | Cheev | Rgesvd | Cgesvd |
|---|---:|---:|---:|---:|
| dd | 3.69 | 2.50 | 2.67 | 2.69 |
| td | 4.32 | 3.58 | 3.36 | 3.04 |
| qd | 3.46 | 3.58 | 2.32 | 3.34 |
| mpfr512 | 2.15 | 1.93 | — | — |

One warm-up per size, best of 3 through n=320, single timing above.
The time limit stopped qd Cgesvd `off` after n=768, so n=1024 has no pair.
Low-priority compiles (nice 19) ran during part of the sweep. For QR use
[the quiet rerun](../resident-qr/) instead of the QR rows here.

Copy `run.sh` to an empty directory, export `BIN` pointing to the
`Rfactor.<type>_cuda_total` executables (`mpfr` for mpfr512), then run:

```sh
bash run.sh
TYPES=mpfr512 OPS=syev NS='32 64 96 128 192 256 384 512' bash run.sh
```
