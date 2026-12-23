# LAUUM and POTRI on one V100 after M8 step 1 #122 (2026-12-23)

One Tesla V100-PCIE-32GB (sm_70, driver and clocks in `gpu-info.txt`) and a Xeon
Gold 5122 (4 cores). The GPU libraries were relinked with the M8 step 1 object
(see `commit.txt`).

Whole calls through the GPU entries, 169 sizes through n=2048. This sweep
measures the two-dense-matrix path for batched LAUUM, including inside POTRI,
not the in-place fallback. A monitor sampling every 10 s saw no other GPU job. `run.sh` holds the
settings and `run.log` records the load and GPU process count at the start
and end of each set.

GFLOPS at n=2048, one GPU:

| type | R lauum | R potri | C lauum | C potri |
|---|---|---|---|---|
| dd | 34.10 | 33.18 | 63.81 | 60.90 |
| td | 20.72 | 18.33 | 32.14 | 27.53 |
| qd | 13.12 | 10.97 | 18.72 | 14.67 |

Last size where the CPU (`../inverse-sweep/*_cpu.csv`) was at least as fast,
matching whole-call seconds by n. As in #118, the default is the next multiple
of 64 strictly above that size:

| type | R lauum | R potri | C lauum | C potri |
|---|---|---|---|---|
| dd | 104 | 169 | 91 | 104 |
| td | 65 | 130 | 64 | 64 |
| qd | 64 | 104 | 64 | 64 |
