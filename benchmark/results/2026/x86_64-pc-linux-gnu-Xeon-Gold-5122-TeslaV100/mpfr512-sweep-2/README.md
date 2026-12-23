# MPFR 512 Rgemm and Rgetrf/Rpotrf on the V100, after 31f12ac2d (Volta lockstep GEMM)

Rgemm kernels and Rgetrf/Rpotrf, on both V100s (see the note at the end). Replaces
the 2026-11-20 results of 282a9955b, which predate the Volta fix and were removed.

## Build on this machine

The V100 needs sm_70 instead of the sm_80/sm_90 the build assumes, and the
HPC SDK keeps cuBLAS and CUPTI outside the CUDA directory, so make was given:

    ML=/opt/nvidia/hpc_sdk/Linux_x86_64/24.11/math_libs/12.6/targets/x86_64-linux
    CU=/opt/nvidia/hpc_sdk/Linux_x86_64/24.11/cuda/12.6
    CP=$CU/extras/CUPTI
    CL="-L$CU/lib64 -L$CP/lib64 -L$ML/lib -Wl,-rpath,$ML/lib -Wl,-rpath,$CU/lib64 -Wl,-rpath,$CP/lib64"
    ./configure ... --enable-mpfr-cuda=yes --with-mpfr-cuda-arch=70 --with-cudatoolkithome=$CU
    make CPPFLAGS="-I$CP/include -I$ML/include" CUDA_CFLAGS="-I$CU/include -I$ML/include" \
         CUDA_LIBS="$CL" CUDA_LDFLAGS="$CL" \
         LDFLAGS="-L$ML/lib -Wl,-rpath,$ML/lib -Wl,-rpath,$CU/lib64 -Wl,-rpath,$CP/lib64" \
         AMPERE_FLAGS="-gencode arch=compute_70,code=sm_70 -m64 -O3" HOPPER_FLAGS="" \
         KERNEL_BENCH_CUDA_ARCH_FLAGS="-gencode arch=compute_70,code=sm_70"

`-I$CP/include` matters: /usr/include has the CUPTI of CUDA 11.5 (API 16,
no CUpti_ActivityKernel9).  The bundled mpc_cuda builds and passes its tests
with CUDA 12.6 for sm_70.


## Note (2026-12-10): these are two-GPU numbers

run.sh did not set `MPLAPACK_MPFR_CUDA_NGPUS`, and the MPFR CUDA library then
uses every visible device (both V100s). The Rgemm sweeps and the Rgetrf /
Rpotrf results here are therefore two-GPU values (getrf n=4096: 9.90 GFLOPS
here vs 9.86 with NGPUS=2 and 6.72 with NGPUS=1 in ../factor-sweep).
One-GPU Rgemm: ../mpfr512-gemm-ngpus1; one-GPU factorizations: ../factor-sweep.
