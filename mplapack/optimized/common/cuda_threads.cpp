// Built by the C++ compiler with the library's OpenMP options, not by NVCC.
#include "lapack_cuda_policy.h"
int lapack_cuda::threads() { return host_threads(); }
