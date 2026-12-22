// Fixed complex GEMM and resident factor rectangles on Volta.
#ifndef MPLAPACK_MPFR_CGEMM_LOCKSTEP_CUDA_H
#define MPLAPACK_MPFR_CGEMM_LOCKSTEP_CUDA_H
#include "Rgemm_tiled_cuda.h"
namespace mplapack_mpfr_cuda {
namespace {
// The shared noinline complex arithmetic uses up to 254 registers on sm_70.
// ptxas rejects a 512-thread caller (128-register limit). Keep one block's
// warps together without changing those callees or capping unrelated jobs.
// Halve KR for two components; retain the real path's precision/shape gates.
template<class V> struct complex_lockstep {
    static constexpr int MR=16,NR=16,KR=4,threads=MR*NR,min_blocks=1;
    struct shared { V a[KR][MR+1],b[KR][NR+1]; };
};
// One column tile per block: wider jobs must use the existing fallback.
template<class V> static bool complex_lockstep_grid_fits(long n) {
    return n<=65535L * complex_lockstep<V>::NR;
}
template<class G,class J> __global__ __launch_bounds__(G::threads,G::min_blocks)
void complex_lockstep_kernel(J j,int *failed) {
    using V=typename J::V;
    static_assert(sizeof(typename G::shared)<=48*1024,"complex Lockstep tiles exceed static shared memory");
    __shared__ __align__(16) unsigned char storage[sizeof(typename G::shared)];
    auto &sh=*reinterpret_cast<typename G::shared*>(storage);
    const int x=threadIdx.x%G::MR,y=threadIdx.x/G::MR;
    const long i=(long)blockIdx.x*G::MR+x,j0=(long)blockIdx.y*G::NR,col=j0+y;
    const bool in=i<j.m && col<j.n;
    V acc;
    if(in) j.init(acc,i,col);
    for(long q=0;q<j.k;q+=G::KR) {
        if(y<G::KR && q+y<j.k) {
            if(i<j.m) sh.a[y][x]=j.left(i,q+y);
            if(x<G::NR && j0+x<j.n) sh.b[y][x]=j.right(q+y,j0+x);
        }
        __syncthreads();
        for(int l=0;l<G::KR && q+l<j.k;++l) {
            V product;
            if(in) product=j.nota ? sh.b[l][y]*sh.a[l][x] : sh.a[l][x]*sh.b[l][y];
            // Even masked lanes must reach every product/add barrier.
            __syncthreads();
            if(in) j.accumulate(acc,product);
        }
        __syncthreads();
    }
    if(in) j.finish(acc,i,col,failed);
}
template<class J> static cudaError_t complex_lockstep_device(J j,cudaStream_t stream,int *failed=nullptr) {
    using G=complex_lockstep<typename J::V>;
    dim3 grid((unsigned)((j.m+G::MR-1)/G::MR),(unsigned)((j.n+G::NR-1)/G::NR));
    complex_lockstep_kernel<G><<<grid,G::threads,0,stream>>>(j,failed);
    return cudaGetLastError();
}
}
}
#endif
