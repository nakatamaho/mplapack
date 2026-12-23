// Copyright (c) 2026 Nakata, Maho. BSD-2-Clause (see Rgetrf.cpp).
// BF adapter for the shared reference-order inverse scheduler.
#ifndef MPLAPACK_INVERSE_GPU_COMMON_CUH
#define MPLAPACK_INVERSE_GPU_COMMON_CUH
#include "Rpotrf_gpu_common.cuh"
#include "Rinverse_schedule.h"
namespace mplapack_inverse_gpu {
#if defined(__CUDACC__)
#ifdef MPLAPACK_INVERSE_COMPARE_DEVICE
static bool old_device_schedule=false;
#endif
// Left, no-transpose TRMM. Save the reference temp and the *original*
// nonzero decision before any thread overwrites B (including signed zeros).
template<class E> struct panel_term { E temp; bool active; };
template<class J> __global__ void stage_panel(J j,panel_term<typename J::E> *x) {
    using E=typename J::E;
    long p=long(blockIdx.x)*blockDim.x+threadIdx.x;
    if(p>=j.m*j.n) return;
    E v=j.b[p%j.m+(p/j.m)*j.ld];
    bool active=v!=E(0);
    x[p]={active?j.alpha*v:v,active};
}
template<class J> __global__ void multiply_panel(J j,const panel_term<typename J::E> *panel) {
    using E=typename J::E;
    long p=long(blockIdx.x)*blockDim.x+threadIdx.x;
    if(p>=j.m*j.n) return;
    long r=p%j.m,c=p/j.m;
    auto x=panel+c*j.m;
    E v=x[r].temp;
    if(x[r].active && !j.unit) v=v*j.a[r+r*j.ld];
    // The sweep cannot touch row r before its own diagonal step.
    const long step=j.upper?1:-1,end=j.upper?j.m:-1;
    for(long k=r+step;k!=end;k+=step)
        if(x[k].active) v+=x[k].temp*j.a[r+k*j.ld];
    j.b[r+c*j.ld]=v;
}
// Right, no-transpose TRSM: one row per thread. Keep the current
// destination local through the entire subtraction chain (also for GETRI).
template<class J> __global__ void solve_panel(J j) {
    using E=typename J::E;
    long r=long(blockIdx.x)*blockDim.x+threadIdx.x;
    if(r>=j.m) return;
    const E one(1),zero(0);
    E *b=j.b+r;
    for(long t=0;t<j.n;++t) {
        long c=j.upper?t:j.n-1-t;
        E v=b[c*j.ld];
        if(j.alpha!=one) v=j.alpha*v;
        // Even the lower solve visits previously solved columns ascending.
        for(long k=j.upper?0:c+1;k<(j.upper?c:j.n);++k) {
            E a=j.a[k+c*j.ld];
            if(a!=zero) v=v-a*b[k*j.ld];
        }
        if(!j.unit) v=(one/j.a[c+c*j.ld])*v;
        b[c*j.ld]=v;
    }
}
// TRTI2: snapshot the current column instead of synchronizing on each
// source term. All rows finish before the next column uses their inverse.
template<class E> __global__ void invert_leaf(trti2_leaf_job<E> j) {
    extern __shared__ double column[];
    E *x=reinterpret_cast<E *>(column);
    const E one(1),zero(0);
    const long step=j.upper?1:-1;
    for(long t=0;t<j.n;++t) {
        long c=j.upper?t:j.n-1-t;
        E *b=j.a+c*j.ld;
        if(threadIdx.x==0 && !j.unit) b[c]=one/b[c];
        for(long i=threadIdx.x;i<t;i+=blockDim.x) {
            long r=j.upper?i:j.n-1-i;
            x[r]=b[r];
        }
        __syncthreads();
        for(long i=threadIdx.x;i<t;i+=blockDim.x) {
            long r=j.upper?i:j.n-1-i;
            E v=x[r];
            if(!j.unit && v!=zero) v=v*j.a[r+r*j.ld];
            for(long k=r+step;k!=c;k+=step)
                if(x[k]!=zero) v=v+x[k]*j.a[r+k*j.ld];
            const E ajj=j.unit?-one:-b[c];
            b[r]=ajj==one?v:ajj*v; // Rscal/Cscal skip only the identity.
        }
        __syncthreads();
    }
}
#endif

template<class E> class bf_inverse_launcher : public mplapack_lapack_gpu::chol_schedule {
    mplapack_lapack_gpu::buffer<long> status;
  public:
    static constexpr bool tiled_mm=true;
    static constexpr bool block_leaves=true;
    bf_inverse_launcher() { if(!error) error=status.allocate(1); }
    ~bf_inverse_launcher() { finish(); }
    long *status_data() { return status.data(); }
#if defined(__CUDACC__)
    mplapack_lapack_gpu::buffer<panel_term<E>> panel;
    using chol_schedule::launch_leaf;
    void launch_leaf(trti2_leaf_job<E> j) {
        if(error) return;
#ifdef MPLAPACK_INVERSE_COMPARE_DEVICE
        if(old_device_schedule) return chol_schedule::launch_leaf(j);
#endif
        invert_leaf<<<1,64,j.n*sizeof(E),stream()>>>(j);
        error=cudaGetLastError();
    }
    template<class J> void launch(J j,long units) {
        if(error || units<=0) return;
#ifdef MPLAPACK_INVERSE_COMPARE_DEVICE
        if(old_device_schedule) return chol_schedule::launch(j,units);
#endif
        if(j.op==3 && j.left && j.ta=='N') {
            unsigned blocks=(j.m*j.n+63)/64;
            stage_panel<<<blocks,64,0,stream()>>>(j,panel.data());
            error=cudaGetLastError();
            if(error) return;
            multiply_panel<<<blocks,64,0,stream()>>>(j,panel.data());
        } else if(j.op==4) {
            solve_panel<<<(j.m+31)/32,32,0,stream()>>>(j);
        } else return chol_schedule::launch(j,units);
        error=cudaGetLastError();
    }
#endif
};
template<class Ops,bool Complex> using arithmetic=inverse_arithmetic<
    mplapack_blas_dev::dreal<Ops>,mplapack_blas_dev::dcomplex<mplapack_blas_dev::dreal<Ops>>,Complex>;
template<class Ops,bool Complex> using job=inverse_job<arithmetic<Ops,Complex>>;
template<class Ops,bool Complex> using context=inverse_schedule<arithmetic<Ops,Complex>,bf_inverse_launcher<typename arithmetic<Ops,Complex>::E>>;
}
#endif
