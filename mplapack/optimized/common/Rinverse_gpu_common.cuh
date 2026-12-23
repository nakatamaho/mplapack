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
static bool time_lauum=false;
static unsigned batched_calls=0,inplace_calls=0;
enum class destination_fault { none, budget, allocation };
static destination_fault force_destination=destination_fault::none;
// In A/B timings POTRI must pay the same M1b TRTRI cost on both sides.
static bool old_tri() { return old_device_schedule && !time_lauum; }
// Test only: adjacent marks delimit jobs on the inverse stream.
struct lau_timer {
    struct mark { cudaEvent_t e; int op; };
    std::vector<mark> marks;
    bool active=false;
    void record(cudaStream_t stream,int op,int &error) {
        if(!active || error) return;
        marks.push_back({nullptr,op});
        auto &e=marks.back().e;
        error=cudaEventCreate(&e);
        if(!error) error=cudaEventRecord(e,stream);
    }
    void report(int &error) {
        if(!active || error) return;
        double ms[7]={};
        for(size_t i=1;i<marks.size();++i) {
            float t;
            error=cudaEventElapsedTime(&t,marks[i-1].e,marks[i].e);
            if(error) return;
            ms[marks[i].op]+=t;
        }
        std::fprintf(stderr,"LAUUM ms leaf=%g rank=%g trmm=%g gemm=%g\n",ms[2],ms[6],ms[3],ms[5]);
    }
    ~lau_timer() { for(auto m:marks) if(m.e) cudaEventDestroy(m.e); }
};
#endif
// One CTA per diagonal copy. Off-panel work never reads these writes.
// Fixed valid arguments: no shared info slot needed, even for complex.
template<class R,class E> __global__ void lau_leaves(bool upper,long n,long nb,const E *src,E *dst) {
    const long s=blockIdx.x*nb,b=nb<n-s?nb:n-s;
    E *a=dst+s+s*n;
    for(long p=threadIdx.x;p<b*b;p+=blockDim.x) {
        long i=p%b,j=p/b;
        if(upper?i<=j:i>=j) a[i+j*n]=src[s+i+(s+j)*n];
    }
    __syncthreads();
    if constexpr(std::is_same<R,E>::value) {
        extern __shared__ double scratch[];
        lauu2_leaf_job<E>{a,n,b,upper}.block_run(threadIdx.x,blockDim.x,reinterpret_cast<E*>(scratch));
    } else {
        // Clauu2_dev: split only independent GEMV outputs. Conjugate
        // and restore X (upper) or Y (lower) around each GEMV.
        const long dx=upper?n:1,dy=upper?1:n;
        for(long i=0;i<b;++i) {
            E *d=a+i+i*n,*y=d-i*dy;
            const R beta=d->real();
            __syncthreads();
            long k=b-i-1;
            if(!k) {
                if(!threadIdx.x) CRscal_dev<R,E>(i+1,beta,y,dy);
                return;
            }
            E *x=d+dx;
            if(!threadIdx.x) {
                *d=beta*beta+Cdotc_dev<R,E>(k,x,dx,x,dx).real();
                Clacgv_dev<R,E>(upper?k:i,upper?x:y,upper?dx:dy);
            }
            __syncthreads();
            for(long r=threadIdx.x;r<i;r+=blockDim.x)
                Cgemv_dev<R,E>(upper?"N":"C",upper?1:k,upper?k:1,E(1),a+(i+1)*dx+r*dy,n,x,dx,E(beta),y+r*dy,dy);
            __syncthreads();
            if(!threadIdx.x) Clacgv_dev<R,E>(upper?k:i,upper?x:y,upper?dx:dy);
            __syncthreads();
        }
    }
}

template<class R,class E> __device__ E lau_adj(E x) {
    if constexpr(std::is_same<R,E>::value) return x;
    else return conj(x);
}
// Tile coordinates (prior index, panel index); transpose stores for L.
// The upper right-side sweep scales the destination before later sources
// propagate. The lower left-side dot scales only after its last term.
template<class R,class E> __global__ void lau_trmm(bool upper,long n,long nb,const E *a,E *out) {
    long s=blockIdx.z*nb,end=s+nb<n?s+nb:n;
    long r=blockIdx.x*8+threadIdx.x,j=s+blockIdx.y*8+threadIdx.y;
    if(r>=s || j>=end) return;
    const E one(1),diag=lau_adj<R>(a[j+j*n]);
    if(upper) {
        E v=a[r+j*n],scale=one*diag;
        if(scale!=one) v=scale*v;
        for(long k=j+1;k<end;++k) {
            E x=a[j+k*n];
            if(x!=E(0)) v+=(one*lau_adj<R>(x))*a[r+k*n];
        }
        out[r+j*n]=v;
    } else {
        E v=a[j+r*n]*diag;
        for(long k=j+1;k<end;++k) v+=lau_adj<R>(a[k+j*n])*a[k+r*n];
        out[j+r*n]=one*v;
    }
}
// Rank and GEMM share the same tail but NOT the same scalar type or
// zero policy. Upper accumulates into C, lower forms a distinct dot.
template<bool Rank,class R,class E> __global__ void lau_tail(bool upper,long n,long nb,const E *a,E *out) {
    using Scale=typename std::conditional<Rank,R,E>::type;
    constexpr bool herm=Rank && !std::is_same<R,E>::value;
    long s=blockIdx.z*nb,start=s+nb;
    long r=(Rank?s:0)+blockIdx.x*8+threadIdx.x,j=s+blockIdx.y*8+threadIdx.y;
    if(start>=n || j>=start || (Rank?r>j:r>=s)) return;
    const Scale one(1);
    E &c=out[upper?r+j*n:j+r*n];
    if(upper) {
        E v=c;
        if constexpr(herm) if(r==j) v=c.real();
        for(long k=start;k<n;++k) {
            E x=a[j+k*n];
            if(Rank && x==E(0)) continue;
            E term=(one*lau_adj<R>(x))*a[r+k*n];
            if constexpr(herm) if(r==j) { v=v.real()+term.real(); continue; }
            v+=term;
        }
        c=v;
    } else {
        if constexpr(herm) if(r==j) {
            R sum(0);
            for(long k=start;k<n;++k) sum+=(conj(a[k+j*n])*a[k+j*n]).real();
            c=one*sum+one*c.real();
            return;
        }
        E sum(0);
        for(long k=start;k<n;++k) sum+=lau_adj<R>(a[k+j*n])*a[k+r*n];
        c=one*sum+one*c;
    }
}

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
#ifdef MPLAPACK_INVERSE_COMPARE_DEVICE
    lau_timer timer;
    void launch_leaf(lauu2_leaf_job<E> j) {
        chol_schedule::launch_leaf(j);
        timer.record(stream(),2,error);
    }
#endif
    void lau_mark(int op) {
        error=cudaGetLastError();
#ifdef MPLAPACK_INVERSE_COMPARE_DEVICE
        timer.record(stream(),op,error);
#endif
    }
    template<class R> void batched_lauum(bool upper,long n,long nb,const E *a,E *out) {
        if(error) return;
        unsigned p=(n+nb-1)/nb,t=(nb+7)/8;
        dim3 tile(8,8),off((n+7)/8,t,p);
        lau_leaves<R><<<p,64,nb*sizeof(R),stream()>>>(upper,n,nb,a,out);
        lau_mark(2); if(error) return;
        lau_tail<true,R><<<dim3(t,t,p),tile,0,stream()>>>(upper,n,nb,a,out);
        lau_mark(6); if(error) return;
        lau_trmm<R><<<off,tile,0,stream()>>>(upper,n,nb,a,out);
        lau_mark(3); if(error) return;
        lau_tail<false,R><<<off,tile,0,stream()>>>(upper,n,nb,a,out);
        lau_mark(5);
#ifdef MPLAPACK_INVERSE_COMPARE_DEVICE
        if(!error) ++batched_calls;
#endif
    }
    void launch_leaf(trti2_leaf_job<E> j) {
        if(error) return;
#ifdef MPLAPACK_INVERSE_COMPARE_DEVICE
        if(old_tri()) return chol_schedule::launch_leaf(j);
#endif
        invert_leaf<<<1,64,j.n*sizeof(E),stream()>>>(j);
        error=cudaGetLastError();
    }
    template<class J> void launch(J j,long units) {
        if(error || units<=0) return;
#ifdef MPLAPACK_INVERSE_COMPARE_DEVICE
        if(old_tri() || (old_device_schedule && timer.active)) {
            chol_schedule::launch(j,units);
            timer.record(stream(),j.op,error);
            return;
        }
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
