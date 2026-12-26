#include <cuda_runtime.h>
#include "device.h"
#include "../../../mpblas/optimized/common/Rgemm_cuda_ops_common.h"
#include <chrono>
#include <cstring>
#include <type_traits>
namespace TRD_NS {
using Ops = mplapack_gemm::TRD_OPS;
using R = Ops::F;
struct Z { R re, im; };
static_assert(sizeof(R)==TRD_LIMBS*8 && sizeof(Z)==2*sizeof(R));
template<bool C> using Value = std::conditional_t<C,Z,R>;

__device__ R mul(R a,R b){ return Ops::mul(a,b); }
__device__ R add(R a,R b){ return Ops::add(a,b); }
__device__ R adj(R a){ return a; }
__device__ R diagonal(R a){ return a; }
__device__ bool zero(R a){
#if TRD_LIMBS == 4
    // libQD3 comparison_eq: renormalize the BF difference before is_zero.
    // td_renorm has the same four-input sweep and high-limb corrections
    // as qd::renorm; only the discarded lower limbs differ.
    if(Ops::is_nan(a) || MPLAPACK_GEMM_ISINF(a.x[0])) return false;
    R d=Ops::sub(a,R{});
    mplapack_gemm::td_renorm(d.x[0],d.x[1],d.x[2],d.x[3]);
    return Ops::is_zero(d);
#else
    return Ops::eq(a,R{});
#endif
}
__device__ Z mul(Z a,Z b){
    return {Ops::sub(mul(a.re,b.re),mul(a.im,b.im)),add(mul(a.re,b.im),mul(a.im,b.re))};
}
__device__ Z add(Z a,Z b){ return {add(a.re,b.re),add(a.im,b.im)}; }
__device__ Z adj(Z a){ return {a.re,Ops::neg(a.im)}; }
__device__ Z diagonal(Z a){ return {a.re,{}}; }
__device__ bool zero(Z a){ return zero(a.re) && zero(a.im); }

// Chemv's complex * real calls Real::operator*=, not binary operator*.
__device__ R scale(R a,R b){
#if TRD_LIMBS == 2
    double e,lo;
    double hi=mplapack_gemm::two_prod(a.x[0],b.x[0],e);
    e+=b.x[1]*a.x[0]+b.x[0]*a.x[1];
    hi=mplapack_gemm::quick_two_sum(hi,e,lo);
    return R{{hi,lo}};
#else
    return mul(a,b);
#endif
}
__device__ R diag_product(R a,R b){ return mul(a,b); }
__device__ Z diag_product(Z a,Z b){ return {scale(a.re,b.re),scale(a.im,b.re)}; }

// Only the products are independent. Never reduce even a register group.
template<bool Column,int P,class D>
__device__ D fold(D y,int i,int j,int end,int n,const D *a,const D *x,D one){
    for(; j+P<=end; j+=P){
        D p[P];
        #pragma unroll
        for(int r=0;r<P;r++){
            int k=j+r;
            p[r]=Column ? mul(adj(a[k+i*n]),x[k]) : mul(mul(one,x[k]),a[i+k*n]);
        }
        #pragma unroll
        for(int r=0;r<P;r++) y=add(y,p[r]);
    }
    for(;j<end;j++) y=add(y,Column ? mul(adj(a[j+i*n]),x[j]) : mul(mul(one,x[j]),a[i+j*n]));
    return y;
}

// Chemv_rows and reference Chemv have the same two folds per output.
// U adds the grouped diagonal and column sum; L adds them separately.
template<int P,class D>
__global__ void mv(bool upper,int n,int ld,const D *__restrict__ a,const D *__restrict__ x,D *w,D one){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n) return;
    D z={}, diag=diag_product(mul(one,x[i]),a[i+i*ld]);
    if(upper){
        D s=fold<true,P>(z,i,0,i,ld,a,x,one);
        w[i]=fold<false,P>(add(z,add(diag,mul(one,s))),i,i+1,n,ld,a,x,one);
    }else{
        D y=fold<false,P>(z,i,0,i,ld,a,x,one);
        D s=fold<true,P>(z,i,i+1,n,ld,a,x,one);
        w[i]=add(add(y,diag),mul(one,s));
    }
}

// N, beta=1. Smaller shared tiles for wider values; still fold all 32
// terms in increasing order, projecting HER2K diagonals even on all skips.
template<int B,class D>
__global__ void update(bool upper,int n,int ld,D *a,const D *v,const D *w,D minus){
    __shared__ D vi[B][B+1],wi[B][B+1],vj[B][B+1],wj[B][B+1];
    __shared__ bool active[B][B+1];
    int x=threadIdx.x,y=threadIdx.y,i=B*blockIdx.x+x,j=B*blockIdx.y+y,h=B*blockIdx.y+x;
    if(upper ? blockIdx.x>blockIdx.y : blockIdx.x<blockIdx.y) return;
    bool mine=i<n && j<n && (upper ? i<=j : i>=j);
    D c={};
    if(mine) c=i==j ? diagonal(a[i+j*ld]) : a[i+j*ld];
    for(int l=0;l<32;l+=B){
        int base=(l+y)*ld;
        if(i<n){ vi[y][x]=v[base+i]; wi[y][x]=w[base+i]; }
        if(h<n){
            D b=v[base+h],d=w[base+h];
            active[y][x]=!zero(b) || !zero(d);
            if(active[y][x]){
                vj[y][x]=adj(mul(minus,b)); wj[y][x]=mul(minus,adj(d));
            }
        }
        __syncthreads();
        if(mine) for(int k=0;k<B;k++) if(active[k][y]) {
            D term=add(mul(vi[k][x],wj[k][y]),mul(wi[k][x],vj[k][y]));
            c=add(c,i==j ? diagonal(term) : term);
        }
        __syncthreads();
    }
    if(mine) a[i+j*ld]=c;
}

using clock_type = std::chrono::steady_clock;
static void check(cudaError_t error) {
    if (error != cudaSuccess) throw error;
}
template<bool C> struct device {
    using D=Value<C>;
    int n;
    bool upper, verbose;
    times &t;
    cudaStream_t stream = nullptr;
    D *a = nullptr, *buffer = nullptr;
    void finish(clock_type::time_point start, double &elapsed, bool wait = true) {
        if (wait || verbose) check(cudaStreamSynchronize(stream));
        elapsed += std::chrono::duration<double>(clock_type::now()-start).count();
    }
    ~device() {
        if (stream) cudaStreamSynchronize(stream);
        if (a) cudaFree(a);
        if (buffer) cudaFreeHost(buffer);
        if (stream) cudaStreamDestroy(stream);
    }
};
template<bool C> void destroy(device<C> *p) { delete p; }
template<bool C> static size_t bytes(int n) { return sizeof(Value<C>)*n*(n+66); }
template<bool C> bool fits(int n) {
    size_t avail, total;
    return cudaMemGetInfo(&avail,&total)==cudaSuccess && bytes<C>(n)<=avail-avail/8;
}
template<bool C> device<C> *create(int n, bool upper, bool verbose, times &t) {
    using D=Value<C>;
    auto p = new device<C>{n,upper,verbose,t};
    try {
        check(cudaStreamCreateWithFlags(&p->stream,cudaStreamNonBlocking));
        check(cudaMalloc(&p->a,bytes<C>(n)));
        check(cudaMallocHost(&p->buffer,sizeof(D)*n));
        return p;
    } catch (...) { delete p; throw; }
}
template<bool C> void upload(device<C> *p, const void *matrix) {
    auto start = clock_type::now();
    check(cudaMemcpyAsync(p->a,matrix,sizeof(Value<C>)*p->n*p->n,cudaMemcpyHostToDevice,p->stream));
    p->finish(start,p->t.upload);
}
template<bool C> void download(device<C> *p, int col, int count, void *out) {
    using D=Value<C>;
    auto start = clock_type::now();
    check(cudaMemcpyAsync(out,p->a+col*p->n,sizeof(D)*p->n*count,cudaMemcpyDeviceToHost,p->stream));
    p->finish(start,p->t.download);
}
template<bool C> void multiply(device<C> *p, int size, const void *v, void *w) {
    using D=Value<C>;
    int ld=p->n, offset=p->upper ? 0 : ld-size;
    D *x=p->a+ld*(ld+64), *y=x+ld;
    size_t len=sizeof(D)*size;
    auto start=clock_type::now();
    std::memcpy(p->buffer,v,len);
    check(cudaMemcpyAsync(x,p->buffer,len,cudaMemcpyHostToDevice,p->stream));
    p->finish(start,p->t.exchange,false);
    start=clock_type::now();
    D one{};
    if constexpr(C) one.re.x[0]=1; else one.x[0]=1;
    mv<sizeof(D)==16?4:1><<<(size+31)/32,32,0,p->stream>>>(p->upper,size,ld,p->a+offset*(ld+1),x,y,one);
    check(cudaGetLastError());
    p->finish(start,p->t.symv,false);
    start=clock_type::now();
    check(cudaMemcpyAsync(p->buffer,y,len,cudaMemcpyDeviceToHost,p->stream));
    check(cudaStreamSynchronize(p->stream));
    std::memcpy(w,p->buffer,len);
    p->finish(start,p->t.exchange,false);
}
template<bool C> void update(device<C> *p, int size, const void *panel, const void *work) {
    using D=Value<C>;
    int ld=p->n, offset=p->upper ? 0 : ld-size;
    D *v=p->a+ld*ld, *w=v+ld*32;
    auto start=clock_type::now();
    check(cudaMemcpyAsync(v,panel,sizeof(D)*ld*32,cudaMemcpyHostToDevice,p->stream));
    check(cudaMemcpyAsync(w,work,sizeof(D)*ld*32,cudaMemcpyHostToDevice,p->stream));
    // Host restores E immediately on return.
    p->finish(start,p->t.upload);
    start=clock_type::now();
    D minus{};
    if constexpr(C) minus={Ops::neg(R{{1}}),Ops::neg(R{})}; // -cone
    else minus=Ops::neg(R{{1}});
    constexpr int B=sizeof(D)>32?8:16;
    int tiles=(size+B-1)/B;
    update<B><<<dim3(tiles,tiles),dim3(B,B),0,p->stream>>>(p->upper,size,ld,p->a+offset*(ld+1),
        v+offset,w+(p->upper?0:32),minus);
    check(cudaGetLastError());
    p->finish(start,p->t.syr2k,false);
}
#define TRD_INSTANTIATE(C) \
    template bool fits<C>(int); \
    template device<C> *create<C>(int,bool,bool,times &); \
    template void upload(device<C> *,const void *); \
    template void destroy(device<C> *); \
    template void download(device<C> *,int,int,void *); \
    template void multiply(device<C> *,int,const void *,void *); \
    template void update(device<C> *,int,const void *,const void *);
TRD_INSTANTIATE(false)
TRD_INSTANTIATE(true)
#undef TRD_INSTANTIATE
}
