#include <cuda_runtime.h>
#include "device.h"
#include "../../../mpblas/optimized/common/Rgemm_cuda_ops_common.h"
#include <chrono>
#include <cstring>
#include <type_traits>
namespace BRD_NS {
using Clock = std::chrono::steady_clock;
using Ops = mplapack_gemm::BRD_OPS;
using R = Ops::F;
struct Z { R re, im; };
static_assert(sizeof(R)==BRD_LIMBS*8 && sizeof(Z)==2*sizeof(R));
template<bool C> using Value = std::conditional_t<C,Z,R>;

__device__ R mul(R a,R b){ return Ops::mul(a,b); }
__device__ R add(R a,R b){ return Ops::add(a,b); }
__device__ R adj(R a){ return a; }
__device__ Z mul(Z a,Z b){
    return {Ops::sub(mul(a.re,b.re),mul(a.im,b.im)),add(mul(a.re,b.im),mul(a.im,b.re))};
}
__device__ Z add(Z a,Z b){ return {add(a.re,b.re),add(a.im,b.im)}; }
__device__ Z adj(Z a){ return {a.re,Ops::neg(a.im)}; }
__device__ R negative_one(R){ return Ops::neg(R{{1}}); }
__device__ Z negative_one(Z){ return {negative_one(R{}),Ops::neg(R{})}; }

// N: SIMD across outputs or scalar reference, same coefficient first.
// T (real) / C (complex): reference column dot, including the epilogue.
// One independent fold per output. Expose product ILP but never split a sum.
template<bool T,class D> __global__ void gemv(int rows,int cols,const D *a,int ld,const D *x,D *y) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i >= (T?cols:rows)) return;
    int end=T?rows:cols;
    D one{}, s{};
    if constexpr (std::is_same_v<D,Z>) one.re.x[0]=1; else one.x[0]=1;
    for (int j=0;j<end;j+=4) {
        D p[4];
#pragma unroll
        for (int r=0;r<4;r++) {
            int k=j+r;
            if (k<end) p[r]=T ? mul(adj(a[k+i*ld]),x[k]) : mul(mul(one,x[k]),a[i+k*ld]);
        }
#pragma unroll
        for (int r=0;r<4;r++) if (j+r<end) s=add(s,p[r]);
    }
    y[i]=T?add(D{},mul(one,s)):s;
}

// NC (real NT) and NN, never CN: both SIMD and reference use temp*A.
// Both calls have nota, beta=1. Scale B before the product (including zero B).
template<bool NT,class D> __global__ void trailing(int m,int n,const D *a,int lda,const D *b,int ldb,D *c,int ldc) {
    int x=threadIdx.x, y=threadIdx.y;
    int i=blockIdx.x*16+x, j=blockIdx.y*16+y;
    __shared__ D left[16][16], right[16][17];
    D s{};
    if (i<m && j<n) s=c[i+j*ldc];
    for (int l=0;l<32;l+=16) {
        if (i<m) left[y][x]=a[i+(l+y)*lda];
        if (j<n) right[x][y]=mul(negative_one(D{}),NT?adj(b[j+(l+x)*ldb]):b[l+x+j*ldb]);
        __syncthreads();
        if (i<m && j<n) {
#pragma unroll 4
            for (int k=0;k<16;k++) s=add(s,mul(right[k][y],left[k][x]));
        }
        __syncthreads();
    }
    if (i<m && j<n) c[i+j*ldc]=s;
}

static void check(cudaError_t e) { if (e!=cudaSuccess) throw e; }
template<bool C> struct device {
    using D=Value<C>;
    int m,n;
    bool profile;
    times &t;
    cudaStream_t stream{};
    D *a=nullptr,*buffer=nullptr;
    ~device() {
        if (stream) cudaStreamSynchronize(stream);
        if (a) cudaFree(a);
        if (buffer) cudaFreeHost(buffer);
        if (stream) cudaStreamDestroy(stream);
    }
    void finish(Clock::time_point &start,double &total,bool wait=true) {
        if (wait || profile) check(cudaStreamSynchronize(stream));
        auto now=Clock::now();
        total+=std::chrono::duration<double>(now-start).count();
        start=now;
    }
    void copy(D *gpu,void *host,int rows,int cols,bool upload) {
        size_t stride=m*sizeof(D);
        check(cudaMemcpy2DAsync(upload?gpu:host,stride,upload?host:gpu,stride,rows*sizeof(D),cols,
             upload?cudaMemcpyHostToDevice:cudaMemcpyDeviceToHost,stream));
    }
};
template<bool C> void destroy(device<C> *p) { delete p; }
template<bool C> device<C> *create(int m,int n,bool profile,times &t) {
    using D=Value<C>;
    size_t bytes=sizeof(D)*(m*n+33*(m+n)), free,total;
    check(cudaMemGetInfo(&free,&total));
    if (bytes>free-free/8) throw "capacity";
    auto p=new device<C>{m,n,profile,t};
    try {
        check(cudaStreamCreateWithFlags(&p->stream,cudaStreamNonBlocking));
        check(cudaMalloc(&p->a,bytes));
        check(cudaMallocHost(&p->buffer,sizeof(D)*(m+n)));
        return p;
    } catch (...) { delete p; throw; }
}
template<bool C> void upload(device<C> *p,const void *a) {
    using D=Value<C>;
    auto start=Clock::now();
    check(cudaMemcpyAsync(p->a,a,sizeof(D)*p->m*p->n,cudaMemcpyHostToDevice,p->stream));
    p->finish(start,p->t.transfers);
}
template<bool C> void download(device<C> *p,int o,bool tail,void *a) {
    using D=Value<C>;
    auto start=Clock::now();
    int ld=p->m, pos=o*(ld+1);
    auto host=static_cast<char *>(a)+sizeof(D)*pos;
    p->copy(p->a+pos,host,ld-o,tail?p->n-o:32,false);
    if (!tail) p->copy(p->a+pos+32*ld,host+sizeof(D)*32*ld,32,p->n-o-32,false);
    p->finish(start,p->t.transfers);
}
template<bool C> void multiply(device<C> *p,bool trans,int rows,int cols,const void *v,int inc,void *out) {
    using D=Value<C>;
    auto start=Clock::now();
    int ld=p->m, len=trans?rows:cols, count=trans?cols:rows;
    D *a=p->a+(ld-rows)+(p->n-cols)*ld;
    D *x=p->a+ld*p->n, *y=x+len;
    for (int k=0;k<len;k++) std::memcpy(p->buffer+k,static_cast<const char *>(v)+sizeof(D)*k*inc,sizeof(D));
    check(cudaMemcpyAsync(x,p->buffer,len*sizeof(D),cudaMemcpyHostToDevice,p->stream));
    p->finish(start,p->t.transfers,false);
    int blocks=(count+31)/32;
    if (trans) gemv<true><<<blocks,32,0,p->stream>>>(rows,cols,a,ld,x,y);
    else gemv<false><<<blocks,32,0,p->stream>>>(rows,cols,a,ld,x,y);
    check(cudaGetLastError());
    p->finish(start,p->t.gemv[trans],false);
    p->t.terms[trans]+=rows*cols;
    check(cudaMemcpyAsync(p->buffer,y,count*sizeof(D),cudaMemcpyDeviceToHost,p->stream));
    p->finish(start,p->t.transfers);
    std::memcpy(out,p->buffer,sizeof(D)*count);
}
template<bool C> void update(device<C> *p,int o,const void *matrix,const void *xy) {
    using D=Value<C>;
    auto start=Clock::now();
    int ld=p->m, m=ld-o-32, n=p->n-o-32, pos=o*(ld+1);
    D *a=p->a+pos, *x=p->a+ld*p->n, *y=x+32*ld;
    // Only the two outside arms of the completed panel are operands. Keep
    // the final reflector one installed through both uploads.
    auto h=static_cast<char *>(const_cast<void *>(matrix))+sizeof(D)*pos;
    p->copy(a+32,h+32*sizeof(D),m,32,true);
    p->copy(a+32*ld,h+32*ld*sizeof(D),32,n,true);
    check(cudaMemcpyAsync(x,xy,32*sizeof(D)*(ld+p->n),cudaMemcpyHostToDevice,p->stream));
    p->finish(start,p->t.transfers);
    dim3 grid((m+15)/16,(n+15)/16), block(16,16);
    D *c=a+32*(ld+1);
    trailing<true><<<grid,block,0,p->stream>>>(m,n,a+32,ld,y+32,p->n,c,ld);
    check(cudaGetLastError());
    trailing<false><<<grid,block,0,p->stream>>>(m,n,x+32,ld,a+32*ld,ld,c,ld);
    check(cudaGetLastError());
    p->finish(start,p->t.updates,false);
}
#define INSTANTIATE(C) \
    template device<C> *create<C>(int,int,bool,times &); \
    template void destroy(device<C> *); \
    template void upload(device<C> *,const void *); \
    template void download(device<C> *,int,bool,void *); \
    template void multiply(device<C> *,bool,int,int,const void *,int,void *); \
    template void update(device<C> *,int,const void *,const void *);
INSTANTIATE(false)
INSTANTIATE(true)
#undef INSTANTIATE
}
