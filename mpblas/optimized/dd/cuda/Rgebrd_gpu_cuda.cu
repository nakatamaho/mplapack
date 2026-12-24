#include <cuda_runtime.h>
#include "../../../../mplapack/optimized/gebrd/device.h"
#include "../../common/Rgemm_cuda_ops_common.h"
#include <chrono>
#include <cstring>

namespace dd_brd {
using Ops = mplapack_gemm::dd_ops;
using R = Ops::F;
static_assert(sizeof(R)==16);
using Clock = std::chrono::steady_clock;

// One independent fold per output. Expose product ILP but never split a sum.
template<bool T> __global__ void gemv(int rows,int cols,const R *a,int ld,const R *x,R *y) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i >= (T?cols:rows)) return;
    int end=T?rows:cols;
    R one{{1}}, s{};
    for (int j=0;j<end;j+=4) {
        R p[4];
#pragma unroll
        for (int r=0;r<4;r++) {
            int k=j+r;
            if (k<end) p[r]=T ? Ops::mul(a[k+i*ld],x[k]) : Ops::mul(Ops::mul(one,x[k]),a[i+k*ld]);
        }
#pragma unroll
        for (int r=0;r<4;r++) if (j+r<end) s=Ops::add(s,p[r]);
    }
    y[i]=T?Ops::add(R{},Ops::mul(one,s)):s;
}

// Both calls have nota, beta=1. Scale B before the product (including zero B).
template<bool NT> __global__ void trailing(int m,int n,const R *a,int lda,const R *b,int ldb,R *c,int ldc) {
    int x=threadIdx.x, y=threadIdx.y;
    int i=blockIdx.x*16+x, j=blockIdx.y*16+y;
    __shared__ R left[16][16], right[16][17];
    R s{};
    if (i<m && j<n) s=c[i+j*ldc];
    for (int l=0;l<32;l+=16) {
        if (i<m) left[y][x]=a[i+(l+y)*lda];
        if (j<n) right[x][y]=Ops::mul(Ops::neg(R{{1}}),b[NT?j+(l+x)*ldb:l+x+j*ldb]);
        __syncthreads();
        if (i<m && j<n) {
#pragma unroll 4
            for (int k=0;k<16;k++) s=Ops::add(s,Ops::mul(right[k][y],left[k][x]));
        }
        __syncthreads();
    }
    if (i<m && j<n) c[i+j*ldc]=s;
}

static void check(cudaError_t e) { if (e!=cudaSuccess) throw e; }
struct device {
    int m,n;
    bool profile;
    times &t;
    cudaStream_t stream{};
    R *a=nullptr,*buffer=nullptr;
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
    void copy(R *gpu,void *host,int rows,int cols,bool upload) {
        size_t stride=m*sizeof(R);
        check(cudaMemcpy2DAsync(upload?gpu:host,stride,upload?host:gpu,stride,rows*sizeof(R),cols,
             upload?cudaMemcpyHostToDevice:cudaMemcpyDeviceToHost,stream));
    }
};
void destroy(device *p) { delete p; }
device *create(int m,int n,bool profile,times &t) {
    size_t bytes=sizeof(R)*(m*n+33*(m+n)), free,total;
    check(cudaMemGetInfo(&free,&total));
    if (bytes>free-free/8) throw "capacity";
    auto p=new device{m,n,profile,t};
    try {
        check(cudaStreamCreateWithFlags(&p->stream,cudaStreamNonBlocking));
        check(cudaMalloc(&p->a,bytes));
        check(cudaMallocHost(&p->buffer,sizeof(R)*(m+n)));
        return p;
    } catch (...) { delete p; throw; }
}
void upload(device *p,const void *a) {
    auto start=Clock::now();
    check(cudaMemcpyAsync(p->a,a,sizeof(R)*p->m*p->n,cudaMemcpyHostToDevice,p->stream));
    p->finish(start,p->t.transfers);
}
void download(device *p,int o,bool tail,void *a) {
    auto start=Clock::now();
    int ld=p->m, pos=o*(ld+1);
    auto host=static_cast<char *>(a)+sizeof(R)*pos;
    p->copy(p->a+pos,host,ld-o,tail?p->n-o:32,false);
    if (!tail) p->copy(p->a+pos+32*ld,host+sizeof(R)*32*ld,32,p->n-o-32,false);
    p->finish(start,p->t.transfers);
}
void multiply(device *p,bool trans,int rows,int cols,const void *v,int inc,void *out) {
    auto start=Clock::now();
    int ld=p->m, len=trans?rows:cols, count=trans?cols:rows;
    R *a=p->a+(ld-rows)+(p->n-cols)*ld;
    R *x=p->a+ld*p->n, *y=x+len;
    for (int k=0;k<len;k++) std::memcpy(p->buffer+k,static_cast<const char *>(v)+sizeof(R)*k*inc,sizeof(R));
    check(cudaMemcpyAsync(x,p->buffer,len*sizeof(R),cudaMemcpyHostToDevice,p->stream));
    p->finish(start,p->t.transfers,false);
    int blocks=(count+31)/32;
    if (trans) gemv<true><<<blocks,32,0,p->stream>>>(rows,cols,a,ld,x,y);
    else gemv<false><<<blocks,32,0,p->stream>>>(rows,cols,a,ld,x,y);
    check(cudaGetLastError());
    p->finish(start,p->t.gemv[trans],false);
    p->t.terms[trans]+=rows*cols;
    check(cudaMemcpyAsync(p->buffer,y,count*sizeof(R),cudaMemcpyDeviceToHost,p->stream));
    p->finish(start,p->t.transfers);
    std::memcpy(out,p->buffer,sizeof(R)*count);
}
void update(device *p,int o,const void *matrix,const void *xy) {
    auto start=Clock::now();
    int ld=p->m, m=ld-o-32, n=p->n-o-32, pos=o*(ld+1);
    R *a=p->a+pos, *x=p->a+ld*p->n, *y=x+32*ld;
    // Only the two outside arms of the completed panel are operands. Keep
    // the final reflector one installed through both uploads.
    auto h=static_cast<char *>(const_cast<void *>(matrix))+sizeof(R)*pos;
    p->copy(a+32,h+32*sizeof(R),m,32,true);
    p->copy(a+32*ld,h+32*ld*sizeof(R),32,n,true);
    check(cudaMemcpyAsync(x,xy,32*sizeof(R)*(ld+p->n),cudaMemcpyHostToDevice,p->stream));
    p->finish(start,p->t.transfers);
    dim3 grid((m+15)/16,(n+15)/16), block(16,16);
    R *c=a+32*(ld+1);
    trailing<true><<<grid,block,0,p->stream>>>(m,n,a+32,ld,y+32,p->n,c,ld);
    check(cudaGetLastError());
    trailing<false><<<grid,block,0,p->stream>>>(m,n,x+32,ld,a+32*ld,ld,c,ld);
    check(cudaGetLastError());
    p->finish(start,p->t.updates,false);
}
}
