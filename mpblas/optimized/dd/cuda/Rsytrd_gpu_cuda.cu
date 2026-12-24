#include <cuda_runtime.h>
#define dd_real DeviceDD
#include "dd_real_cuda.h"
#undef dd_real
#include "../../../../mplapack/optimized/sytrd/device.h"
#include <chrono>
#include <cstring>
namespace dd_trd {
using D = DeviceDD;
__device__ D mul(D a,D b){ D c; dd_mul(a,b,c); return c; }
__device__ D add(D a,D b){ D c; dd_add(a,b,c); return c; }

// Only the products are independent. Never reduce even a register group.
template<bool Column,int P>
__device__ D fold(D y,int i,int j,int end,int n,const D *a,const D *x,D one){
    for(; j+P<=end; j+=P){
        D p[P];
        #pragma unroll
        for(int r=0;r<P;r++){
            int k=j+r;
            p[r]=Column ? mul(a[k+i*n],x[k]) : mul(mul(one,x[k]),a[i+k*n]);
        }
        #pragma unroll
        for(int r=0;r<P;r++) y=add(y,p[r]);
    }
    for(;j<end;j++) y=add(y,Column ? mul(a[j+i*n],x[j]) : mul(mul(one,x[j]),a[i+j*n]));
    return y;
}

template<int P>
__global__ void mv(bool upper,int n,int ld,const D *__restrict__ a,const D *__restrict__ x,D *w,D one){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n) return;
    D z={}, diag=mul(mul(one,x[i]),a[i+i*ld]);
    if(upper){
        D s=fold<true,P>(z,i,0,i,ld,a,x,one);
        w[i]=fold<false,P>(add(z,add(diag,mul(one,s))),i,i+1,n,ld,a,x,one);
    }else{
        D y=fold<false,P>(z,i,0,i,ld,a,x,one);
        D s=fold<true,P>(z,i,i+1,n,ld,a,x,one);
        w[i]=add(add(y,diag),mul(one,s));
    }
}

// N, beta=1 specialization of the 16x16 syrk_load/step scheme.
__global__ void update(bool upper,int n,int ld,D *a,const D *v,const D *w,D minus){
    __shared__ D vi[16][17],wi[16][17],vj[16][17],wj[16][17];
    __shared__ bool active[16][17];
    int x=threadIdx.x,y=threadIdx.y,i=16*blockIdx.x+x,j=16*blockIdx.y+y,h=16*blockIdx.y+x;
    if(upper ? blockIdx.x>blockIdx.y : blockIdx.x<blockIdx.y) return;
    bool mine=i<n && j<n && (upper ? i<=j : i>=j);
    D c={};
    if(mine) c=a[i+j*ld];
    for(int l=0;l<32;l+=16){
        int base=(l+y)*ld;
        if(i<n){ vi[y][x]=v[base+i]; wi[y][x]=w[base+i]; }
        if(h<n){
            D b=v[base+h],d=w[base+h];
            // QD equality tests the high limb after subtracting zero.
            if((active[y][x]=add(b,D{{-0.,-0.}}).x[0]!=0 || add(d,D{{-0.,-0.}}).x[0]!=0)){
                vj[y][x]=mul(minus,b); wj[y][x]=mul(minus,d);
            }
        }
        __syncthreads();
        if(mine) for(int k=0;k<16;k++) if(active[k][y])
            c=add(c,add(mul(vi[k][x],wj[k][y]),mul(wi[k][x],vj[k][y])));
        __syncthreads();
    }
    if(mine) a[i+j*ld]=c;
}

using clock_type = std::chrono::steady_clock;
static void check(cudaError_t error) {
    if (error != cudaSuccess) throw error;
}
struct device {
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
void destroy(device *p) { delete p; }
static size_t bytes(int n) { return sizeof(D)*n*(n+66); }
bool fits(int n) {
    size_t avail, total;
    return cudaMemGetInfo(&avail,&total)==cudaSuccess && bytes(n)<=avail-avail/8;
}
device *create(int n, bool upper, bool verbose, const void *matrix, times &t) {
    auto p = new device{n,upper,verbose,t};
    try {
        check(cudaStreamCreateWithFlags(&p->stream,cudaStreamNonBlocking));
        check(cudaMalloc(&p->a,bytes(n)));
        check(cudaMallocHost(&p->buffer,sizeof(D)*n));
        auto start = clock_type::now();
        check(cudaMemcpyAsync(p->a,matrix,sizeof(D)*n*n,cudaMemcpyHostToDevice,p->stream));
        p->finish(start,t.upload);
        return p;
    } catch (...) { delete p; throw; }
}
void download(device *p, int col, int count, void *out) {
    auto start = clock_type::now();
    check(cudaMemcpyAsync(out,p->a+col*p->n,sizeof(D)*p->n*count,cudaMemcpyDeviceToHost,p->stream));
    p->finish(start,p->t.download);
}
void multiply(device *p, int size, const void *v, void *w) {
    int ld=p->n, offset=p->upper ? 0 : ld-size;
    D *x=p->a+ld*(ld+64), *y=x+ld;
    size_t len=sizeof(D)*size;
    auto start=clock_type::now();
    std::memcpy(p->buffer,v,len);
    check(cudaMemcpyAsync(x,p->buffer,len,cudaMemcpyHostToDevice,p->stream));
    p->finish(start,p->t.exchange,false);
    start=clock_type::now();
    mv<4><<<(size+31)/32,32,0,p->stream>>>(p->upper,size,ld,p->a+offset*(ld+1),x,y,D{{1,0}});
    check(cudaGetLastError());
    p->finish(start,p->t.symv,false);
    start=clock_type::now();
    check(cudaMemcpyAsync(p->buffer,y,len,cudaMemcpyDeviceToHost,p->stream));
    check(cudaStreamSynchronize(p->stream));
    std::memcpy(w,p->buffer,len);
    p->finish(start,p->t.exchange,false);
}
void update(device *p, int size, const void *panel, const void *work) {
    int ld=p->n, offset=p->upper ? 0 : ld-size;
    D *v=p->a+ld*ld, *w=v+ld*32;
    auto start=clock_type::now();
    check(cudaMemcpyAsync(v,panel,sizeof(D)*ld*32,cudaMemcpyHostToDevice,p->stream));
    check(cudaMemcpyAsync(w,work,sizeof(D)*ld*32,cudaMemcpyHostToDevice,p->stream));
    // Host restores E immediately on return.
    p->finish(start,p->t.upload);
    start=clock_type::now();
    int tiles=(size+15)/16;
    update<<<dim3(tiles,tiles),dim3(16,16),0,p->stream>>>(p->upper,size,ld,p->a+offset*(ld+1),
        v+offset,w+(p->upper?0:32),D{{-1,0}});
    check(cudaGetLastError());
    p->finish(start,p->t.syr2k,false);
}
} // namespace dd_trd
