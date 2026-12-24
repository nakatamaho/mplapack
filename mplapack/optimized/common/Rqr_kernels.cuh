// Resident left/forward/columnwise LARFB for real and complex QR.
#include "../../../mpblas/optimized/common/Rgemm_cuda_common.cuh"
#include "Rqr_device.h"
#include <chrono>
#include <cstring>

namespace mplapack_qr {
namespace {
using namespace mplapack_gemm;
using Base = QR_OPS;
using R = Base::F;
struct Z { R re, im; };
static_assert(sizeof(R)==QR_LIMBS*8 && sizeof(Z)==2*sizeof(R));

struct RealOps : Base {
    static constexpr bool complex = false;
    static __device__ R adj(R x) { return x; }
    static __device__ bool equal(R a, R b) {
#if QR_LIMBS == 4
        // libQD3 comparison_eq renormalizes the difference before testing
        // its high limb. td_renorm has the same four-input high corrections.
        if (is_nan(a) || is_nan(b) || MPLAPACK_GEMM_ISINF(a.x[0]) || MPLAPACK_GEMM_ISINF(b.x[0])) return eq(a,b);
        R d = sub(a,b);
        td_renorm(d.x[0],d.x[1],d.x[2],d.x[3]);
        return is_zero(d);
#else
        return eq(a,b);
#endif
    }
};
struct ComplexOps {
    static constexpr bool complex = true;
    using F = Z;
    static __device__ Z neg(Z a) { return {Base::neg(a.re),Base::neg(a.im)}; }
    static __host__ __device__ Z from_d(double a) { return {Base::from_d(a),{}}; }
    static __device__ Z adj(Z a) { return {a.re,Base::neg(a.im)}; }
    static __device__ bool equal(Z a,Z b) { return RealOps::equal(a.re,b.re) && RealOps::equal(a.im,b.im); }
    static __device__ Z add(Z a,Z b) { return {Base::add(a.re,b.re),Base::add(a.im,b.im)}; }
    static __device__ Z sub(Z a,Z b) { return {Base::sub(a.re,b.re),Base::sub(a.im,b.im)}; }
    static __device__ Z mul(Z a,Z b) {
        return {Base::sub(Base::mul(a.re,b.re),Base::mul(a.im,b.im)),
                Base::add(Base::mul(a.re,b.im),Base::mul(a.im,b.re))};
    }
};

// A thread owns one W entry. Follow Rblas_lanes_common.h, l3_trmm,
// right-side branches. Only lower-transposed traverses k backwards.
template<bool upper, bool trans, class D, class F>
__global__ void right(long n, long b, const F *a, long ld, const F *src, F *dst) {
    long i = blockIdx.x * blockDim.x + threadIdx.x, j = blockIdx.y;
    if (i >= n) return;
    F one = D::from_d(1), scale = one;
    if (upper) scale = D::mul(one, trans ? D::adj(a[j + j*ld]) : a[j + j*ld]);
    F x = src[i + j*n];
    if (!trans || (upper && !D::equal(scale,one))) x = D::mul(scale, x);
    const long first = upper == trans ? j+1 : 0, end = upper == trans ? b : j;
    for (long p = first; p < end; ++p) {
        long k = !upper && trans ? j-1-p : p;
        F v = trans ? a[j + k*ld] : a[k + j*ld];
        // CPU TRMM compares by subtraction, including the low limb.
        if (!D::equal(v, D::from_d(0)))
            x = D::add(x, D::mul(D::mul(one, trans ? D::adj(v) : v), src[i + k*n]));
    }
    dst[i + j*n] = x;
}

template<class D, class F>
__global__ void transpose_top(long n, long ld, F *c, F *w, bool subtract) {
    long i = blockIdx.x * blockDim.x + threadIdx.x, j = blockIdx.y;
    if (i >= n) return;
    if (subtract) c[j+i*ld] = D::sub(c[j+i*ld], D::adj(w[i+j*n]));
    else w[i+j*n] = D::adj(c[j+i*ld]);
}

// TN/CN skinny dot: transpose C in shared memory to coalesce both reads.
// Never split the reduction, even when there are very few columns.
template<class D, class F>
__global__ void cross(bool simd, long h, long n, long ld, const F *c, const F *v, F *w, long b) {
    __shared__ F ct[16][17], vt[16][17];
    int x = threadIdx.x, y = threadIdx.y;
    long base = blockIdx.x*16, i = base+x, j = blockIdx.y*16+y;
    F sum = D::from_d(0);
    for (long l = 0; l < h; l += 16) {
        if (l+x < h) {
            if (base+y < n) ct[x][y] = D::adj(c[l+x+(base+y)*ld]);
            if (j < b) vt[y][x] = v[l+x+j*ld];
        }
        __syncthreads();
        if (i < n && j < b)
            for (int k = 0; k < 16 && l+k < h; ++k)
                sum = D::add(sum, simd ? D::mul(vt[y][k],ct[k][x]) : D::mul(ct[k][x],vt[y][k]));
        __syncthreads();
    }
    if (i < n && j < b) {
        F one = D::from_d(1), &out = w[i+j*n];
        // Cgemm CN: alpha*dot + beta*C, even when beta is one.
        if constexpr (D::complex) out = D::add(D::mul(one,sum),D::mul(one,out));
        else out = D::add(out,D::mul(one,sum));
    }
}

// Pack alpha*op(B) for the common tiled axpy engine. Clarfb uses
// -one (including imaginary -0), not the complex literal (-1,+0).
template<class D, class F>
__global__ void pack(long n, long b, const F *w, F *z) {
    long i = blockIdx.x * blockDim.x + threadIdx.x, j = blockIdx.y;
    if (i < n) z[j+i*b] = D::mul(D::neg(D::from_d(1)),D::adj(w[i+j*n]));
}

void check(cudaError_t e) { if (e != cudaSuccess) throw e; }
template<class D, class F>
void apply(bool form, long simd_min, long m, long n, long b, long ld, F *v, F *t, F *w, F *z, cudaStream_t s) {
    F *c = v+b*ld;
    dim3 grid((n+127)/128,b), tile(16,16);
    transpose_top<D><<<grid,128,0,s>>>(n,ld,c,w,false);
    check(cudaGetLastError());
    right<false,false,D><<<grid,128,0,s>>>(n,b,v,ld,w,z);
    check(cudaGetLastError());
    long h = m-b;
    if (h) {
        // Packed complex SIMD uses t*x, i.e. B*conj(A); split uses conj(A)*B.
        bool reverse = D::complex && 4*n*b*h >= simd_min;
        cross<D><<<gpu_grid2(n,b),tile,0,s>>>(reverse,h,n,ld,c+b,v+b,z,b);
        check(cudaGetLastError());
    }
    if (form) right<true,true,D><<<grid,128,0,s>>>(n,b,t,b,z,w);
    else right<true,false,D><<<grid,128,0,s>>>(n,b,t,b,z,w);
    check(cudaGetLastError());
    if (h) {
        shape a{true,false,h,n,b,ld,n,ld};
        gpu_scalars<F> sc{D::from_d(-1),D::from_d(1),false,true};
        pack<D><<<grid,128,0,s>>>(n,b,w,z);
        check(cudaGetLastError());
        k_tiled<D><<<gpu_grid2(h,n),tile,0,s>>>(a,sc,v+b,z,c+b,0);
        check(cudaGetLastError());
    }
    right<false,true,D><<<grid,128,0,s>>>(n,b,v,ld,w,z);
    check(cudaGetLastError());
    transpose_top<D><<<grid,128,0,s>>>(n,ld,c,z,true);
    check(cudaGetLastError());
}

template<class F> struct buffers {
    cudaStream_t stream = nullptr;
    F *a = nullptr;
    void *panel = nullptr;
    ~buffers() {
        if (stream) cudaStreamSynchronize(stream);
        if (a) cudaFree(a);
        if (panel) cudaFreeHost(panel);
        if (stream) cudaStreamDestroy(stream);
    }
};
}

bool fits(long m, long n, long b, bool complex) {
    size_t avail, total;
    return cudaMemGetInfo(&avail,&total)==cudaSuccess &&
           (m*n + 2*n*b + b*b)*(complex ? sizeof(Z) : sizeof(R)) <= avail - avail/10;
}

template<class D> bool execute(job &q) try {
    using F = typename D::F;
    // Current device only; never switch the caller's device. Dimensions
    // bounded by the host gate (including grid.y and all byte products).
    const long m=q.m, n=q.n, b=q.b;
    size_t bytes = (m*n + 2*n*b + b*b)*sizeof(F);
    buffers<F> buf;
    check(cudaStreamCreateWithFlags(&buf.stream,cudaStreamNonBlocking));
    auto s = buf.stream;
    check(cudaMalloc(&buf.a,bytes));
    const size_t panelBytes = m*b*sizeof(F);
    check(cudaMallocHost(&buf.panel,panelBytes));
    F *a=buf.a, *w=a+m*n, *z=w+n*b, *t=z+n*b;
    using clock = std::chrono::steady_clock;
    auto start = clock::now();
    auto finish = [&](double &time, bool required) {
        if (required || q.verbose) check(cudaStreamSynchronize(s));
        if (q.verbose) time += std::chrono::duration<double>(clock::now()-start).count();
    };
    check(cudaMemcpyAsync(a,q.matrix,m*n*sizeof(F),cudaMemcpyHostToDevice,s));
    finish(q.times.upload,false);
    for (long p=0; p<q.split; p+=b) {
        long i=q.form ? q.split-b-p : p;
        auto host = static_cast<char *>(q.matrix)+i*m*sizeof(F);
        F *col=a+i*m;
        if (!q.form) {
            start=clock::now();
            check(cudaMemcpyAsync(buf.panel,col,panelBytes,cudaMemcpyDeviceToHost,s));
            finish(q.times.download,true);
            std::memcpy(host,buf.panel,panelBytes);
        }
        if (!q.host(q,i,false)) return false;
        start=clock::now();
        if (!q.form) {
            std::memcpy(buf.panel,host,panelBytes);
            check(cudaMemcpyAsync(col,buf.panel,panelBytes,cudaMemcpyHostToDevice,s));
        }
        check(cudaMemcpyAsync(t,q.t,b*b*sizeof(F),cudaMemcpyHostToDevice,s));
        finish(q.times.upload,false);
        start=clock::now();
        apply<D>(q.form,q.simd_min,m-i,n-i-b,b,m,col+i,t,w,z,s);
        finish(q.times.apply,q.form);
        if (q.form) {
            if (!q.host(q,i,true)) return false;
            start=clock::now();
            std::memcpy(buf.panel,host,panelBytes);
            check(cudaMemcpyAsync(col,buf.panel,panelBytes,cudaMemcpyHostToDevice,s));
            finish(q.times.upload,false);
        }
    }
    start=clock::now();
    // GEQRF already owns the completed columns on the host.
    long skip=q.form ? 0 : q.split*m;
    check(cudaMemcpyAsync(static_cast<char *>(q.matrix)+skip*sizeof(F),a+skip,(m*n-skip)*sizeof(F),cudaMemcpyDeviceToHost,s));
    finish(q.times.download,true);
    return true;
} catch (...) { return false; }

bool resident(job &q) {
    return q.complex ? execute<ComplexOps>(q) : execute<RealOps>(q);
}
}
