#include "../steqr_cuda_config.h"
#include "../resident_rotations.h"
#include "../eigen_cuda_policy.h"
#include <cuda_runtime_api.h>
#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <string>
#include <thread>
#include <vector>
#include <unistd.h>
#ifdef __SSE__
#include <xmmintrin.h>
#endif

// Only this private Rsyev -> Rsteqr dispatcher substitutes the allocation.
// Ask the runtime for more than the entire device, without exhausting it.
namespace mplapack_rotations {
static cudaError_t failure = cudaSuccess;
template<class S, class E>
std::unique_ptr<Resident<S,E>> impossible_rows(size_t, size_t, size_t) {
    size_t avail, total;
    void *p = nullptr;
    if (cudaMemGetInfo(&avail, &total) == cudaSuccess) {
        failure = cudaMalloc(&p, total + 1);
        if (p) cudaFree(p);
    }
    throw std::bad_alloc();
}
}
namespace fault {
#define make_rows impossible_rows
#define STEQR_ENTRY failing_entry
#include "../steqr_cuda_dispatch.h"
#undef STEQR_ENTRY
#undef make_rows
#define Rsteqr fault::Rsteqr
#include "../../../reference/Rsyev.cpp"
#undef Rsteqr
}

namespace {
constexpr INTEGER n = 192;
using R = std::vector<REAL>;
using C = std::vector<COMPLEX>;
template<class T> bool same(const std::vector<T> &a, const std::vector<T> &b) {
    return a.size() == b.size() && (a.empty() || !std::memcmp(a.data(), b.data(), sizeof(T)*a.size()));
}
struct Result {
    INTEGER info = -999;
    R w, a, b;
    C u, v;
    bool operator==(const Result &x) const {
        return info == x.info && same(w,x.w) && same(a,x.a) && same(b,x.b) && same(u,x.u) && same(v,x.v);
    }
};
enum Driver { syev, heev, gesvd, cgesvd, gesdd, sygv, minimal, nan_input, indefinite, oom, gels, tall_svd, rectangular_qr };
Result run(Driver op) {
    Result out;
    auto &info = out.info;
    out.w.resize(n);
    auto w = out.w.data();
    const INTEGER l = op == minimal ? 3*n-1 : 6*n*n+128*n;
    R work(l);
    // Deterministic dense columns, with distinct diagonals and complex phases.
    uint32_t state = 17;
    auto sample = [&]() {
        state = state*1664525u + 1013904223u;
        return REAL((int(state >> 16)-32768)/1048576.0);
    };
    if (op == gels || op == tall_svd || op == rectangular_qr) {
        constexpr INTEGER m = 4*n;
        R a(m*n);
        for (auto &x : a) x = sample();
        for (INTEGER j=0; j<n; ++j) a[j*(m+1)] += REAL(2.0+j/128.0);
        if (op == gels) {
            out.b.resize(2*m);
            for (auto &x : out.b) x = sample();
            Rgels("N",m,n,2,a.data(),m,out.b.data(),m,work.data(),l,info);
            out.a.swap(a);
        } else if (op == tall_svd) {
            out.a.resize(m*n); out.b.resize(n*n);
            Rgesvd("S","A",m,n,a.data(),m,w,out.a.data(),m,out.b.data(),n,work.data(),l,info);
        } else {
            Rgeqrf(m,n,a.data(),m,w,work.data(),l,info);
            out.a = a;
            if (!info) Rorgqr(m,n,n,a.data(),m,w,work.data(),l,info);
            out.b.swap(a);
        }
    } else if (op == heev || op == cgesvd) {
        C a(n*n), z(l);
        for (INTEGER i=0; i<n*n; ++i) {
            REAL x = sample(), y = sample();
            if (i%(n+1)==0) { x += REAL(2.0+i/(n+1)/128.0); y = 0; }
            a[i] = COMPLEX(x,y);
        }
        if (op == heev) {
            Cheev("V","L",n,a.data(),n,w,z.data(),l,work.data(),info);
            out.u.swap(a);
        } else {
            out.u.resize(n*n); out.v.resize(n*n);
            Cgesvd("A","A",n,n,a.data(),n,w,out.u.data(),n,out.v.data(),n,z.data(),l,work.data(),info);
        }
    } else {
        R a(n*n);
        for (INTEGER i=0; i<n*n; ++i) {
            a[i] = sample();
            if (i%(n+1)==0) a[i] += REAL(2.0+i/(n+1)/128.0);
        }
        if (op == gesvd || op == gesdd || op == nan_input) {
            out.a.resize(n*n); out.b.resize(n*n);
            if (op == gesvd)
                Rgesvd("A","A",n,n,a.data(),n,w,out.a.data(),n,out.b.data(),n,work.data(),l,info);
            else {
                if (op == nan_input) a[0].x[0] = std::numeric_limits<double>::quiet_NaN();
                std::vector<INTEGER> iw(8*n);
                Rgesdd("A",n,n,a.data(),n,w,out.a.data(),n,out.b.data(),n,work.data(),l,iw.data(),info);
            }
        } else if (op == sygv || op == indefinite) {
            out.b.assign(n*n,REAL(0));
            for (INTEGER i=0; i<n; ++i) out.b[i*(n+1)] = REAL(1.0+i/256.0);
            if (op == indefinite) out.b[0] = REAL(-1);
            Rsygv(1,"V","L",n,a.data(),n,out.b.data(),n,w,work.data(),l,info);
            out.a.swap(a);
        } else {
            (op == oom ? fault::Rsyev : ::Rsyev)("V","L",n,a.data(),n,w,work.data(),l,info);
            out.a.swap(a);
        }
    }
    if (info) { // no eigenvectors or singular values defined on these errors
        out.w.clear(); out.a.clear(); out.b.clear();
    }
    return out;
}
#define CHECK(x) do { if (!(x)) { std::printf("line %d: %s\n",__LINE__,#x); return 1; } } while (0)
int compare() {
    for (auto key : {STEQR_ENV "STEQR_CUDA", STEQR_ENV "BDSQR_CUDA", STEQR_ENV "SYTRD_CUDA", STEQR_ENV "GEBRD_CUDA", STEQR_ENV "QR_CUDA"}) {
        unsetenv(key);
        unsetenv((std::string(key)+"_MIN").c_str());
        unsetenv((std::string(key)+"_VERBOSE").c_str());
    }
    setenv(STEQR_ENV "CUDA_NGPUS","1",1);
    for (Driver op : {syev,heev,gesvd,cgesvd,gesdd,sygv,minimal,nan_input,indefinite,gels,tall_svd,rectangular_qr}) {
        std::printf("driver %d\n",int(op));
        setenv(STEQR_ENV "CUDA","0",1);
        setenv(STEQR_ENV "BLAS_CUDA","0",1);
        setenv(STEQR_ENV "LAPACK_CUDA","0",1);
        Result cpu = run(op);
        CHECK(cpu.info == (op == indefinite ? n+1 : op == nan_input ? -4 : 0));
        CHECK(cudaPeekAtLastError() == cudaSuccess);
        unsetenv(STEQR_ENV "CUDA");
        unsetenv(STEQR_ENV "BLAS_CUDA");
        unsetenv(STEQR_ENV "LAPACK_CUDA");
        if (op == syev) {
            bool ok[2]{};
            auto caller = [&](int i) { ok[i] = run(syev) == cpu && cudaPeekAtLastError() == cudaSuccess; };
            std::thread a(caller,0), b(caller,1);
            a.join(); b.join();
            CHECK(ok[0] && ok[1]);
            CHECK(run(oom) == cpu);
#ifdef QD_FMS
            CHECK(mplapack_rotations::failure == cudaErrorMemoryAllocation);
#endif
        } else CHECK(run(op) == cpu);
        CHECK(cudaPeekAtLastError() == cudaSuccess);
        if (op == rectangular_qr) {
            // Leave QR automatic, but keep fallback BLAS off the device: it
            // consumes pending errors. BLAS_CUDA=0 does not cover Rgemm.
            setenv(STEQR_ENV "BLAS_CUDA","0",1);
            setenv(STEQR_ENV "CUDA_MIN_MNK","1000000000000",1);
            CHECK(cudaSetDevice(-1) == cudaErrorInvalidDevice);
            CHECK(cudaPeekAtLastError() == cudaErrorInvalidDevice);
            CHECK(run(op) == cpu);
            CHECK(cudaGetLastError() == cudaErrorInvalidDevice);
            unsetenv(STEQR_ENV "BLAS_CUDA");
            unsetenv(STEQR_ENV "CUDA_MIN_MNK");
        }
    }
    R d(n,REAL(1)), e(n,REAL(0.25)), z(n*n,REAL(1)), work(2*n);
    INTEGER info = -7;
    const auto pending = cudaSetDevice(-1);
    CHECK(pending == cudaErrorInvalidDevice && cudaPeekAtLastError() == pending);
    CHECK(!STEQR_PUBLIC_ENTRY("V",n,d.data(),e.data(),z.data(),n,work.data(),info));
    CHECK(info == -7 && cudaGetLastError() == pending);
    return 0;
}
}
int main() {
    int count = 0;
    if (cudaGetDeviceCount(&count) != cudaSuccess || !count) return 77;
    FILE *sink = std::tmpfile();
    int saved = dup(STDERR_FILENO);
    CHECK(sink && saved >= 0 && dup2(fileno(sink),STDERR_FILENO) >= 0);
    int rc = compare();
    std::fflush(stderr);
    CHECK(dup2(saved,STDERR_FILENO) >= 0);
    close(saved);
    CHECK(std::ftell(sink) == 0);
    std::fclose(sink);
    return rc;
}
