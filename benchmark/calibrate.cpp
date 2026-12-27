// Private one-size worker. Debug traces bracket the batch; the timed
// calls have no diagnostic I/O. LAPACK dispatch reads its gate on each call.
#include <mpblas.h>
#include <mplapack.h>
#include <cuda_runtime_api.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef __linux__
#include <sched.h>
#endif
#include <cmath>
#include <cstring>
#include <type_traits>
#ifndef CALIB_VERSION
#define CALIB_VERSION "unknown"
#endif
#include <vector>
#include "factor_input.h"
#include "../mplapack/optimized/common/lapack_cuda_policy.h"

namespace {
using namespace lapack_cuda;
#if defined(MPLAPACK_BUILD_WITH_DD)
constexpr Backend kind=dd;
#elif defined(MPLAPACK_BUILD_WITH_TD)
constexpr Backend kind=lapack_cuda::td;
#else
constexpr Backend kind=lapack_cuda::qd;
#endif

bool same(const REAL &a,const REAL &b) {
    for (double x:a.x) if (!std::isfinite(x)) return false;
    return !std::memcmp(a.x,b.x,sizeof a.x);
}
bool same(const COMPLEX &a,const COMPLEX &b) {
    return same(a.real(),b.real()) && same(a.imag(),b.imag());
}
template<class T> bool equal_output(const std::vector<T> &a,const std::vector<T> &b) {
    for (size_t i=0;i<a.size();++i) if (!same(a[i],b[i])) return false;
    return true;
}

// Like dispatch_hash, compare all returned limbs, not just leading doubles.
template<class T> struct State {
    std::vector<T> a,tau,p;
    std::vector<REAL> d,e;
    std::vector<INTEGER> piv;
    explicit State(INTEGER n):a(size_t(n)*n),tau(n,T(0)),p(n,T(0)),d(n,REAL(0)),e(n,REAL(0)),piv(n) { std::iota(piv.begin(),piv.end(),INTEGER(1)); }
    bool matches(const State &b) const {
        return equal_output(a,b.a) && equal_output(tau,b.tau) && equal_output(p,b.p)
            && equal_output(d,b.d) && equal_output(e,b.e) && piv==b.piv;
    }
};

// Check sampled entries of PA=LU or A=LL* once. All other results must
// match this reference bit for bit. Indices include late, long dot products.
template<class T> bool residual(Op op, INTEGER n, const State<T> &input, const State<T> &f) {
    std::vector<INTEGER> rows(n);
    std::iota(rows.begin(),rows.end(),INTEGER(0));
    if (op==getrf) for (INTEGER k=0;k<n;++k) {
        INTEGER p=f.piv[k]-1;
        if (p<k || p>=n) return false;
        std::swap(rows[k],rows[p]);
    }
    for (INTEGER i : {INTEGER(0),INTEGER(n/2),INTEGER(n-1)}) {
        for (INTEGER j : {INTEGER(i/2),i,INTEGER(n-1)}) {
            if (op==potrf && j>i) continue;
            T sum(0);
            for (INTEGER k=0;k<=std::min(i,j);++k) {
                T l=(op==getrf && k==i) ? T(1) : f.a[i+k*n];
                sum+=l*(op==getrf ? f.a[k+j*n] : adjoint(f.a[j+k*n]));
            }
            if (!(abs(sum-input.a[rows[i]+j*n]) < REAL(1e-24)*REAL(n))) return false;
        }
    }
    return true;
}

#define CALL(r,z,...) do { if constexpr(c) z(__VA_ARGS__,info); else r(__VA_ARGS__,info); } while(0)
template<class T> int measure(Op op,INTEGER n,int first,int count) {
    constexpr bool c=std::is_same_v<T,COMPLEX>;
    const char *key=keys[kind].order[op][c].text;
    INTEGER lw=256*n,info=-1;
    std::vector<T> work(lw,T(0));
    std::vector<REAL> rw(8*n,REAL(0));
    State<T> input(n);
    std::mt19937 rng(20261101);
    factor_input(input.a.data(),n,rng);
    // Synthetic unit L (small multipliers), dominant U, identity pivots.
    if (op==getri) for (INTEGER j=0;j<n;++j) for (INTEGER i=j+1;i<n;++i) input.a[i+j*n]/=T(2*n);
    for (INTEGER i=0;i<n;++i) {
        input.d[i]=REAL(2)+scalar<REAL>(rng);
        input.e[i]=scalar<REAL>(rng);
    }
    if (op==orgqr) {
        CALL(Rgeqrf,Cgeqrf,n,n,input.a.data(),n,input.tau.data(),work.data(),lw);
        if (info) return 1;
    }
    State<T> reference=input,s=input;
    for (int pair=-1;pair<=count;++pair) {
        if (pair==count && setenv(std::getenv("CALIB_VERBOSE_KEY"),"1",1)) return 1;
        double seconds[2];
        // count=0 is a single unmodified public call for the profile smoke test.
        for (int j=0;j<(count ? 2 : 1);++j) {
            bool on=j ^ (pair>=0 && pair<count && (first+pair)%2);
            if (count && setenv(key,on?"0":"never",1)) return 1;
            if (pair<0 || pair==count) std::fprintf(stderr,"%s %d\n",pair<0?"WARM":"POST",int(on));
            s=input;
            auto a=s.a.data(),t=s.tau.data(),w=work.data();
            auto d=s.d.data(),e=s.e.data();
            info=-1;
            auto start=std::chrono::steady_clock::now();
            switch (op) {
            case getrf: CALL(Rgetrf,Cgetrf,n,n,a,n,s.piv.data()); break;
            case potrf: CALL(Rpotrf,Cpotrf,"L",n,a,n); break;
            case trtri: CALL(Rtrtri,Ctrtri,"L","N",n,a,n); break;
            case lauum: CALL(Rlauum,Clauum,"L",n,a,n); break;
            case potri: CALL(Rpotri,Cpotri,"L",n,a,n); break;
            case getri: CALL(Rgetri,Cgetri,n,a,n,s.piv.data(),w,lw); break;
            case steqr: CALL(Rsteqr,Csteqr,"V",n,d,e,a,n,rw.data()); break;
            case bdsqr: CALL(Rbdsqr,Cbdsqr,"U",n,n,0,0,d,e,a,n,a,1,a,1,rw.data()); break;
            case sytrd: CALL(Rsytrd,Chetrd,"L",n,a,n,d,e,t,w,lw); break;
            case gebrd: CALL(Rgebrd,Cgebrd,n,n,a,n,d,e,t,s.p.data(),w,lw); break;
            case geqrf: CALL(Rgeqrf,Cgeqrf,n,n,a,n,t,w,lw); break;
            case orgqr: CALL(Rorgqr,Cungqr,n,n,n,a,n,t,w,lw); break;
            default: return 1;
            }
            auto status=cudaDeviceSynchronize();
            seconds[on]=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            if (info || status!=cudaSuccess || cudaGetLastError()!=cudaSuccess) {
                std::fprintf(stderr,"invalid call info=%ld CUDA=%s\n",long(info),cudaGetErrorString(status));
                return 1;
            }
            if (!count) return 0;
            if (pair<0 && !on) {
                if ((op==getrf || op==potrf) && !residual(op,n,input,s)) {
                    std::fprintf(stderr,"factor residual failed\n");
                    return 1;
                }
                reference=s;
            } else if (!s.matches(reference)) {
                std::fprintf(stderr,"nonfinite or differing output\n");
                return 1;
            }
        }
        if (pair<0) {
            std::fprintf(stderr,"TIMED\n");
            if (unsetenv(std::getenv("CALIB_VERBOSE_KEY"))) return 1;
        } else if (pair<count) std::printf("PAIR %.12g %.12g\n",seconds[0],seconds[1]);
    }
    return 0;
}
}

// Union of team masks, not just the master (which may be pinned).
static void report_threads() {
    int team=1, maximum=1, limit=1, omp=0;
#ifdef __linux__
    cpu_set_t mask;
    CPU_ZERO(&mask);
    bool ok=true;
#endif
#ifdef _OPENMP
    omp=_OPENMP;
    maximum=omp_get_max_threads();
    limit=omp_get_thread_limit();
#pragma omp parallel
#endif
    {
#ifdef _OPENMP
#pragma omp single
        team=omp_get_num_threads();
#endif
#ifdef __linux__
        cpu_set_t local;
        int rc=sched_getaffinity(0,sizeof local,&local);
#ifdef _OPENMP
#pragma omp critical
#endif
        {
            if (rc) ok=false;
            else CPU_OR(&mask,&mask,&local);
        }
#endif
    }
    std::printf("OpenMP=%d max=%d team=%d limit=%d affinity=",omp,maximum,team,limit);
#ifdef __linux__
    if (ok) {
        for (int i=0;i<CPU_SETSIZE;++i) if (CPU_ISSET(i,&mask)) std::printf("%d,",i);
    } else
#endif
        std::printf("unknown");
    std::puts("");
}

int main(int argc,char **argv) {
    int devices=0;
    if (cudaGetDeviceCount(&devices)!=cudaSuccess || devices!=1) return 77;
    if (argc==2 && !std::strcmp(argv[1],"--info")) {
        char pci[32];
        int runtime=0;
        cudaDeviceProp prop{};
        if (cudaDeviceGetPCIBusId(pci,sizeof pci,0)!=cudaSuccess ||
            cudaGetDeviceProperties(&prop,0)!=cudaSuccess || cudaRuntimeGetVersion(&runtime)!=cudaSuccess) return 1;
        std::printf("%s MPLAPACK=%s CUDA runtime=%d GPU=%s limbs=%zu\n",
                    pci,CALIB_VERSION,runtime,prop.name,sizeof(REAL)/sizeof(double));
        report_threads();
        return 0;
    }
    if (argc!=5 || !std::getenv("CALIB_VERBOSE_KEY")) return 2;
    int n=std::atoi(argv[2]),first=std::atoi(argv[3]),count=std::atoi(argv[4]);
    size_t free,total;
    if (n<2 || n>32768 || cudaMemGetInfo(&free,&total)!=cudaSuccess || size_t(n)*n*sizeof(COMPLEX)*2>free) return 1;
    for (int i=getrf;i<=orgqr;++i) {
        if (!std::strcmp(argv[1],table[i].real)) return measure<REAL>(Op(i),n,first,count);
        if (!std::strcmp(argv[1],table[i].imag)) return measure<COMPLEX>(Op(i),n,first,count);
    }
    return 2;
}
