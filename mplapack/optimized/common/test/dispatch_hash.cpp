// Same public calls in two processes, linked to opt and opt_cuda respectively.
#include "dispatch_expected.h"
#include "../eigen_cuda_policy.h"
#include <mpblas.h>
#include <mplapack.h>
#include <cstdint>
#include <type_traits>
#include <vector>
#ifdef DISPATCH_CUDA
#include <cuda_runtime_api.h>
#endif

namespace {
using namespace lapack_cuda;
#if defined(MPLAPACK_BUILD_WITH_DD)
constexpr Backend type=dd;
#elif defined(MPLAPACK_BUILD_WITH_TD)
constexpr Backend type=lapack_cuda::td;
#elif defined(MPLAPACK_BUILD_WITH_QD)
constexpr Backend type=lapack_cuda::qd;
#else
constexpr Backend type=lapack_cuda::mpfr;
#endif
int thread_count;
struct Hash {
    uint64_t value=14695981039346656037ULL;
    void bytes(const void *p,size_t n) {
        auto a=static_cast<const unsigned char *>(p);
        while (n--) value=(value ^ *a++)*1099511628211ULL;
    }
    void add(INTEGER i) { bytes(&i,sizeof i); }
    void add(const REAL &x) {
#ifdef MPLAPACK_BUILD_WITH_MPFR
        auto v=x.get_mpfr_t();
        add(mpfr_get_prec(v)); add(mpfr_signbit(v));
        if (!mpfr_number_p(v)) std::abort();
        if (!mpfr_zero_p(v)) {
            mpz_t z;
            mpz_init(z);
            add(mpfr_get_z_2exp(z,v));
            bytes(mpz_limbs_read(z),mpz_size(z)*sizeof(mp_limb_t));
            mpz_clear(z);
        }
#else
        bytes(x.x,sizeof x.x);
#endif
    }
    void add(const COMPLEX &x) { add(x.real()); add(x.imag()); }
    template<class T> void all(const std::vector<T> &a) { for (const auto &x:a) add(x); }
};

enum Mode { automatic, forced, pending };
template<class T> uint64_t run(Op op,INTEGER n,INTEGER rhs=0,bool upper=false,INTEGER fail=0,
                               const char *trans="N",Mode mode=automatic,bool sparse=false) {
    constexpr bool c=std::is_same<T,COMPLEX>::value;
    const char *u=upper?"U":"L";
    bool chol=op==potrf || op==posv || op==potrs;
    bool driver=op==gesv || op==posv;
    long limit=fixture::order(type,op,c,thread_count);
    bool resident=limit>0 && n>=limit;
    if (driver || op==getrs || op==potrs)
        resident=resident && (chol ? !upper : *trans=='N') && rhs>=fixture::width(type,op,c,thread_count,n);
    if (mode!=automatic) {
        setenv(keys[type].order[op][c].text,"0",1);
        if (op==getrs || op==potrs) setenv(keys[type].rhs[op-getrs][c].text,"0",1);
        resident=mode==forced;
    }
    const char *path=resident?(c?table[op].imag:table[op].real):"-";
    if (!resident && driver && meets(n,fixture::order(type,chol?potrf:getrf,c,thread_count))) {
        auto &row=table[chol?potrf:getrf];
        path=c?row.imag:row.real;
    }
    std::fprintf(stderr,"CASE %s %ld %ld %s %ld %d %s\n",c?table[op].imag:table[op].real,long(n),long(rhs),chol?u:trans,long(fail),int(mode),path);
    INTEGER info=-1,lw=256*n,ld=n+3;
    std::vector<T> a(ld*n,T(71)),b(ld*rhs,T(73)),work(lw),tau(n,T(0)),p(n,T(0));
    std::vector<INTEGER> piv(n);
    std::vector<REAL> d(n),e(n),rw(8*n,REAL(0));
    auto scalar=[](int i,int j) -> T {
        double x=((17*i+13*j)%37-18)/1024.;
        if constexpr(c) return COMPLEX(REAL(x),REAL(((7*i+j)%23-11)/1024.));
        else return REAL(x);
    };
    for (INTEGER j=0;j<n;++j) {
        piv[j]=n;
        d[j]=REAL(2+j%7); e[j]=REAL(0.125);
        for (INTEGER i=0;i<n;++i) a[i+j*ld]=i==j ? T(32) : scalar(i,j);
    }
    for (INTEGER j=0;j<rhs;++j) for (INTEGER i=0;i<n;++i) b[i+j*ld]=scalar(j,i);
    a[1]=a[ld]=T(-0.0);
    if (op==getrf || op==gesv) {
        for (INTEGER j=0;j<n;++j) std::swap(a[j*ld],a[n-1+j*ld]);
        a[1]=T(32); // tie with last row; first maximum must win
    }
    if (rhs) b[0]=T(-0.0);
    if (fail) {
        if (chol) a[(fail-1)*(ld+1)]=T(-1);
        else for (INTEGER i=0;i<n;++i) a[i+(fail-1)*ld]=T(-0.0);
    }
    // Standalone Q generator: dense projections and coordinate reflectors.
    if (op==orgqr) for (INTEGER i=0;i<n;++i) {
#ifdef MPLAPACK_BUILD_WITH_MPFR
        if (!sparse) {
            REAL norm=1;
            for (INTEGER j=i+1;j<n;++j) {
                T v=scalar(j,i)+T(0.03125);
                a[j+i*ld]=v;
                if constexpr (c) norm+=v.real()*v.real()+v.imag()*v.imag();
                else norm+=v*v;
            }
            tau[i]=T(REAL(2)/norm);
            continue;
        }
#endif
        tau[i]=T(2);
        for (INTEGER j=i+1;j<n;++j) a[j+i*ld]=T(0);
    }
#ifdef DISPATCH_CUDA
    if (mode==pending && cudaSetDevice(-1)!=cudaErrorInvalidDevice) std::abort();
#endif
#define CALL(r,z,...) do { if constexpr(c) z(__VA_ARGS__,info); else r(__VA_ARGS__,info); } while(0)
    switch(op) {
    case getrf: CALL(Rgetrf,Cgetrf,n,n,a.data(),ld,piv.data()); break;
    case potrf: CALL(Rpotrf,Cpotrf,u,n,a.data(),ld); break;
    case gesv: CALL(Rgesv,Cgesv,n,rhs,a.data(),ld,piv.data(),b.data(),ld); break;
    case posv: CALL(Rposv,Cposv,u,n,rhs,a.data(),ld,b.data(),ld); break;
    case getrs: CALL(Rgetrs,Cgetrs,trans,n,rhs,a.data(),ld,piv.data(),b.data(),ld); break;
    case potrs: CALL(Rpotrs,Cpotrs,u,n,rhs,a.data(),ld,b.data(),ld); break;
    case trtri: CALL(Rtrtri,Ctrtri,u,"N",n,a.data(),ld); break;
    case lauum: CALL(Rlauum,Clauum,u,n,a.data(),ld); break;
    case potri: CALL(Rpotri,Cpotri,u,n,a.data(),ld); break;
    case getri: CALL(Rgetri,Cgetri,n,a.data(),ld,piv.data(),work.data(),lw); break;
    case steqr: CALL(Rsteqr,Csteqr,"V",n,d.data(),e.data(),a.data(),ld,rw.data()); break;
    case bdsqr: CALL(Rbdsqr,Cbdsqr,u,n,n,0,0,d.data(),e.data(),a.data(),ld,a.data(),1,a.data(),1,rw.data()); break;
    case sytrd: CALL(Rsytrd,Chetrd,u,n,a.data(),ld,d.data(),e.data(),tau.data(),work.data(),lw); break;
    case gebrd: CALL(Rgebrd,Cgebrd,n,n,a.data(),ld,d.data(),e.data(),tau.data(),p.data(),work.data(),lw); break;
    case geqrf: CALL(Rgeqrf,Cgeqrf,n,n,a.data(),ld,tau.data(),work.data(),lw); break;
    case orgqr: CALL(Rorgqr,Cungqr,n,n,n,a.data(),ld,tau.data(),work.data(),lw); break;
    }
#undef CALL
#ifdef DISPATCH_CUDA
    if (cudaGetLastError()!=(mode==pending ? cudaErrorInvalidDevice : cudaSuccess)) std::abort();
#endif
    if (mode!=automatic) {
        unsetenv(keys[type].order[op][c].text);
        if (op==getrs || op==potrs) unsetenv(keys[type].rhs[op-getrs][c].text);
    }
    if ((op==getrf || op==gesv) && fail!=1 && piv[0]!=2) std::abort();
    if (info!=fail) { std::fprintf(stderr,"unexpected INFO=%ld\n",long(info)); std::exit(1); }
    Hash h;
    h.add(info); h.all(a); h.all(b); h.all(piv); h.all(d); h.all(e); h.all(tau); h.all(p);
    std::printf("%016llx\n",static_cast<unsigned long long>(h.value));
    return h.value;
}

template<class T> void suite(bool factors_only=false) {
    constexpr bool c=std::is_same<T,COMPLEX>::value;
    const bool many=thread_count>8;
    for (int i=getrf;i<=(factors_only?potrs:orgqr);++i) {
        Op op=static_cast<Op>(i);
        long m=fixture::order(type,op,c,thread_count);
        if (m==off || m>=2048) continue;
        // Sample expensive boundaries once. The CPU fixture covers both sides.
        if (many && m>=1024 && (op==orgqr || op==gesv)) continue;
        for (long n : {m-1,m,m+1}) {
            if (n!=m && (many || m>=512 || op==gesv || op==posv)) continue;
            INTEGER rhs=op>=gesv && op<=potrs ? fixture::width(type,op,c,thread_count,n) : 0;
            auto hash=run<T>(op,n,rhs);
            if (type==lapack_cuda::mpfr && op==orgqr && n>=m)
                run<T>(op,n,0,false,0,"N",automatic,true);
            if (op==potrf && !many) run<T>(op,n,0,true);
            if (n!=m || many || !rhs) continue;
            if (m<=512 && hash!=run<T>(op,n,rhs,false,0,"N",forced)) std::abort();
            if (op==gesv || op==posv) {
                run<T>(op,n,rhs,false,65);
                if (m<=512) run<T>(op,n,rhs,false,2);
            }
        }
    }
    if (many) {
        run<T>(getrf,192);
        run<T>(potrf,256);
        run<T>(gesv,384,128);
        run<T>(getrs,192,128);
        run<T>(potrs,256,256);
        if (!factors_only && type==lapack_cuda::mpfr) {
            run<T>(steqr,64);
            run<T>(bdsqr,64);
            run<T>(sytrd,128);
            run<T>(gebrd,192);
        }
        return;
    }
    run<T>(getrf,32,0,false,0,"N",pending);
    for (auto trans : {"T","C"}) {
        auto hash=run<T>(getrs,192,128,false,0,trans);
        if (hash!=run<T>(getrs,192,128,false,0,trans,forced)) std::abort();
    }
    run<T>(potrs,256,256,true);
    run<T>(gesv,513,1,false,513);
    run<T>(posv,513,1,true,513);
}
}
int main() {
    const char *threads_env=std::getenv("OMP_NUM_THREADS");
    thread_count=threads_env ? std::atoi(threads_env) : 1;
#ifdef DISPATCH_CUDA
    int count=0;
    if (cudaGetDeviceCount(&count)!=cudaSuccess || !count) return 77;
    // Simulate a failed cleanup during decline, without exhausting device memory.
    {
        mplapack_eigen_cuda::Attempt attempt;
        if (!attempt.ready() || attempt.reserve(0,SIZE_MAX)) return 1;
        struct Cleanup {
            ~Cleanup() {
                if (cudaSetDevice(-1)!=cudaErrorInvalidDevice || cudaPeekAtLastError()!=cudaErrorInvalidDevice)
                    std::abort();
            }
        } cleanup;
    }
    if (cudaPeekAtLastError()!=cudaSuccess) return 1;
#endif
#ifdef MPLAPACK_BUILD_WITH_MPFR
    mpfrxx::set_default_precision_bits(512);
    mpfrxx::set_default_mpc_precision_bits(512);
#endif
    suite<REAL>(); suite<COMPLEX>();
#ifdef MPLAPACK_BUILD_WITH_MPFR
    if (mpfr_set_emin(-32765) || mpfr_set_emax(32768) ||
        mpfr_get_emin()!=-32765 || mpfr_get_emax()!=32768) return 1;
    suite<REAL>(true);
    // Off by default, so the threshold loop never selects the resident driver.
    run<REAL>(posv,512,128,false,0,"N",forced);
    run<REAL>(steqr,64);
    run<COMPLEX>(steqr,64);
    run<REAL>(bdsqr,64);
    run<COMPLEX>(bdsqr,64);
    if (thread_count<=8) {
        // The defaults apply in the narrow range, too.
        run<REAL>(sytrd,128);
        run<COMPLEX>(gebrd,192);
    }
    for (auto op : {sytrd,gebrd}) {
        const char *key=op==sytrd ? "MPLAPACK_MPFR_SYTRD_CUDA" : "MPLAPACK_MPFR_GEBRD_CUDA";
        setenv(key,"1",1);
        run<REAL>(op,160,0,false,0,"N",forced);
        run<COMPLEX>(op,160,0,false,0,"N",forced);
        unsetenv(key);
    }
#endif
}
