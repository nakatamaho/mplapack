#include <mpblas.h>
#include <mplapack.h>
#include <cuda_runtime_api.h>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <random>
#include <vector>
#include "reduction_trace.h"

static int completed, declined;
static std::function<void()> check_original;
extern "C" void mplapack_mpfr_org_trace(bool done) {
    if (done) ++completed;
    else {
        ++declined;
        if (check_original) check_original();
    }
}
extern "C" cudaError_t cudaFree(void *p) {
    static auto release = reinterpret_cast<decltype(&cudaFree)>(dlsym(RTLD_NEXT,"cudaFree"));
    auto status = release(p);
    if (p && status==cudaSuccess && trace::counts.fault==6 && trace::counts.panels>=3)
        return trace::fail();
    return status;
}

namespace {
constexpr auto key = "MPLAPACK_MPFR_QR_CUDA";
#define CHECK(x) do { if (!(x)) { std::fprintf(stderr,"ORG test line %d: %s\n",__LINE__,#x); std::exit(1); } } while (0)
bool same(mpfr_srcptr a, mpfr_srcptr b) {
    return mpfr_equal_p(a,b) && mpfr_signbit(a)==mpfr_signbit(b) && mpfr_get_prec(a)==mpfr_get_prec(b);
}
bool same(const REAL &a, const REAL &b) { return same(a.get_mpfr_t(),b.get_mpfr_t()); }
bool same(const COMPLEX &a, const COMPLEX &b) {
    return same(mpc_realref(a.mpc_data()),mpc_realref(b.mpc_data())) &&
           same(mpc_imagref(a.mpc_data()),mpc_imagref(b.mpc_data()));
}
template<class V, class Fn> void exercise(Fn fn, bool row, int pass) {
    const bool zeros = pass==1 || pass==3;
    constexpr int faults[] = {0,0,4,0,1,5,6}; // download, upload, last verify, release
    const int fault = faults[pass];
    INTEGER m = row ? 173 : 185, n = row ? 185 : 173, k = 161, ld = m+7, lw = 32*173;
    std::vector<V> a(ld*n,V(-5.)), tau(k), w(lw,V(7.));
    std::mt19937_64 rng(12);
    auto fill = [&](mpfr_ptr x) {
        long r = rng();
        if (zeros || !(r%9)) mpfr_set_zero(x,r<0 ? -1 : 1);
        else {
            mpfr_set_si(x,r,MPFR_RNDN);
            mpfr_div_ui(x,x,rng() | (1UL<<63),MPFR_RNDN);
            mpfr_div_2ui(x,x,4,MPFR_RNDN);
        }
    };
    auto init = [&](V &v) {
        if constexpr (std::is_same_v<V,REAL>) fill(v.get_mpfr_t());
        else { fill(mpc_realref(v.mpc_data())); fill(mpc_imagref(v.mpc_data())); }
    };
    for (INTEGER j=0;j<n;++j) for (INTEGER i=0;i<m;++i) init(a[i+j*ld]);
    for (auto &x:tau) {
        if (pass==3) x=V(2.); // coordinate reflectors with signed-zero tails
        else init(x);
    }
    auto ref=a, t=tau, work=w;
    INTEGER info=-1;
    setenv(key,"0",1);
    fn(m,n,k,ref.data(),ld,t.data(),work.data(),lw,info);
    CHECK(info==0);
    setenv(key,"1",1);
    trace::counts={};
    trace::counts.fault=fault;
    completed=declined=0;
    info=-1;
    check_original=[&, original=a, scratch=w] {
        CHECK(info==-1);
        for (size_t i=0;i<a.size();++i) CHECK(same(a[i],original[i]));
        for (size_t i=0;i<w.size();++i) CHECK(same(w[i],scratch[i]));
        for (size_t i=0;i<t.size();++i) CHECK(same(tau[i],t[i]));
    };
    fn(m,n,k,a.data(),ld,tau.data(),w.data(),lw,info);
    check_original={};
    CHECK(completed==!fault && declined==bool(fault));
    CHECK(info==0 && same(w[0],work[0]));
    CHECK(trace::counts.verifies==(fault==1 ? 0 : 2));
    if (fault==1 || fault==5) CHECK(!trace::counts.panels);
    else CHECK(trace::counts.panels>=3);
    CHECK(trace::counts.injected==bool(fault) && cudaPeekAtLastError()==cudaSuccess);
    for (size_t i=0;i<a.size();++i) {
        if (!same(a[i],ref[i])) std::fprintf(stderr,"mismatch %zu, fault %d zero %d\n",i,fault,zeros);
        CHECK(same(a[i],ref[i]));
    }
    for (size_t i=0;i<t.size();++i) CHECK(same(t[i],tau[i]));
}

// An identity tail makes the last row of V enter W unchanged. Only
// the last block's trailing update squares it, below the supplied emin.
void decline(bool mixed) {
    constexpr INTEGER n=161, lw=32*n;
    auto lo=mpfr_get_emin();
    CHECK(mpfr_set_emin(-512)==0);
    std::vector<REAL> a(n*n,REAL(0.)), tau(n,REAL(0.)), work(lw,REAL(3.));
    tau[0]=1;
    mpfr_set_ui_2exp(a[n-1].get_mpfr_t(),1,-400,MPFR_RNDN);
    auto ref=a, w=work;
    if (mixed) {
        mpfr_prec_round(a[n-1].get_mpfr_t(),256,MPFR_RNDN);
        mpfr_prec_round(ref[n-1].get_mpfr_t(),256,MPFR_RNDN);
    }
    INTEGER info=-1;
    setenv(key,"0",1);
    Rorgqr(n,n,n,ref.data(),n,tau.data(),w.data(),lw,info);
    CHECK(info==0);
    setenv(key,"1",1);
    trace::counts={};
    info=-1;
    completed=declined=0;
    Rorgqr(n,n,n,a.data(),n,tau.data(),work.data(),lw,info);
    CHECK(!completed && declined==1);
    CHECK(info==0 && same(work[0],w[0]));
    CHECK(trace::counts.verifies==(mixed ? 0 : 2) && !trace::counts.panels);
    for (size_t i=0;i<a.size();++i) CHECK(same(a[i],ref[i]));
    CHECK(mpfr_set_emin(lo)==0);
}
}
int main() {
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    if (!__builtin_cpu_supports("bmi2") || !__builtin_cpu_supports("adx")) return 77;
#endif
    if (gmpfrxx_mkII::detail::build_options::enable_fma) return 77;
    int count;
    if (cudaGetDeviceCount(&count)!=cudaSuccess || !count) return 77;
    mpfrxx::set_default_precision_bits(512);
    mpfrxx::set_default_mpc_precision_bits(512);
    setenv("MPLAPACK_MPFR_CUDA_L3","0",1);
    setenv("MPLAPACK_MPFR_CUDA_L12","0",1);
    setenv("MPLAPACK_MPFR_CUDA_MIN_MNK","999999999",1);
    setenv("MPLAPACK_MPFR_QR_CUDA_MIN","129",1);
    for (int pass=0;pass<7;++pass) {
        auto lo=mpfr_get_emin(), hi=mpfr_get_emax();
        if (pass==0) { mpfr_set_emin(-4096); mpfr_set_emax(4096); }
#define RUN(F,V,L) exercise<V>(F,L,pass)
        RUN(Cungqr,COMPLEX,false);
        RUN(Cunglq,COMPLEX,true);
        RUN(Cungql,COMPLEX,false);
        RUN(Rorgqr,REAL,false);
        RUN(Rorglq,REAL,true);
        RUN(Rorgql,REAL,false);
#undef RUN
        mpfr_set_emin(lo); mpfr_set_emax(hi);
    }
    decline(true);
    decline(false);
    std::puts("MPFR ORG passed");
}
