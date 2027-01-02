// The direct entry must succeed even when quiet. Public BDSQR with the
// switch off supplies the oracle; compare all storage, including gaps.
#include <mpblas.h>
#include <mplapack.h>
#include <mpblas_mpfr_cuda.h>
#include <cuda_runtime_api.h>
#include <algorithm>
#include <cfenv>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <type_traits>
#include <vector>
#ifdef BDSQR_INSTRUMENTED
#include "bdsqr_proxy.h"
#endif
#ifdef BDSQR_TEST_INTERNAL_TRANSPORT
#include "../steqr_transport.h"
#endif

namespace {
constexpr auto gate = "MPLAPACK_MPFR_BDSQR_CUDA";
constexpr auto fixedKey = "MPLAPACK_MPFR_BDSQR_CUDA_FIXED";
bool expect_fixed() {
    const char *setting=std::getenv(fixedKey);
    return !setting || std::string(setting)=="1";
}
int errors;
#ifdef BDSQR_TEST_INTERNAL_TRANSPORT
void check_window_dispatch() {
    using namespace mplapack_mpfr_cuda;
    const char *setting=std::getenv("MPLAPACK_MPFR_CUDA_ROTATION_WINDOW");
    const std::string mode=setting ? setting : "";
    if (mode!="0" && mode!="1") return;
    constexpr size_t rows=7, cols=9;
    Limb512 one{}, zero{};
    one.sign=1; one.exp=1; one.m[7]=1ULL<<63;
    zero.set_zero(); zero.sign=1;
    for (bool both:{false,true}) {
        std::vector<Limb512> z(rows*cols*(1+both),zero);
        auto device=bdsqr_transport(rows,cols,both,{-4096,3072},16);
        device->upload(z.data());
        for (int s=0;s<3;++s) {
            auto p=device->acquire(0,cols-1,true);
            for (size_t j=0;j<cols-1;++j) p[j]={one,zero,0};
            device->apply(0,cols-1,true);
        }
        device->drain();
        if (device->stats.waves!=1 || device->stats.window_waves!=(mode=="1" ? 1u : 0u)) {
            std::fprintf(stderr,"FAIL BDSQR window dispatch (mode %s, complex=%d)\n",mode.c_str(),both);
            ++errors;
        }
    }
}
#endif
bool same(mpfr_srcptr a, mpfr_srcptr b) {
    return mpfr_get_prec(a)==mpfr_get_prec(b) && mpfr_signbit(a)==mpfr_signbit(b) &&
           (mpfr_equal_p(a,b) || (mpfr_nan_p(a) && mpfr_nan_p(b)));
}
bool same(const REAL &a, const REAL &b) { return same(a.get_mpfr_t(),b.get_mpfr_t()); }
bool same(const COMPLEX &a, const COMPLEX &b) {
    return same(mpc_realref(a.mpc_data()),mpc_realref(b.mpc_data())) &&
           same(mpc_imagref(a.mpc_data()),mpc_imagref(b.mpc_data()));
}
mpfr_ptr part(REAL &x) { return x.get_mpfr_t(); }
mpfr_ptr part(COMPLEX &x) { return mpc_realref(x.mpc_data()); }
void fill(mpfr_ptr x, long i) {
    if (i%4 < 2) mpfr_set_zero(x, i%2 ? -1 : 1);
    else {
        mpfr_set_si(x,i%23-11,MPFR_RNDN);
        mpfr_div_ui(x,x,29,MPFR_RNDN);
    }
}
template<class T> struct Case {
    static constexpr bool real = std::is_same_v<T,REAL>;
    const char *side;
    INTEGER n,v,r,k,lv,lu,lc,info=-73;
    std::vector<REAL> d,e,w;
    std::vector<T> vt,u,c;
    Case(const char *s, INTEGER m, int mask) : side(s),n(m),v(mask&1?n+4:0),r(mask&2?n+2:0),k(mask&4?n/2+2:0),
        lv(n+2),lu(r+4),lc(n+4),d(n),e(n-1),w(4*n),vt(lv*v),u(lu*n),c(lc*k) {
        for (long i=0;i<n;++i) {
            d[i]=(*s=='L' ? n-i : i+1)*(i%3 ? 1 : -1);
            if (i<n-1) e[i]=i%2 ? -0.25 : 0.125;
        }
        for (auto &x:w) x=-17;
        for (auto a:{&vt,&u,&c}) for (size_t i=0;i<a->size();++i) {
            fill(part((*a)[i]),i);
            if constexpr (!real) fill(mpc_imagref((*a)[i].mpc_data()),i/3+1);
        }
    }
    template<class Fn> auto call(Fn f) {
        return f(side,n,v,r,k,d.data(),e.data(),vt.data(),lv,u.data(),lu,c.data(),lc,w.data(),info);
    }
    void test(bool expected, const char *label, bool proxy=false) { test(expected,label,proxy,*this); }
    void test(bool expected, const char *label, bool proxy, Case ref, bool fallback=false) {
#ifdef BDSQR_INSTRUMENTED
        using namespace bdsqr_test;
        if (!proxy && expected && std::string(std::getenv("MPLAPACK_MPFR_BDSQR_CUDA_VERBOSE"))=="0") {
            stats={};
            Case(*this).test(true,label,true);
        }
#endif
        if (expected || fallback) {
            setenv(gate,"0",1);
#ifdef BDSQR_INSTRUMENTED
            if (proxy) ref.call([](auto &&...args){ oracle(args...); });
            else
#endif
            if constexpr (real) ref.call(Rbdsqr); else ref.call(Cbdsqr);
            setenv(gate,"1",1);
        }
        bool used;
#ifdef BDSQR_INSTRUMENTED
        if (proxy) used=call([](auto &&...args){ return direct(args...); });
        else
#endif
        if (fallback) {
            if constexpr (real) call(Rbdsqr); else call(Cbdsqr);
            used=false; // the direct refusal is checked separately
        } else if constexpr (real) used=call(Rbdsqr_mpfr_cuda); else used=call(Cbdsqr_mpfr_cuda);
        auto fail=[&](const char *field,size_t i) {
            ++errors;
            std::fprintf(stderr,"FAIL %cbdsqr %s %s n=%ld used=%d info=%ld %s[%zu]\n",
                         real?'R':'C',side,label,long(n),used,long(info),field,i);
        };
#ifdef BDSQR_INSTRUMENTED
        if (proxy) {
            if (expected && stats.cpu.size()!=stats.gpu.size()) fail("event count",0);
            for (size_t i=0;expected && i<std::min(stats.cpu.size(),stats.gpu.size());++i) {
                auto &x=stats.cpu[i], &y=stats.gpu[i];
                if (x.target!=y.target || x.kind!=y.kind || x.first!=y.first || x.width!=y.width ||
                    !same(x.cs,y.cs) || !same(x.sn,y.sn)) { fail("rotation",i); break; }
            }
            if (stats.limited && info<=0) fail("nonconvergence",0);
            if (stats.fault!=none && !stats.injected) fail("fault not reached",0);
            const size_t active = !!v + !!r + !!k;
            if (expected && (stats.uploads!=active || stats.downloads!=active)) fail("transfers",0);
            if (expected && (n==2 ? (stats.rotations!=active || stats.sweeps) : (!stats.sweeps || !stats.pairs))) fail("counts",0);
            if (!expected && stats.fault==none && stats.allocations && !stats.expect_scalar_failure) fail("late refusal",0);
        }
#endif
        if (expected!=used || info!=ref.info) fail("dispatch/info",0);
        auto compare=[&](const auto &x,const auto &y,const char *name) {
            for (size_t i=0;i<x.size();++i) if (!same(x[i],y[i])) { fail(name,i); break; }
        };
        compare(d,ref.d,"D"); compare(e,ref.e,"E"); compare(w,ref.w,"WORK");
        compare(vt,ref.vt,"VT"); compare(u,ref.u,"U"); compare(c,ref.c,"C");
    }
};
template<class T> void suite(bool small, bool gated) {
    using A=Case<T>;
    if (gated) { A("U",9,7).test(false,"CPU policy"); return; }
    setenv("MPLAPACK_MPFR_BDSQR_CUDA_VERBOSE","1",1);
    A("L",9,7).test(true,"rectangular");
    if (small) return;
    setenv("MPLAPACK_MPFR_BDSQR_CUDA_VERBOSE","0",1);
    A("U",2,7).test(true,"ROT only");
#ifdef BDSQR_INSTRUMENTED
    using namespace bdsqr_test;
    for (auto fault:{allocation,upload,packet,download}) {
        stats={}; stats.fault=fault;
        A("L",9,7).test(false,"fault",true);
    }
    for (auto side:{"U","L"}) {
        stats={}; stats.limited=true;
        A partial(side,9,7);
        partial.e[5]=0;
        partial.test(true,"iteration limit",true);
    }
    stats={};
#endif
    setenv("MPLAPACK_MPFR_BDSQR_CUDA_HOST_BYTES",A::real?"80000":"145000",1);
    A("U",9,7).test(false,"aggregate budget");
#ifdef BDSQR_INSTRUMENTED
    A("U",9,7).test(false,"aggregate budget",true);
#endif
    unsetenv("MPLAPACK_MPFR_BDSQR_CUDA_HOST_BYTES");
    const char *wave=std::getenv("MPLAPACK_MPFR_BDSQR_CUDA_WAVE");
    const bool hadWave=wave!=nullptr;
    const std::string savedWave=wave?wave:"";
    for (auto mode:{"0","1"}) {
        setenv("MPLAPACK_MPFR_BDSQR_CUDA_WAVE",mode,1);
        for (auto s:{"U","L"}) for (int mask=1;mask<=7;++mask)
            A(s,mask==7?33:7,mask).test(true,"quiet");
        // Opposite endpoint order selects the other chase direction.
        // A zero interior diagonal forces the relative-accuracy zero shift.
        for (bool reverse:{false,true}) for (bool zero:{false,true}) {
            A a("U",67,7);
            if (reverse) std::reverse(a.d.begin(),a.d.end());
            if (zero) a.d[30]=0;
            a.test(true,zero ? "zero shift" : "shifted");
        }
        A blocks("U",73,7);
        blocks.e[34]=blocks.e[36]=0;
        std::reverse(blocks.d.begin()+37,blocks.d.end());
        blocks.test(true,"split reversal and ROT");
    }
    // Exercise both packet capacities with a rectangular identity target.
    for (int rows:{703,705}) {
        A a("U",35,2);
        a.r=rows; a.lu=rows+2;
        a.u.assign(a.lu*a.n,T(0.));
        for (int j=0;j<a.n;++j) a.u[j*(a.lu+1)]=T(1.);
        a.test(true,"tall identity");
    }
    A split("U",7,7);
    split.e[1]=split.e[2]=split.e[3]=0;
    split.d[2]=split.d[3]=-4;
    split.test(true,"split/tie");
    A("U",9,0).test(false,"values");
    A diagonal("U",7,7);
    for (auto &x:diagonal.e) x=0;
    diagonal.test(false,"no vector kernels");
    A inactive("L",9,1);
    mpfr_set_nan(part(inactive.u[0]));
    mpfr_set_nan(part(inactive.vt[9])); // padding
    inactive.test(true,"inactive storage");
    auto emin=mpfr_get_emin(), emax=mpfr_get_emax();
    if (mpfr_set_emin(-32765) || mpfr_set_emax(32768)) std::abort();
    A("L",9,7).test(true,"LAPACK range");
    for (long power:{-8000,8000}) {
        A scaled("L",9,7);
        for (auto p:{&scaled.d,&scaled.e}) for (auto &x:*p)
            mpfr_mul_2si(part(x),part(x),power,MPFR_RNDN);
        scaled.test(true,"scaled");
    }
    A zeros("U",9,7);
    mpfr_set_zero(part(zeros.d[1]),-1);
    mpfr_set_zero(part(zeros.e[2]),-1);
    zeros.test(true,"negative zero");
    for (int shift:{-508,-505}) {
        A near("U",7,7);
        mpfr_set_ui_2exp(part(near.e[3]),1,shift,MPFR_RNDN);
        near.test(true,"near split threshold");
    }
    A stale("U",2,7);
    mpfr_set_ui_2exp(part(stale.c[0]),1,1200,MPFR_RNDN);
    A before=stale; // MPC copies can round in the narrower range.
    if (mpfr_set_emin(-1536) || mpfr_set_emax(1200)) std::abort();
    stale.test(false,"C above current emax",false,std::move(before));
    if (expect_fixed()) {
        // LASV2 can represent the ratio but not its square.
        A under("U",2,7);
        mpfr_set_ui_2exp(part(under.d[0]),1,1000,MPFR_RNDN);
        under.d[1]=1;
        under.e[0]=1;
#ifdef BDSQR_INSTRUMENTED
        stats={}; stats.expect_scalar_failure=true;
        A(under).test(false,"scalar underflow",true);
        if (!stats.uploads || stats.rotations || stats.downloads) ++errors;
#endif
        under.test(false,"scalar underflow");
        under.test(false,"scalar underflow public fallback",false,under,true);
        // Leading 2x2 overflows LASV2 after the trailing block has submitted.
        A lateScalar("U",9,7);
        lateScalar.e[1]=0;
        // Keep |D[0]|+|E[0]| representable in the initial sminoa scan.
        mpfr_set_ui_2exp(part(lateScalar.d[0]),3,1197,MPFR_RNDN);
        mpfr_set_ui_2exp(part(lateScalar.d[1]),15,1196,MPFR_RNDN);
        mpfr_set_ui_2exp(part(lateScalar.e[0]),1,1199,MPFR_RNDN);
#ifdef BDSQR_INSTRUMENTED
        stats={}; stats.expect_scalar_failure=true;
        A(lateScalar).test(false,"scalar overflow",true);
        if (!stats.sweeps || stats.downloads) ++errors;
#endif
        lateScalar.test(false,"scalar overflow");
        lateScalar.test(false,"scalar overflow public fallback",false,lateScalar,true);
    }
    A edge("U",2,7);
    mpfr_set_ui_2exp(part(edge.c[0]),1,1199,MPFR_RNDN);
    edge.test(true,"upper endpoint");
    A tiny("U",2,7);
    mpfr_set_ui_2exp(part(tiny.c[0]),1,-1537,MPFR_RNDN);
    tiny.c[1]=T(1.);
    tiny.test(false,"hidden product in last download");
    // The trailing block converges before the isolated leading ROT.
    A tail("U",67,7);
    tail.e[1]=0;
    tail.c[1]=T(1.);
    A(tail).test(true,"late ROT control");
    mpfr_set_ui_2exp(part(tail.c[0]),1,-1537,MPFR_RNDN);
    tail.test(false,"late ROT after waves");
    tail.test(false,"late ROT public fallback",false,tail,true);
    if (hadWave) setenv("MPLAPACK_MPFR_BDSQR_CUDA_WAVE",savedWave.c_str(),1);
    else unsetenv("MPLAPACK_MPFR_BDSQR_CUDA_WAVE");
    if (mpfr_set_emin(-512) || mpfr_set_emax(128)) std::abort();
    A("U",2,7).test(true,"tight scalar range");
    if (mpfr_set_emax(64)) std::abort();
    A("U",2,7).test(!expect_fixed(),"pow overflow");
    if (mpfr_set_emin(-511)) std::abort();
    A("U",2,7).test(false,"epsilon guard");
    if (mpfr_set_emin(emin) || mpfr_set_emax(emax)) std::abort();
    A late("U",2,7);
    mpfr_set_ui_2exp(part(late.c[0]),1,mpfr_get_emin()-1,MPFR_RNDN);
    late.test(false,"device intermediate underflow");
    A mixed("U",9,7);
    mpfr_prec_round(part(mixed.u[0]),256,MPFR_RNDN);
    mixed.test(false,"precision");
    if constexpr (!A::real) {
        A imag("U",9,7);
        mpfr_prec_round(mpc_imagref(imag.vt[0].mpc_data()),256,MPFR_RNDN);
        imag.test(false,"imaginary precision");
    }
    A inf("L",9,7);
    mpfr_set_inf(part(inf.c[1]),1);
    inf.test(false,"nonfinite");
    A a("U",9,7);
    for (auto key:{gate,"MPLAPACK_MPFR_CUDA","MPLAPACK_MPFR_LAPACK_CUDA","MPLAPACK_MPFR_CUDA_NGPUS"}) {
        setenv(key,"0",1); a.test(false,key); setenv(key,"1",1);
    }
    setenv("MPLAPACK_MPFR_BDSQR_CUDA_MIN","10",1); a.test(false,"threshold");
    setenv("MPLAPACK_MPFR_BDSQR_CUDA_MIN","9",1); a.test(true,"inclusive");
    setenv("MPLAPACK_MPFR_BDSQR_CUDA_MIN","2",1);
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDN,MPFR_RNDZ);
    a.test(false,"MPC rounding");
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDN);
    std::fesetround(FE_UPWARD); a.test(false,"rounding"); std::fesetround(FE_TONEAREST);
}
}
int main(int argc,char **argv) {
    const std::string mode=argc>1?argv[1]:"";
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    if (!__builtin_cpu_supports("bmi2") || !__builtin_cpu_supports("adx")) return 77;
#endif
    if (gmpfrxx_mkII::detail::build_options::enable_fma) return 77;
    int count=0;
    if (cudaGetDeviceCount(&count)!=cudaSuccess || !count) return 77;
#ifdef BDSQR_TEST_INTERNAL_TRANSPORT
    check_window_dispatch();
#endif
    mpfrxx::set_default_precision_bits(512);
    setenv("MPLAPACK_MPFR_CUDA_L12","0",1); // keep the oracle on CPU
    setenv("MPLAPACK_MPFR_CPU_FREAL",mode=="disabled"?"0":"1",1);
    if (mode=="default") unsetenv("MPLAPACK_MPFR_CPU_FREAL_MIN");
    else setenv("MPLAPACK_MPFR_CPU_FREAL_MIN",mode=="minimum"?"730":"0",1);
    setenv("MPLAPACK_MPFR_CPU_FREAL_L12_PREC",mode=="l12"?"256":"512",1);
    setenv("MPLAPACK_MPFR_BDSQR_CUDA_MIN","2",1);
    for (auto key:{gate,"MPLAPACK_MPFR_CUDA","MPLAPACK_MPFR_LAPACK_CUDA","MPLAPACK_MPFR_CUDA_NGPUS"}) setenv(key,"1",1);
    bool gated=mode=="disabled" || mode=="minimum" || mode=="l12";
    if (mode=="default") {
        setenv("MPLAPACK_MPFR_BDSQR_CUDA_VERBOSE","0",1);
        for (auto side:{"U","L"}) {
            Case<REAL> a(side,9,7);
            a.v=a.r=a.k=1;
            a.e[6]=0;
            a.test(true,"narrow");
            Case<COMPLEX> narrow(side,9,7);
            narrow.v=narrow.r=narrow.k=1;
            narrow.e[6]=0;
            narrow.test(true,"narrow");
            Case<COMPLEX> crossing(side,33,7);
            crossing.v=crossing.r=crossing.k=17;
            crossing.test(true,"LASR crossover");
            for (int signs=0; signs<16; ++signs) {
                Case<COMPLEX> b(side,9,7);
                b.v=b.r=b.k=1;
                b.e[6]=0;
                for (int j=0;j<9;++j) for (auto *z:{&b.vt[j],&b.c[j],&b.u[j*b.lu]}) {
                    int bits=signs >> (2*(j%2));
                    mpfr_set_zero(part(*z),bits&1?-1:1);
                    mpfr_set_zero(mpc_imagref(z->mpc_data()),bits&2?-1:1);
                }
                b.test(true,"narrow signed zeros");
            }
        }
    } else {
        // Exercise the inherited setting (including the unset default) first.
        for (bool alternate:{false,true}) {
            if (alternate) setenv(fixedKey,expect_fixed()?"0":"1",1);
            if (mode!="small") suite<REAL>(false,gated);
            suite<COMPLEX>(mode=="small",gated);
        }
    }
    std::printf("MPFR BDSQR %s: %d failures\n",mode.c_str(),errors);
    return errors!=0;
}
