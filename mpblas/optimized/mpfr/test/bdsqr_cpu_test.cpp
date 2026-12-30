// Exercise the public CPU dispatch against the generated driver and rotations.
#include <mpblas.h>
#include <mplapack.h>
#include <mplapack_arithmetic_params.h>
#include <mplapack_arithmetic_params_double.h>
#include <cstdio>
#include <cfenv>
#include <cstring>
#include <cstdlib>
#include <type_traits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "../openmp/Rfreal_state.h"

// Return instead of terminating on invalid arguments.
static int bad_argument;
void Mxerbla(const char *, int i) { bad_argument=i; }
bool mplapack_bdsqr_fixed_cpu();

namespace oracle {
#include "../../../../mplapack/reference/Rlasr.cpp"
#include "../../../../mplapack/reference/Clasr.cpp"
#include "../../../reference/Rrot.cpp"
#include "../../../reference/CRrot.cpp"
#include "../../../reference/Rscal.cpp"
#include "../../../reference/CRscal.cpp"
#include "../../../reference/Rswap.cpp"
#include "../../../reference/Cswap.cpp"
#ifdef BDSQR_TEST_LIMIT
#define iceil(x) INTEGER(0)
#endif
#include "../../../../mplapack/reference/Rbdsqr.cpp"
#include "../../../../mplapack/reference/Cbdsqr.cpp"
#undef iceil
}

namespace {
bool equal_part(mpfr_srcptr a, mpfr_srcptr b) {
    return mpfr_get_prec(a)==mpfr_get_prec(b) && mpfr_signbit(a)==mpfr_signbit(b) &&
           (mpfr_equal_p(a,b) || (mpfr_nan_p(a) && mpfr_nan_p(b)));
}
bool same(const REAL &a, const REAL &b) { return equal_part(a.get_mpfr_t(),b.get_mpfr_t()); }
bool same(const COMPLEX &a, const COMPLEX &b) {
    return equal_part(mpc_realref(a.mpc_data()),mpc_realref(b.mpc_data())) &&
           equal_part(mpc_imagref(a.mpc_data()),mpc_imagref(b.mpc_data()));
}
void fill(mpfr_ptr x, long i) {
    if (i%4 < 2) mpfr_set_zero(x, i%2 ? -1 : 1);
    else mpfr_set_si(x,i%23-11,MPFR_RNDN);
}

template<class T> void check(const char *side, INTEGER n, int mask, int kind, bool require_fixed=false) {
    constexpr bool real = std::is_same_v<T,REAL>;
    const INTEGER v=mask&1?n+4:0, r=mask&2?n+2:0, k=mask&4?n/2+2:0;
    const INTEGER lv=n+2, lu=r+4, lc=n+4;
    struct Data {
        std::vector<REAL> d,e,w;
        std::vector<T> vt,u,c;
        INTEGER info=-1;
    } x;
    x.d.resize(n); x.e.resize(n); x.w.resize(4*n,REAL(-17));
    x.vt.resize(lv*v); x.u.resize(lu*n); x.c.resize(lc*k);
    for (INTEGER i=0;i<n;++i) {
        x.d[i]=(*side=='L' ? n-i : i+1)*(i%3 ? 1 : -1);
        x.e[i]=i%2 ? -0.25 : 0.125;
        if (kind==1) {
            x.d[i]=i%3-1;
            if (i%4==0) x.e[i]=0;
        }
        if (kind==2 && i==n/2) x.d[i]=0;
        if (kind==3 || kind==4) {
            for (auto p : {&x.d[i],&x.e[i]})
                mpfr_mul_2si(p->get_mpfr_t(),p->get_mpfr_t(),kind==3?800:-800,MPFR_RNDN);
        }
        if (kind==5 || (kind==11 && i>=4)) x.e[i]=0;
        if (kind==12) mpfr_set_ui_2exp(x.e[i].get_mpfr_t(),1,-520,MPFR_RNDN);
        if (kind==13 && i%2) x.e[i]=0;
    }
    if (kind==6) mpfr_set_ui_2exp(x.d[n/2].get_mpfr_t(),1,mpfr_get_emin()-1,MPFR_RNDN);
    for (auto a:{&x.vt,&x.u,&x.c}) for (size_t i=0;i<a->size();++i) {
        if constexpr (real) fill((*a)[i].get_mpfr_t(),i);
        else {
            fill(mpc_realref((*a)[i].mpc_data()),i);
            fill(mpc_imagref((*a)[i].mpc_data()),i/3+1);
        }
    }
    // The trailing block rotates before the isolated leading LASV2 overflows
    // (7), or a final ROT product underflows (8). Retry must not double-rotate.
    if (kind==7 || kind==8) {
        x.e[1]=0;
        if (kind==7) {
            mpfr_set_ui_2exp(x.d[0].get_mpfr_t(),3,1197,MPFR_RNDN);
            mpfr_set_ui_2exp(x.d[1].get_mpfr_t(),15,1196,MPFR_RNDN);
            mpfr_set_ui_2exp(x.e[0].get_mpfr_t(),1,1199,MPFR_RNDN);
        } else {
            x.c[1]=T(1.);
            mpfr_ptr p;
            if constexpr (real) p=x.c[0].get_mpfr_t();
            else p=mpc_realref(x.c[0].mpc_data());
            mpfr_set_ui_2exp(p,1,-1537,MPFR_RNDN);
        }
    }
    Data y=x;
    if (kind==9) for (auto p:{&x,&y})
        mpfr_prec_round(p->d[3].get_mpfr_t(),257,MPFR_RNDN);
    auto call=[&](Data &a, auto f) {
        f(side,n,v,r,k,a.d.data(),a.e.data(),a.vt.data(),lv,a.u.data(),lu,a.c.data(),lc,a.w.data(),a.info);
    };
    if constexpr (real) call(x,oracle::Rbdsqr); else call(x,oracle::Cbdsqr);
    const auto before=mplapack_bdsqr_done.load();
    if constexpr (real) call(y,Rbdsqr); else call(y,Cbdsqr);
    auto fail=[&](const char *what,size_t i) {
        std::fprintf(stderr,"%cbdsqr %s n=%ld mask=%d kind=%d %s[%zu] info=%ld/%ld\n",
                     real?'R':'C',side,long(n),mask,kind,what,i,long(x.info),long(y.info));
        std::abort();
    };
    if (x.info!=y.info) fail("info",0);
    const auto commits=mplapack_bdsqr_done.load()-before;
    if ((!mask || kind==5 || kind>=7 || mpfr_get_prec(x.d[0].get_mpfr_t())!=512) && commits)
        fail("unexpected fixed commit",0);
    if (require_fixed && commits!=1) fail("fixed commits",0);
#ifdef BDSQR_TEST_LIMIT
    if (require_fixed && y.info<=0) fail("iteration limit",0);
#endif
    auto compare=[&](auto &a,auto &b,const char *what) {
        for (size_t i=0;i<a.size();++i) if (!same(a[i],b[i])) fail(what,i);
    };
    compare(x.d,y.d,"D"); compare(x.e,y.e,"E"); compare(x.w,y.w,"WORK");
    compare(x.vt,y.vt,"VT"); compare(x.u,y.u,"U"); compare(x.c,y.c,"C");
}

void suite(bool require_fixed) {
    mpfrxx::set_default_precision_bits(512);
    mpfrxx::set_default_mpc_precision_bits(512);
    check<REAL>("L",32,7,0,require_fixed);
    check<COMPLEX>("U",32,7,0,require_fixed);
    for (auto s:{"U","L"}) for (int mask=0;mask<=7;++mask) {
        check<REAL>(s,10,mask,0,require_fixed && mask);
        check<COMPLEX>(s,10,mask,0,require_fixed && mask);
#ifndef BDSQR_TEST_LIMIT
        check<REAL>(s,11,mask,mask%6+1);
        check<COMPLEX>(s,11,mask,mask%6+1);
#endif
    }
}
}
int main(int argc,char **argv) {
    const bool require_fixed=argc==1 || std::strcmp(argv[1],"disabled")!=0;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    if (require_fixed && (!__builtin_cpu_supports("bmi2") || !__builtin_cpu_supports("adx"))) {
        std::puts("SKIP: CPU lacks BMI2 or ADX");
        return 77;
    }
#endif
#ifdef _OPENMP
    for (int p=1;p<=4;++p) {
        omp_set_num_threads(p);
        suite(require_fixed);
    }
#pragma omp parallel num_threads(2)
#pragma omp single
#endif
    suite(require_fixed);
    mpfrxx::set_default_precision_bits(512);
    mpfrxx::set_default_mpc_precision_bits(512);
#ifndef BDSQR_TEST_LIMIT
    if (!require_fixed && mplapack_bdsqr_fixed_cpu()) std::abort();
    for (int i:{9,11,13}) {
        INTEGER info;
        auto invalid = [&](auto f) {
            bad_argument=0;
            f("U",10,10,10,10,nullptr,nullptr,nullptr,10-(i==9),nullptr,10-(i==11),nullptr,10-(i==13),nullptr,info);
            if (info!=-i || bad_argument!=i) std::abort();
        };
        invalid(Rbdsqr); invalid(Cbdsqr);
    }
    check<REAL>("U",16,7,13); check<COMPLEX>("L",16,7,13);
    for (int kind:{9,11,12}) {
        check<REAL>("U",10,7,kind); check<COMPLEX>("L",10,7,kind);
    }
    mpfrxx::set_default_rounding_mode(MPFR_RNDD);
    check<REAL>("U",10,7,10);
    mpfrxx::set_default_rounding_mode(MPFR_RNDN);
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDU);
    check<COMPLEX>("L",10,7,10);
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDN);
    std::fesetround(FE_DOWNWARD);
    check<REAL>("L",10,7,10);
    std::fesetround(FE_TONEAREST);
    auto lo=mpfr_get_emin(), hi=mpfr_get_emax();
    mpfr_set_emin(-1536); mpfr_set_emax(1200);
    for (int kind:{7,8}) {
        check<REAL>("U",12,7,kind); check<COMPLEX>("U",12,7,kind);
    }
    for (long limit:{-1536L,-512L,-511L}) {
        mpfr_set_emin(limit); mpfr_set_emax(128);
        check<REAL>("L",12,7,6); check<COMPLEX>("U",12,7,6);
    }
    mpfr_set_emin(-512); mpfr_set_emax(64);
    check<REAL>("U",10,7,0); check<COMPLEX>("L",10,7,0);
    mpfr_set_emin(lo); mpfr_set_emax(hi);
    for (int n:{1,2,3}) {
        check<REAL>("U",n,7,0); check<COMPLEX>("L",n,7,0);
    }
    mpfrxx::set_default_precision_bits(257);
    mpfrxx::set_default_mpc_precision_bits(257);
    check<REAL>("U",9,3,0); check<COMPLEX>("L",9,4,0);
    if (!require_fixed && mplapack_bdsqr_done.load()) std::abort();
#endif
}
