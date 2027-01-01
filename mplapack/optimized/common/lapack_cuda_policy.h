#pragma once
// Host dispatch only. See CUDA_DEFAULTS.md. No device queries or cached ICVs.
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#if defined(_OPENMP) && !defined(__CUDACC__)
#include <omp.h>
#endif

#if defined(__GNUC__)
#pragma GCC visibility push(hidden)
#endif
// Tag both the out-of-line helpers and their inline callers: a static
// link must not coalesce policy calls across precision libraries.
#if defined(MPLAPACK_BUILD_WITH_DD)
#define MPLAPACK_ATTEMPT_NS dd_backend
#elif defined(MPLAPACK_BUILD_WITH_TD)
#define MPLAPACK_ATTEMPT_NS td_backend
#elif defined(MPLAPACK_BUILD_WITH_QD)
#define MPLAPACK_ATTEMPT_NS qd_backend
#elif defined(MPLAPACK_BUILD_WITH_MPFR)
#define MPLAPACK_ATTEMPT_NS mpfr_backend
#endif
namespace lapack_cuda {
#ifdef MPLAPACK_ATTEMPT_NS
inline namespace MPLAPACK_ATTEMPT_NS {
#endif
#ifndef __CUDACC__
inline int host_threads() {
#ifdef _OPENMP
    if (omp_in_parallel() && omp_get_active_level() >= omp_get_max_active_levels()) return 1;
    return omp_get_max_threads();
#else
    return 1;
#endif
}
#endif
#if defined(__CUDACC__) || defined(MPLAPACK_CUDA_THREAD_HELPER)
int threads();
#else
inline int threads() { return host_threads(); } // standalone C++ policy tests and bridges
#endif

enum Backend { dd, td, qd, mpfr };
enum Op { getrf, potrf, gesv, posv, getrs, potrs, trtri, lauum, potri, getri,
          steqr, bdsqr, sytrd, gebrd, geqrf, orgqr };
inline Backend backend(const char *prefix) {
    if (!std::strncmp(prefix,"MPLAPACK_TD",11)) return td;
    if (!std::strncmp(prefix,"MPLAPACK_QD",11)) return qd;
    if (!std::strncmp(prefix,"MPLAPACK_MPFR",13)) return mpfr;
    return dd;
}
constexpr long off = -2, absent = -1;
struct Pair { long r,c; };
struct Row { const char *real,*imag; Pair few[4], many[4]; };
constexpr Pair no{off,off};
inline constexpr Row table[] = {
    //                      dd        td        qd        mpfr           dd           td         qd          mpfr
    {"RGETRF","CGETRF", {{256,384},{128,128},{128,128},{512,512}}, {{2048,2048},{1024,1024},{512,512},{1024,1024}}},
    {"RPOTRF","CPOTRF", {{384,512},{256,512},{256,512},{512,512}}, {{4096,off},{512,off},{512,off},{2048,4096}}},
    {"RGESV","CGESV",   {{256,384},{1024,1024},{512,512},{1024,off}}, {no,no,no,{1024,off}}},
    {"RPOSV","CPOSV",   {{512,512},{512,off},{512,off},no}, {no,no,no,no}},
    {"RGETRS","CGETRS", {{192,128},{128,128},{128,128},{384,128}}, {no,no,no,{2048,2048}}},
    {"RPOTRS","CPOTRS", {{512,384},{384,128},{256,256},{384,192}}, {no,no,no,{2048,2048}}},
    {"RTRTRI","CTRTRI", {{640,320},{384,128},{320,128},no}, {{1024,1024},{1024,512},{1024,512},no}},
    {"RLAUUM","CLAUUM", {{128,128},{128,128},{128,128},no}, {{256,256},{256,256},{256,256},no}},
    {"RPOTRI","CPOTRI", {{192,128},{192,128},{128,128},no}, {{512,512},{512,512},{512,512},no}},
    {"RGETRI","CGETRI", {{192,256},{128,128},{128,128},no}, {{512,512},{512,512},{512,512},no}},
    {"RSTEQR","CSTEQR", {{64,64},{64,64},{64,64},{64,64}}, {{128,128},{128,128},{128,128},no}},
    {"RBDSQR","CBDSQR", {{64,64},{64,64},{64,64},{64,64}}, {{128,128},{128,128},{128,128},no}},
    {"RSYTRD","CHETRD", {{160,160},{160,160},{160,160},{128,128}}, {{512,512},{512,512},{512,512},no}},
    {"RGEBRD","CGEBRD", {{160,160},{160,160},{160,160},{192,192}}, {{512,512},{512,512},{512,512},no}},
    {"RGEQRF","CGEQRF", {{192,192},{192,192},{192,192},no}, {{1024,1024},{1024,1024},{1024,1024},no}},
    {"RORGQR","CUNGQR", {{192,192},{192,192},{192,192},{255,255}}, {{1024,1024},{1024,1024},{1024,1024},no}}
};
inline long minimum(Backend b, Op op, bool c, int nt) {
    const Pair p = (nt <= 8 ? table[op].few : table[op].many)[b];
    return c ? p.c : p.r;
}
inline bool meets(long long n, long limit) { return limit >= 0 && n >= limit; }
inline long parse(const char *s) {
    if (!s || !*s) return absent;
    if (!std::strcmp(s,"never")) return off;
    if (s[std::strspn(s,"0123456789")]) return absent;
    errno = 0;
    long v = std::strtol(s,nullptr,10);
    return errno ? absent : v;
}
// Build the environment names from the routine table at compile time. Only
// their values (not their spelling) need to be resolved on each call.
struct Key {
    char text[48]{};
    constexpr Key(const char *prefix="",const char *name="",const char *suffix="") {
        int i=0;
        while (*prefix) text[i++]=*prefix++;
        while (*name) text[i++]=*name++;
        while (*suffix) text[i++]=*suffix++;
    }
};
struct Keys {
    Key order[orgqr+1][2]{}, rhs[2][2]{};
    Key common, inverse, driver, solve, width;
    constexpr Keys(const char *prefix)
        : common(prefix,"LAPACK_CUDA_MIN"), inverse(prefix,"LAPACK_INVERSE_CUDA_MIN"),
          driver(prefix,"LAPACK_DRIVER_CUDA_MIN"), solve(prefix,"LAPACK_SOLVE_CUDA_MIN"),
          width(prefix,"LAPACK_SOLVE_CUDA_MIN_RHS") {
        for (int i=getrf;i<=orgqr;++i) for (int c=0;c<2;++c) {
            const char *name=c ? table[i].imag : table[i].real;
            order[i][c]=Key(prefix,name,"_CUDA_MIN");
            if (i==getrs || i==potrs) rhs[i-getrs][c]=Key(prefix,name,"_CUDA_MIN_RHS");
        }
    }
};
inline constexpr Keys keys[]={"MPLAPACK_DD_","MPLAPACK_TD_","MPLAPACK_QD_","MPLAPACK_MPFR_"};
inline long specific(Backend b, Op op, bool c) {
    return parse(std::getenv(keys[b].order[op][c].text));
}
inline long legacy(const Key &key,long fallback,bool negative_veto=false) {
    const char *s=std::getenv(key.text);
    if (!s) return fallback;
    char *end;
    long v=std::strtol(s,&end,10);
    if (end==s || *end) return fallback;
    return v>=0 ? v : negative_veto ? off : fallback;
}
inline long setting(Backend b,Op op,bool c) {
    long v=specific(b,op,c);
    if (v!=absent) return v;
    bool inverse=op>=trtri && op<=getri;
    // Legacy MPFR inverse settings, unlike other families, veto on negatives.
    bool veto=inverse && b==mpfr;
    const Keys &k=keys[b];
    v=legacy(k.common,absent,veto);
    if (op<=potrf) return v;
    return legacy(inverse ? k.inverse : op<=posv ? k.driver : k.solve,v,veto);
}
inline bool enabled(const char *prefix,Op op,bool c,long long n) {
    Backend b=backend(prefix);
    long v=setting(b,op,c);
    return meets(n,v==absent ? minimum(b,op,c,threads()) : v);
}
inline bool inverse_enabled(const char *prefix,int kind,bool c,long long n) {
    return enabled(prefix,static_cast<Op>(trtri+kind),c,n);
}
inline bool solve(Backend b,Op op,bool c,int nt,char orientation,long n,long rhs,
                  long order=absent,long width=absent,long factor=absent) {
    bool driver=op==gesv || op==posv, chol=op==posv || op==potrs;
    bool measured=orientation==(chol?'L':'N');
    if (order!=absent) {
        // Forced BF solves allow narrow RHS. MPFR has a separate width floor.
        if (width==absent) width=b==mpfr ? 2048 : 0;
        return meets(n,order) && (driver || meets(rhs,width));
    }
    // MPFR's original gates remain available even for other orientations.
    if (b==mpfr) {
        if (driver && nt>8) return meets(n,minimum(b,op,c,nt));
        if (!driver && n>=2048 && meets(rhs,width==absent ? 2048 : width)) return true;
        if (nt>8) return false;
    }
    if (!measured || !meets(n,minimum(b,op,c,nt))) return false;
    if (driver && !meets(n,factor==absent ? minimum(b,chol?potrf:getrf,c,nt) : factor)) return false;
    if (width==absent) width=(b==mpfr ? !c : chol && !(b==td && c)) ? n : 128;
    return meets(rhs,width);
}
inline bool solver(const char *prefix,bool driver,bool chol,bool c,char f,long n,long rhs) {
    Backend b=backend(prefix);
    Op op=driver ? (chol?posv:gesv) : (chol?potrs:getrs);
    long order=setting(b,op,c), width=absent, factor=absent;
    int nt=order==absent ? threads() : 1;
    if (!meets(n,order==absent ? minimum(b,op,c,nt) : order)) return false;
    if (!driver) {
        if (order==absent && f!=(chol?'L':'N') && !(b==mpfr && n>=2048)) return false;
        width=parse(std::getenv(keys[b].rhs[op-getrs][c].text));
        if (width==absent) width=legacy(keys[b].width,absent);
    } else if (order==absent) {
        if (chol && f!='L') return false;
        // Common minimum already known absent.
        factor=specific(b,chol?potrf:getrf,c);
    }
    return solve(b,op,c,nt,f,n,rhs,order,width,factor);
}
#ifdef MPLAPACK_ATTEMPT_NS
}
#endif
} // namespace lapack_cuda
#if defined(__GNUC__)
#pragma GCC visibility pop
#endif
