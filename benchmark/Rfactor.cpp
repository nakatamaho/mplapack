// Reproducible factorization and eigensolver timings; separate from the legacy
// drivers and their benchmark/results output contracts.
// Standalone GETRS accepts --trans N|T|C (default N). Square QR times
// factorization or Q generation alone. SYEV and GESVD accept --jobz N|V
// (default V); --phases adds a separate checked decomposition to the CSV.
// --hash fingerprints the last driver output on stderr, outside timing.
#include <cstdint>
#include <new>
#include <type_traits>
#include <mpblas.h>
#include <mplapack.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef MPLAPACK_FACTOR_CUDA
#include <cuda_runtime_api.h>
#if defined(MPLAPACK_BUILD_WITH_DD)
#include <mpblas_dd_cuda.h>
#define ENTRY(R) R##_dd_cuda
#elif defined(MPLAPACK_BUILD_WITH_TD)
#include <mpblas_td_cuda.h>
#define ENTRY(R) R##_td_cuda
#elif defined(MPLAPACK_BUILD_WITH_QD)
#include <mpblas_qd_cuda.h>
#define ENTRY(R) R##_qd_cuda
#elif defined(MPLAPACK_BUILD_WITH_MPFR)
#include <mpblas_mpfr_cuda.h>
#define ENTRY(R) R##_mpfr_cuda
#endif
#include "Rsolver_legacy_bench.h"
#endif

namespace {
double cold_setup_seconds=0;
#ifdef MPLAPACK_FACTOR_CUDA
bool legacy_path=false;
#define SOLVE_CPU(R) (legacy_path?solver_legacy_##R:R)
#else
#define SOLVE_CPU(R) R
#endif
template<class T> T scalar(std::mt19937 &rng) { return T(double(int(rng()%65536)-32768)/65536.0); }
template<> COMPLEX scalar<COMPLEX>(std::mt19937 &rng) {
    REAL r=scalar<REAL>(rng), i=scalar<REAL>(rng); return COMPLEX(r,i);
}
REAL adjoint(REAL x) { return x; }
COMPLEX adjoint(COMPLEX x) { return conj(x); }
void factor(bool pot, bool upper, INTEGER n, REAL *a, INTEGER *p, INTEGER &info, bool entry) {
    if (entry) {
#ifdef MPLAPACK_FACTOR_CUDA
        if (!(pot ? ENTRY(Rpotrf)(upper?"U":"L",n,a,n,info) : ENTRY(Rgetrf)(n,n,a,n,p,info)))
            throw std::runtime_error("factor entry rejected");
        return;
#else
        throw std::runtime_error("--entry requires CUDA benchmark");
#endif
    }
    if (pot) Rpotrf(upper?"U":"L",n,a,n,info); else Rgetrf(n,n,a,n,p,info);
}
void factor(bool pot, bool upper, INTEGER n, COMPLEX *a, INTEGER *p, INTEGER &info, bool entry) {
    if (entry) {
#ifdef MPLAPACK_FACTOR_CUDA
        if (!(pot ? ENTRY(Cpotrf)(upper?"U":"L",n,a,n,info) : ENTRY(Cgetrf)(n,n,a,n,p,info)))
            throw std::runtime_error("factor entry rejected");
        return;
#else
        throw std::runtime_error("--entry requires CUDA benchmark");
#endif
    }
    if (pot) Cpotrf(upper?"U":"L",n,a,n,info); else Cgetrf(n,n,a,n,p,info);
}
#define SOLVE(H,K) \
void solve(bool pot,bool upper,const char *trans,INTEGER n,INTEGER rhs,H *a,INTEGER *p,H *b,INTEGER &info,bool entry,bool driver) { \
    if(entry) { \
        SOLVE_ENTRY(K) \
    } else if(driver) { if(pot) SOLVE_CPU(K##posv)(upper?"U":"L",n,rhs,a,n,b,n,info); else SOLVE_CPU(K##gesv)(n,rhs,a,n,p,b,n,info); } \
    else { if(pot) SOLVE_CPU(K##potrs)(upper?"U":"L",n,rhs,a,n,b,n,info); else SOLVE_CPU(K##getrs)(trans,n,rhs,a,n,p,b,n,info); } \
}
#ifdef MPLAPACK_FACTOR_CUDA
#define SOLVE_ENTRY(K) if(!(driver?(pot?ENTRY(K##posv)(upper?"U":"L",n,rhs,a,n,b,n,info):ENTRY(K##gesv)(n,rhs,a,n,p,b,n,info)):(pot?ENTRY(K##potrs)(upper?"U":"L",n,rhs,a,n,b,n,info):ENTRY(K##getrs)(trans,n,rhs,a,n,p,b,n,info)))) throw std::runtime_error("entry rejected");
#else
#define SOLVE_ENTRY(K) throw std::runtime_error("--entry requires CUDA benchmark");
#endif
SOLVE(REAL,R)
SOLVE(COMPLEX,C)
#undef SOLVE
#undef SOLVE_ENTRY
#undef SOLVE_CPU
#ifdef MPLAPACK_FACTOR_CUDA
#define INVERSE_ENTRY(K) \
    ok = op==0 ? ENTRY(K##trtri)(up,"N",n,a,n,info) : \
         op==1 ? ENTRY(K##lauum)(up,n,a,n,info) : \
         op==2 ? ENTRY(K##potri)(up,n,a,n,info) : \
                 ENTRY(K##getri)(n,a,n,p,w,lw,info);
#else
#define INVERSE_ENTRY(K) throw std::runtime_error("--entry requires CUDA benchmark");
#endif
#define INVERSE(H,K) \
void inverse(int op,bool upper,INTEGER n,H *a,INTEGER *p,H *w,INTEGER lw,INTEGER &info,bool entry) { \
    const char *up=upper?"U":"L"; \
    if(entry) { bool ok=false; INVERSE_ENTRY(K) if(!ok) throw std::runtime_error("inverse entry rejected"); } \
    else if(op==0) K##trtri(up,"N",n,a,n,info); \
    else if(op==1) K##lauum(up,n,a,n,info); \
    else if(op==2) K##potri(up,n,a,n,info); \
    else K##getri(n,a,n,p,w,lw,info); \
}
INVERSE(REAL,R)
INVERSE(COMPLEX,C)
#undef INVERSE
#undef INVERSE_ENTRY

int repeat_count(INTEGER n, int requested_repeats) {
    return requested_repeats>0?requested_repeats:(n<=2000?3:1);
}

REAL real_part(const REAL &x) { return x; }
REAL real_part(const COMPLEX &x) { return x.real(); }

bool hash_output=false;

// FNV-1a over NUL-delimited components, preserving signed zero and low limbs.
struct OutputHash {
    std::uint64_t state=14695981039346656037ULL;
    void text(const char *s) {
        do { state=(state^static_cast<unsigned char>(*s))*1099511628211ULL; } while (*s++);
    }
    void integer(INTEGER i) { text(std::to_string(i).c_str()); }
    void add(const REAL &x) {
#if defined(MPLAPACK_BUILD_WITH_MPFR)
        char *s=nullptr;
        if (mpfr_asprintf(&s,"%Ra",x.get_mpfr_t())<0) throw std::bad_alloc();
        text(s);
        mpfr_free_str(s);
#elif defined(MPLAPACK_BUILD_WITH_GMP)
        throw std::runtime_error("--hash unsupported for GMP: get_str can omit stored low bits");
#else
        char buf[80];
#if defined(MPLAPACK_BUILD_WITH_DD) || defined(MPLAPACK_BUILD_WITH_TD) || defined(MPLAPACK_BUILD_WITH_QD)
        for (double d:x.x) { std::snprintf(buf,sizeof(buf),"%a",d); text(buf); }
#elif defined(MPLAPACK_BUILD_WITH_BINARY128) && MPLAPACK_BINARY128_IO == MPLAPACK_BINARY128_IO_QUADMATH_SNPRINTF
        quadmath_snprintf(buf,sizeof(buf),"%Qa",x); text(buf);
#elif defined(MPLAPACK_BUILD_WITH_BINARY128) && MPLAPACK_BINARY128_IO == MPLAPACK_BINARY128_IO_STRFROMF128
        strfromf128(buf,sizeof(buf),"%a",x); text(buf);
#elif defined(MPLAPACK_BUILD_WITH_BINARY80) && MPLAPACK_BINARY80_IO == MPLAPACK_BINARY80_IO_STRFROMF64X
        strfromf64x(buf,sizeof(buf),"%a",x); text(buf);
#elif defined(MPLAPACK_BUILD_WITH_BINARY80) || defined(MPLAPACK_BUILD_WITH_BINARY128)
        std::snprintf(buf,sizeof(buf),"%La",x); text(buf);
#else
        std::snprintf(buf,sizeof(buf),"%a",x); text(buf);
#endif
#endif
    }
    void add(const COMPLEX &x) { add(x.real()); add(x.imag()); }
    template<class T> void all(const std::vector<T> &v) { for (const auto &x:v) add(x); }
    template<class T> void triangle(const std::vector<T> &a, INTEGER n, bool upper) {
        for (INTEGER j=0;j<n;++j)
            for (INTEGER i=upper?0:j;i<(upper?j+1:n);++i) add(a[i+j*n]);
    }
    void print(const std::string &name, INTEGER n, INTEGER info) {
        integer(info);
        std::fprintf(stderr,"hash %s n=%ld %016llx\n",name.c_str(),long(n),static_cast<unsigned long long>(state));
    }
};

struct Timing {
    const char *name;
    double best=1e100;
    template<class F> void measure(int r, INTEGER &info, F call) {
        info=-1;
        auto start=std::chrono::steady_clock::now();
        call();
#ifdef MPLAPACK_FACTOR_CUDA
        const auto status=cudaDeviceSynchronize();
#endif
        const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
#ifdef MPLAPACK_FACTOR_CUDA
        const auto last=cudaGetLastError();
        if (status!=cudaSuccess || last!=cudaSuccess)
            throw std::runtime_error(std::string("CUDA runtime (timing invalid; possible CPU fallback): ")+
                                     cudaGetErrorString(status!=cudaSuccess?status:last));
#endif
        if (info) throw std::runtime_error(std::string(name)+" info="+std::to_string(info));
        if (r>=0) best=std::min(best,seconds);
    }
    void print(INTEGER n, int repeats, double flops=0) const {
        std::printf("%s,%ld,%d,%.9g,%.9g\n",name,long(n),repeats,best,flops?flops/best/1e9:0);
        std::fflush(stdout);
    }
};

REAL frobenius(const char *uplo, INTEGER n, REAL *a) {
    return Rlansy("F",uplo,n,a,n,nullptr);
}
REAL frobenius(const char *uplo, INTEGER n, COMPLEX *a) {
    return Clanhe("F",uplo,n,a,n,nullptr);
}

// Use the linked library's public driver, including in CUDA builds.
void eigen(const char *jobz, const char *uplo, INTEGER n, REAL *a, REAL *w,
           REAL *work, INTEGER lwork, REAL *, INTEGER &info) {
    Rsyev(jobz,uplo,n,a,n,w,work,lwork,info);
}
void eigen(const char *jobz, const char *uplo, INTEGER n, COMPLEX *a, REAL *w,
           COMPLEX *work, INTEGER lwork, REAL *rwork, INTEGER &info) {
    Cheev(jobz,uplo,n,a,n,w,work,lwork,rwork,info);
}

REAL eigen_magnitude(const REAL &x) { return x<REAL(0)?REAL(-x):x; }
REAL eigen_magnitude(const COMPLEX &x) { return abs(x); }

template<class T> void check_eigenvectors(const char *name, INTEGER n, const std::vector<T> &a,
                                          const std::vector<T> &g, const std::vector<REAL> &w,
                                          const REAL &anorm, const REAL &roundoff) {
    const INTEGER count=std::min(n,INTEGER(8));
    const REAL residual_limit=roundoff*anorm;
    const size_t stride=n;
    const T *sample[8];
    std::vector<T> residual(n);
    for (INTEGER s=0;s<count;++s) {
        const INTEGER col=count==1?0:s*(n-1)/(count-1);
        const T *v=g.data()+col*stride;
        sample[s]=v;
        const T minus_lambda(REAL(-w[col]));
        for (INTEGER i=0;i<n;++i) residual[i]=minus_lambda*v[i];
        // Both triangles of A are available; traverse each column contiguously.
        for (INTEGER j=0;j<n;++j)
            for (INTEGER i=0;i<n;++i) residual[i]+=a[i+j*stride]*v[j];
        for (const T &x:residual) {
            const REAL magnitude=eigen_magnitude(x);
            if (!(magnitude<=residual_limit))
                throw std::runtime_error(std::string(name)+" eigenvector residual too large at column "+std::to_string(col));
        }
        for (INTEGER t=0;t<=s;++t) {
            T dot(0);
            for (INTEGER i=0;i<n;++i) dot+=adjoint(sample[t][i])*v[i];
            if (t==s) dot-=T(1);
            const REAL error=eigen_magnitude(dot);
            if (!(error<=roundoff))
                throw std::runtime_error(std::string(name)+(t==s?" eigenvector is not normalized at column ":
                                                          " sampled eigenvectors are not orthogonal at column ")+
                                         std::to_string(col));
        }
    }
}

template<class T> void run_eigen(INTEGER n, bool complex, bool upper, const char *jobz,
                                 int requested_repeats, int warmups, bool split) {
    const char *uplo=upper?"U":"L";
    const char *name=complex?"Cheev":"Rsyev";
    std::mt19937 rng(20261101);
    std::vector<T> a(size_t(n)*n), g(a.size());
    REAL trace=0;
    for (INTEGER j=0;j<n;++j) {
        REAL diagonal=scalar<REAL>(rng);
        a[j+j*n]=T(diagonal);
        trace+=real_part(a[j+j*n]);
        for (INTEGER i=0;i<j;++i) {
            T x=scalar<T>(rng);
            a[i+j*n]=x;
            a[j+i*n]=adjoint(x);
        }
    }
    // Allow a modest constant for roundoff in the solver and the checks.
    const REAL roundoff=REAL(16*n)*Rlamch("E");
    const REAL anorm=frobenius(uplo,n,a.data());
    std::vector<REAL> w(n), rwork(complex?3*n-2:0);
    INTEGER info=-1;
    T query;
    eigen(jobz,uplo,n,g.data(),w.data(),&query,-1,rwork.data(),info);
    if (info) throw std::runtime_error(std::string(name)+" workspace query info="+std::to_string(info));
    const INTEGER lwork=castINTEGER(real_part(query));
    std::vector<T> work(lwork);

    const int repeats=repeat_count(n,requested_repeats);
    const std::string label=std::string(name)+"_"+jobz+"_"+uplo;
    Timing driver{label.c_str()}, reduce{complex?"Chetrd":"Rsytrd"}, form{complex?"Cungtr":"Rorgtr"};
    Timing diagonalize{*jobz=='N'?"Rsterf":complex?"Csteqr":"Rsteqr"};
    std::vector<T> tau(split?n:0);
    std::vector<REAL> e(split?n:0), scratch(split?2*n:0);
    for (int r=-warmups;r<repeats;++r) {
        g=a;
        if (!split) {
            driver.measure(r,info,[&]{ eigen(jobz,uplo,n,g.data(),w.data(),work.data(),lwork,rwork.data(),info); });
        } else {
            // The bounded input needs no driver scaling. Keep E and TAU separate.
            reduce.measure(r,info,[&]{
                if constexpr (std::is_same_v<T,REAL>) Rsytrd(uplo,n,g.data(),n,w.data(),e.data(),tau.data(),work.data(),lwork,info);
                else Chetrd(uplo,n,g.data(),n,w.data(),e.data(),tau.data(),work.data(),lwork,info);
            });
            if (*jobz=='V') form.measure(r,info,[&]{
                if constexpr (std::is_same_v<T,REAL>) Rorgtr(uplo,n,g.data(),n,tau.data(),work.data(),lwork,info);
                else Cungtr(uplo,n,g.data(),n,tau.data(),work.data(),lwork,info);
            });
            diagonalize.measure(r,info,[&]{
                if (*jobz=='N') Rsterf(n,w.data(),e.data(),info);
                else if constexpr (std::is_same_v<T,REAL>) Rsteqr("V",n,w.data(),e.data(),g.data(),n,scratch.data(),info);
                else Csteqr("V",n,w.data(),e.data(),g.data(),n,scratch.data(),info);
            });
        }
        REAL sum=0, correction=0, sum_abs=0;
        for (INTEGER i=0;i<n;++i) {
            if (i && !(w[i-1]<=w[i]))
                throw std::runtime_error(std::string(name)+" eigenvalues are not ascending");
            // Kahan summation: retain low bits lost when adding each eigenvalue.
            const REAL y=w[i]-correction;
            const REAL next=sum+y;
            correction=(next-sum)-y;
            sum=next;
            sum_abs+=eigen_magnitude(w[i]);
        }
        const REAL tolerance=roundoff*std::max(anorm,sum_abs);
        const REAL error=sum-trace;
        if (!(error<=tolerance && error>=-tolerance))
            throw std::runtime_error(std::string(name)+" eigenvalue sum does not match the trace");
        if (*jobz=='V' && r==repeats-1)
            check_eigenvectors(name,n,a,g,w,anorm,roundoff);
    }
    if (split) {
        reduce.print(n,repeats);
        if (*jobz=='V') form.print(n,repeats);
        diagonalize.print(n,repeats);
        return;
    }
    if (hash_output) {
        OutputHash h;
        h.all(w);
        if (*jobz=='V') h.all(g);
        h.print(label,n,info);
    }
    // Nominal real work: 4n^3/3 for eigenvalues only, 9n^3 with vectors;
    // multiply by four for the complex driver.
    const double flops=(*jobz=='N'?4.0/3:9.0)*double(n)*n*n*(complex?4:1);
    driver.print(n,repeats,flops);
}

template<class T> std::vector<T> dense_input(INTEGER n) {
    std::mt19937 rng(20261101);
    std::vector<T> a(size_t(n)*n);
    for (auto &x:a) x=scalar<T>(rng);
    return a;
}

// Check complete sampled columns of A=QR or A=U diag(s) VT, and the
// corresponding columns of Q^H Q (U^H U for SVD) against the identity.
template<class T> void check_product(INTEGER n, const std::vector<T> &a, const std::vector<T> &q,
                                     const std::vector<T> &right, const REAL *s=nullptr) {
    const REAL tolerance=REAL(32*n)*Rlamch("E");
    const REAL residual_limit=tolerance*REAL(n); // ||A||_F <= n
    const INTEGER count=std::min(n,INTEGER(8));
    for (INTEGER sample=0;sample<count;++sample) {
        const INTEGER j=count==1?0:sample*(n-1)/(count-1);
        std::vector<T> product(n,T(0));
        for (INTEGER k=0;k<n;++k) {
            T dot(0);
            for (INTEGER i=0;i<n;++i) dot+=adjoint(q[i+k*n])*q[i+j*n];
            if (k==j) dot-=T(1);
            if (!(eigen_magnitude(dot)<=tolerance)) throw std::runtime_error("non-orthogonal columns");
            if (!s && k>j) continue;
            T weight=right[k+j*n];
            if (s) weight*=T(s[k]);
            for (INTEGER i=0;i<n;++i) product[i]+=q[i+k*n]*weight;
        }
        for (INTEGER i=0;i<n;++i)
            if (!(eigen_magnitude(T(product[i]-a[i+j*n]))<=residual_limit))
                throw std::runtime_error("reconstruction residual too large at column "+std::to_string(j));
    }
}

// Scalar, unblocked Householder QR for the bounded benchmark input only.
// Neither GEQRF nor its BLAS dependencies may dispatch during ORGQR setup:
// both executables must start with identical packed reflectors and tau.
template<class T> void prepare_qr(INTEGER n, std::vector<T> &a, std::vector<T> &tau) {
    for (INTEGER k=0;k<n;++k) {
        T *v=a.data()+k*n;
        REAL tail=0;
        for (INTEGER i=k+1;i<n;++i) tail+=real_part(T(adjoint(v[i])*v[i]));
        const T alpha=v[k];
        if (tail==REAL(0) && alpha==T(real_part(alpha))) {
            tau[k]=T(0);
            continue;
        }
        REAL beta=sqrt(REAL(tail+real_part(T(adjoint(alpha)*alpha))));
        if (real_part(alpha)>=REAL(0)) beta=-beta;
        v[k]=T(beta);
        tau[k]=(v[k]-alpha)/v[k];
        const T divisor=alpha-v[k];
        for (INTEGER i=k+1;i<n;++i) v[i]/=divisor;
        // Apply H^H with implicit unit leading entry of v.
        for (INTEGER j=k+1;j<n;++j) {
            T *x=a.data()+j*n;
            T dot=x[k];
            for (INTEGER i=k+1;i<n;++i) dot+=adjoint(v[i])*x[i];
            dot*=adjoint(tau[k]);
            x[k]-=dot;
            for (INTEGER i=k+1;i<n;++i) x[i]-=v[i]*dot;
        }
    }
}

template<class T> void run_qr(INTEGER n, bool form, int requested, int warmups) {
    constexpr bool real=std::is_same_v<T,REAL>;
    const auto a=dense_input<T>(n);
    std::vector<T> packed=a, q(a.size()), tau(n), work(1);
    INTEGER info=0;
    auto factorize=[&](INTEGER lw){
        if constexpr (real) Rgeqrf(n,n,packed.data(),n,tau.data(),work.data(),lw,info);
        else Cgeqrf(n,n,packed.data(),n,tau.data(),work.data(),lw,info);
    };
    auto generate=[&](INTEGER lw){
        if constexpr (real) Rorgqr(n,n,n,q.data(),n,tau.data(),work.data(),lw,info);
        else Cungqr(n,n,n,q.data(),n,tau.data(),work.data(),lw,info);
    };
    INTEGER lw=1;
    if (!form) {
        factorize(-1);
        if (info) throw std::runtime_error("geqrf workspace query failed");
        lw=castINTEGER(real_part(work[0]));
    }
    generate(-1);
    if (info) throw std::runtime_error("orgqr workspace query failed");
    lw=std::max(lw,castINTEGER(real_part(work[0])));
    work.resize(lw);
    std::vector<T> setup_tau(form?n:0);
    if (form) prepare_qr(n,packed,setup_tau);
    Timing timer{form?(real?"Rorgqr":"Cungqr"):(real?"Rgeqrf":"Cgeqrf")};
    const int repeats=repeat_count(n,requested);
    for (int r=-warmups;r<repeats;++r) {
        if (form) { q=packed; tau=setup_tau; } else packed=a;
        timer.measure(r,info,[&]{ if (form) generate(lw); else factorize(lw); });
    }
    if (hash_output) {
        OutputHash h;
        h.all(form?q:packed);
        if (!form) h.all(tau);
        h.print(timer.name,n,info);
    }
    if (!form) {
        q=packed;
        generate(lw);
        if (info) throw std::runtime_error("Q generation failed");
    }
    check_product(n,a,q,packed);
    timer.print(n,repeats,4.0/3*n*n*n*(real?1:4));
}

template<class T> void run_svd(INTEGER n, const char *jobz, int requested, int warmups, bool split) {
    constexpr bool real=std::is_same_v<T,REAL>;
    const bool vectors=*jobz=='V';
    const char *job=vectors?"A":"N";
    const auto a=dense_input<T>(n);
    std::vector<T> g(a.size()), u(vectors?a.size():1), vt(u.size()), work(1);
    std::vector<REAL> s(n), scratch(5*n);
    // Sum by column to keep accumulation error proportional to n, not n^2.
    REAL norm2=0;
    for (INTEGER j=0;j<n;++j) {
        REAL column=0;
        for (INTEGER i=0;i<n;++i) {
            const T &x=a[i+j*n];
            column+=real_part(T(adjoint(x)*x));
        }
        norm2+=column;
    }
    const REAL tolerance=REAL(32*n)*Rlamch("E")*norm2;
    INTEGER info=0;
    auto gesvd=[&](INTEGER lw){
        if constexpr (real) Rgesvd(job,job,n,n,g.data(),n,s.data(),u.data(),n,vt.data(),n,work.data(),lw,info);
        else Cgesvd(job,job,n,n,g.data(),n,s.data(),u.data(),n,vt.data(),n,work.data(),lw,scratch.data(),info);
    };
    gesvd(-1);
    if (info) throw std::runtime_error("gesvd workspace query failed");
    const INTEGER lw=castINTEGER(real_part(work[0]));
    work.resize(lw);
    const std::string name=std::string(real?"Rgesvd_":"Cgesvd_")+jobz;
    Timing driver{name.c_str()}, reduce{real?"Rgebrd":"Cgebrd"}, form{real?"Rorgbr":"Cungbr"},
           diagonalize{real?"Rbdsqr":"Cbdsqr"};
    std::vector<T> tq(split?n:0), tp(split?n:0);
    std::vector<REAL> e(split?n:0);
    const int repeats=repeat_count(n,requested);
    for (int r=-warmups;r<repeats;++r) {
        g=a;
        if (!split) {
            driver.measure(r,info,[&]{ gesvd(lw); });
        } else {
            // Square path: upper bidiagonal, Q and P^H from the same packed reduction.
            reduce.measure(r,info,[&]{
                if constexpr (real) Rgebrd(n,n,g.data(),n,s.data(),e.data(),tq.data(),tp.data(),work.data(),lw,info);
                else Cgebrd(n,n,g.data(),n,s.data(),e.data(),tq.data(),tp.data(),work.data(),lw,info);
            });
            if (vectors) {
                u=g; vt=g;
                form.measure(r,info,[&]{
                    auto generate=[&](const char *side,T *out,T *tau){
                        if constexpr (real) Rorgbr(side,n,n,n,out,n,tau,work.data(),lw,info);
                        else Cungbr(side,n,n,n,out,n,tau,work.data(),lw,info);
                    };
                    generate("Q",u.data(),tq.data());
                    if (!info) generate("P",vt.data(),tp.data());
                });
            }
            const INTEGER nv=vectors?n:0;
            T dummy;
            diagonalize.measure(r,info,[&]{
                if constexpr (real) Rbdsqr("U",n,nv,nv,0,s.data(),e.data(),vt.data(),n,u.data(),n,&dummy,1,scratch.data(),info);
                else Cbdsqr("U",n,nv,nv,0,s.data(),e.data(),vt.data(),n,u.data(),n,&dummy,1,scratch.data(),info);
            });
        }
        REAL sum=0;
        for (INTEGER i=0;i<n;++i) {
            // Every singular value is bounded by ||A||_F <= n.
            if (!(s[i]>=REAL(0) && s[i]<=REAL(n)) || (i && !(s[i-1]>=s[i])))
                throw std::runtime_error("invalid or unordered singular values");
            sum+=s[i]*s[i];
        }
        if (!(eigen_magnitude(REAL(sum-norm2))<=tolerance))
            throw std::runtime_error("singular values do not preserve the Frobenius norm");
    }
    if (vectors) check_product(n,a,u,vt,s.data());
    // SVD iteration counts depend on the data; report time only (zero GFLOPS).
    if (split) {
        reduce.print(n,repeats);
        if (vectors) form.print(n,repeats);
        diagonalize.print(n,repeats);
    } else {
        if (hash_output) {
            OutputHash h;
            h.all(s);
            if (vectors) { h.all(u); h.all(vt); }
            h.print(name,n,info);
        }
        driver.print(n,repeats);
    }
}

// GETRS uses packed factors with P*A=L*U. Apply op(A) to the computed
// solution, including the pivots, before comparing with the original RHS.
#define APPLY_GETRS(H,K) \
REAL apply_getrs(const char *trans,INTEGER n,INTEGER rhs,H *a,INTEGER *p,H *x) { \
    const bool notran=*trans=='N'; \
    if (!notran) K##laswp(rhs,x,n,1,n,p,1); \
    K##trmm("L",notran?"U":"L",trans,notran?"N":"U",n,rhs,H(1),a,n,x,n); \
    K##trmm("L",notran?"L":"U",trans,notran?"U":"N",n,rhs,H(1),a,n,x,n); \
    if (notran) K##laswp(rhs,x,n,1,n,p,-1); \
    std::vector<REAL> work(n); \
    const char *norm=notran?"I":"1"; \
    const REAL lnorm=K##lantr(norm,"L","U",n,n,a,n,work.data()); \
    return lnorm*K##lantr(norm,"U","N",n,n,a,n,work.data()); \
}
APPLY_GETRS(REAL,R)
APPLY_GETRS(COMPLEX,C)
#undef APPLY_GETRS

template<class T> void check_getrs(const std::string &name,const char *trans,INTEGER n,INTEGER rhs,T *a,INTEGER *p,
                                   const std::vector<T> &x,const std::vector<T> &original_b) {
    std::vector<T> product=x;
    // The product of the factor norms bounds the infinity norm of op(A).
    const REAL anorm=apply_getrs(trans,n,rhs,a,p,product.data());
    const REAL roundoff=REAL(16*n)*Rlamch("E");
    for (INTEGER j=0;j<rhs;++j) {
        REAL xnorm=0, bnorm=0;
        const size_t start=size_t(j)*n;
        for (size_t k=start;k<start+n;++k) {
            xnorm=std::max(xnorm,eigen_magnitude(x[k]));
            bnorm=std::max(bnorm,eigen_magnitude(original_b[k]));
        }
        const REAL tolerance=roundoff*(anorm*xnorm+bnorm);
        // An infinite x would give an infinite tolerance that any residual meets
        // (inf - inf is NaN for every type here; a NaN in x fails the loop below).
        if (!((tolerance-tolerance)==REAL(0)))
            throw std::runtime_error(name+" solve gave a non-finite solution");
        for (size_t k=start;k<start+n;++k)
            if (!(eigen_magnitude(T(product[k]-original_b[k]))<=tolerance))
                throw std::runtime_error(name+" solve residual too large");
    }
}

template<class T> void run(INTEGER n, bool pot, bool complex, bool upper,INTEGER requested_rhs,bool entry,bool driver,int requested_repeats,int inverse_op,bool samples,int warmups,const char *trans) {
    std::mt19937 rng(20261101);
    std::vector<T> a(size_t(n)*n), g(a.size());
    for (INTEGER j=0;j<n;++j) for (INTEGER i=0;i<=j;++i) {
        T x = i==j?T(2*n):scalar<T>(rng);
        a[i+j*n]=x; a[j+i*n]=adjoint(x);
    }
    // Synthetic GETRI factors of a well-conditioned matrix: U retains the
    // dominant diagonal, while unit L has small subdiagonal entries. Do not
    // accidentally benchmark an exponentially ill-conditioned random unit L.
    INTEGER rhs=requested_rhs==0?n:requested_rhs;
    // The standalone GETRS uses the same synthetic factors: a random unit L
    // would make x overflow for large n and the residual check meaningless.
    if(inverse_op==3 || (inverse_op<0 && rhs>=0 && !driver && !pot)) for(INTEGER j=0;j<n;++j) for(INTEGER i=j+1;i<n;++i)
        a[i+j*n] /= T(2*n);
    std::vector<T> original_b(rhs<0?0:size_t(n)*rhs),b;
    for(auto &v:original_b) v=scalar<T>(rng);
    std::vector<INTEGER> piv(n);
    // Standalone solves accept synthetic nonsingular triangular factors.
    // This avoids timing (or repeatedly paying for) an unrelated factorization.
    if((rhs>=0 && !driver) || inverse_op>=0) for(INTEGER i=0;i<n;++i) piv[i]=n;
    const char *inverse_names[]={complex?"Ctrtri":"Rtrtri",complex?"Clauum":"Rlauum",complex?"Cpotri":"Rpotri",complex?"Cgetri":"Rgetri"};
    std::string routine=inverse_op>=0?inverse_names[inverse_op]:rhs<0?(pot?(complex?"Cpotrf":"Rpotrf"):(complex?"Cgetrf":"Rgetrf")):driver?(pot?(complex?"Cposv":"Rposv"):(complex?"Cgesv":"Rgesv")):(pot?(complex?"Cpotrs":"Rpotrs"):(complex?"Cgetrs":"Rgetrs"));
    if (*trans!='N') { routine+='_'; routine+=*trans; }
    const INTEGER lw=inverse_op==3?std::max(INTEGER(1),n*iMlaenv(1,inverse_names[3]," ",n,-1,-1,-1)):1;
    std::vector<T> work(lw);
    double best=1e100;
    int repeats=repeat_count(n,requested_repeats);
    for (int r=-warmups;r<repeats;++r) {
        g=a; b=original_b; INTEGER info=-1;
        auto start=std::chrono::steady_clock::now();
        if(inverse_op>=0) inverse(inverse_op,upper,n,g.data(),piv.data(),work.data(),lw,info,entry);
        else if(rhs<0) factor(pot,upper,n,g.data(),piv.data(),info,entry);
        else solve(pot,upper,trans,n,rhs,g.data(),piv.data(),b.data(),info,entry,driver);
#ifdef MPLAPACK_FACTOR_CUDA
        cudaError_t status = cudaDeviceSynchronize();
#endif
        double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        // In sample mode without warmup, the first call includes the runtime
        // probe performed below. Warmups consume that cold setup outside timing.
        if(samples && r>=0) { seconds+=cold_setup_seconds; cold_setup_seconds=0; }
#ifdef MPLAPACK_FACTOR_CUDA
        if (status != cudaSuccess)
            throw std::runtime_error(std::string("CUDA runtime (timing invalid; possible CPU fallback): ")+cudaGetErrorString(status));
#endif
        if (info) throw std::runtime_error("factorization info="+std::to_string(info));
        if(r<0) { cold_setup_seconds=0; continue; }
        best=std::min(best,seconds);
        if (r==repeats-1 && inverse_op<0 && rhs>=0 && !driver && !pot)
            check_getrs(routine,trans,n,rhs,a.data(),piv.data(),b,original_b);
        if (hash_output && r==repeats-1) {
            OutputHash h;
            if (inverse_op>=0 || rhs<0 || driver) {
                if (inverse_op>=0?inverse_op<3:pot) h.triangle(g,n,upper);
                else h.all(g);
            }
            if (inverse_op<0 && rhs>=0) h.all(b);
            if (inverse_op<0 && !pot && (rhs<0 || driver)) for (INTEGER i:piv) h.integer(i);
            h.print(routine,n,info);
        }
        if(samples) {
            std::printf("%s,%ld,%ld,%d,%s,%.9g\n",routine.c_str(),long(n),long(rhs),r,(r || warmups)?"warm":"cold",seconds);
            std::fflush(stdout);
        }
    }
    if(samples) return;
    if(inverse_op>=0) {
        const double flops=(inverse_op==3?4.0:inverse_op==2?2.0:1.0)*double(n)*n*n/3*(complex?4:1);
        std::printf("%s,%ld,%d,%.9g,%.9g\n",inverse_names[inverse_op],long(n),repeats,best,flops/best/1e9);
        std::fflush(stdout);
        return;
    }
    double flops=((rhs>=0 && !driver?0:(pot?1.0:2.0)*double(n)*double(n)*double(n)/3)+(rhs<0?0:2.0*n*n*rhs))*(complex?4:1);
    if(rhs<0) std::printf("%s,%ld,%d,%.9g,%.9g\n",routine.c_str(),long(n),repeats,best,flops/best/1e9);
    else std::printf("%s,%ld,%ld,%d,%.9g,%.9g\n",routine.c_str(),long(n),long(rhs),repeats,best,flops/best/1e9);
    std::fflush(stdout);
}
}
int main(int argc, char **argv) {
    try {
        INTEGER limit=2048,rhs=-1; int repeats=-1,inverse_op=-1,warmups=0; bool pot=false, complex=false, upper=false,entry=false,driver=true,samples=false;
        bool syev=false, geqrf=false, orgqr=false, gesvd=false, phases=false, getrs=false, other_routine=false;
        const char *jobz=nullptr, *trans=nullptr;
        std::set<INTEGER> sizes;
        for (int i=1;i<argc;++i) {
            if (!std::strcmp(argv[i],"--samples")) samples=true;
            else if (!std::strcmp(argv[i],"--syev")) syev=true;
            else if (!std::strcmp(argv[i],"--geqrf")) geqrf=true;
            else if (!std::strcmp(argv[i],"--orgqr")) orgqr=true;
            else if (!std::strcmp(argv[i],"--gesvd")) gesvd=true;
            else if (!std::strcmp(argv[i],"--hash")) hash_output=true;
            else if (!std::strcmp(argv[i],"--phases")) phases=true;
            else if (!std::strcmp(argv[i],"--jobz")) {
                if (++i==argc || (std::strcmp(argv[i],"N") && std::strcmp(argv[i],"V")))
                    throw std::runtime_error("--jobz requires N or V");
                jobz=argv[i];
            }
            else if (!std::strcmp(argv[i],"--trans")) {
                if (++i==argc || (std::strcmp(argv[i],"N") && std::strcmp(argv[i],"T") && std::strcmp(argv[i],"C")))
                    throw std::runtime_error("--trans requires N, T, or C");
                trans=argv[i];
            }
            else if (!std::strcmp(argv[i],"--trtri")) inverse_op=0;
            else if (!std::strcmp(argv[i],"--lauum")) inverse_op=1;
            else if (!std::strcmp(argv[i],"--potri")) inverse_op=2;
            else if (!std::strcmp(argv[i],"--getri")) inverse_op=3;
            else if (!std::strcmp(argv[i],"--potrf")) { pot=true; other_routine=true; }
            else if (!std::strcmp(argv[i],"--gesv")) { pot=false; rhs=1; other_routine=true; }
            else if (!std::strcmp(argv[i],"--posv")) { pot=true; rhs=1; other_routine=true; }
            else if (!std::strcmp(argv[i],"--getrs")) { pot=false; rhs=1; driver=false; getrs=true; }
            else if (!std::strcmp(argv[i],"--potrs")) { pot=true; rhs=1; driver=false; other_routine=true; }
            else if (!std::strcmp(argv[i],"--entry")) entry=true;
            else if (!std::strcmp(argv[i],"--legacy")) {
#ifdef MPLAPACK_FACTOR_CUDA
                legacy_path=true;
#else
                throw std::runtime_error("--legacy requires CUDA benchmark");
#endif
            }
            else if (!std::strcmp(argv[i],"--warmup") && i+1<argc) {
                std::string v=argv[++i]; size_t end=0; long r=std::stol(v,&end);
                if(end!=v.size() || r<0 || r>100) throw std::runtime_error("invalid warmup");
                warmups=int(r);
            }
            else if (!std::strcmp(argv[i],"--repeat") && i+1<argc) {
                std::string v=argv[++i]; size_t end=0; long r=std::stol(v,&end);
                if(end!=v.size() || r<1 || r>100) throw std::runtime_error("invalid repeat");
                repeats=int(r);
            }
            else if (!std::strcmp(argv[i],"--nrhs") && i+1<argc) {
                std::string v=argv[++i]; size_t end=0; long r=std::stol(v,&end);
                if(end!=v.size() || r<0 || r>100000) throw std::runtime_error("invalid nrhs (0 means n)");
                rhs=r;
            }
            else if (!std::strcmp(argv[i],"--complex")) complex=true;
            else if (!std::strcmp(argv[i],"--upper")) upper=true;
            else if ((!std::strcmp(argv[i],"--max") || !std::strcmp(argv[i],"--n")) && i+1<argc) {
                bool single=!std::strcmp(argv[i],"--n");
                std::string value=argv[++i]; size_t end=0;
                long n=std::stol(value,&end);
                if (end!=value.size() || n<1 || n>100000) throw std::runtime_error("invalid size");
                if (single) sizes.insert(n); else limit=n;
            } else throw std::runtime_error("usage: Rfactor [--potrf | --gesv | --posv | --getrs [--trans N|T|C] | --potrs | --trtri | --lauum | --potri | --getri | --geqrf | --orgqr | --syev | --gesvd] [--jobz N|V] [--phases] [--hash] [--nrhs N (0=n)] [--entry | --legacy] [--repeat N] [--warmup N] [--samples] [--complex] [--upper] [--max N | --n N ...]\n"
                                            "  --trans: GETRS only, defaults to N; C is equivalent to T for real types.\n"
                                            "  --syev: Rsyev (Cheev with --complex), jobz V and uplo L by default.\n"
                                            "  Nominal flops: 4n^3/3 for jobz N, 9n^3 for jobz V; 4x for complex.\n"
                                            "  --geqrf: square QR; --orgqr: Q generation only (Cungqr for complex).\n"
                                            "  --gesvd: jobz V (default) computes both vector sets; N values only.\n"
                                            "  --phases: additional SYEV/GESVD phase timings. --hash: last result to stderr.\n"
                                            "  QR, SYEV and GESVD exclude other routines, --nrhs, --entry, --legacy and --samples.");
        }
#ifdef MPLAPACK_BUILD_WITH_GMP
        if (hash_output) throw std::runtime_error("--hash unsupported for GMP: get_str can omit stored low bits");
#endif
        if (trans && (!getrs || other_routine || inverse_op>=0 || syev))
            throw std::runtime_error("--trans requires --getrs without another routine");
        if (!trans) trans="N";
        if (!syev && !gesvd && (jobz || phases)) throw std::runtime_error("--jobz and --phases require --syev or --gesvd");
        if (!jobz) jobz="V";
        if (geqrf || orgqr || gesvd) {
            if (geqrf+orgqr+gesvd+syev>1 || pot || rhs>=0 || inverse_op>=0 || samples)
                throw std::runtime_error("QR/SVD cannot be combined with other routines, --nrhs or --samples");
            if (entry) throw std::runtime_error("no direct QR/SVD CUDA entries available");
#ifdef MPLAPACK_FACTOR_CUDA
            if (legacy_path) throw std::runtime_error("QR/SVD cannot be combined with --legacy");
#endif
        }
        if (syev && (pot || rhs>=0 || inverse_op>=0 || entry || samples))
            throw std::runtime_error("--syev cannot be combined with other routines, --nrhs, --entry, or --samples");
#ifdef MPLAPACK_FACTOR_CUDA
        if (syev && legacy_path) throw std::runtime_error("--syev cannot be combined with --legacy");
        const auto setup_start=std::chrono::steady_clock::now();
        int devices=0;
        if (cudaGetDeviceCount(&devices)!=cudaSuccess || !devices) return 77;
        cold_setup_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-setup_start).count();
#endif
#if defined(MPLAPACK_BUILD_WITH_MPFR)
        long precision=512;
        if(const char *p=std::getenv("MPFRXX_DEFAULT_PRECISION_BITS")) {
            std::string value=p;size_t end=0;precision=std::stol(value,&end);
            if(end!=value.size() || precision<MPFR_PREC_MIN || precision>MPFR_PREC_MAX)
                throw std::runtime_error("invalid MPFRXX_DEFAULT_PRECISION_BITS");
        }
        // At n <= 100000 this keeps even 32*n^2*2^-p below 2e-8.
        if ((geqrf || orgqr || gesvd) && precision<64)
            throw std::runtime_error("QR/SVD validation requires at least 64 bits of MPFR precision");
        mpfr_set_default_prec(precision);
        REAL probe=0;
        if(mpfr_get_prec(probe.get_mpfr_t())!=precision)
            throw std::runtime_error("MPFR benchmark precision mismatch");
        if (syev || ((geqrf || orgqr || gesvd) && complex)) {
            COMPLEX complex_probe;
            mpfr_prec_t real_precision, imag_precision;
            mpc_get_prec2(&real_precision,&imag_precision,complex_probe.mpc_data());
            if (real_precision!=precision || imag_precision!=precision)
                throw std::runtime_error("MPC benchmark precision mismatch");
        }
#endif
        if (sizes.empty()) {
            for (INTEGER n=1;n<=limit;n*=2) sizes.insert(n);
            for (INTEGER n=13;n<=limit;n+=13) sizes.insert(n);
        }
        std::puts(samples?"routine,n,nrhs,call,temperature,seconds":rhs<0?"routine,n,repeats,seconds,gflops":"routine,n,nrhs,repeats,seconds,gflops");
        for (INTEGER n:sizes) {
            if (geqrf || orgqr) {
                if (complex) run_qr<COMPLEX>(n,orgqr,repeats,warmups);
                else run_qr<REAL>(n,orgqr,repeats,warmups);
            } else if (syev || gesvd) {
                // SYEV/HEEV return directly for n=1, without any phases.
                const bool split_phases=phases && !(syev && n==1);
                for (int split=0;split<=int(split_phases);++split) {
                    if (syev) {
                        if (complex) run_eigen<COMPLEX>(n,true,upper,jobz,repeats,warmups,split);
                        else run_eigen<REAL>(n,false,upper,jobz,repeats,warmups,split);
                    } else if (complex) run_svd<COMPLEX>(n,jobz,repeats,warmups,split);
                    else run_svd<REAL>(n,jobz,repeats,warmups,split);
                }
            } else if (complex) run<COMPLEX>(n,pot,true,upper,rhs,entry,driver,repeats,inverse_op,samples,warmups,trans); else run<REAL>(n,pot,false,upper,rhs,entry,driver,repeats,inverse_op,samples,warmups,trans);
        }
    } catch (const std::exception &e) { std::fprintf(stderr,"%s\n",e.what()); return 1; }
}
