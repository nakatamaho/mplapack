// CUDA host events, included inside bd.
template<class T> struct Adapter {
    BdsqrEvents<T> &events;
    T *v, *u0, *c0;
    REAL *scratch;
    mpfr_class *work;
    void sweep(const char *side,const char *pivot,const char *direct,INTEGER m,INTEGER n,
               REAL *cs,REAL *sn,T *a,INTEGER ld) {
        check();
        auto copy = [&](REAL *p) {
            auto q = work + (p-scratch);
            for (INTEGER i=0; i<(*side=='L'?m:n)-1; ++i) fr_to_mpfr(q[i].get_mpfr_t(),p[i]);
            return q;
        };
        events.sweep(side,pivot,direct,m,n,copy(cs),copy(sn),a,ld);
    }
    void rot(INTEGER n,T *x,INTEGER ix,T *y,INTEGER iy,REAL cs,REAL sn) {
        events.rot(n,x,ix,y,iy,host(cs),host(sn));
    }
    void scale(INTEGER n,REAL f,T *x,INTEGER ix) { events.scale(n,host(f),x,ix); }
};
// The generated real signature uses REAL for both scalars and matrices.
// Bind every matrix address expression to the actual shadow instead, before
// any indexing (the unused formal pointers are null). No matrix BLAS here.
#define BD_EVENT(call) do { [[maybe_unused]] auto vt=this->v, u=this->u0, c=this->c0; call; } while (0)
#define iceil(x) (events.limited ? INTEGER(0) : iceil(x))
struct Real : Adapter<mpfr_class> {
#define Rlasr(...) BD_EVENT(sweep(__VA_ARGS__))
#define Rrot(...) BD_EVENT(rot(__VA_ARGS__))
#define Rscal(...) BD_EVENT(scale(__VA_ARGS__))
#define Rswap(...) BD_EVENT(events.exchange(__VA_ARGS__))
#define Rbdsqr iterate
#include "../../../../mplapack/reference/Rbdsqr.cpp"
#undef Rbdsqr
#undef Rswap
#undef Rscal
#undef Rrot
#undef Rlasr
};
struct Complex : Adapter<mpc_class> {
#undef COMPLEX
#define COMPLEX mpc_class
#define Clasr sweep
#define CRrot rot
#define CRscal scale
#define Cswap events.exchange
#define Cbdsqr iterate
#include "../../../../mplapack/reference/Cbdsqr.cpp"
#undef Cbdsqr
#undef Cswap
#undef CRscal
#undef CRrot
#undef Clasr
};
