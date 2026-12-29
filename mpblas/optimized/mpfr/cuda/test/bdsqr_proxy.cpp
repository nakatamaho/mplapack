// Compile once per element type, only into the test executable. Delegate
// to the library's actual resident rows, including asynchronous destruction.
#define MPLAPACK_BDSQR_TEST_PROXY
#include "../bdsqr_rows.h"
#include "bdsqr_proxy.h"
namespace mplapack_rotations {
template<> std::unique_ptr<Resident<REAL,BdsqrElement>> make_rows<REAL,BdsqrElement>(size_t,size_t,EigenRange,const char *);
namespace {
using namespace bdsqr_test;
using Base = Resident<REAL,BdsqrElement>;
void inject(Fault f) {
    if (stats.fault != f) return;
    stats.injected = true;
    if (f == allocation) throw std::bad_alloc();
    throw std::runtime_error("injected transport failure");
}
struct Proxy final : Base {
    std::unique_ptr<Base> rows;
    Proxy(size_t m,size_t n,EigenRange range,const char *name) : rows(make_rows<REAL,BdsqrElement>(m,n,range,name)) {}
    void upload(const BdsqrElement *a) override {
        rows->upload(a);
        if (++stats.uploads == 2) inject(bdsqr_test::upload);
    }
    void sweep(size_t first,size_t width,bool forward,const REAL *c,const REAL *s) override {
        rows->sweep(first,width,forward,c,s);
        for (size_t i=0;i+1<width;++i) stats.pairs += c[i]!=REAL(1.) || s[i]!=REAL(0.);
        if (++stats.sweeps == 5) inject(packet);
    }
    void adjacent(size_t first,REAL c,REAL s) override {
        rows->adjacent(first,c,s);
        ++stats.rotations;
    }
    void drain() override { rows->drain(); }
    void download(BdsqrElement *a) override {
        rows->download(a);
        if (++stats.downloads == 2) inject(bdsqr_test::download);
    }
};
template<class S,class T> std::unique_ptr<Base> test_rows(size_t m,size_t n,EigenRange range,const char *name) {
    if (++stats.allocations == 2) inject(allocation);
    return std::make_unique<Proxy>(m,n,range,name);
}
}
}
// At 512 bits both reference inclusions set maxitr via this sole iceil.
// Zero forces the first iteration-budget check after actual QR sweeps.
#define iceil(x) (bdsqr_test::stats.limited ? INTEGER(0) : iceil(x))
#ifdef MPLAPACK_BDSQR_COMPLEX
#define Cbdsqr bdsqr_test::oracle
#include "../../../../../mplapack/reference/Cbdsqr.cpp"
#undef Cbdsqr
#else
#define Rbdsqr bdsqr_test::oracle
#include "../../../../../mplapack/reference/Rbdsqr.cpp"
#undef Rbdsqr
#endif
#define make_rows test_rows
#define bdsqr_plan(n) true
#define BDSQR_ENTRY bdsqr_test::direct
#include "../../../../../mplapack/optimized/common/Rbdsqr_cuda_entry.cuh"
