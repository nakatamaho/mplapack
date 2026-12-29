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
    char target;
    Proxy(size_t m,size_t n,EigenRange range,const char *name) : rows(make_rows<REAL,BdsqrElement>(m,n,range,name)), target(*name) {}
    void upload(const BdsqrElement *a) override {
        rows->upload(a);
        if (++stats.uploads == 2) inject(bdsqr_test::upload);
    }
    void sweep(size_t first,size_t width,bool forward,const REAL *c,const REAL *s) override {
        rows->sweep(first,width,forward,c,s);
        for (size_t i=0;i+1<width;++i) {
            stats.gpu.push_back({target,forward?'F':'B',first,width,c[i],s[i]});
            stats.pairs += c[i]!=REAL(1.) || s[i]!=REAL(0.);
        }
        if (++stats.sweeps == 5) inject(packet);
    }
    void adjacent(size_t first,REAL c,REAL s) override {
        rows->adjacent(first,c,s);
        stats.gpu.push_back({target,'R',first,2,c,s});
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
// Record generated CPU calls before executing them, including skipped identities.
namespace {
void record(BdsqrElement *a,BdsqrElement *vt,BdsqrElement *u,BdsqrElement *c,
            INTEGER n,INTEGER ldu,char kind,size_t width,const REAL *cs,const REAL *sn) {
    for (size_t i=0;i<size_t(n);++i) {
        char target = vt && a==vt+i ? 'V' : u && a==u+i*ldu ? 'U' : c && a==c+i ? 'C' : 0;
        if (target) {
            for (size_t j=0;j+1<width;++j) bdsqr_test::stats.cpu.push_back({target,kind,i,width,cs[j],sn[j]});
            return;
        }
    }
    std::abort();
}
}
#define RECORD(a,k,w,x,y) record(a,ncvt?vt:nullptr,nru?u:nullptr,ncc?c:nullptr,n,ldu,k,w,x,y)
#define TRACE_SWEEP(side,p,dir,m_,n_,x,y,a,ld) RECORD(a,*dir,*side=='L'?m_:n_,x,y)
#define TRACE_ROT(len,a,ix,b,iy,x,y) RECORD(a,'R',2,&x,&y)
#define Rlasr(...) do { TRACE_SWEEP(__VA_ARGS__); Rlasr(__VA_ARGS__); } while (0)
#define Clasr(...) do { TRACE_SWEEP(__VA_ARGS__); Clasr(__VA_ARGS__); } while (0)
#define Rrot(...) do { TRACE_ROT(__VA_ARGS__); Rrot(__VA_ARGS__); } while (0)
#define CRrot(...) do { TRACE_ROT(__VA_ARGS__); CRrot(__VA_ARGS__); } while (0)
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
#undef Rlasr
#undef Clasr
#undef Rrot
#undef CRrot
#define make_rows test_rows
#define bdsqr_plan(n) true
#define BDSQR_ENTRY bdsqr_test::direct
#include "../../../../../mplapack/optimized/common/Rbdsqr_cuda_entry.cuh"
