// Direct bool entries vs the public STEQR of this very CUDA library, off.
#include <mpblas.h>
#include <mplapack.h>
#include <mpblas_mpfr_cuda.h>
#include <cuda_runtime_api.h>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <type_traits>
#include <vector>

#ifdef STEQR_TEST_INTERNAL_TRANSPORT
#include "../steqr_transport.h"
#include "../mpfr_pack_cuda.h"
#include <cstring>
#include <stdexcept>
#endif

namespace {
int errors;
void fail(const std::string &what,long n) {
    ++errors;
    std::fprintf(stderr,"FAIL %s n=%ld: ",what.c_str(),n);
}
bool equal_part(mpfr_srcptr a, mpfr_srcptr b) {
    return mpfr_get_prec(a)==mpfr_get_prec(b) && mpfr_signbit(a)==mpfr_signbit(b) &&
        (mpfr_equal_p(a,b) || (mpfr_nan_p(a) && mpfr_nan_p(b)));
}
bool same(const REAL &a, const REAL &b) { return equal_part(a.get_mpfr_t(),b.get_mpfr_t()); }
bool same(const COMPLEX &a, const COMPLEX &b) {
    return equal_part(mpc_realref(a.mpc_data()),mpc_realref(b.mpc_data())) &&
           equal_part(mpc_imagref(a.mpc_data()),mpc_imagref(b.mpc_data()));
}
void difference(mpfr_srcptr a, mpfr_srcptr b) {
    mpfr_fprintf(stderr,"got=%Ra (%ld bits), expected=%Ra (%ld bits)\n",
                 a,long(mpfr_get_prec(a)),b,long(mpfr_get_prec(b)));
}
void difference(const REAL &a, const REAL &b) { difference(a.get_mpfr_t(),b.get_mpfr_t()); }
void difference(const COMPLEX &a, const COMPLEX &b) {
    auto x=a.mpc_data(), y=b.mpc_data();
    if (!equal_part(mpc_realref(x),mpc_realref(y))) {
        std::fprintf(stderr,"real "); difference(mpc_realref(x),mpc_realref(y));
    } else {
        std::fprintf(stderr,"imag "); difference(mpc_imagref(x),mpc_imagref(y));
    }
}
void fill(mpfr_ptr x, long k) {
    if (k%3==0) mpfr_set_zero(x,k%2 ? -1 : 1);
    else {
        mpfr_set_si(x,k%19-9,MPFR_RNDN);
        mpfr_div_ui(x,x,23,MPFR_RNDN);
    }
}
void fill(REAL &x,long k) { fill(x.get_mpfr_t(),k); }
void fill(COMPLEX &x,long k) {
    fill(mpc_realref(x.mpc_data()),k);
    fill(mpc_imagref(x.mpc_data()),k+5);
}
mpfr_ptr part(REAL &x) { return x.get_mpfr_t(); }
mpfr_ptr part(COMPLEX &x) { return mpc_realref(x.mpc_data()); }

template<class T> struct Case {
    INTEGER n,ld,info=-41;
    std::vector<REAL> d,e,w;
    std::vector<T> z;
    Case(INTEGER m,bool reverse=false,int scale=0) : n(m),ld(n+3),d(n),e(n-1),w(2*(n-1)),z(ld*n) {
        for (long i=0; i<n; ++i) {
            d[i]=reverse ? n-i : i+1;
            mpfr_mul_2si(d[i].get_mpfr_t(),d[i].get_mpfr_t(),scale,MPFR_RNDN);
            if (i==n-1) break;
            e[i]=(n>8 && i==n/2) ? 0. : -0.125;
            mpfr_mul_2si(e[i].get_mpfr_t(),e[i].get_mpfr_t(),scale,MPFR_RNDN);
        }
        for (long i=0; i<ld*n; ++i) fill(z[i],i);
        for (auto &a:w) a=-7;
    }
    void check_outputs(const Case &b,const std::string &what) const {
        if (info!=b.info) {
            fail(what,n);
            std::fprintf(stderr,"INFO got=%ld, expected=%ld\n",long(info),long(b.info));
            return;
        }
        auto differs=[&](const auto &x,const auto &y,const char *name) {
            for (size_t i=0; i<x.size(); ++i) if (!same(x[i],y[i])) {
                fail(what,n);
                std::fprintf(stderr,"%s[%zu] ",name,i);
                difference(x[i],y[i]);
                return true;
            }
            return false;
        };
        if (differs(d,b.d,"D") || differs(e,b.e,"E") || differs(w,b.w,"WORK")) return;
        differs(z,b.z,"Z");
    }
    bool entry(const char *c="V") {
        if constexpr (std::is_same_v<T,REAL>) return Rsteqr_mpfr_cuda(c,n,d.data(),e.data(),z.data(),ld,w.data(),info);
        else return Csteqr_mpfr_cuda(c,n,d.data(),e.data(),z.data(),ld,w.data(),info);
    }
    void driver() {
        if constexpr (std::is_same_v<T,REAL>) Rsteqr("V",n,d.data(),e.data(),z.data(),ld,w.data(),info);
        else Csteqr("V",n,d.data(),e.data(),z.data(),ld,w.data(),info);
    }
    void decline(const char *why,const char *c="V") { decline(why,c,*this); }
    void decline(const char *why,const char *c,Case before) {
        if (entry(c)) {
            fail(why,n);
            std::fprintf(stderr,"unexpected acceptance\n");
        } else check_outputs(before,why);
    }
    void compare(const char *label, bool accept=true) {
        const std::string id=std::string(std::is_same_v<T,REAL> ? "Rsteqr " : "Csteqr ")+label;
        Case cpu=*this, gpu=*this, pub=*this;
        setenv("MPLAPACK_MPFR_STEQR_CUDA","0",1);
        cpu.driver();
        setenv("MPLAPACK_MPFR_STEQR_CUDA","1",1);
        {
            setenv("MPLAPACK_MPFR_STEQR_CUDA_WAVE","0",1);
            Case old=*this;
            if (old.entry()!=accept) fail("old acceptance "+id,n);
            old.check_outputs(accept ? cpu : *this,"old "+id);
            setenv("MPLAPACK_MPFR_STEQR_CUDA_WAVE","1",1);
        }
        const bool accepted=gpu.entry();
        if (accepted!=accept) {
            fail("direct "+id,n);
            std::fprintf(stderr,"unexpected %s\n",accepted ? "acceptance" : "decline");
        }
        gpu.check_outputs(accepted ? cpu : *this,"direct "+id);
        unsetenv("MPLAPACK_MPFR_STEQR_CUDA_WAVE");
        pub.driver();
        pub.check_outputs(cpu,"dispatch "+id);
        if (cpu.info!=0) {
            fail("CPU "+id,n);
            std::fprintf(stderr,"INFO=%ld, expected=0\n",long(cpu.info));
        }
    }
};
#ifdef STEQR_TEST_INTERNAL_TRANSPORT
void check_waves(const mplapack_mpfr_cuda::SteqrStats &stats,size_t expected,size_t n) {
    if (stats.waves!=expected) fail("wave count",n);
    if (const char *mode=std::getenv("MPLAPACK_MPFR_CUDA_ROTATION_WINDOW")) {
        if (!std::strcmp(mode,"1") && stats.window_waves!=stats.waves) fail("forced window dispatch",n);
        if (!std::strcmp(mode,"0") && stats.window_waves!=0) fail("forced global dispatch",n);
    }
}
// Link the device object directly for this test: the factory is hidden
// in shared builds. Exact identities need not occur in a QR trace.
void identities() {
    using namespace mplapack_mpfr_cuda;
    constexpr size_t n=19;
    Limb512 one{},zero{};
    one.sign=1; one.exp=1; one.m[7]=1ULL<<63;
    zero.set_zero(); zero.sign=1;
    for (bool both:{false,true}) for (unsigned k:{1,16,32}) {
        std::vector<Limb512> z(n*n*(1+both),zero);
        for (size_t i=0;i<z.size();i+=2) z[i].sign=-1;
        auto rows=steqr_transport(n,both,{-4096,3072},k);
        rows->upload(z.data());
        for (bool forward:{true,false}) for (unsigned i=0;i<7;++i) {
            auto p=rows->acquire(0,n-1,forward);
            for (size_t j=0;j<n-1;++j) p[j]={one,zero,0};
            rows->apply(0,n-1,forward);
        }
        rows->download(z.data()); // also flushes the partial backward batch
        check_waves(rows->stats,k==1 ? 0u : 2u,n);
        for (size_t i=0;i<z.size();++i)
            if (!z[i].is_zero() || z[i].sign!=(i%2 ? 1 : -1)) fail("identity wire",n);
    }
    // Move the holes between overlapping sweeps so the next sweep must
    // consume results from both sides of an inactive edge.
    // Alternating disjoint intervals with a small gap stay in one batch.
    // The intervening columns must pass through without arithmetic.
    // A full batch over 2*W+3 columns forces circular slot reuse.
    for (unsigned full:{16,32}) for (bool disjoint:{false,true}) for (bool both:{false,true}) for (bool forward:{true,false}) {
        const size_t cols=2*(2*full+2)+3, plane=n*cols;
        std::vector<Limb512> serial;
        for (unsigned k:{1u,full}) {
            std::vector<Limb512> z((1+both)*plane,one);
            for (size_t i=0;i<z.size();++i) {
                z[i].m[7] |= (i+1)<<48;
                z[i].sign = i%3 ? 1 : -1;
            }
            auto unpack=[](const Limb512 &f,mpfr_ptr out) {
                if (f.is_zero()) mpfr_set_zero(out,f.sign);
                else mplapack_mpfr_cuda_host::unpack<512>(f,out);
            };
            std::vector<REAL> real(both ? 0 : plane), c(cols), sine(cols);
            std::vector<COMPLEX> complex(both ? plane : 0);
            auto host_part=[&](size_t i) {
                if (!both) return part(real[i]);
                return i<plane ? part(complex[i]) : mpc_imagref(complex[i-plane].mpc_data());
            };
            for (size_t i=0;i<z.size();++i) {
                if (i%5==0) { z[i].set_zero(); z[i].sign=i%2 ? -1 : 1; }
                unpack(z[i],host_part(i));
            }
            auto rows=bdsqr_transport(n,cols,both,{-4096,3072},k);
            rows->upload(z.data());
            for (size_t s=0;s<full;++s) {
                const size_t half=(cols-1)/2;
                const size_t first=disjoint ? (s%2)*(half+2) : s/2;
                const size_t count=disjoint ? half-2 : cols-1-s;
                auto p=rows->acquire(first,count,forward);
                for (size_t j=0;j<count;++j) {
                    const bool active=(first+j+s)%4 != 2;
                    p[j] = active ? Rotation512{zero,one,1} : Rotation512{one,zero,0};
                    c[j]=active ? 0 : 1;
                    sine[j]=active ? 1 : 0;
                }
                rows->apply(first,count,forward);
                const char *dir=forward ? "F" : "B";
                if (both) Clasr("R","V",dir,n,count+1,c.data(),sine.data(),complex.data()+first*n,n);
                else Rlasr("R","V",dir,n,count+1,c.data(),sine.data(),real.data()+first*n,n);
            }
            rows->download(z.data());
            REAL got;
            for (size_t i=0;i<z.size();++i) {
                unpack(z[i],part(got));
                if (!equal_part(part(got),host_part(i))) fail("mixed CPU LASR",cols);
            }
            check_waves(rows->stats,k==1 ? 0u : 1u,cols);
            if (k==1) serial=z;
            else {
                for (size_t i=0;i<z.size();++i)
                    if (z[i].sign!=serial[i].sign || z[i].exp!=serial[i].exp ||
                        std::memcmp(z[i].m,serial[i].m,sizeof(z[i].m))) fail("mixed wire",cols);
            }
        }
    }
    // Make the checked product fail inside a wave, not the small-batch
    // path: exp=3 times 1 lies above the artificial upper limit of 2.
    for (bool both:{false,true}) for (unsigned k:{16,32}) {
        std::vector<Limb512> z((1+both)*n*n,one);
        auto rows=steqr_transport(n,both,{-2,2},k);
        rows->upload(z.data());
        Limb512 large=one;
        large.exp=3;
        for (int i=0;i<3;++i) {
            auto p=rows->acquire(0,n-1,true);
            for (size_t j=0;j<n-1;++j) p[j]={large,zero,1};
            rows->apply(0,n-1,true);
        }
        bool refused=false;
        try { rows->download(z.data()); }
        catch (const std::range_error &) { refused=true; }
        if (!refused) fail("wave range status",n);
        check_waves(rows->stats,1,n);
    }
}
#endif

template<class T> void run() {
    for (int n:{2,7,33,65}) for (bool reverse:{false,true}) Case<T>(n,reverse).compare(reverse ? "descending" : "ascending");
    Case<T>(9,false,400).compare("ascending scale=400");
    Case<T>(9,true,-400).compare("descending scale=-400");
    // Beyond sqrt(safmax)/3 and sqrt(safmin)/eps^2 at the default MPFR limits.
    Case<T>(2,false,600000000).compare("ascending scale=600000000");
    // Scaling up underflows Rlascl's cfromc*smlnum probe. Like CPU freal,
    // decline without committing; public dispatch must still match CPU.
    Case<T>(2,true,-600000000).compare("descending scale=-600000000",false);
    Case<T> a(9);
    for (auto &x:a.d) x=1;
    a.compare("equal diagonal");
    a.decline("compz","I");
    for (auto key:{"MPLAPACK_MPFR_STEQR_CUDA","MPLAPACK_MPFR_LAPACK_CUDA"}) {
        setenv(key,"0",1); a.decline(key); setenv(key,"1",1);
    }
    setenv("MPLAPACK_MPFR_CUDA_NGPUS","2",1); a.decline("count");
    setenv("MPLAPACK_MPFR_CUDA_NGPUS","1",1);
    setenv("MPLAPACK_MPFR_STEQR_CUDA_MIN","10",1); a.decline("threshold");
    setenv("MPLAPACK_MPFR_STEQR_CUDA_MIN","2",1);
    mpfr_set_default_rounding_mode(MPFR_RNDZ); a.decline("rounding");
    mpfr_set_default_rounding_mode(MPFR_RNDN);
    auto emin=mpfr_get_emin();
    auto emax=mpfr_get_emax();
    if (mpfr_set_emin(-32765) || mpfr_set_emax(32768)) std::abort();
    a.compare("LAPACK range");
    Case<T>(2,false,18000).compare("narrow rescale");
    Case<T> stale(2);
    mpfr_set_ui_2exp(part(stale.z[0]),1,3072,MPFR_RNDN);
    Case<T> before=stale; // MPC copies can round in the narrower range.
    if (mpfr_set_emin(-4096) || mpfr_set_emax(3072)) std::abort();
    stale.decline("Z above current emax","V",std::move(before));
    // Two independent two-column sweeps. The first changes resident Z;
    // both sums in the second hide the tiny products behind a normal term.
    Case<T> packets(4);
    packets.e[1]=0;
    packets.z[3*packets.ld]=T(1.);
    auto component=part(packets.z[2*packets.ld]);
    if constexpr (std::is_same_v<T,COMPLEX>) component=mpc_imagref(packets.z[2*packets.ld].mpc_data());
    if constexpr (std::is_same_v<T,COMPLEX>) packets.z[3*packets.ld]=COMPLEX(1.,1.);
    mpfr_set_ui_2exp(component,1,-4088,MPFR_RNDN);
    packets.compare("two packets control");
    mpfr_set_ui_2exp(component,1,-4097,MPFR_RNDN);
    packets.compare("second packet underflow",false);
    {
        Case<T> reversal(81);
        reversal.e[40]=0;
        for (int i=41;i<81;++i) reversal.d[i]=81-i;
        reversal.compare("QL then QR after split");
        // Identical isolated 2x2 blocks give exactly one same-direction
        // sweep each, repeated eigenvalues and untouched identity columns.
        auto blocks=[](int n,int count) {
            Case<T> b(n);
            for (int i=0;i<n;++i) {
                b.d[i]=1+i%2;
                if (i<n-1) b.e[i]=(i%2==0 && i<2*count) ? -0.125 : 0.;
                for (int j=0;j<n;++j)
                    if (i==j) b.z[i+j*b.ld]=1;
                    else {
                        auto &x=b.z[i+j*b.ld];
                        mpfr_set_zero(part(x),(i+j)%2 ? -1 : 1);
                        if constexpr (std::is_same_v<T,COMPLEX>)
                            mpfr_set_zero(mpc_imagref(x.mpc_data()),j%2 ? -1 : 1);
                    }
            }
            return b;
        };
        for (int k:{32,16}) for (int count:{k-1,k,k+1})
            blocks(k==32 ? 67 : 705,count).compare("batch boundary");
        auto late=blocks(193,96);
        late.compare("three batches control");
        mpfr_set_ui_2exp(part(late.z[190*late.ld]),1,-4097,MPFR_RNDN);
        late.compare("third batch product underflow",false);
        auto middle=blocks(193,96);
        mpfr_set_ui_2exp(part(middle.z[64*middle.ld]),1,-4097,MPFR_RNDN);
        middle.compare("second batch product underflow followed by success",false);
    }
    if (mpfr_set_emin(-1023)) std::abort();
    a.decline("CPU eps squared guard");
    if (mpfr_set_emin(emin) || mpfr_set_emax(emax)) std::abort();
    for (auto &x:a.e) x=0;
    a.compare("diagonal",false);
    Case<T> special(9);
    mpfr_set_inf(part(special.z[2]),-1); special.decline("infinity");
    mpfr_set_zero(part(special.z[2]),1);
    mpfr_set_nan(special.d[1].get_mpfr_t()); special.decline("NaN");
    Case<T> mixed(9);
    mpfr_prec_round(mixed.d[1].get_mpfr_t(),256,MPFR_RNDN); mixed.decline("mixed precision");
    Case<T> defaults(9);
    mpfrxx::set_default_mpc_precision_bits(256,512);
    defaults.decline("MPC real precision");
    mpfrxx::set_default_mpc_precision_bits(512,256);
    defaults.decline("MPC imaginary precision");
    mpfrxx::set_default_mpc_precision_bits(512);
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDN,MPFR_RNDZ);
    defaults.decline("MPC rounding");
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDN);
    if constexpr (std::is_same_v<T,COMPLEX>) {
        mpfr_prec_round(mpc_imagref(defaults.z[2].mpc_data()),256,MPFR_RNDN);
        defaults.decline("mixed imaginary precision");
        // One isolated rotation, all 16 zero-sign combinations across its rows.
        Case<T> zeros(16);
        for (auto &x:zeros.e) x=0;
        for (int i=0; i<16; ++i) for (int j=0; j<2; ++j) {
            auto &x=zeros.z[i+j*zeros.ld];
            mpfr_set_zero(mpc_realref(x.mpc_data()),(i & (1<<(2*j))) ? -1 : 1);
            mpfr_set_zero(mpc_imagref(x.mpc_data()),(i & (2<<(2*j))) ? -1 : 1);
        }
        for (double e:{-0.125,0.125}) { zeros.e[0]=e; zeros.compare(e<0 ? "signed zeros E<0" : "signed zeros E>0"); }
    }
    // Both coefficients are strictly smaller than 1. The min-normal input
    // makes a product leave the exponent range, after the kernel launched.
    Case<T> late(2);
    mpfr_set_ui_2exp(part(late.z[0]),1,emin-1,MPFR_RNDN);
    late.compare("min-normal Z",false);
    mpfrxx::set_default_precision_bits(256);
    Case<T>(9).decline("unsupported precision");
    mpfrxx::set_default_precision_bits(512);
}
}
int main(int argc,char **argv) {
    if (gmpfrxx_mkII::detail::build_options::enable_fma) return 77;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    if (!__builtin_cpu_supports("bmi2") || !__builtin_cpu_supports("adx")) return 77;
#endif
    int count=0;
    if (cudaGetDeviceCount(&count)!=cudaSuccess || !count) return 77;
    mpfrxx::set_default_precision_bits(512);
    // Optional mode: reject n=9 (729 work units) with one cached gate changed.
    const std::string mode=argc>1 ? argv[1] : "";
    if (argc>2 || (argc==2 && mode!="disabled" && mode!="minimum")) return 2;
    setenv("MPLAPACK_MPFR_CPU_FREAL",mode=="disabled" ? "0" : "1",1);
    setenv("MPLAPACK_MPFR_CPU_FREAL_MIN",mode=="minimum" ? "730" : "0",1);
    setenv("MPLAPACK_MPFR_STEQR_CUDA","1",1);
    setenv("MPLAPACK_MPFR_CUDA","1",1);
    setenv("MPLAPACK_MPFR_CUDA_NGPUS","1",1);
    setenv("MPLAPACK_MPFR_LAPACK_CUDA","1",1);
    setenv("MPLAPACK_MPFR_STEQR_CUDA_MIN","2",1);
    if (argc==2) {
        Case<REAL>(9).decline(argv[1]);
        Case<COMPLEX>(9).decline(argv[1]);
    } else {
#ifdef STEQR_TEST_INTERNAL_TRANSPORT
        identities();
#endif
        run<REAL>();
        run<COMPLEX>();
    }
    std::printf("MPFR512 R/Csteqr: %s (%d errors)\n",errors?"FAIL":"PASS",errors);
    return errors!=0;
}
