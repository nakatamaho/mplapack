#include <mpblas.h>
#include <mplapack.h>
#include <cuda_runtime.h>
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>
#include <unistd.h>
#include "device.h"

#define BRD BRD_ENV "GEBRD_CUDA"
#ifdef MPLAPACK_GEBRD_COMPLEX
using V=COMPLEX;
constexpr bool complex_case=true;
#define DRIVER Cgebrd
#define MV Cgemv
#define HIT "Cgebrd_resident "
#else
using V=REAL;
constexpr bool complex_case=false;
#define DRIVER Rgebrd
#define MV Rgemv
#define HIT "Rgebrd_resident "
#endif
namespace {
using Array=std::vector<V>;
void require(bool ok,const char *why) {
    if (!ok) { std::fprintf(stderr,"failed: %s\n",why); std::exit(1); }
}
template<class T> void compare(const std::vector<T> &a,const std::vector<T> &b,const char *name) {
    require(a.size()==b.size(),name);
    for (size_t i=0;i<a.size();i++) if (std::memcmp(&a[i],&b[i],sizeof(T))) {
        std::fprintf(stderr,"%s[%zu] differs\n",name,i);
        std::exit(1);
    }
}
struct result {
    int m,n,ld,k;
    Array a,q,p,w;
    std::vector<REAL> d,e;
    bool scratch=false;
    result(int m,int n,int pattern,int pad=3):m(m),n(n),ld(std::max(1,m+pad)),k(std::min(m,n)),
        a(ld*n,V(REAL(NAN))),q(k),p(k),w(1),d(k),e(k) {
        unsigned seed=333;
        for (int j=0;j<n;j++) for (int i=0;i<m;i++) {
            seed=1664525*seed+1013904223;
            REAL v=REAL(int(seed>>8)-8388608)/8388609.;
            if (pattern==1) v=i==j?REAL(i):REAL(i%2?-0.:0.);
            if (pattern==2) v*=0x1p-350;
            if (pattern==3) v=(REAL((i+j)%2?1:-1)+0x1p-65*v)*0x1p300;
            // A zero leading limb need not represent zero (notably qd).
            if (pattern==4 && i==j) { v.x[0]=0; v.x[1]=0.5; }
            if (pattern==5 && !i && !j) v=REAL(NAN);
#ifdef MPLAPACK_GEBRD_COMPLEX
            seed=1664525*seed+1013904223;
            REAL u=REAL(int(seed>>8)-8388608)/8388609.;
            if (pattern==1) u=0;
            if (pattern==2) u*=0x1p-350;
            if (pattern==3) u*=0x1p235;
            a[i+j*ld]=V(v,u);
#else
            a[i+j*ld]=v;
#endif
        }
    }
    void run(int lw) {
        INTEGER info=-1;
        V poison(12345.25);
        w.assign(std::max(lw,1),poison);
        DRIVER(m,n,a.data(),ld,d.data(),e.data(),q.data(),p.data(),w.data(),lw,info);
        require(!info,"gebrd info");
        for (size_t i=1;i<w.size();++i) if (std::memcmp(&w[i],&poison,sizeof(V))) scratch=true;
        w.resize(1);
    }
    void hash(char job) {
        unsigned long long h=14695981039346656037ULL;
        auto mix=[&](const auto &v) {
            auto bytes=reinterpret_cast<const unsigned char *>(v.data());
            for (size_t i=0;i<v.size()*sizeof(v[0]);++i) h=(h^bytes[i])*1099511628211ULL;
        };
        if (job=='B') {
            run((m+n)*32);
            mix(a); mix(d); mix(e); mix(q); mix(p); mix(w);
        } else {
            INTEGER info=-1;
            const char *op=job=='V'?"A":"N";
            Array u(m*m),vt(n*n);
            for (int pass=0;pass<2;pass++) {
#ifdef MPLAPACK_GEBRD_COMPLEX
                std::vector<REAL> rw(5*k);
                Cgesvd(op,op,m,n,a.data(),ld,d.data(),u.data(),m,vt.data(),n,w.data(),pass?INTEGER(w.size()):-1,rw.data(),info);
                if (!pass && !info) w.resize(castINTEGER(w[0].real()));
#else
                Rgesvd(op,op,m,n,a.data(),ld,d.data(),u.data(),m,vt.data(),n,w.data(),pass?INTEGER(w.size()):-1,info);
                if (!pass && !info) w.resize(castINTEGER(w[0]));
#endif
                require(!info,"gesvd info");
            }
            mix(d);
            if (job=='V') { mix(u); mix(vt); }
        }
        std::printf("%c %d %d %016llx\n",job,m,n,h);
    }
};
#ifndef BRD_HASH_ONLY
void profile(int n) {
    result r(n,n,0,0);
    BRD_NS::times t;
    std::unique_ptr<BRD_NS::device<complex_case>,decltype(&BRD_NS::destroy<complex_case>)> gpu(BRD_NS::create<complex_case>(n,n,true,t),BRD_NS::destroy<complex_case>);
    BRD_NS::upload(gpu.get(),r.a.data());
    for (int trans:{0,1}) {
        Array y(n),ref(n);
        int inc=trans?1:n;
        MV(trans?(complex_case?"C":"T"):"N",n,n,V(1),r.a.data(),n,r.a.data(),inc,V(0),ref.data(),1);
        BRD_NS::multiply(gpu.get(),trans,n,n,r.a.data(),inc,y.data());
        t={};
        for (int i=0;i<30;i++) BRD_NS::multiply(gpu.get(),trans,n,n,r.a.data(),inc,y.data());
        compare(y,ref,"GEMV");
        std::printf("GEMV %c n=%d %.4f Gterms/s (%g s, copies %g s)\n",trans?(complex_case?'C':'T'):'N',n,t.terms[trans]*1e-9/t.gemv[trans],t.gemv[trans],t.transfers);
    }
}
#endif
void test(int m,int n,int pattern,int lw,bool verbose,bool decline=false,bool automatic=false) {
    result x(m,n,pattern,pattern==1?0:3), ref=x;
    setenv(BRD,"0",1);
    ref.run(lw);
    if (automatic) unsetenv(BRD);
    else setenv(BRD,"1",1);
    std::fprintf(stderr,"test %dx%d pattern=%d lw=%d\n",m,n,pattern,lw);
    FILE *log=std::tmpfile();
    int saved=dup(2);
    require(log && saved>=0 && dup2(fileno(log),2)>=0,"capture");
    x.run(lw);
    std::fflush(stderr);
    require(dup2(saved,2)>=0,"restore");
    close(saved);
    std::rewind(log);
    int hits=0;
    char line[512];
    while (std::fgets(line,sizeof line,log)) {
        std::fputs(line,stderr);
        hits+=std::strstr(line,HIT)!=nullptr;
    }
    std::fclose(log);
    bool blocked=x.k>128 && lw>=32*(m+n);
    require(hits==int(verbose && blocked && !decline),"dispatch count");
    // A normal blocked call always overwrites our sentinel. Only a completed
    // resident transaction can leave it intact, even with diagnostics off.
    if (blocked) require(ref.scratch && x.scratch==decline,"workspace witness");
    compare(x.a,ref.a,"A"); compare(x.d,ref.d,"D"); compare(x.e,ref.e,"E");
    compare(x.q,ref.q,"tauq"); compare(x.p,ref.p,"taup"); compare(x.w,ref.w,"work");
}
}
int main(int argc,char **argv) {
    if (argc==5 && !std::strcmp(argv[1],"--hash")) {
        int m=std::atoi(argv[2]), n=std::atoi(argv[3]);
        require(m>0 && n>0 && m<=4096 && n<=4096 && std::strchr("BNV",*argv[4]),"hash args");
        result(m,n,0).hash(*argv[4]);
        return 0;
    }
#if !defined(__SSE2__) || FLT_EVAL_METHOD != 0 || defined(__FAST_MATH__) || __FINITE_MATH_ONLY__ || !defined(QD_BF_ADD) || !defined(QD_BF_MUL) || !defined(QD_FMS)
    return 77;
#endif
    int count=0;
    auto err=cudaGetDeviceCount(&count);
    if (err==cudaErrorNoDevice || err==cudaErrorInsufficientDriver || (!err && !count)) return 77;
    require(err==cudaSuccess,"device");
    setenv(BRD_ENV "BLAS_CUDA","0",1);
    setenv(BRD_ENV "CUDA","1",1);
#ifndef BRD_HASH_ONLY
    if (argc==2 && !std::strcmp(argv[1],"--profile")) {
        for (int n:{129,513,1024,2048}) profile(n);
        return 0;
    }
#endif
    bool verbose=true,small=false;
    for (int i=1;i<argc;i++) {
        if (!std::strcmp(argv[i],"--quiet")) verbose=false;
        else if (!std::strcmp(argv[i],"--small")) small=true;
        else return 2;
    }
    setenv(BRD "_VERBOSE",verbose?"1":"0",1);
    unsetenv(BRD "_MIN");
    test(159,181,0,340*32,verbose,true,true);
    test(180,160,0,340*32,verbose,false,true);
    setenv(BRD "_MIN","1",1);
    test(163,177,0,340*32,verbose);
    test(177,163,0,340*32,verbose);
    if (!small) {
        for (int n:{0,1,31,32,33,127,128,129,200,513}) {
            test(n,n,0,-1,verbose);
            test(n,n,0,n?64*n:1,verbose);
        }
        for (int lw:{129,258*16,258*32-1}) test(129,129,0,lw,verbose);
        for (int j=1;j<=5;j++) {
            test(129,143,j,272*32,verbose,j==5);
            test(143,129,j,272*32,verbose,j==5);
        }
        setenv(BRD "_MIN","130",1);
        test(129,129,0,258*32,verbose,true);
    }
#if defined(MPLAPACK_BUILD_WITH_DD) && !defined(MPLAPACK_GEBRD_COMPLEX)
    // A complex-only Winograd cutoff must not disable real publication.
    require(setenv(BRD_ENV "CGEMM_WINOGRAD_CUTOFF","8",1)==0,"set CGEMM cutoff");
    test(130,143,0,273*32,verbose);
#endif
    require(cudaDeviceSynchronize()==cudaSuccess && cudaGetLastError()==cudaSuccess,"cuda status");
    return 0;
}
