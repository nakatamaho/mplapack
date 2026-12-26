// Exercise the public ABI. --hash N U|L leaves dispatch policy to the caller.
#include <cfloat>
#include <mpblas.h>
#include <mplapack.h>
#include <cuda_runtime_api.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <unistd.h>
#include "device.h"

namespace {
#ifdef MPLAPACK_SYTRD_COMPLEX
using V=COMPLEX;
constexpr bool is_complex=true;
#define DRIVER Chetrd
#define FORM Cungtr
#define UPDATE Cher2k
#define LABEL "Chetrd_" TRD_TYPE
V value(REAL r, REAL i) { return V(r,i); }
V adj(V x) { return conj(x); }
V diag(V x) { return x.real(); }
#else
using V=REAL;
constexpr bool is_complex=false;
#define DRIVER Rsytrd
#define FORM Rorgtr
#define UPDATE Rsyr2k
#define LABEL "Rsytrd_" TRD_TYPE
V value(REAL r, REAL) { return r; }
V adj(V x) { return x; }
V diag(V x) { return x; }
#endif
using array = std::vector<V>;
REAL limbs(double a,double b) {
    REAL r(a);
    r.x[1]=b;
    return r;
}
void require(bool ok, const char *what) {
    if (!ok) { std::fprintf(stderr,"SYTRD failure: %s\n",what); std::exit(1); }
}
struct result {
    array a,t,w;
    std::vector<REAL> d,e;
    bool used_scratch=false;
    result(int n, int ld): a(ld*(n+1),V(NAN)), t(n+2,V(-17)), w(32*n+2,V(-19)), d(n+2,REAL(-17)), e(d) {}
    void run(const char *u, INTEGER n, INTEGER ld, INTEGER lw) {
        INTEGER info=-1;
        DRIVER(u,n,a.data(),ld,d.data(),e.data(),t.data(),w.data(),lw,info);
        require(!info,"info");
        // The resident transaction never receives WORK. A blocked CPU replay
        // writes W here; calibrate this witness against the disabled call.
        for (INTEGER i=1;i<lw;++i) used_scratch |= w[i]!=REAL(-19);
        w.resize(1);
    }
    void compare(const result &r) const {
        auto check=[](const char *name,const auto &x,const auto &y) {
            for (size_t i=0;i<x.size();++i) if (std::memcmp(&x[i],&y[i],sizeof(x[i]))) {
                std::fprintf(stderr,"%s[%zu] differs\n",name,i);
                std::exit(1);
            }
        };
        check("A",a,r.a); check("D",d,r.d); check("E",e,r.e); check("tau",t,r.t); check("work",w,r.w);
    }
    void hash() const {
        unsigned long long h=14695981039346656037ULL;
        auto mix=[&](const auto *v) {
            auto bytes=reinterpret_cast<const unsigned char *>(v->data());
            for (size_t i=0;i<v->size()*sizeof(*v->data());++i) h=(h^bytes[i])*1099511628211ULL;
        };
        mix(&a); mix(&d); mix(&e); mix(&t); mix(&w);
        std::printf("%016llx\n",h);
    }
};
result input(int n,int ld,bool upper,int pattern) {
    result x(n,ld);
    unsigned seed=47;
    for (int j=0;j<n;++j) for (int i=upper?0:j;i<(upper?j+1:n);++i) {
        seed=1664525*seed+1013904223;
        REAL v=REAL(int(seed>>8)-8388608)/8388609.;
        if (pattern==1) v=i==j?REAL(j):REAL(i%2?-0.:0.);
        if (pattern==2) v*=0x1p-350;
        if (pattern==3) v=(REAL((i+j)%2?1:-1)+0x1p-65*v)*0x1p300;
        if (pattern==4 && i==j) v=limbs(0.,0.5);
        REAL im(0);
        if (is_complex && pattern!=1) {
            seed=1664525*seed+1013904223;
            im=REAL(int(seed>>8)-8388608)/8388611.;
            if (pattern==2) im*=0x1p-350;
            if (pattern==3) im*=0x1p300;
        }
        x.a[i+j*ld]=value(v,im);
    }
    return x;
}
// Independent check of A Q = Q T and Q^H Q = I on the two-panel case.
void reconstruct(const char *u,int n,int ld,result x) {
    auto original=input(n,ld,*u=='U',0);
    auto q=x.a.data();
    array work(n*32);
    INTEGER info=0;
    FORM(u,n,q,ld,x.t.data(),work.data(),work.size(),info);
    require(info==0,"orgtr");
    for (int j=0;j<n;++j) for (int i=0;i<n;++i) {
        V product(0),inner(0);
        for (int k=0;k<n;++k) {
            int idx=(*u=='U'?i<=k:i>=k)?i+k*ld:k+i*ld;
            V a=original.a[idx];
            product+=(i==k?diag(a):idx==i+k*ld?a:adj(a))*q[k+j*ld];
            inner+=adj(q[k+i*ld])*q[k+j*ld];
        }
        product-=q[i+j*ld]*x.d[j];
        if (j) product-=q[i+(j-1)*ld]*x.e[j-1];
        if (j+1<n) product-=q[i+(j+1)*ld]*x.e[j];
        require(abs(product)<1e-25 && abs(inner-REAL(i==j?1:0))<1e-25,"reconstruction/orthogonality");
    }
}
#ifndef SYTRD_CPU_HASH_ONLY
// Drive the actual update with controlled column coefficients. Include both
// halves of the K tile and a partial output tile. No test hook in the library.
void coefficients(const char *u,bool verbose) {
#if TRD_LIMBS == 4
    // Exact cancellation, a tail residual, and cancellation across scales.
    const REAL extra[]={REAL(1.,-1.,0x1p-80,-0x1p-80),
                        REAL(1.,-1.,0x1p-80,-0x1.0000000000001p-80),
                        REAL(0x1p-100,1.,-0x1p-100,-1.)};
    constexpr int pairs=25+2*sizeof(extra)/sizeof(extra[0]);
#else
    constexpr int pairs=25;
#endif
    constexpr int m=pairs+2, ld=m+32;
    const bool upper=*u=='U';
    const int off=upper?0:32;
    array a(ld*ld,value(3,7)), v(ld*32,V(0)), w(ld*32,V(0));
    const REAL values[]={limbs(0.,0.5),limbs(1.,-1.),limbs(-0.,0.),limbs(0.,-0.),REAL(1)};
    // One pair per column. Even adding zero would normalize the sentinel
    // at (i,j), so both erroneous skips and erroneous updates are visible.
    int i=upper?0:m-1;
    for (int k=0;k<pairs;++k) {
        int j=upper?k+1:k;
        a[off+i+(off+j)*ld]=limbs(0.,0.25);
        v[off+i+k*ld]=value(1,3);
        w[off+i+k*ld]=value(2,-5);
        REAL b=values[k%5], d=values[(k/5)%5];
#if TRD_LIMBS == 4
        if (k>=25) {
            b=d=REAL(0);
            ((k-25)%2 ? b : d)=extra[(k-25)/2];
        }
#endif
        v[off+j+k*ld]=value(b,0);
        w[off+j+k*ld]=is_complex?value(0,d):V(d);
    }
    auto expected=a;
    UPDATE(u,"N",m,32,-V(1),v.data()+off,ld,w.data()+off,ld,1,expected.data()+off*(ld+1),ld);
    TRD_NS::times times;
    auto p=TRD_NS::create<is_complex>(ld,upper,verbose,times);
    TRD_NS::upload(p,a.data());
    TRD_NS::update(p,m,v.data(),w.data());
    TRD_NS::download(p,0,ld,a.data());
    TRD_NS::destroy(p);
    require(!std::memcmp(a.data(),expected.data(),a.size()*sizeof(V)),"SYR2K coefficients");
}
#endif
void test(const char *u,int n,int pattern,int lw,bool verbose,bool automatic=false) {
    int ld=n+1+n%2;
    result r=input(n,ld,*u=='U',pattern), x=r;
    setenv(TRD_ENV "SYTRD_CUDA","0",1);
    r.run(u,n,ld,lw);
    if (automatic) unsetenv(TRD_ENV "SYTRD_CUDA");
    else setenv(TRD_ENV "SYTRD_CUDA","1",1);
    std::fprintf(stderr,"test %s n=%d pattern=%d lw=%d\n",u,n,pattern,lw);
    FILE *log=std::tmpfile();
    int saved=dup(2);
    require(log && saved>=0 && dup2(fileno(log),2)>=0,"capture");
    x.run(u,n,ld,lw);
    std::fflush(stderr);
    require(dup2(saved,2)>=0,"restore");
    close(saved);
    std::rewind(log);
    int hits=0;
    char line[512];
    while (std::fgets(line,sizeof line,log)) {
        std::fputs(line,stderr);
        hits+=std::strstr(line,LABEL "_resident ")!=nullptr;
    }
    std::fclose(log);
    bool blocked=n>32 && lw==32*n;
    bool decline=automatic && n<160;
    require(hits==int(verbose && blocked && !decline),"dispatch count");
    if (blocked) require(r.used_scratch && x.used_scratch==decline,"blocked CPU replay");
    x.compare(r);
    if (n==79) reconstruct(u,n,ld,x);
}
}
int main(int argc,char **argv) {
    if (argc==4 && !std::strcmp(argv[1],"--hash")) {
        int n=std::atoi(argv[2]);
        require(n>0 && n<=4096,"size");
        int ld=n+1+n%2;
        auto x=input(n,ld,*argv[3]=='U',0);
        x.run(argv[3],n,ld,n*32);
        x.hash();
        return 0;
    }
// Same arithmetic requirements as the admission gate in host.cpp: without them the entry declines.
#if !defined(__SSE2__) || FLT_EVAL_METHOD != 0 || !defined(QD_BF_ADD) || !defined(QD_BF_MUL) || !defined(QD_FMS)
    std::fputs("resident reduction is not available with this host arithmetic\n",stderr);
    return 77;
#endif
    int count=0;
    auto err=cudaGetDeviceCount(&count);
    if (err==cudaErrorNoDevice || err==cudaErrorInsufficientDriver || (!err && !count)) return 77;
    require(err==cudaSuccess,"device");
    bool verbose=true, small=false;
    for (int i=1;i<argc;++i) {
        if (!std::strcmp(argv[i],"--quiet")) verbose=false;
        else if (!std::strcmp(argv[i],"--small")) small=true;
        else return 2;
    }
    setenv(TRD_ENV "BLAS_CUDA","0",1);
    setenv(TRD_ENV "CUDA","1",1);
    setenv(TRD_ENV "SYTRD_CUDA_VERBOSE",verbose?"1":"0",1);
    unsetenv(TRD_ENV "SYTRD_CUDA_MIN");
    test("L",159,0,159*32,verbose,true);
    test("U",160,0,160*32,verbose,true);
    setenv(TRD_ENV "SYTRD_CUDA_MIN","1",1);
    for (auto u : {"L","U"}) {
#ifndef SYTRD_CPU_HASH_ONLY
        coefficients(u,verbose);
#endif
        test(u,79,0,79*32,verbose);
        if (small) continue;
        for (int n : {0,1,31,32,33,64,65,127,128,129,200,513}) {
            test(u,n,0,-1,verbose);
            test(u,n,0,n?32*n:1,verbose);
        }
        for (int lw : {1,129*16,129*32-1}) test(u,129,0,lw,verbose);
        for (int p=1;p<=4;++p) test(u,129,p,129*32,verbose);
    }
    require(cudaDeviceSynchronize()==cudaSuccess && cudaGetLastError()==cudaSuccess,"cuda status");
    return 0;
}
