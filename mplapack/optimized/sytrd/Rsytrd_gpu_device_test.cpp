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
using array = std::vector<REAL>;
void require(bool ok, const char *what) {
    if (!ok) { std::fprintf(stderr,"SYTRD failure: %s\n",what); std::exit(1); }
}
struct result {
    array a,d,e,t,w;
    bool used_scratch=false;
    result(int n, int ld): a(ld*(n+1),REAL(NAN)), d(n+2,REAL(-17)), e(d), t(d), w(32*n+2,REAL(-19)) {}
    void run(const char *u, INTEGER n, INTEGER ld, INTEGER lw) {
        INTEGER info=-1;
        Rsytrd(u,n,a.data(),ld,d.data(),e.data(),t.data(),w.data(),lw,info);
        require(!info,"info");
        // The resident transaction never receives WORK. A blocked CPU replay
        // writes W here; calibrate this witness against the disabled call.
        for (INTEGER i=1;i<lw;++i) used_scratch |= w[i]!=REAL(-19);
        w.resize(1);
    }
    void compare(const result &r) const {
        auto check=[](const char *name,const array &x,const array &y) {
            for (size_t i=0;i<x.size();++i) if (std::memcmp(&x[i],&y[i],sizeof(REAL))) {
                std::fprintf(stderr,"%s[%zu] %a %a vs %a %a\n",name,i,x[i].x[0],x[i].x[1],y[i].x[0],y[i].x[1]);
                std::exit(1);
            }
        };
        check("A",a,r.a); check("D",d,r.d); check("E",e,r.e); check("tau",t,r.t); check("work",w,r.w);
    }
    void hash() const {
        unsigned long long h=14695981039346656037ULL;
        for (auto v : {&a,&d,&e,&t,&w}) {
            auto bytes=reinterpret_cast<const unsigned char *>(v->data());
            for (size_t i=0;i<v->size()*sizeof(REAL);++i) h=(h^bytes[i])*1099511628211ULL;
        }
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
        if (pattern==4 && i==j) v=REAL(0.,0.5);
        x.a[i+j*ld]=v;
    }
    return x;
}
// Independent check of A Q = Q T and Q^T Q = I on the two-panel case.
void reconstruct(const char *u,int n,int ld,result x) {
    auto original=input(n,ld,*u=='U',0);
    auto q=x.a.data();
    array work(n*32);
    INTEGER info=0;
    Rorgtr(u,n,q,ld,x.t.data(),work.data(),work.size(),info);
    require(info==0,"orgtr");
    for (int j=0;j<n;++j) for (int i=0;i<n;++i) {
        REAL product=0,inner=0;
        for (int k=0;k<n;++k) {
            int idx=(*u=='U'?i<=k:i>=k)?i+k*ld:k+i*ld;
            product+=original.a[idx]*q[k+j*ld];
            inner+=q[k+i*ld]*q[k+j*ld];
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
    constexpr int m=26, ld=m+32;
    const bool upper=*u=='U';
    const int off=upper?0:32;
    array a(ld*ld,REAL(3)), v(ld*32,REAL(0)), w(ld*32,REAL(0));
    const REAL values[]={REAL(0.,0.5),REAL(1.,-1.),REAL(-0.,0.),REAL(0.,-0.),REAL(1)};
    // One pair per column. Even adding zero would normalize the sentinel
    // at (i,j), so both erroneous skips and erroneous updates are visible.
    int i=upper?0:m-1;
    for (int k=0;k<25;++k) {
        int j=upper?k+1:k;
        a[off+i+(off+j)*ld]=REAL(0.,0.25);
        v[off+i+k*ld]=REAL(1);
        w[off+i+k*ld]=REAL(2);
        v[off+j+k*ld]=values[k%5];
        w[off+j+k*ld]=values[k/5];
    }
    auto expected=a;
    Rsyr2k(u,"N",m,32,-1,v.data()+off,ld,w.data()+off,ld,1,expected.data()+off*(ld+1),ld);
    dd_trd::times times;
    auto p=dd_trd::create(ld,upper,verbose,a.data(),times);
    dd_trd::update(p,m,v.data(),w.data());
    dd_trd::download(p,0,ld,a.data());
    dd_trd::destroy(p);
    require(!std::memcmp(a.data(),expected.data(),a.size()*sizeof(REAL)),"SYR2K coefficients");
}
#endif
void test(const char *u,int n,int pattern,int lw,bool verbose) {
    int ld=n+1+n%2;
    result r=input(n,ld,*u=='U',pattern), x=r;
    setenv("MPLAPACK_DD_SYTRD_CUDA","0",1);
    r.run(u,n,ld,lw);
    setenv("MPLAPACK_DD_SYTRD_CUDA","1",1);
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
        hits+=std::strstr(line,"Rsytrd_dd_resident ")!=nullptr;
    }
    std::fclose(log);
    require(hits==int(verbose && n>32 && lw==32*n),"dispatch count");
    if (n>32 && lw==32*n) require(r.used_scratch && !x.used_scratch,"blocked CPU replay");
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
    std::fputs("resident Rsytrd is not available with this host arithmetic\n",stderr);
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
    setenv("MPLAPACK_DD_BLAS_CUDA","0",1);
    setenv("MPLAPACK_DD_SYTRD_CUDA_MIN","1",1);
    setenv("MPLAPACK_DD_SYTRD_CUDA_VERBOSE",verbose?"1":"0",1);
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
