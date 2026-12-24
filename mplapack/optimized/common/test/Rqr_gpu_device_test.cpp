// Standalone: compare with CPU BLAS bindings and require a commit trace.
// --dump also supports byte comparison across independently linked libraries.
#ifndef MPLAPACK_BUILD_WITH_DD
#define MPLAPACK_BUILD_WITH_DD
#endif
#include <mpblas.h>
#include <mplapack.h>
#include <cuda_runtime_api.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unistd.h>
#include <vector>

namespace {
using Vec = std::vector<REAL>;
const REAL guard(987.125);
struct Case { INTEGER m,n,k,blocks; int pattern; };
int diagnostic = STDERR_FILENO;
void require(bool ok, const char *what) {
    if (!ok) { dprintf(diagnostic,"QR failure: %s\n",what); std::exit(1); }
}
bool same(const Vec &a, const Vec &b) {
    return a.size()==b.size() && !std::memcmp(a.data(),b.data(),a.size()*sizeof(REAL));
}
struct Result { Vec packed, tau, q, meta; };
void check_math(const Case &c, const Vec &input, const Result &r) {
    const INTEGER ld=c.m+3, n=std::min(c.m,c.n);
    // Probe first, middle, last columns in dd, independent of library BLAS.
    for (INTEGER j : {INTEGER(0),n/2,n-1}) {
        if (j<0 || j>=n) continue;
        for (INTEGER i=0;i<n;++i) {
            REAL dot=0;
            for (INTEGER l=0;l<c.m;++l) dot+=r.q[1+l+j*ld]*r.q[1+l+i*ld];
            require(abs(dot-double(i==j))<1.e-24,"orthogonality");
        }
        if (j>=c.k) continue;
        for (INTEGER i=0;i<c.m;++i) {
            REAL value=0;
            for (INTEGER l=0;l<=j;++l) value+=r.q[1+i+l*ld]*r.packed[1+l+j*ld];
            require(abs(value-input[1+i+j*ld])<1.e-24*(1.+abs(input[1+i+j*ld])),"reconstruction");
        }
    }
}
Result run(Case c, bool on) {
    setenv("MPLAPACK_DD_QR_CUDA",on?"1":"0",1);
    INTEGER m=c.m,n=c.n,ld=m+3,p=std::min(m,n);
    Vec input(ld*n+2,guard);
    unsigned seed=7;
    for (INTEGER j=0;j<n;++j) for (INTEGER i=0;i<m;++i) {
        seed=seed*1664525u+1013904223u;
        double x=(int(seed%2047)-1023)/1024.;
        REAL v=x ? REAL(x,std::ldexp(x,-58)) : REAL(0);
        if (c.pattern==1 && (j%5==0 || i==m-1)) v=0.;
        if (c.pattern==2) v*=std::ldexp(1.,-960);
        if (c.pattern==3) v=REAL(i==j?1.:-0.);
        if (c.pattern==4) v*=std::ldexp(1.,400);
        input[1+i+j*ld]=v;
    }
    Result r{input,Vec(p+2,guard),{}, {}};
    for (bool form : {false,true}) {
        INTEGER cols=form?p:n, info=-99, k=form?c.k:p;
        Vec &a=form?r.q:r.packed;
        if (c.pattern==5) {
            if (!form) continue; // Independent ORGQR: H = I - (4/3) v v^T.
            a=input;
            for (INTEGER j=0;j<p;++j) {
                r.tau[1+j]=0.;
                for (INTEGER i=0;i<m;++i) a[1+i+j*ld]=i<=j ? NAN : 0.;
            }
            a[1+1]=REAL(0.,.5); // Noncanonical lower V entry in the first block.
            a[1+64]=.5;
            r.tau[1]=REAL(4)/3.;
        } else if (form) a=r.packed;
        Vec initial=a, tau=r.tau;
        INTEGER lw=std::max<INTEGER>(1,c.blocks*cols);
        Vec work(lw+2,guard);
        auto call=[&](INTEGER l) {
            if (form) Rorgqr(m,cols,k,a.data()+1,ld,r.tau.data()+1,work.data()+1,l,info);
            else Rgeqrf(m,cols,a.data()+1,ld,r.tau.data()+1,work.data()+1,l,info);
            require(info==0 && work.front()==guard && work.back()==guard,"INFO or WORK guard");
            r.meta.push_back(work[1]);
        };
        call(-1);
        require(same(initial,a) && same(tau,r.tau),"query modified data");
        work[1]=guard;
        call(lw);
        require(r.tau.front()==guard && r.tau.back()==guard && (!form || same(tau,r.tau)),"tau");
        require(a.front()==guard && a.back()==guard,"matrix guard");
        for (INTEGER j=0;j<n;++j) for (INTEGER i=j<cols?m:0;i<ld;++i)
            require(a[1+i+j*ld]==initial[1+i+j*ld],"lda padding");
    }
    if (c.pattern==5)
        require(abs(r.q[1+1+64*ld]+REAL(1)/3.)<1.e-28,"low-limb V update");
    else check_math(c,input,r);
    return r;
}
}
int main(int argc,char **argv) {
    bool small=false,dump=false,on=true,fallback=false,verbose=true;
#ifndef QD_FMS
    // Exercise both blocked drivers without device discovery. Require no
    // resident commits and byte-identical results with QR disabled/enabled.
    small=fallback=true;
    setenv("MPLAPACK_DD_LAPACK_CUDA","1",1);
    setenv("MPLAPACK_DD_CUDA_NGPUS","1",1);
#else
    for (int i=1;i<argc;++i) {
        if (!std::strcmp(argv[i],"--small")) small=true;
        else if (!std::strcmp(argv[i],"--dump")) dump=true;
        else if (!std::strcmp(argv[i],"--off")) on=false;
        else if (!std::strcmp(argv[i],"--quiet")) verbose=false;
        else if (!std::strcmp(argv[i],"--fallback")) fallback=true;
        else return 2;
    }
    if (on) {
        int count=0;
        if (cudaGetDeviceCount(&count)!=cudaSuccess || !count) return 77;
    }
#endif
    setenv("MPLAPACK_DD_QR_CUDA_MIN","1",1);
    setenv("MPLAPACK_DD_QR_CUDA_VERBOSE",verbose?"1":"0",1);
    std::vector<Case> cases;
    if (small) cases.push_back({165,161,161,32,1}); // Two blocked panels in both directions.
    else {
        for (int n : {0,1,31,32,33,127,128,129,159,160,161,513}) cases.push_back({n,n,n,32,0});
        for (Case c : {Case{0,17,0,1,0},Case{17,0,0,1,0},Case{237,170,135,32,0},Case{164,226,164,32,1},Case{162,160,0,32,0},
                       Case{161,161,161,1,0},Case{169,159,148,7,0},Case{132,131,129,2,1},
                       Case{143,137,137,32,2},Case{161,161,161,32,3},Case{150,149,149,32,4},Case{165,161,161,32,5}})
            cases.push_back(c);
    }
    for (Case c:cases) {
        std::fprintf(stderr,"case m=%ld n=%ld k=%ld blocks=%ld pattern=%d\n",long(c.m),long(c.n),long(c.k),long(c.blocks),c.pattern);
        if (!dump) {
            setenv("MPLAPACK_DD_CUDA","0",1);
            setenv("MPLAPACK_DD_BLAS_CUDA","0",1);
        }
        Result cpu;
        if (!dump) cpu=run(c,false);
#ifdef QD_FMS
        if (!dump) {
            setenv("MPLAPACK_DD_CUDA","1",1);
            setenv("MPLAPACK_DD_BLAS_CUDA","1",1);
        }
#endif
        FILE *log=std::tmpfile();
        int saved=dup(2);
        require(log && saved>=0 && dup2(fileno(log),2)>=0,"capture");
        diagnostic=saved;
        Result got=run(c,on);
        std::fflush(stderr);
        require(dup2(saved,2)>=0,"restore stderr");
        diagnostic=STDERR_FILENO;
        close(saved);
        std::rewind(log);
        char line[1024]; int ge=0,org=0;
        while (std::fgets(line,sizeof(line),log)) {
            std::fputs(line,stderr);
            ge+=std::strstr(line,"Rgeqrf_dd_resident ")!=nullptr;
            org+=std::strstr(line,"Rorgqr_dd_resident ")!=nullptr;
        }
        std::fclose(log);
        bool expect=verbose && on && !fallback && c.blocks>=2;
        require(ge==(expect && c.pattern!=5 && std::min(c.m,c.n)>128) && org==(expect && c.k>128),"commit count");
        if (dump) {
            for (const Vec *v : {&got.packed,&got.tau,&got.q,&got.meta})
                require(std::fwrite(v->data(),sizeof(REAL),v->size(),stdout)==v->size(),"dump");
        } else {
            require(same(cpu.packed,got.packed) && same(cpu.tau,got.tau),"packed or tau limbs");
            require(same(cpu.q,got.q) && same(cpu.meta,got.meta),"Q or WORK(1) limbs");
        }
    }
#ifndef QD_FMS
    std::fprintf(stderr,"QR no-FMS decline and fallback PASS\n");
    return 77;
#else
    std::fprintf(stderr,"QR cases passed\n");
#endif
}
