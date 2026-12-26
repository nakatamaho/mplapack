// Standalone: compare with CPU BLAS bindings and require a commit trace.
// --dump also supports byte comparison across independently linked libraries.
#include "../Rqr_device.h"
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
#ifdef MPLAPACK_QR_COMPLEX
using Value = COMPLEX;
#define QR_FORM Cungqr
#define QR_FACTOR Cgeqrf
Value adj(Value x) { return conj(x); }
#else
using Value = REAL;
#define QR_FORM Rorgqr
#define QR_FACTOR Rgeqrf
Value adj(Value x) { return x; }
#endif
#define QR_STR_IMPL(x) #x
#define QR_STR(x) QR_STR_IMPL(x)
REAL sample(double x) {
    REAL a(x);
    for (int l=1;l<QR_LIMBS;l++) a.x[l]=std::ldexp(x,-58*l);
    return a;
}
using Vec = std::vector<Value>;
const Value guard(987.125);
struct Case { INTEGER m,n,k,blocks; int pattern; bool automatic=false; };
int diagnostic = STDERR_FILENO;
void require(bool ok, const char *what) {
    if (!ok) { dprintf(diagnostic,"QR failure: %s\n",what); std::exit(1); }
}
bool same(const Vec &a, const Vec &b) {
    return a.size()==b.size() && !std::memcmp(a.data(),b.data(),a.size()*sizeof(Value));
}
struct Result { Vec packed, tau, q, meta; };
void check_math(const Case &c, const Vec &input, const Result &r) {
    const INTEGER ld=c.m+3, n=std::min(c.m,c.n);
    // Probe first, middle, last columns in working precision, independent of library BLAS.
    for (INTEGER j : {INTEGER(0),n/2,n-1}) {
        if (j<0 || j>=n) continue;
        for (INTEGER i=0;i<n;++i) {
            Value dot=0;
            for (INTEGER l=0;l<c.m;++l) dot+=adj(r.q[1+l+j*ld])*r.q[1+l+i*ld];
            require(abs(dot-double(i==j))<1.e-24,"orthogonality");
        }
        if (j>=c.k) continue;
        for (INTEGER i=0;i<c.m;++i) {
            Value value=0;
            for (INTEGER l=0;l<=j;++l) value+=r.q[1+i+l*ld]*r.packed[1+l+j*ld];
            require(abs(value-input[1+i+j*ld])<1.e-24*(1.+abs(input[1+i+j*ld])),"reconstruction");
        }
    }
}
Result run(Case c, bool on, bool fallback=false) {
    if (on && c.automatic) {
        unsetenv(QR_ENV "QR_CUDA");
        unsetenv(QR_ENV "QR_CUDA_MIN");
    } else {
        setenv(QR_ENV "QR_CUDA",on?"1":"0",1);
        setenv(QR_ENV "QR_CUDA_MIN","1",1);
    }
    INTEGER m=c.m,n=c.n,ld=m+3,p=std::min(m,n);
    Vec input(ld*n+2,guard);
    unsigned seed=7;
    for (INTEGER j=0;j<n;++j) for (INTEGER i=0;i<m;++i) {
        seed=seed*1664525u+1013904223u;
        double x=(int(seed%2047)-1023)/1024.;
        Value v=sample(x);
#ifdef MPLAPACK_QR_COMPLEX
        v.imag(sample((int((seed>>12)%2047)-1023)/2048.));
#endif
        if (c.pattern==1 && (j%5==0 || i==m-1)) v=0.;
        if (c.pattern==2) v*=REAL(std::ldexp(1.,-960));
        if (c.pattern==3) v=Value(i==j?1.:-0.);
        if (c.pattern==4) v*=REAL(std::ldexp(1.,400));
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
            REAL low(0); low.x[1]=.5;
            a[1+1]=low; // Noncanonical lower V entry in the first block.
            a[1+64]=.5;
            r.tau[1]=REAL(4)/3.;
        } else if (form) a=r.packed;
        Vec initial=a, tau=r.tau;
        INTEGER lw=std::max<INTEGER>(1,c.blocks*cols);
        Vec work(lw+2,guard);
        auto call=[&](INTEGER l) {
            if (form) QR_FORM(m,cols,k,a.data()+1,ld,r.tau.data()+1,work.data()+1,l,info);
            else QR_FACTOR(m,cols,a.data()+1,ld,r.tau.data()+1,work.data()+1,l,info);
            require(info==0 && work.front()==guard && work.back()==guard,"INFO or WORK guard");
            r.meta.push_back(work[1]);
        };
        call(-1);
        require(same(initial,a) && same(tau,r.tau),"query modified data");
        work[1]=guard;
        call(lw);
        // Both blocked CPU drivers write T into WORK. Calibrate against
        // QR-off; the resident transaction never receives caller scratch.
        if (c.blocks>=2 && k>128) {
            bool touched=false;
            for (INTEGER i=2;i<=lw;++i) touched |= work[i]!=guard;
            require(touched==(!on || fallback || (c.automatic && k<192)),form?"Q scratch witness":"GEQRF scratch witness");
        }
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
int schedule(int argc,char **argv,bool verbose) {
    bool small=false,dump=false,on=true,fallback=false;
#ifndef QD_FMS
    // Exercise both blocked drivers without device discovery. Require no
    // resident commits and byte-identical results with QR disabled/enabled.
    small=fallback=true;
    setenv(QR_ENV "LAPACK_CUDA","1",1);
    setenv(QR_ENV "CUDA_NGPUS","1",1);
#else
    for (int i=1;i<argc;++i) {
        if (!std::strcmp(argv[i],"--small")) small=true;
        else if (!std::strcmp(argv[i],"--dump")) dump=true;
        else if (!std::strcmp(argv[i],"--off")) on=false;
        else if (!std::strcmp(argv[i],"--quiet")) verbose=false;
        else if (!std::strcmp(argv[i],"--verbose")) verbose=true;
        else if (!std::strcmp(argv[i],"--fallback")) fallback=true;
        else return 2;
    }
    if (on) {
        int count=0;
        if (cudaGetDeviceCount(&count)!=cudaSuccess || !count) return 77;
    }
#endif
    setenv(QR_ENV "QR_CUDA_VERBOSE",verbose?"1":"0",1);
    std::vector<Case> cases;
    if (small) cases.push_back({165,161,161,32,1}); // Two blocked panels in both directions.
    else {
        for (INTEGER k : {191,192}) cases.push_back({257,192,k,32,0,true});
        cases.push_back({257,191,191,32,0,true});
        for (int n : {0,1,31,32,33,127,128,129,159,160,161,513}) cases.push_back({n,n,n,32,0});
        for (Case c : {Case{0,17,0,1,0},Case{17,0,0,1,0},Case{237,170,135,32,0},Case{164,226,164,32,1},Case{162,160,0,32,0},
                       Case{161,161,161,1,0},Case{169,159,148,7,0},Case{132,131,129,2,1},
                       Case{143,137,137,32,2},Case{161,161,161,32,3},Case{150,149,149,32,4},Case{165,161,161,32,5}})
            cases.push_back(c);
    }
    for (Case c:cases) {
        std::fprintf(stderr,"case m=%ld n=%ld k=%ld blocks=%ld pattern=%d\n",long(c.m),long(c.n),long(c.k),long(c.blocks),c.pattern);
        if (!dump) {
            setenv(QR_ENV "CUDA","0",1);
            setenv(QR_ENV "BLAS_CUDA","0",1);
        }
        Result cpu;
        if (!dump) cpu=run(c,false);
#ifdef QD_FMS
        if (!dump) {
            setenv(QR_ENV "CUDA","1",1);
            setenv(QR_ENV "BLAS_CUDA","1",1);
        }
#endif
        FILE *log=std::tmpfile();
        int saved=dup(2);
        require(log && saved>=0 && dup2(fileno(log),2)>=0,"capture");
        diagnostic=saved;
        Result got=run(c,on,fallback);
        std::fflush(stderr);
        require(dup2(saved,2)>=0,"restore stderr");
        diagnostic=STDERR_FILENO;
        close(saved);
        std::rewind(log);
        char line[1024]; int ge=0,org=0;
#ifdef MPLAPACK_QR_OBSERVE
        int committed_ge=0,committed_q=0;
#endif
        while (std::fgets(line,sizeof(line),log)) {
#ifdef MPLAPACK_QR_OBSERVE
            if (std::strstr(line," committed=1")) {
                committed_ge+=std::strstr(line,"observed " QR_STR(QR_FACTOR) " ")!=nullptr;
                committed_q+=std::strstr(line,"observed " QR_STR(QR_FORM) " ")!=nullptr;
            }
#endif
            std::fputs(line,stderr);
            ge+=std::strstr(line,QR_STR(QR_FACTOR) "_" QR_TYPE "_resident ")!=nullptr;
            org+=std::strstr(line,QR_STR(QR_FORM) "_" QR_TYPE "_resident ")!=nullptr;
        }
        std::fclose(log);
        bool expect=on && !fallback && c.blocks>=2;
        const int minimum=c.automatic?192:129;
        bool factor=expect && c.pattern!=5 && std::min(c.m,c.n)>=minimum, form=expect && c.k>=minimum;
        require(ge==(verbose && factor) && org==(verbose && form),"verbose trace count");
#ifdef MPLAPACK_QR_OBSERVE
        require(committed_ge==factor && committed_q==form,"transaction return count");
#endif
        if (dump) {
            for (const Vec *v : {&got.packed,&got.tau,&got.q,&got.meta})
                require(std::fwrite(v->data(),sizeof(Value),v->size(),stdout)==v->size(),"dump");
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
    return 0;
}
int main(int argc,char **argv) {
    // Automake invokes without arguments. CTest names each schedule.
    int status=schedule(argc,argv,true);
    return status || argc>1 ? status : schedule(argc,argv,false);
}
