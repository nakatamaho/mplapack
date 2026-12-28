// Direct-entry contract and whole padded matrix oracle for MPFR real factors.
#include <mpblas.h>
#include <mplapack.h>
#include <mpblas_mpfr_cuda.h>
#include "../../../../../mplapack/optimized/common/lapack_cuda_policy.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>
#ifndef MPLAPACK_MPFR_CUDA_HOST_EMULATION
#include <cuda_runtime_api.h>
#include "stack_policy_test.h"
#endif
#define Rgetrf2 factor_oracle_getrf2
#include "../../../../../mplapack/reference/Rgetrf2.cpp"
#define Rgetrf factor_oracle_getrf
#include "../../../../../mplapack/reference/Rgetrf.cpp"
#undef Rgetrf
#undef Rgetrf2
#define Rpotrf2 factor_oracle_potrf2
#include "../../../../../mplapack/reference/Rpotrf2.cpp"
#define Rpotrf factor_oracle_potrf
#include "../../../../../mplapack/reference/Rpotrf.cpp"
#undef Rpotrf
#undef Rpotrf2
#define Rgetrs factor_oracle_getrs
#include "../../../../../mplapack/reference/Rgetrs.cpp"
#undef Rgetrs
#define Rpotrs factor_oracle_potrs
#include "../../../../../mplapack/reference/Rpotrs.cpp"
#undef Rpotrs
namespace {
long checks=0,errors=0,elements=0,zero_differences=0;
long routine_cases[2]{},routine_errors[2]{},routine_elements[2]{},routine_zeros[2]{};
gmp_randstate_t rng;
bool same(const REAL &a,const REAL &b) {
    auto x=a.get_mpfr_t(),y=b.get_mpfr_t();
    ++elements;
    if(mpfr_get_prec(x)!=mpfr_get_prec(y)) return false;
    if(mpfr_zero_p(x) && mpfr_zero_p(y)) {
        if(mpfr_signbit(x)!=mpfr_signbit(y)) { ++zero_differences; return false; }
        return true;
    }
    if(mpfr_nan_p(x) && mpfr_nan_p(y)) return true;
    if(mpfr_inf_p(x) || mpfr_inf_p(y)) return mpfr_inf_p(x) && mpfr_inf_p(y) && mpfr_signbit(x)==mpfr_signbit(y);
    if(!mpfr_regular_p(x) || !mpfr_regular_p(y) || mpfr_signbit(x)!=mpfr_signbit(y) || mpfr_get_exp(x)!=mpfr_get_exp(y)) return false;
    return !std::memcmp(mpfr_custom_get_significand(x),mpfr_custom_get_significand(y),((mpfr_get_prec(x)+63)/64)*sizeof(mp_limb_t));
}
void check(bool pass,const char *what,long m=0,long n=0,long kind=0) {
    ++checks; if(!pass) { ++errors; std::fprintf(stderr,"FAIL %s m=%ld n=%ld kind=%ld\n",what,m,n,kind); }
}
bool backward(bool chol,bool upper,long m,long n,long ld,const std::vector<REAL> &a,
              std::vector<REAL> original,const std::vector<INTEGER> &piv) {
    REAL norm=0,residual=0;
    for(long j=0;j<n;++j) { REAL sum=0; for(long i=0;i<m;++i) sum+=abs(original[i+j*ld]); if(sum>norm) norm=sum; }
    if(!chol) for(long k=0;k<std::min(m,n);++k) for(long j=0;j<n;++j)
        std::swap(original[k+j*ld],original[piv[k]-1+j*ld]);
    for(long j=0;j<n;++j) {
        REAL sum=0;
        for(long i=0;i<m;++i) {
            REAL product=0;
            if(chol) for(long k=0;k<=std::min(i,j);++k)
                product+=upper?a[k+i*ld]*a[k+j*ld]:a[i+k*ld]*a[j+k*ld];
            else for(long k=0;k<std::min(m,n);++k) {
                REAL l=i==k?REAL(1):(i>k?a[i+k*ld]:REAL(0));
                REAL u=k<=j?a[k+j*ld]:REAL(0); product+=l*u;
            }
            sum+=abs(product-original[i+j*ld]);
        }
        if(sum>residual) residual=sum;
    }
    return residual/(REAL(std::max(m,n))*norm*Rlamch("E"))<=REAL(30);
}
void trial(bool chol,bool upper,long m,long n,int kind,long failure=0) {
    long previous_errors=errors,previous_elements=elements,previous_zeros=zero_differences;
    ++routine_cases[chol?1:0];
    long lda=m+3; std::vector<REAL> a(lda*n),b; std::vector<INTEGER> p(std::min(m,n)+3,-71),q=p;
    for(long j=0;j<n;++j) for(long i=0;i<lda;++i) {
        REAL &v=a[i+j*lda];
        if(i>=m) { v=731; continue; }
        mpfr_urandomb(v.get_mpfr_t(),rng);
        v=(v-REAL(0.5))/REAL(8);
        if(i==j) v+=REAL(n+2);
        if(i!=j && (i+j)%7==0) mpfr_set_zero(v.get_mpfr_t(),(i+j)%2?1:-1);
    }
    if(chol) {
        for(long j=0;j<n;++j) for(long i=j+1;i<m;++i) a[j+i*lda]=a[i+j*lda];
        if(kind==5) {
            for(long j=0;j<n;++j) for(long i=0;i<n;++i) {
                a[i+j*lda]=i==j?1:0;
                if(i!=j) mpfr_set_zero(a[i+j*lda].get_mpfr_t(),(i+j)%2?1:-1);
            }
            const long cut=std::min(n-1,long(iMlaenv(1,"Rpotrf","L",n,-1,-1,-1)));
            REAL value=REAL(1)-REAL(64)*Rlamch("E");
            a[cut-1+cut*lda]=value; a[cut+(cut-1)*lda]=value;
        } else if(kind) a[(kind==1?0:n/2)*(lda+1)]=-1;
    } else {
        if(kind==1) for(long i=0;i<m;++i) a[i+(n/2)*lda]=0;
        if(kind==2 && n>1) for(long i=0;i<m;++i) a[i+lda]=a[i];
        if(kind==3) for(long j=0;j<n;++j) for(long i=0;i<m;++i) a[i+j*lda]=i+j+1;
        if(kind==4) for(long i=0;i<m;++i) a[i]=i%2?-1:1;
        if(kind==5) for(long i=0;i<m;++i) a[i]=REAL(1)/(i+1);
        if(kind==5) for(long i=0;i<m;++i) mpfr_mul_2si(a[i].get_mpfr_t(),a[i].get_mpfr_t(),-1073741823L,MPFR_RNDN);
    }
    if(chol && failure) a[(failure-1)*(lda+1)]=-1;
    b=a; auto original=a; INTEGER info=-99,ref=-98; bool ran;
    if(chol) factor_oracle_potrf(upper?"U":"L",n,b.data(),lda,ref);
    else factor_oracle_getrf(m,n,b.data(),lda,q.data(),ref);
#ifndef MPLAPACK_MPFR_CUDA_HOST_EMULATION
    // A zero column beyond min(m,n) in a wide matrix need not make a
    // diagonal pivot singular. Select actual numerical failures by the oracle.
    if(!chol && kind==1 && ref>0) {
        auto r=mpfr_stack_test::numerical_policies("Rgetrf singular trial",mpfr_stack_test::factor_bytes(mpfrxx::default_precision_bits(),false),[&] {
            mpfr_stack_test::result<REAL> r;r.a=original;r.piv=p;
            r.computed=Rgetrf_mpfr_cuda(m,n,r.a.data(),lda,r.piv.data(),r.info);return r;
        });
        ran=r.computed;a=r.a;p=r.piv;info=r.info;
        mpfr_stack_test::require(info>0,"singular trial reports positive info");
    } else
#endif
    if(chol) ran=Rpotrf_mpfr_cuda(upper?"U":"L",n,a.data(),lda,info);
    else ran=Rgetrf_mpfr_cuda(m,n,a.data(),lda,p.data(),info);
    check(ran && info==ref && p==q,chol?"potrf status":"getrf status",m,n,kind);
    long bad=0; for(size_t i=0;i<a.size();++i) if(!same(a[i],b[i])) {
        if(!bad && errors<10) { std::fprintf(stderr,"first diff idx=%zu ",i); mpfr_out_str(stderr,16,0,a[i].get_mpfr_t(),MPFR_RNDN); std::fputs(" vs ",stderr); mpfr_out_str(stderr,16,0,b[i].get_mpfr_t(),MPFR_RNDN); std::fputc('\n',stderr); } ++bad;
    }
    check(!bad,chol?"potrf A":"getrf A",m,n,kind);
    if(!kind && n<=65 && ran && !info) check(backward(chol,upper,m,n,lda,a,original,p),"backward error",m,n,kind);
    routine_errors[chol?1:0]+=errors-previous_errors;
    routine_elements[chol?1:0]+=elements-previous_elements;
    routine_zeros[chol?1:0]+=zero_differences-previous_zeros;
}
#ifndef MPLAPACK_MPFR_CUDA_HOST_EMULATION
void memory_refusal(long prec) {
    mpfr_stack_test::numerical_policies("Rgetrf memory refusal",mpfr_stack_test::factor_bytes(prec,false),[] {
        mpfr_stack_test::result<REAL> r;r.a.assign(12,REAL(3));r.piv={-7,-8};
        auto before=r;
        r.computed=Rgetrf_mpfr_cuda(1048576,1048576,r.a.data(),1048576,r.piv.data(),r.info);
        mpfr_stack_test::require(r==before,"memory refusal leaves A/ipiv/info untouched");return r;
    },false);
}
void stack_policies(long prec) {
    for(bool chol:{false,true}) mpfr_stack_test::policies("Rfactor",mpfr_stack_test::factor_bytes(prec,false),[&] {
        mpfr_stack_test::result<REAL> r;
        r.a.assign(15,REAL(731)); r.piv.assign(3,-71);
        for(long j=0;j<3;++j) for(long i=0;i<3;++i) r.a[i+j*5]=i==j?REAL(8):REAL(1)/REAL(16);
        r.computed=chol?Rpotrf_mpfr_cuda("L",3,r.a.data(),5,r.info):Rgetrf_mpfr_cuda(3,3,r.a.data(),5,r.piv.data(),r.info);
        return r;
    });
}
#endif
void range_trials(long prec) {
    const auto low=mpfr_get_emin(),high=mpfr_get_emax();
    auto limits=[](long lo,long hi) {
        check(!mpfr_set_emin(lo) && !mpfr_set_emax(hi) && mpfr_get_emin()==lo && mpfr_get_emax()==hi,"set limits");
    };
    const char *forced=std::getenv("MPLAPACK_MPFR_CUDA_FORCE_RUNTIME");
    bool fixed=(!forced || !std::atol(forced)) && (prec==256 || prec==512 || prec==768 || prec==1024 || prec==2048);
    limits(-32765,32768);
    if(!fixed) {
        REAL a=1; INTEGER info=-9;
        check(!Rpotrf_mpfr_cuda("L",1,&a,1,info) && info==-9 && a==1,"runtime range gate");
        limits(low,high); return;
    }
    setenv("MPLAPACK_MPFR_LAPACK_SOLVE_CUDA_MIN_RHS","0",1);
    using Values=std::vector<REAL>;
    auto equal=[](const Values &a,const Values &b) { return std::equal(a.begin(),a.end(),b.begin(),same); };
    if(prec==512) {
        constexpr long n=131;
        trial(false,false,n,n,0);
        for(bool upper:{false,true}) trial(true,upper,n,n,0);
        // Only the last diagonal update underflows. At full range its
        // contribution rounds away too, so even an exact output scan misses it.
        auto hidden=[&](long n,char op) {
            Values a(n*n,REAL(0));
            for(long i=0;i<n;++i) a[i*(n+1)]=1;
            mpfr_set_ui_2exp(a[op=='L'?n-1:n*(n-1)].get_mpfr_t(),1,-32766,MPFR_RNDN);
            if(op=='G') a[n-1]=0.5;
            auto original=a;
            std::vector<INTEGER> p(n,-1),saved=p;
            INTEGER info=-9;
            bool ran=op=='G'?Rgetrf_mpfr_cuda(n,n,a.data(),n,p.data(),info):Rpotrf_mpfr_cuda(op=='L'?"L":"U",n,a.data(),n,info);
            check(!ran && info==-9 && p==saved && equal(a,original),"hidden block update",n,n,op);
        };
        for(char op:{'G','L','U'}) hidden(n,op);
#ifndef MPLAPACK_MPFR_CUDA_HOST_EMULATION
        using mpfr_stack_test::require;
        int count=0;
        require(cudaGetDeviceCount(&count)==cudaSuccess,"range device count");
        if(count<2) std::puts("SKIP block-1 range failure: fewer than two GPUs visible");
        else {
            struct Setting {
                const char *key;
                bool had;
                std::string old;
                Setting(const char *k,const char *v):key(k),had(std::getenv(k)!=nullptr),old(had?std::getenv(k):"") {
                    require(!setenv(k,v,1),"set multi-GPU fixture");
                }
                ~Setting() { if(had) setenv(key,old.c_str(),1); else unsetenv(key); }
            } gpus("MPLAPACK_MPFR_CUDA_NGPUS","2"),threshold("MPLAPACK_MPFR_LAPACK_CUDA_MULTI_MIN","0"),
              stack("MPLAPACK_MPFR_CUDA_STACK_RESTORE","0");
            int current=0;
            require(!cudaGetDevice(&current) && !cudaSetDevice(0),"select GPU 0");
            for(char op:{'G','L','U'}) {
                const long nb=iMlaenv(1,op=='G'?"Rgetrf":"Rpotrf",op=='G'?" ":op=='L'?"L":"U",67,op=='G'?67:-1,-1,-1);
                require(nb==64,"last diagonal belongs to block 1");
                trial(op!='G',op=='U',67,67,0); // same-shape success control
                // A single-device decline on GPU 0 cannot raise GPU 1's stack.
                size_t saved=0,small=0,after=0;
                const size_t need=mpfr_stack_test::factor_bytes(prec,false);
                require(!cudaSetDevice(1) && !cudaDeviceGetLimit(&saved,cudaLimitStackSize) &&
                        !cudaDeviceSetLimit(cudaLimitStackSize,1024) && !cudaDeviceGetLimit(&small,cudaLimitStackSize) &&
                        small<need && !cudaSetDevice(0),"prime GPU 1 stack");
                hidden(67,op);
                require(!cudaSetDevice(1) && !cudaDeviceGetLimit(&after,cudaLimitStackSize) && after>=need,
                        "multi-device failure raised GPU 1 stack");
                require(!cudaDeviceSetLimit(cudaLimitStackSize,saved) && !cudaSetDevice(0),"restore GPU 1 stack");
            }
            require(!cudaSetDevice(current),"restore current device");
        }
#endif
    }
    for(long lo:{-32765,-19,-3}) {
        long hi=lo==-32765?32768:lo==-19?7:3;
        limits(lo,hi);
        Values rhs(5);
        int k=0;
        for(long e:{lo,lo+1,hi-1,hi}) mpfr_set_ui_2exp(rhs[k++].get_mpfr_t(),1,e-1,MPFR_RNDN);
        mpfr_set_zero(rhs[4].get_mpfr_t(),-1);
        for(bool driver:{false,true}) for(auto flag:{"N","L","U"}) {
            bool chol=*flag!='N';
            Values a(4,REAL(0)); a[0]=a[3]=1;
            Values b=rhs; b.insert(b.end(),rhs.begin(),rhs.end());
            Values x=a,y=b;
            INTEGER p[]={1,2},q[]={1,2},info=-9,ref=-8;
            if(driver) {
                if(chol) factor_oracle_potrf(flag,2,x.data(),2,ref);
                else factor_oracle_getrf(2,2,x.data(),2,q,ref);
            }
            if(chol) factor_oracle_potrs(flag,2,5,x.data(),2,y.data(),2,ref);
            else factor_oracle_getrs(flag,2,5,x.data(),2,q,y.data(),2,ref);
            bool ran=chol ? (driver ? Rposv_mpfr_cuda(flag,2,5,a.data(),2,b.data(),2,info)
                                    : Rpotrs_mpfr_cuda(flag,2,5,a.data(),2,b.data(),2,info))
                          : (driver ? Rgesv_mpfr_cuda(2,5,a.data(),2,p,b.data(),2,info)
                                    : Rgetrs_mpfr_cuda(flag,2,5,a.data(),2,p,b.data(),2,info));
            check(ran && info==ref && equal(a,x) && equal(b,y) && p[0]==q[0] && p[1]==q[1],"range solve",lo,hi,*flag);
        }
    }
    // U^T solve: 7-4*2=-1 or 1-min*0.5. Only the product escapes
    // the range in the wide evaluation; checking final values would miss it.
    for(bool over:{false,true}) {
        Values a={1,0,over?4.0:0.0625,1},b={over?2.0:0.5,over?7:1},x=a,y=b;
        INTEGER p[]={1,2},info=-9;
        check(!Rgetrs_mpfr_cuda("T",2,1,a.data(),2,p,b.data(),2,info) && info==-9 && equal(a,x) && equal(b,y),"hidden product",over);
        factor_oracle_getrs("T",2,1,a.data(),2,p,b.data(),2,info);
        check(!info && (over?mpfr_inf_p(b[1].get_mpfr_t()):b[1]==1),"CPU replay",over);
    }
    // At p bits, (1+d)(1-d)=1-d^2 rounds up to 1 for d=2^(1-p).
    // Scale the factors to straddle 2^emax or 2^(emin-1) in [-3,3]. An
    // unchecked overflow would give 7-8=-1, which is in range again.
    for(bool over:{false,true}) {
        Values a={1,0,over?4.0:0.25,1},b={over?2.0:0.25,over?7:0};
        mpfr_nextabove(a[2].get_mpfr_t());
        mpfr_nextbelow(b[0].get_mpfr_t());
        mpfr_nextbelow(b[0].get_mpfr_t());
        Values x=a,y=b,original=b;
        INTEGER p[]={1,2},info=-9,ref=-8;
        factor_oracle_getrs("T",2,1,x.data(),2,p,y.data(),2,ref);
        check(!ref && (over?mpfr_inf_p(y[1].get_mpfr_t()):y[1]==-0.0625),"CPU carry product",over);
        bool ran=Rgetrs_mpfr_cuda("T",2,1,a.data(),2,p,b.data(),2,info);
        check(ran==!over && info==(over?-9:ref) && equal(a,x) && equal(b,over?original:y),"carry product",over);
    }
    // Positive factorization and first solve succeed; the second solve overflows.
    Values a={1,0,0,0.25},b={1,2},x=a,y=b;
    INTEGER info=-9;
    check(!Rposv_mpfr_cuda("L",2,1,a.data(),2,b.data(),2,info) && info==-9 && equal(a,x) && equal(b,y),"late driver failure");
    // The pivot reciprocal underflows, although scaling zero still gives zero.
    limits(-1,7);
    Values column={64,0},original=column;
    INTEGER pivot=-1;
    check(!Rgetrf_mpfr_cuda(2,1,column.data(),2,&pivot,info) && info==-9 && pivot==-1 && equal(column,original),"hidden reciprocal");
    factor_oracle_getrf(2,1,column.data(),2,&pivot,info);
    check(info==0 && pivot==1 && equal(column,original),"CPU reciprocal replay");
    info=-9;
    limits(low,high);
    b[1]=4; y=b;
    limits(-2,2);
    check(!Rpotrs_mpfr_cuda("U",2,1,a.data(),2,b.data(),2,info) && info==-9 && equal(b,y),"stale RHS");
    check(!Rpotrf_mpfr_cuda("L",1,&b[1],1,info) && info==-9 && equal(b,y),"stale A");
    limits(low,high);
    unsetenv("MPLAPACK_MPFR_LAPACK_SOLVE_CUDA_MIN_RHS");
}
void rejected() {
    std::vector<REAL> a(12,REAL(3)),b=a; INTEGER p[2]={-7,-8},info=-9;
    auto untouched=[&] { bool result=info==-9 && p[0]==-7 && p[1]==-8; for(size_t i=0;i<a.size();++i) result=same(a[i],b[i])&&result; return result; };
    check(!Rgetrf_mpfr_cuda(0,2,a.data(),3,p,info)&&untouched(),"quick return");
    check(!Rgetrf_mpfr_cuda(3,0,a.data(),3,p,info)&&untouched(),"zero columns");
    check(!Rpotrf_mpfr_cuda("L",0,a.data(),3,info)&&untouched(),"potrf quick return");
    check(!Rgetrf_mpfr_cuda(2,2,a.data(),3,nullptr,info)&&untouched(),"null pivots");
    check(!Rpotrf_mpfr_cuda(nullptr,2,a.data(),3,info)&&untouched(),"null flag");
    check(!Rgetrf_mpfr_cuda(3,2,a.data(),2,p,info)&&untouched(),"bad lda");
    check(!Rpotrf_mpfr_cuda("?",2,a.data(),3,info)&&untouched(),"bad uplo");
    check(!Rgetrf_mpfr_cuda(std::numeric_limits<INTEGER>::max(),2,a.data(),std::numeric_limits<INTEGER>::max(),p,info)&&untouched(),"size overflow");
#ifndef MPLAPACK_MPFR_CUDA_HOST_EMULATION
    check(!Rgetrf_mpfr_cuda(1048576,1048576,a.data(),1048576,p,info)&&untouched(),"memory budget");
#endif
    setenv("MPLAPACK_MPFR_LAPACK_CUDA","0",1);
    check(!Rgetrf_mpfr_cuda(2,2,a.data(),3,p,info)&&untouched(),"disabled");
    setenv("MPLAPACK_MPFR_LAPACK_CUDA","1",1); setenv("MPLAPACK_MPFR_LAPACK_CUDA_MIN","3",1);
    check(!Rgetrf_mpfr_cuda(2,2,a.data(),3,p,info)&&untouched(),"threshold");
    setenv("MPLAPACK_MPFR_LAPACK_CUDA_MIN","0",1);
    mpfr_set_default_rounding_mode(MPFR_RNDZ);
    check(!Rgetrf_mpfr_cuda(2,2,a.data(),3,p,info)&&untouched(),"rounding");
    mpfr_set_default_rounding_mode(MPFR_RNDN);
    auto emin=mpfr_get_emin(); check(!mpfr_set_emin(emin-1),"widen");
    check(!Rpotrf_mpfr_cuda("L",2,a.data(),3,info)&&untouched(),"wider than device");
    check(!mpfr_set_emin(emin),"restore");
    mpfr_set_prec(a[0].get_mpfr_t(),mpfr_get_prec(a[0].get_mpfr_t())+1);
    mpfr_set_ui(a[0].get_mpfr_t(),3,MPFR_RNDN);
    mpfr_set_prec(b[0].get_mpfr_t(),mpfr_get_prec(a[0].get_mpfr_t()));
    mpfr_set(b[0].get_mpfr_t(),a[0].get_mpfr_t(),MPFR_RNDN);
    check(!Rgetrf_mpfr_cuda(2,2,a.data(),3,p,info)&&untouched(),"mixed precision");
    mpfr_set_prec(a[0].get_mpfr_t(),mpfrxx::default_precision_bits());
    mpfr_set_prec(b[0].get_mpfr_t(),mpfrxx::default_precision_bits()); a[0]=3;
    mpfr_set_inf(a[0].get_mpfr_t(),1); b=a;
    check(!Rgetrf_mpfr_cuda(2,2,a.data(),3,p,info)&&untouched(),"nonfinite");
    a.assign(12,REAL(1)); b=a;
    mpfr_set_ui_2exp(a[1].get_mpfr_t(),1,mpfr_get_emax()-1,MPFR_RNDN); b=a;
    check(!Rpotrf_mpfr_cuda("L",2,a.data(),3,info)&&untouched(),"intermediate overflow");
}
void natural_defaults() {
    mpfrxx::set_default_precision_bits(512);
    unsetenv("MPLAPACK_MPFR_LAPACK_CUDA_MIN");
    setenv("MPLAPACK_MPFR_CUDA","1",1); setenv("MPLAPACK_MPFR_LAPACK_CUDA","1",1);
    setenv("MPLAPACK_MPFR_CUDA_FORCE_RUNTIME","0",1);
    for(bool chol:{false,true}) {
        long n=lapack_cuda::threads()<=8 ? 512 : (chol?2048:1024);
        std::vector<REAL> a(n*n,REAL(0)); std::vector<INTEGER> p(n,-11);
        for(long i=0;i<n;++i) a[i+i*n]=2;
        INTEGER info=-9;
        bool ran=chol?Rpotrf_mpfr_cuda("L",n,a.data(),n,info):Rgetrf_mpfr_cuda(n,n,a.data(),n,p.data(),info);
        check(ran && !info,"natural default eligible",n,n);
        REAL diagonal=2,zero=0;
        if(chol) mpfr_sqrt(diagonal.get_mpfr_t(),diagonal.get_mpfr_t(),MPFR_RNDN);
        bool correct=true;
        for(long j=0;j<n;++j) for(long i=0;i<n;++i) correct=same(a[i+j*n],i==j?diagonal:zero)&&correct;
        if(!chol) for(long i=0;i<n;++i) correct=correct && p[i]==i+1;
        check(correct,"natural default result",n,n);
        auto previous=p; info=-9;
        ran=chol?Rpotrf_mpfr_cuda("L",n-1,a.data(),n,info):Rgetrf_mpfr_cuda(n-1,n-1,a.data(),n,p.data(),info);
        correct=!ran && info==-9 && p==previous;
        for(long j=0;j<n;++j) for(long i=0;i<n;++i) correct=same(a[i+j*n],i==j?diagonal:zero)&&correct;
        check(correct,"below natural default untouched",n-1,n-1);
    }
    std::printf("natural defaults checks=%ld elements=%ld errors=%ld signed_zero_diffs=%ld\n",checks,elements,errors,zero_differences);
}
}
int main(int argc,char **argv) {
#ifndef MPLAPACK_MPFR_CUDA_HOST_EMULATION
    int devices=0; if(cudaGetDeviceCount(&devices)!=cudaSuccess || !devices) {
        std::puts("SKIP Rfactor: no CUDA device available"); return 77;
    }
#endif
    if(argc>1 && !std::strcmp(argv[1],"--defaults")) { natural_defaults(); return errors?1:0; }
    bool quick=argc>2 && !std::strcmp(argv[2],"--quick");
    bool stack_errors=argc>2 && !std::strcmp(argv[2],"--stack-errors");
    setenv("MPLAPACK_MPFR_LAPACK_CUDA_MIN","0",1);
    gmp_randinit_default(rng); gmp_randseed_ui(rng,7);
    bool selected=false;
    for(long prec:{256,512,768,1024,2048,200,64,333,4096}) {
        if(argc>1 && std::atol(argv[1])!=prec) continue;
        if(argc==1 && (prec==64 || prec==333 || prec==4096)) continue;
        selected=true;
        mpfrxx::set_default_precision_bits(prec);
        if(argc>2 && !std::strcmp(argv[2],"--range")) {
            range_trials(prec);
            std::printf("Rfactor range p=%ld checks=%ld errors=%ld\n",prec,checks,errors);
            continue;
        }
#ifndef MPLAPACK_MPFR_CUDA_HOST_EMULATION
        if(stack_errors) {
            trial(false,false,7,7,1);trial(false,false,10,7,1);memory_refusal(prec);
            std::printf("Rfactor numerical error trials p=%ld errors=%ld\n",prec,errors);continue;
        }
        bool restore=mpfr_stack_test::restore_mode();
        stack_policies(prec);mpfr_stack_test::begin_sweep("Rfactor",restore);
#endif
        if(std::getenv("MPLAPACK_FACTOR_LARGE_CHECK")) {
            trial(false,false,1000,1000,0); trial(true,false,1000,1000,0); trial(true,true,1000,1000,0);
            std::printf("p=%ld n=1000 checks=%ld errors=%ld signed_zero_diffs=%ld\n",prec,checks,errors,zero_differences);
            std::fflush(stdout); continue;
        }
        long first=checks,ec=elements,zc=zero_differences,fail=errors;
        long cases_before[2]={routine_cases[0],routine_cases[1]};
        long errors_before[2]={routine_errors[0],routine_errors[1]};
        long elements_before[2]={routine_elements[0],routine_elements[1]};
        long zeros_before[2]={routine_zeros[0],routine_zeros[1]};
        for(long n:{1,2,3,31,32,33,63,64,65,127,128,129,131}) {
            if(quick && n>65) continue;
            for(int kind=0;kind<6;++kind) { trial(false,false,n,n,kind); trial(false,false,n+3,n,kind); trial(false,false,n,n+3,kind); }
            for(bool u:{false,true}) for(int k=0;k<3;++k) trial(true,u,n,n,k);
        }
        // Odd sizes through 599, with padded leading dimensions and both
        // rectangular orientations. Full edge-case families run above.
        for(long n:{257,599}) {
            if(quick) continue;
            trial(false,false,n,n,0); trial(false,false,n+3,n,0); trial(false,false,n,n+3,0);
            trial(true,false,n,n,0); trial(true,true,n,n,0);
        }
        if(quick) { // Three blocks exercise actual panel/far-update overlap.
            trial(false,false,134,131,0); trial(false,false,131,134,0);
            trial(true,false,131,131,0); trial(true,true,131,131,0);
        }
        const long nb=iMlaenv(1,"Rpotrf","L",512,-1,-1,-1),boundary_n=3*nb+5;
        for(bool upper:{false,true}) {
            trial(true,upper,boundary_n,boundary_n,5);
            for(long bad:{1L,nb-1,nb,nb+1,nb+2,2*nb,2*nb+1,boundary_n})
                trial(true,upper,boundary_n,boundary_n,0,bad);
        }
        setenv("MPLAPACK_MPFR_LAPACK_FAST","1",1);
        trial(false,false,35,33,0); trial(true,false,33,33,0); trial(true,true,33,33,0);
        unsetenv("MPLAPACK_MPFR_LAPACK_FAST");
        rejected();
        range_trials(prec);
        for(int r=0;r<2;++r) std::printf("p=%ld routine=%s cases=%ld elements=%ld errors=%ld signed_zero_diffs=%ld\n",
            prec,r?"Rpotrf":"Rgetrf",routine_cases[r]-cases_before[r],routine_elements[r]-elements_before[r],
            routine_errors[r]-errors_before[r],routine_zeros[r]-zeros_before[r]);
        std::printf("p=%ld checks=%ld elements=%ld errors=%ld signed_zero_diffs=%ld\n",prec,checks-first,elements-ec,errors-fail,zero_differences-zc); std::fflush(stdout);
    }
    gmp_randclear(rng); return !selected?2:errors?1:0;
}
