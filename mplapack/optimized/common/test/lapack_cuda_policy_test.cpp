#include "../eigen_cuda_policy.h"
#include <initializer_list>
#include "dispatch_expected.h"
#define CHECK(x) do { if (!(x)) { std::fprintf(stderr,"line %d: %s\n",__LINE__,#x); return 1; } } while(0)
int main() {
    using namespace lapack_cuda;
    for (int nt : {1,4,8,9,32}) {
        CHECK(minimum(dd,getrf,true,nt)==(nt<=8?384:2048));
        CHECK(minimum(mpfr,steqr,true,nt)==(nt<=8?64:off));
        CHECK(minimum(qd,orgqr,false,nt)==(nt<=8?192:1024));
        for (auto b : {dd,td,qd,mpfr}) for (bool c : {false,true}) {
            for (int i=getrf;i<=orgqr;++i) {
                Op op=static_cast<Op>(i);
                long n=minimum(b,op,c,nt);
                CHECK(n==fixture::order(b,op,c,nt));
                if (n==off) { CHECK(!meets(100000,n)); continue; }
                CHECK(!meets(n-1,n) && meets(n,n));
                if (op<gesv || op>potrs) continue;
                bool chol=op==posv || op==potrs;
                char f=chol?'L':'N';
                long w=fixture::width(b,op,c,nt,n);
                CHECK(solve(b,op,c,nt,f,n,w));
                CHECK(!solve(b,op,c,nt,f,n-1,w));
                if (w>1) CHECK(!solve(b,op,c,nt,f,n,w-1));
                if (b!=mpfr || nt<=8) CHECK(!solve(b,op,c,nt,chol?'U':'T',n,w));
            }
        }
    }
    CHECK(backend("MPLAPACK_TD_CUDA")==td && backend("MPLAPACK_QD")==qd);
    CHECK(backend("MPLAPACK_MPFR_CUDA")==mpfr);
    CHECK(!solve(dd,gesv,false,4,'N',256,128,absent,absent,off));
    CHECK(!solve(td,posv,true,4,'L',1024,1024));
    CHECK(!solve(qd,gesv,true,4,'N',511,511));
    CHECK(solve(mpfr,gesv,false,32,'N',1024,1));
    CHECK(!solve(mpfr,potrs,false,4,'U',512,512));
    CHECK(solve(mpfr,getrs,true,4,'N',512,128));
    CHECK(!solve(mpfr,getrs,true,4,'C',512,128));
    CHECK(!solve(mpfr,gesv,false,4,'N',1024,128));
    CHECK(solve(mpfr,gesv,false,4,'N',1024,1,0));
    CHECK(solve(mpfr,getrs,true,4,'C',2048,2048));
    CHECK(solve(mpfr,getrs,true,4,'N',512,1,0,0));
    CHECK(!solve(mpfr,getrs,false,4,'N',4096,4096,absent,off));
    CHECK(solve(mpfr,potrs,false,4,'U',2048,2048));
    for (auto s : {"","-1","-0","+1"," 1","1x","Never","999999999999999999999"}) CHECK(parse(s)==absent);
    CHECK(parse("0")==0 && parse("never")==off);
    const char *p="MPLAPACK_DD";
    setenv("MPLAPACK_DD_LAPACK_CUDA_MIN","8",1);
    CHECK(enabled(p,getri,false,8));
    setenv("MPLAPACK_DD_LAPACK_INVERSE_CUDA_MIN","9",1);
    setenv("MPLAPACK_DD_RGETRI_CUDA_MIN","7",1);
    CHECK(enabled(p,getri,false,7) && !enabled(p,getri,true,8));
    setenv("MPLAPACK_DD_RGETRI_CUDA_MIN","never",1);
    CHECK(!enabled(p,getri,false,5000));
    setenv("MPLAPACK_DD_RGETRI_CUDA_MIN","bad",1);
    CHECK(!enabled(p,getri,false,8) && enabled(p,getri,false,9));
    CHECK(solver(p,false,false,false,'T',8,1));
    setenv("MPLAPACK_DD_LAPACK_SOLVE_CUDA_MIN","10",1);
    CHECK(!solver(p,false,false,false,'T',8,1));
    setenv("MPLAPACK_DD_RGETRS_CUDA_MIN","1",1);
    CHECK(solver(p,false,false,false,'T',8,1));
    setenv("MPLAPACK_DD_LAPACK_SOLVE_CUDA_MIN_RHS","2",1);
    CHECK(!solver(p,false,false,false,'T',8,1));
    setenv("MPLAPACK_DD_RGETRS_CUDA_MIN_RHS","0",1);
    CHECK(solver(p,false,false,false,'T',8,1));
    setenv("MPLAPACK_DD_RGETRS_CUDA_MIN_RHS","never",1);
    CHECK(!solver(p,false,false,false,'T',8,10));
    using namespace mplapack_eigen_cuda;
    auto trd=[](bool c){return eligible(Routine::sytrd,"MPLAPACK_DD_SYTRD_CUDA","MPLAPACK_DD_SYTRD_CUDA_MIN","MPLAPACK_DD_CUDA",200,0,0,0,c);};
    setenv("MPLAPACK_DD_SYTRD_CUDA_MIN","300",1);
    setenv("MPLAPACK_DD_CHETRD_CUDA_MIN","200",1);
    CHECK(trd(true) && !trd(false));
    setenv("MPLAPACK_DD_SYTRD_CUDA","0",1);
    CHECK(!trd(true));
    setenv("MPLAPACK_DD_CUNGQR_CUDA_MIN","never",1);
    CHECK(specific(dd,orgqr,true)==off && specific(dd,geqrf,true)==absent);
    auto rot=[](int n,int width) {
        return eligible(Routine::bdsqr,"MPLAPACK_MPFR_BDSQR_CUDA","MPLAPACK_MPFR_BDSQR_CUDA_MIN",
                        "MPLAPACK_MPFR_CUDA",n,width,0,0,true);
    };
#ifdef _OPENMP
    omp_set_num_threads(8);
#endif
    CHECK(!rot(511,64) && !rot(512,63) && rot(512,64));
    CHECK(!solver("MPLAPACK_MPFR",false,false,true,'N',128,1));
    setenv("MPLAPACK_MPFR_CGETRS_CUDA_MIN_RHS","1",1);
    CHECK(solver("MPLAPACK_MPFR",false,false,true,'N',128,1));
    CHECK(!solver("MPLAPACK_MPFR",false,false,true,'C',128,1));
    unsetenv("MPLAPACK_MPFR_CGETRS_CUDA_MIN_RHS");
#ifdef _OPENMP
    omp_set_num_threads(9);
    CHECK(!rot(512,512));
    auto ste=[] { return eligible(Routine::steqr,"MPLAPACK_MPFR_STEQR_CUDA",
        "MPLAPACK_MPFR_STEQR_CUDA_MIN","MPLAPACK_MPFR_CUDA",64); };
    setenv("MPLAPACK_MPFR_STEQR_CUDA_MIN","64",1);
    CHECK(!ste());
    setenv("MPLAPACK_MPFR_STEQR_CUDA","1",1);
    CHECK(ste());
    setenv("MPLAPACK_MPFR_BDSQR_CUDA_MIN","64",1);
    CHECK(!rot(512,512));
    setenv("MPLAPACK_MPFR_CBDSQR_CUDA_MIN","64",1);
    CHECK(rot(64,64));
    unsetenv("MPLAPACK_MPFR_CBDSQR_CUDA_MIN");
    setenv("MPLAPACK_MPFR_BDSQR_CUDA","1",1);
    CHECK(rot(64,1));
    unsetenv("MPLAPACK_MPFR_BDSQR_CUDA_MIN");
#endif
    setenv("MPLAPACK_MPFR_BDSQR_CUDA","1",1);
    CHECK(!rot(511,1) && rot(512,1));
    setenv("MPLAPACK_MPFR_CBDSQR_CUDA_MIN","5",1);
    CHECK(rot(5,1));
    setenv("MPLAPACK_MPFR_CUDA","0",1);
    CHECK(!rot(512,512));
    unsetenv("MPLAPACK_DD_LAPACK_CUDA_MIN");
#ifdef _OPENMP
    omp_set_dynamic(0);
    for (int nt : {1,4,8,9,32}) {
        omp_set_num_threads(nt);
        CHECK(threads()==nt && enabled(p,getrf,false,256)==(nt<=8));
    }
    for (int levels : {1,2}) {
        omp_set_max_active_levels(levels);
        int observed=0;
#pragma omp parallel num_threads(2)
        {
#pragma omp single
            {
                omp_set_num_threads(9);
                observed=threads();
            }
        }
        CHECK(observed==(levels==1 ? 1 : 9));
    }
#else
    CHECK(threads()==1);
#endif
}
