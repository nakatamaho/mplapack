// Rgeev phase shares, dd. Phases are timed inside Rgeev with ld --wrap.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>
#include <mplapack_dd.h>
typedef mplapackint I; typedef dd_real R;
static double t[4]; static int depth=0; /* Rhseqr calls Rgehrd/Rorghr itself: count outermost calls only */ static long ncalls[4]; static I nb_eff, q_ilo, q_ihi;
static double now(){return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();}
#define W(x) __asm__("__wrap_" x)
#define L(x) __asm__("__real_" x)
#define S_HRD "_Z6RgehrdlllP7dd_reallS0_S0_lRl"
#define S_GHR "_Z6RorghrlllP7dd_reallS0_S0_lRl"
#define S_HSQ "_Z6RhseqrPKcS0_lllP7dd_reallS2_S2_S2_lS2_lRl"
#define S_TRV "_Z7Rtrevc3PKcS0_PblP7dd_reallS3_lS3_llRlS3_lS4_"
void r_hrd(I,I,I,R*,I,R*,R*,I,I&) L(S_HRD);
void r_ghr(I,I,I,R*,I,R*,R*,I,I&) L(S_GHR);
void r_hsq(const char*,const char*,I,I,I,R*,I,R*,R*,R*,I,R*,I,I&) L(S_HSQ);
void r_trv(const char*,const char*,bool*,I,R*,I,R*,I,R*,I,I,I&,R*,I,I&) L(S_TRV);
void w_hrd(I,I,I,R*,I,R*,R*,I,I&) W(S_HRD);
void w_ghr(I,I,I,R*,I,R*,R*,I,I&) W(S_GHR);
void w_hsq(const char*,const char*,I,I,I,R*,I,R*,R*,R*,I,R*,I,I&) W(S_HSQ);
void w_trv(const char*,const char*,bool*,I,R*,I,R*,I,R*,I,I,I&,R*,I,I&) W(S_TRV);
#define T(k,call) double s=now(); ++depth; call; --depth; if(lw!=-1 && !depth){t[k]+=now()-s;ncalls[k]++;}
void w_hrd(I n,I lo,I hi,R*a,I la,R*u,R*w,I lw,I&f){ if(lw!=-1 && !depth){nb_eff=std::min<I>(32,(lw-65*64)/n);q_ilo=lo;q_ihi=hi;} T(0,r_hrd(n,lo,hi,a,la,u,w,lw,f)) }
void w_ghr(I n,I lo,I hi,R*a,I la,R*u,R*w,I lw,I&f){ T(1,r_ghr(n,lo,hi,a,la,u,w,lw,f)) }
void w_hsq(const char*j,const char*c,I n,I lo,I hi,R*h,I lh,R*wr,R*wi,R*z,I lz,R*w,I lw,I&f){ T(2,r_hsq(j,c,n,lo,hi,h,lh,wr,wi,z,lz,w,lw,f)) }
void w_trv(const char*sd,const char*h,bool*s0,I n,R*a,I la,R*vl,I ll,R*vr,I lr,I mm,I&m,R*w,I lw,I&f){ T(3,r_trv(sd,h,s0,n,a,la,vl,ll,vr,lr,mm,m,w,lw,f)) }
static unsigned long long hash(const std::vector<R>&v,unsigned long long h){ const unsigned char*p=(const unsigned char*)v.data(); for(size_t i=0;i<v.size()*sizeof(R);++i){h^=p[i];h*=1099511628211ull;} return h;}
int main(int c,char**v){
  I n=atol(v[1]); const char*jl=v[2],*jr=v[3];
  std::mt19937_64 g(12345); std::uniform_real_distribution<double> d(-1,1);
  std::vector<R> a(n*n),wr(n),wi(n),vl(n*n),vr(n*n); for(auto&x:a) x=R(d(g))+R(d(g))*1e-17;
  R q; I info; Rgeev(jl,jr,n,a.data(),n,wr.data(),wi.data(),vl.data(),n,vr.data(),n,&q,-1,info);
  I lw=(I)to_double(q); std::vector<R> w(lw);
  double s=now(); Rgeev(jl,jr,n,a.data(),n,wr.data(),wi.data(),vl.data(),n,vr.data(),n,w.data(),lw,info); double tot=now()-s;
  unsigned long long h=hash(vr,hash(vl,hash(wi,hash(wr,1469598103934665603ull))));
  printf("%ld,%s%s,%ld,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%ld,%ld,%ld,%016llx\n",(long)n,jl,jr,(long)info,tot,t[0],t[1],t[2],t[3],tot-t[0]-t[1]-t[2]-t[3],(long)q_ilo,(long)q_ihi,(long)nb_eff,h);
}
