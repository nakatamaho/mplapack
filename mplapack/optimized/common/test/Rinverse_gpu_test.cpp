// Direct BF inverse entries: no dispatcher fallback is allowed for n>0.
#include "../Rinverse_cuda_entry.cuh"
#include <string>
namespace {
int inverse_calls=0,inverse_rejections=0;
#define INVERSE_DIRECT_WRAPPERS(H,P) \
static void direct_##P##trtri(const char *u,const char *d,INTEGER n,H *a,INTEGER ld,INTEGER &info) { \
    if(!n) {P##trtri(u,d,n,a,ld,info);return;} ++inverse_calls;if(!TEST_ENTRY(P##trtri)(u,d,n,a,ld,info))++inverse_rejections; } \
static void direct_##P##lauum(const char *u,INTEGER n,H *a,INTEGER ld,INTEGER &info) { \
    if(!n) {P##lauum(u,n,a,ld,info);return;} ++inverse_calls;if(!TEST_ENTRY(P##lauum)(u,n,a,ld,info))++inverse_rejections; } \
static void direct_##P##potri(const char *u,INTEGER n,H *a,INTEGER ld,INTEGER &info) { \
    if(!n) {P##potri(u,n,a,ld,info);return;} ++inverse_calls;if(!TEST_ENTRY(P##potri)(u,n,a,ld,info))++inverse_rejections; } \
static void direct_##P##getri(INTEGER n,H *a,INTEGER ld,INTEGER *p,H *w,INTEGER lw,INTEGER &info) { \
    if(!n || lw==-1) {P##getri(n,a,ld,p,w,lw,info);return;} ++inverse_calls;if(!TEST_ENTRY(P##getri)(n,a,ld,p,w,lw,info))++inverse_rejections; }
#if defined(MPLAPACK_BUILD_WITH_DD)
#define TEST_ENTRY(R) R##_dd_cuda
#define TEST_PREFIX "MPLAPACK_DD"
#elif defined(MPLAPACK_BUILD_WITH_TD)
#define TEST_ENTRY(R) R##_td_cuda
#define TEST_PREFIX "MPLAPACK_TD"
#else
#define TEST_ENTRY(R) R##_qd_cuda
#define TEST_PREFIX "MPLAPACK_QD"
#endif
INVERSE_DIRECT_WRAPPERS(REAL,R)
INVERSE_DIRECT_WRAPPERS(COMPLEX,C)
#undef INVERSE_DIRECT_WRAPPERS

template<class T> struct inverse_contract_api;
#define INVERSE_CONTRACT_API(H,P) \
template<> struct inverse_contract_api<H> { \
static bool tri(const char *u,const char *d,INTEGER n,H *a,INTEGER ld,INTEGER &i){return TEST_ENTRY(P##trtri)(u,d,n,a,ld,i);} \
static bool lau(const char *u,INTEGER n,H *a,INTEGER ld,INTEGER &i){return TEST_ENTRY(P##lauum)(u,n,a,ld,i);} \
static bool pot(const char *u,INTEGER n,H *a,INTEGER ld,INTEGER &i){return TEST_ENTRY(P##potri)(u,n,a,ld,i);} \
static bool get(INTEGER n,H *a,INTEGER ld,INTEGER *p,H *w,INTEGER lw,INTEGER &i){return TEST_ENTRY(P##getri)(n,a,ld,p,w,lw,i);} \
};
INVERSE_CONTRACT_API(REAL,R)
INVERSE_CONTRACT_API(COMPLEX,C)
#undef INVERSE_CONTRACT_API
static void inverse_test_setting(const char *suffix,const char *value) {std::string key=std::string(TEST_PREFIX)+suffix;setenv(key.c_str(),value,1);}
#ifdef MPLAPACK_INVERSE_COMPARE_DEVICE
// The device test compiles the entry itself. Only this TU can switch to
// the original lane kernels and two-thread leaf. Compare all caller storage.
template<class T> static int compare_schedules(INTEGER n,bool full,bool timing=false) {
    using API=inverse_contract_api<T>;
    using mplapack_inverse_gpu::old_device_schedule;
    const INTEGER ld=n+3,lw=n*64;
    std::vector<T> input(ld*n,T(17));
    std::vector<INTEGER> piv(n);
    auto component=[full](double x) {
        REAL r(x);
        // Exact power-of-two spacing keeps the nonzero limbs nonoverlapping.
        if(full) for(size_t k=1;k<sizeof(r.x)/sizeof(double);++k)
            r.x[k]=r.x[k-1]*(-0x1p-55);
        return r;
    };
    for(INTEGER j=0;j<n;++j) {
        piv[j]=j+1<n?j+2:j+1;
        for(INTEGER i=0;i<n;++i) {
            double x=((17*i+13*j)%23-11)/32768.0;
            T v(component(x));
            if constexpr(std::is_same<T,COMPLEX>::value) v=T(component(x),component(((i+5*j)%19-9)/65536.0));
            if((i+j)%29==0) v=T(-0.0);
            input[i+j*ld]=i==j?T(component(1.125)):v;
        }
    }
    int bad=0;
    for(const char *u:{"L","U"}) for(int op=0;op<4;++op) {
        if((op==3 && *u=='U') || (timing && (op!=0 || *u!='L'))) continue;
        if constexpr(std::is_same<T,COMPLEX>::value) {
            // Exercise both complex division branches within each panel.
            if(full) for(INTEGER j=0;j<n;++j)
                input[j+j*ld]=T(component(1.125),component(op==2?0.0:(j%2?2.0:-0.5)));
        }
        auto run=[&](std::vector<T> &a,std::vector<T> &w,INTEGER &info) {
            auto p=piv;
            bool ok=op<2?API::tri(u,op?"U":"N",n,a.data(),ld,info):
                    op==2?API::pot(u,n,a.data(),ld,info):
                    API::get(n,a.data(),ld,p.data(),w.data(),lw,info);
            return ok && !info && p==piv;
        };
        auto a=input;
        std::vector<T> w(lw,T(5));
        INTEGER info=-1;
        bool ok=run(a,w,info);
        if(!timing) {
            auto ref=input;
            std::vector<T> rw(lw,T(5));
            INTEGER ri=-1;
            old_device_schedule=true;
            bool accepted=run(ref,rw,ri);
            old_device_schedule=false;
            ok=ok && accepted && info==ri && !std::memcmp(a.data(),ref.data(),a.size()*sizeof(T)) &&
                !std::memcmp(w.data(),rw.data(),w.size()*sizeof(T));
        }
        if(!ok) {
            std::fprintf(stderr,"inverse schedule failure n=%ld complex=%d full=%d u=%s op=%d\n",long(n),int(std::is_same<T,COMPLEX>::value),int(full),u,op);
            ++bad;
        }
    }
    return bad;
}
#endif
template<class T> static int inverse_contracts() {
    using API=inverse_contract_api<T>;
    std::vector<T> a(28,T(3)),w(128,T(17));std::vector<INTEGER> p={1,2,3,4};
    const auto before=a,beforew=w;const auto beforep=p;INTEGER info=-77;int bad=0,cases=0;
    auto reject=[&](bool computed) {
        ++cases;
        if(computed || info!=-77 || std::memcmp(a.data(),before.data(),a.size()*sizeof(T)) ||
           std::memcmp(w.data(),beforew.data(),w.size()*sizeof(T)) || p!=beforep) {
            ++bad;std::fprintf(stderr,"FAIL inverse rejection/no-publication case %d\n",cases);
        }
        a=before;w=beforew;p=beforep;info=-77;
    };
    for(INTEGER n:{INTEGER(-1),INTEGER(0)}) {
        reject(API::tri("U","N",n,a.data(),7,info));reject(API::lau("L",n,a.data(),7,info));
        reject(API::pot("U",n,a.data(),7,info));reject(API::get(n,a.data(),7,p.data(),w.data(),128,info));
    }
    reject(API::tri("X","N",4,a.data(),7,info));reject(API::tri("U","X",4,a.data(),7,info));
    reject(API::lau("X",4,a.data(),7,info));reject(API::pot("X",4,a.data(),7,info));
    reject(API::tri("U","N",4,a.data(),3,info));reject(API::lau("L",4,a.data(),3,info));
    reject(API::pot("U",4,a.data(),3,info));reject(API::get(4,a.data(),3,p.data(),w.data(),128,info));
    reject(API::get(4,a.data(),7,p.data(),w.data(),-1,info));reject(API::get(4,a.data(),7,p.data(),w.data(),3,info));
    reject(API::get(4,a.data(),7,nullptr,w.data(),128,info));reject(API::get(4,a.data(),7,p.data(),nullptr,128,info));
    p[2]=0;const auto invalidp=p;
    // Restore p after checking its actual invalid input, not the valid baseline.
    bool result=API::get(4,a.data(),7,p.data(),w.data(),128,info);
    ++cases;if(result || p!=invalidp || info!=-77 || std::memcmp(a.data(),before.data(),a.size()*sizeof(T)) ||
        std::memcmp(w.data(),beforew.data(),w.size()*sizeof(T)))++bad;p=beforep;
    reject(API::tri("U","N",4,nullptr,7,info));
    const INTEGER huge=std::numeric_limits<INTEGER>::max();reject(API::tri("U","N",huge,a.data(),huge,info));
    for(const char *suffix:{"_LAPACK_CUDA","_LAPACK_INVERSE_CUDA_MIN"}) {
        inverse_test_setting(suffix,!std::strcmp(suffix,"_LAPACK_CUDA")?"0":"1000");
        reject(API::tri("U","N",4,a.data(),7,info));reject(API::lau("L",4,a.data(),7,info));
        reject(API::pot("U",4,a.data(),7,info));reject(API::get(4,a.data(),7,p.data(),w.data(),128,info));
        inverse_test_setting(suffix,!std::strcmp(suffix,"_LAPACK_CUDA")?"1":"0");
    }
    std::printf("inverse rejection contracts: %d cases, %d failures\n",cases,bad);return bad;
}
}
#define MPLAPACK_INVERSE_TEST_ACTUAL(R) direct_##R
#define main inverse_numeric_main
#include "Rfactor_test.cpp"
#undef main
#undef MPLAPACK_INVERSE_TEST_ACTUAL
int main(int argc,char **argv) {
#if defined(__CUDACC__)
    int count=0;if(cudaGetDeviceCount(&count)!=cudaSuccess || !count)return 77;
#endif
    inverse_test_setting("_LAPACK_CUDA_MIN","0");inverse_test_setting("_LAPACK_INVERSE_CUDA_MIN","0");
    inverse_test_setting("_LAPACK_CUDA","1");
    int bad=inverse_contracts<REAL>()+inverse_contracts<COMPLEX>();
#ifdef MPLAPACK_INVERSE_COMPARE_DEVICE
    if(argc>1 && !std::strcmp(argv[1],"--time-trtri")) {
        inverse_test_setting("_CUDA_VERBOSE","1");
        for(int n:{131,1024,2048}) bad+=compare_schedules<REAL>(n,false,true);
        return bad?1:0;
    }
    for(int n:{65,131,256}) for(bool full:{false,true}) {
        bad+=compare_schedules<REAL>(n,full);
        bad+=compare_schedules<COMPLEX>(n,full);
    }
    std::printf("old/new inverse device comparisons and contracts: %d failures\n",bad);
#endif
    const bool quick=argc>1 && (!std::strcmp(argv[1],"--quick") || !std::strcmp(argv[1],"--inverse-quick"));
    char name[]="inverse-test",q[]="--inverse-quick",full[]="--inverses";char *args[]={name,quick?q:full};
    int status=inverse_numeric_main(2,args);
#if defined(__CUDACC__)
    if(cudaDeviceSynchronize()!=cudaSuccess)++bad;
#endif
    std::printf("inverse direct calls: %d, unexpected rejections: %d\n",inverse_calls,inverse_rejections);
    return status || bad || inverse_rejections?1:0;
}
