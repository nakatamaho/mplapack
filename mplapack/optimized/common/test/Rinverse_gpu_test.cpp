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
template<class T> static bool check_lau_cpu(const char *,bool,INTEGER,INTEGER,const std::vector<T>&,const std::vector<T>&);
// The device test compiles the entry itself. Only this TU can switch to
// the original lane kernels and two-thread leaf. Compare all caller storage.
template<class T> static int compare_schedules(INTEGER n,bool full,bool timing=false) {
    using API=inverse_contract_api<T>;
    using mplapack_inverse_gpu::old_device_schedule;
    using mplapack_inverse_gpu::batched_calls;
    using mplapack_inverse_gpu::inplace_calls;
    using mplapack_inverse_gpu::destination_fault;
    using mplapack_inverse_gpu::force_destination;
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
    for(const char *u:{"L","U"}) for(int op=0;op<5;++op) {
        const bool lau=op==2 || op==4;
        const bool bench=mplapack_inverse_gpu::time_lauum;
        if((op==3 && *u=='U') || (timing && (bench?!lau:(op!=0 || *u!='L')))) continue;
        if(!timing && !lau && n!=65 && n!=131 && n!=256) continue;
        if constexpr(std::is_same<T,COMPLEX>::value) {
            // Exercise both complex division branches within each panel.
            if(full) for(INTEGER j=0;j<n;++j)
                input[j+j*ld]=T(component(1.125),component(j%2?2.0:-0.5));
        }
        auto run=[&](std::vector<T> &a,std::vector<T> &w,INTEGER &info) {
            auto p=piv;
            const auto batches=batched_calls,inplace=inplace_calls;
            bool ok=op<2?API::tri(u,op?"U":"N",n,a.data(),ld,info):
                    op==2?API::pot(u,n,a.data(),ld,info):
                    op==4?API::lau(u,n,a.data(),ld,info):
                    API::get(n,a.data(),ld,p.data(),w.data(),lw,info);
            if(lau && !timing) {
                const auto nb=iMlaenv(1,std::is_same<T,COMPLEX>::value?"Clauum":"Rlauum",u,n,-1,-1,-1);
                const bool expect_batch=!old_device_schedule && force_destination==destination_fault::none &&
                                        nb>1 && nb<n && nb<=64;
                if(batched_calls-batches!=unsigned(expect_batch) || inplace_calls-inplace!=unsigned(!expect_batch)) {
                    std::fprintf(stderr,"unexpected LAUUM dispatch nb=%ld expected_batch=%d fault=%d\n",
                                 long(nb),int(expect_batch),int(force_destination));
                    return false;
                }
            }
            return ok && !info && p==piv;
        };
        auto a=input;
        std::vector<T> w(lw,T(5));
        INTEGER info=-1;
        auto measured=[&](auto &matrix,auto &work,INTEGER &i) {
            auto start=std::chrono::steady_clock::now();
            bool accepted=run(matrix,work,i);
            if(bench) std::fprintf(stderr,"%s %s %s%s %s n=%ld wall_ms=%.4f\n",TEST_PREFIX,
                old_device_schedule?"old":"new",std::is_same<T,COMPLEX>::value?"C":"R",op==2?"potri":"lauum",u,long(n),
                std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count());
            return accepted;
        };
        bool ok=measured(a,w,info);
        if(!timing && lau) ok=check_lau_cpu(u,op==2,n,ld,input,a) && ok;
        // Ragged, blocked case in both quick and full runs. Compare padding and the unused triangle too.
        if(!timing && lau && n==65 && full) {
            for(auto fault:{destination_fault::budget,destination_fault::allocation}) {
                auto fallback=input;
                INTEGER fi=-1;
                force_destination=fault;
                bool accepted=run(fallback,w,fi);
                force_destination=destination_fault::none;
                if(!accepted || fi!=info || std::memcmp(a.data(),fallback.data(),a.size()*sizeof(T))) {
                    std::fprintf(stderr,"destination fallback failure fault=%d\n",int(fault));
                    ok=false;
                }
            }
        }
        if(!timing || bench) {
            auto ref=input;
            std::vector<T> rw(lw,T(5));
            INTEGER ri=-1;
            old_device_schedule=true;
            bool accepted=measured(ref,rw,ri);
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
// Test the production gate without cubic host emulation at the largest minima.
static int inverse_gate_tests() {
#if defined(MPLAPACK_BUILD_WITH_DD)
    constexpr int last_cpu[2][4]={{585,650,624,130},{299,1768,832,195}};
#elif defined(MPLAPACK_BUILD_WITH_TD)
    constexpr int last_cpu[2][4]={{338,572,520,65},{65,923,624,64}};
#else
    constexpr int last_cpu[2][4]={{260,512,455,65},{91,1274,767,64}};
#endif
    int bad=0;
    struct parse_case { const char *text; long expected; };
    const parse_case cases[]={
        {"",-1},{"-1",-1},{"bad",-1},{"0x",-1},{"0 ",-1},{" +41",41},{"0",0},
        {"99999999999999999999999999999999",std::numeric_limits<long>::max()}
    };
    for(const auto &p:cases) for(const char *key:{"_LAPACK_CUDA_MIN","_LAPACK_INVERSE_CUDA_MIN","_LAPACK_CUDA"}) {
        inverse_test_setting(key,p.text);
        if(inverse_setting(key,-1)!=p.expected) {
            std::fprintf(stderr,"FAIL inverse parser %s='%s'\n",key,p.text);
            ++bad;
        }
    }
    for(int c=0;c<2;++c)for(int k=0;k<4;++k) {
        auto check=[&](int minimum) {
            if(inverse_enabled(k,c,minimum-1) || !inverse_enabled(k,c,minimum)) {
                std::fprintf(stderr,"FAIL inverse gate complex=%d kind=%d expected minimum=%d\n",c,k,minimum);
                ++bad;
            }
        };
        unsetenv(TEST_PREFIX "_LAPACK_CUDA_MIN");
        unsetenv(TEST_PREFIX "_LAPACK_INVERSE_CUDA_MIN");
        unsetenv(TEST_PREFIX "_LAPACK_CUDA");
        const int def=64*(last_cpu[c][k]/64+1);
        check(def);
        inverse_test_setting("_LAPACK_CUDA_MIN","1junk");
        inverse_test_setting("_LAPACK_INVERSE_CUDA_MIN","");
        inverse_test_setting("_LAPACK_CUDA","0junk");
        check(def);
        inverse_test_setting("_LAPACK_CUDA_MIN","41");
        check(41);
        inverse_test_setting("_LAPACK_INVERSE_CUDA_MIN","invalid");
        check(41);
        inverse_test_setting("_LAPACK_INVERSE_CUDA_MIN","2049");
        check(2049);
        inverse_test_setting("_LAPACK_INVERSE_CUDA_MIN","0");
        if(!inverse_enabled(k,c,1))++bad;
        inverse_test_setting("_LAPACK_CUDA","0");
        if(inverse_enabled(k,c,2049))++bad;
    }
    return bad;
}
#define MPLAPACK_INVERSE_TEST_ACTUAL(R) direct_##R
#define main inverse_numeric_main
#include "Rfactor_test.cpp"
#undef main
#undef MPLAPACK_INVERSE_TEST_ACTUAL
#ifdef MPLAPACK_INVERSE_COMPARE_DEVICE
namespace {
template<class T> static bool check_lau_cpu(const char *u,bool pot,INTEGER n,INTEGER ld,const std::vector<T> &input,const std::vector<T> &gpu) {
    auto cpu=input;
    INTEGER info=-1;
    if(pot) inverse_potri(u,n,cpu.data(),ld,info,true);
    else inverse_lauum(u,n,cpu.data(),ld,info,true);
    if(!info && !std::memcmp(cpu.data(),gpu.data(),cpu.size()*sizeof(T))) return true;
    std::fprintf(stderr,"CPU mismatch: ");
    return false;
}
}
static int inverse_default_rounding() {
    unsetenv(TEST_PREFIX "_LAPACK_CUDA_MIN");
    unsetenv(TEST_PREFIX "_LAPACK_INVERSE_CUDA_MIN");
    unsetenv(TEST_PREFIX "_LAPACK_CUDA");
#if defined(MPLAPACK_BUILD_WITH_DD)
    constexpr INTEGER n=704;
#else
    constexpr INTEGER n=576;
#endif
    int bad=0;
    using API=inverse_contract_api<REAL>;
    std::mt19937 rng(698);
    for(bool dense:{false,true}) for(const char *u:{"L","U"}) {
        std::vector<REAL> input(n*n,REAL(0));
        auto at=[&](INTEGER i,INTEGER j)->REAL& {return input[*u=='L'?i+j*n:j+i*n];};
        for(INTEGER j=0;j<n;++j) at(j,j)=REAL(1);
        if(!dense) {
            // dd: column 698 (or its transpose). Inversion just negates the tail.
            for(INTEGER k=1;k<=6;++k) at(n-7+k,n-7)=REAL(k==1?0x1p-27:0x1p-54);
        } else {
            for(INTEGER j=0;j<n;++j) for(INTEGER i=j;i<n;++i) {
                REAL &v=at(i,j);
                double scale=i==j?1.0:(rng()&1?0x1p-12:-0x1p-12);
                for(double &limb:v.x) {
                    limb=scale*(1.0+rng()*0x1p-32);
                    scale=(rng()&1?-1:1)*std::abs(scale)*0x1p-56;
                }
            }
        }
        for(bool pot:{false,true}) {
            auto cpu=input,gpu=input;
            INTEGER ri=-1,gi=-1;
            if(pot) inverse_potri(u,n,cpu.data(),n,ri,true);
            else inverse_lauum(u,n,cpu.data(),n,ri,true);
            if(!dense && !pot && (API::lau(u,n-1,gpu.data(),n,gi) || gi!=-1 ||
                    std::memcmp(input.data(),gpu.data(),input.size()*sizeof(REAL)))) {
                std::fprintf(stderr,"FAIL default Rlauum %s below threshold\n",u);
                ++bad;
            }
            const auto batches=mplapack_inverse_gpu::batched_calls;
            bool accepted=pot?API::pot(u,n,gpu.data(),n,gi):API::lau(u,n,gpu.data(),n,gi);
            if(!accepted || mplapack_inverse_gpu::batched_calls!=batches+1 || ri || gi || std::memcmp(cpu.data(),gpu.data(),cpu.size()*sizeof(REAL))) {
                std::fprintf(stderr,"FAIL default R%s %s n=%ld dense=%d accepted=%d\n",
                             pot?"potri":"lauum",u,long(n),int(dense),int(accepted));
                ++bad;
            }
        }
    }
    return bad;
}
#endif
int main(int argc,char **argv) {
#if defined(__CUDACC__)
    int count=0;if(cudaGetDeviceCount(&count)!=cudaSuccess || !count)return 77;
#endif
    int bad=inverse_gate_tests();
#ifdef MPLAPACK_INVERSE_COMPARE_DEVICE
    const bool quick_device=argc>1 && (!std::strcmp(argv[1],"--quick") || !std::strcmp(argv[1],"--inverse-quick"));
    const char *fast_env=std::getenv("MPLAPACK_MPBLAS_FAST");
    const std::string saved_fast=fast_env?fast_env:"";
    const bool restore_fast=fast_env!=nullptr;
    unsetenv("MPLAPACK_MPBLAS_FAST");
    if(!(argc>1 && !std::strncmp(argv[1],"--time-",7))) bad+=inverse_default_rounding();
#endif
    inverse_test_setting("_LAPACK_CUDA_MIN","0");inverse_test_setting("_LAPACK_INVERSE_CUDA_MIN","0");
    inverse_test_setting("_LAPACK_CUDA","1");
    bad+=inverse_contracts<REAL>()+inverse_contracts<COMPLEX>();
#ifdef MPLAPACK_INVERSE_COMPARE_DEVICE
    if(argc>1 && !std::strcmp(argv[1],"--time-trtri")) {
        inverse_test_setting("_CUDA_VERBOSE","1");
        for(int n:{131,1024,2048}) bad+=compare_schedules<REAL>(n,false,true);
        return bad?1:0;
    }
    if(argc>1 && !std::strcmp(argv[1],"--time-lauum")) {
        inverse_test_setting("_CUDA_VERBOSE","1");
        mplapack_inverse_gpu::time_lauum=true;
        for(int n:{131,1024,2048}) {
            bad+=compare_schedules<REAL>(n,false,true);
            bad+=compare_schedules<COMPLEX>(n,false,true);
        }
        return bad?1:0;
    }
    for(int n:{31,32,33,63,64,65,95,96,97,127,128,129,131,256,703,704}) for(bool full:{false,true}) {
        if(quick_device && (n>97 || !full)) continue;
        bad+=compare_schedules<REAL>(n,full);
        bad+=compare_schedules<COMPLEX>(n,full);
    }
    if(restore_fast) setenv("MPLAPACK_MPBLAS_FAST",saved_fast.c_str(),1);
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
