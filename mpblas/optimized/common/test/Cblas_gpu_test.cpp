/*
 * Copyright (c) 2026
 *      Nakata, Maho
 *      All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions
 * are met:
 * 1. Redistributions of source code must retain the above copyright
 *    notice, this list of conditions and the following disclaimer.
 * 2. Redistributions in binary form must reproduce the above copyright
 *    notice, this list of conditions and the following disclaimer in the
 *    documentation and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE AUTHOR AND CONTRIBUTORS ``AS IS'' AND
 * ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED.  IN NO EVENT SHALL THE AUTHOR OR CONTRIBUTORS BE LIABLE
 * FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
 * DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS
 * OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
 * HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
 * LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
 * OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF
 * SUCH DAMAGE.
 *
 */

// Cblas_omp_test.cpp for the CUDA complex Level 1/2/3 BLAS (dd/td/qd and
// MPFR: ../blas_cuda): every call is sent to the GPU and compared bit for bit with
// the reference routines.  With
// MPLAPACK_GEMM_CUDA_HOST_EMULATION (dd/td/qd) or
// MPLAPACK_MPFR_CUDA_HOST_EMULATION (MPFR) the GPU code runs on the host;
// otherwise link the CUDA library, and the test is skipped (77) without a
// device.

#include <cstdlib>

#define RBLAS_TEST_GPU 1

#if defined(MPLAPACK_BUILD_WITH_MPFR)
#include <mpblas_mpfr_cuda.h>
#ifndef MPLAPACK_MPFR_CUDA_HOST_EMULATION
#include "../../mpfr/cuda/test/stack_policy_test.h"
#endif
namespace mplapack_mpfr_cuda {
int device_count();
}
static void rblas_test_gpu_setup()
{
    setenv("MPLAPACK_MPFR_CUDA_MIN_MNK", "0", 1);
    setenv("MPLAPACK_MPFR_CUDA_L12", "1", 1);
    // signed zeros as the reference (the cu_freal engine: =0 in the environment)
    setenv("MPLAPACK_MPFR_CUDA_FORCE_RUNTIME", "1", 0);
}
static bool rblas_test_have_gpu() {
    if(mplapack_mpfr_cuda::device_count()<=0) return false;
#ifndef MPLAPACK_MPFR_CUDA_HOST_EMULATION
    bool restore=mpfr_stack_test::restore_mode();
    long p=mpfrxx::default_precision_bits();
    size_t required=mpfr_stack_test::fixed(p)?size_t(16384)*((p+511)/512):65536;
    mpfr_stack_test::policies("Cblas Ctrsm",required,[] {
        mpfr_stack_test::result<mpc_class> r;
        r.a.assign(15,mpc_class(19)); r.b.assign(5,mpc_class(23));
        for(long j=0;j<3;++j) for(long i=0;i<3;++i) r.a[i+j*5]=i==j?mpc_class(4):mpc_class(.125,.0625);
        r.computed=Ctrsm_mpfr_cuda("L","U","N","N",3,1,mpc_class(1),r.a.data(),5,r.b.data(),5);
        return r;
    });
    mpfr_stack_test::begin_sweep("Cblas",restore);
#endif
    return true;
}
#else
#if defined(MPLAPACK_BUILD_WITH_DD)
#define RBLAS_TEST_PREFIX "MPLAPACK_DD"
#elif defined(MPLAPACK_BUILD_WITH_TD)
#define RBLAS_TEST_PREFIX "MPLAPACK_TD"
#elif defined(MPLAPACK_BUILD_WITH_QD)
#define RBLAS_TEST_PREFIX "MPLAPACK_QD"
#else
#error "Rblas_gpu_test.cpp: dd, td, qd or mpfr only"
#endif
static void rblas_test_gpu_setup()
{
    setenv(RBLAS_TEST_PREFIX "_BLAS_CUDA_MIN", "0", 1);
    setenv(RBLAS_TEST_PREFIX "_BLAS_CUDA_L12", "1", 1);
}
#ifdef MPLAPACK_GEMM_CUDA_HOST_EMULATION
static bool rblas_test_have_gpu() { return true; }
#else
#include <cuda_runtime.h>
static bool rblas_test_have_gpu()
{
    int count = 0;
    return cudaGetDeviceCount(&count) == cudaSuccess && count > 0;
}
#endif
#endif

#if defined(MPLAPACK_BUILD_WITH_MPFR)
static int rblas_test_restore_sweep();
static void test_matrix_staging();
#endif
#include "Cblas_omp_test.cpp"

#if defined(MPLAPACK_BUILD_WITH_MPFR)
#ifdef MPLAPACK_MPFR_CUDA_HOST_EMULATION
namespace mplapack_mpfr_cuda {
extern thread_local long gemm_counts[3], gemm_pitches[3];
}
#endif

static void test_matrix_staging()
{
    const COMPLEX alpha(.75, .125), beta(.25), guard(REAL(-0.0), REAL(-0.0));
    if (csame(guard, COMPLEX(REAL(0), REAL(-0.0)), true) || csame(guard, COMPLEX(REAL(-0.0), REAL(0)), true)) {
        std::printf("FAIL signed-zero guards\n");
        ++failures;
    }
#ifdef MPLAPACK_MPFR_CUDA_HOST_EMULATION
    {
        const long m = 4, n = 7, k = 23, ld = 1024;
        std::vector<COMPLEX> a(ld * k, alpha), b(ld * k, beta), c(ld * n, guard);
        auto ref = c;
        Cgemm_reference_cpu("N", "C", m, n, k, alpha, a.data(), ld, b.data(), ld, beta, ref.data(), ld);
        if (!Cgemm_mpfr_cuda("N", "C", m, n, k, alpha, a.data(), ld, b.data(), ld, beta, c.data(), ld))
            ++failures;
        compare("rectangular Cgemm N,C", ref, c, ld, m);
        const long counts[] = {m * k, n * k, m * n}, pitches[] = {m, n, m};
        for (int i = 0; i < 3; ++i) {
            const long count = mplapack_mpfr_cuda::gemm_counts[i], pitch = mplapack_mpfr_cuda::gemm_pitches[i];
            if (count != counts[i] || pitch != pitches[i]) {
                ++failures;
                std::printf("FAIL Cgemm N,C %c: staged count=%ld pitch=%ld\n", 'A' + i, count, pitch);
            }
        }
    }
#endif
    for (long m : {1L, 4L, 17L})
        for (long n : {1L, 13L})
            for (long ld : {m, m + 3, 4 * m}) {
                std::vector<COMPLEX> a(ld * m, guard), b(ld * n, guard);
                if (ld > m + 1)
                    for (long j = 0; j < n; ++j)
                        b[ld - 1 + j * ld] = COMPLEX(73, -41);
                for (long j = 0; j < m; ++j)
                    for (long i = 0; i < m; ++i)
                        a[i + j * ld] = COMPLEX(i + 2, j - 3);
                for (long j = 0; j < n; ++j)
                    for (long i = 0; i < m; ++i)
                        b[i + j * ld] = COMPLEX(j + 1, i + 1);

                for (const char *u : {"U", "L"}) {
                    std::vector<COMPLEX> ref(ld * m, guard), got = ref;
                    Cherk_reference_cpu(u, "N", m, m, REAL(1), a.data(), ld, REAL(0), ref.data(), ld);
                    if (!Cherk_mpfr_cuda(u, "N", m, m, REAL(1), a.data(), ld, REAL(0), got.data(), ld))
                        ++failures;
                    compare(tag("staged Cherk", {u}, {m, ld}), ref, got, ld, m, *u);
                }

                // B and C alias: the bridge snapshots inputs before committing.
                auto ref = b, got = b;
                Cgemm_reference_cpu("N", "N", m, n, m, alpha, a.data(), ld, b.data(), ld, beta, ref.data(), ld);
                if (!Cgemm_mpfr_cuda("N", "N", m, n, m, alpha, a.data(), ld, got.data(), ld, beta, got.data(), ld))
                    ++failures;
                compare(tag("staged Cgemm", {}, {m, n, ld}), ref, got, ld, m);

                ref = got = b;
                Ctrmm_reference_cpu("L", "U", "C", "N", m, n, alpha, a.data(), ld, ref.data(), ld);
                if (!Ctrmm_mpfr_cuda("L", "U", "C", "N", m, n, alpha, a.data(), ld, got.data(), ld))
                    ++failures;
                compare(tag("staged Ctrmm", {}, {m, n, ld}), ref, got, ld, m);

                // Reject a zero divisor at the last logical diagonal, without commit.
                a[(m - 1) * (ld + 1)] = COMPLEX(0);
                b[0] = guard;
                got = b;
                if (Ctrsm_mpfr_cuda("L", "U", "N", "N", m, n, alpha, a.data(), ld, got.data(), ld))
                    ++failures;
                compare(tag("staged Ctrsm fallback", {}, {m, n, ld}), b, got, ld, 0);
            }
}

static int rblas_test_restore_sweep() {
    // A real, bounded numerical sweep: 18 GEMMs and 48 TRSMs with CPU
    // oracles, all transpose/side/uplo/diag forms, two nontrivial sizes.
    // Unlike policies(), this never overrides the caller's environment.
    for(long n:{2L,7L}) {
        const long ld=n+3;
        std::vector<COMPLEX> a(ld*n),b(ld*n),c(ld*n);fill(a);fill(b);fill(c);
        for(long i=0;i<n;++i) a[i+i*ld]+=COMPLEX(n+2);
        for(const char *ta:{"N","T","C"}) for(const char *tb:{"N","T","C"}) {
            auto ref=c,got=c;
            Cgemm_reference_cpu(ta,tb,n,n,n,COMPLEX(.75,.125),a.data(),ld,b.data(),ld,COMPLEX(.25),ref.data(),ld);
#ifndef MPLAPACK_MPFR_CUDA_HOST_EMULATION
            long p=mpfrxx::default_precision_bits();
            mpfr_stack_test::call_limit limit("Cblas Cgemm n="+std::to_string(n),mpfr_stack_test::fixed(p)?size_t(16384)*((p+511)/512):65536);
#endif
            bool used=Cgemm_mpfr_cuda(ta,tb,n,n,n,COMPLEX(.75,.125),a.data(),ld,b.data(),ld,COMPLEX(.25),got.data(),ld);
#ifndef MPLAPACK_MPFR_CUDA_HOST_EMULATION
            limit.finish(used);
#endif
            if(!used) ++failures;
            compare(tag("short Cgemm",{ta,tb},{n}),ref,got,ld,n);
        }
        for(const char *s:{"L","R"}) for(const char *u:{"U","L"}) for(const char *t:{"N","T","C"}) for(const char *d:{"N","U"}) {
            auto ref=b,got=b;
            Ctrsm_reference_cpu(s,u,t,d,n,n,COMPLEX(.75,.125),a.data(),ld,ref.data(),ld);
#ifndef MPLAPACK_MPFR_CUDA_HOST_EMULATION
            long p=mpfrxx::default_precision_bits();
            mpfr_stack_test::call_limit limit("Cblas Ctrsm n="+std::to_string(n),mpfr_stack_test::fixed(p)?size_t(16384)*((p+511)/512):65536);
#endif
            bool used=Ctrsm_mpfr_cuda(s,u,t,d,n,n,COMPLEX(.75,.125),a.data(),ld,got.data(),ld);
#ifndef MPLAPACK_MPFR_CUDA_HOST_EMULATION
            limit.finish(used);
#endif
            if(!used) ++failures;
            compare(tag("short Ctrsm",{s,u,t,d},{n}),ref,got,ld,n);
        }
    }
    std::printf("complex BLAS short restore sweep: %ld checks, %ld failures, %ld CPU/fixed zero signs\n",checks,failures,zero_signs);
    return failures?1:0;
}
#endif

#ifdef MPLAPACK_GEMM_CUDA_HOST_EMULATION
// the device code, compiled for the host
#if defined(MPLAPACK_BUILD_WITH_DD)
#include "../../dd/cuda/Rgemm_gpu_cuda.cu"
#elif defined(MPLAPACK_BUILD_WITH_TD)
#include "../../td/cuda/Rgemm_gpu_cuda.cu"
#else
#include "../../qd/cuda/Rgemm_gpu_cuda.cu"
#endif
#endif
