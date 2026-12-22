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

/*
 * Device code of the MPFR complex Level 1/2/3 BLAS (and Rgemmtr): the jobs
 * of ../../common/Cblas_cuda_jobs_common.h with the cu_freal device types of
 * Cblas_mpfr_dev_types.h for the precisions of
 * MPLAPACK_MPFR_CUDA_FIXED_PRECISIONS; the runtime-precision types are in
 * Cblas_mpfr_device_rt*_cuda.cu.  Compile with -fmad=false.  With
 * MPLAPACK_MPFR_CUDA_HOST_EMULATION the jobs run on the host.
 */

#include "Cblas_mpfr_device_cuda.h"
#if MPLAPACK_CBLAS_CUDA_DEVICE
#include "Cgemm_lockstep_cuda.h"
#endif

namespace mplapack_blas_dev {

long mplapack_mpfr_rt_prec_h = 0;
#if MPLAPACK_CBLAS_CUDA_DEVICE
__device__ long mplapack_mpfr_rt_prec_d = 0;

template<int PB> struct fixed_cgemm_rectangle : job_Cgemm<mpfr_fixed<PB>> {
    using V=mcomplex<PB>;
    bool nota,notb,conja,conjb;
    __device__ void init(V &v,long i,long j) const { cgemm_tile<mpfr_fixed<PB>>(*this).init(v,i,j); }
    __device__ V left(long i,long l) const {
        if(nota) return this->A[i+l*this->lda];
        auto a=this->A[l+i*this->lda];
        return conja?conj(a):a;
    }
    __device__ V right(long l,long j) const {
        auto b=this->B[notb?l+j*this->ldb:j+l*this->ldb];
        if(conjb) b=conj(b);
        return nota?this->alpha*b:b;
    }
    __device__ void accumulate(V &v,const V &p) const { v+=p; }
    __device__ void finish(const V &v,long i,long j,int *) const { cgemm_tile<mpfr_fixed<PB>>(*this).finish(v,i,j); }
};

// ADL in run_job: keep the common uploads, column partition and downloads.
template<int PB> static int job_device(job_Cgemm<mpfr_fixed<PB>> j,long units,
    job_Cgemm<mpfr_fixed<PB>> *scratch,const cgpu_pool *pool) {
    using namespace mplapack_mpfr_cuda;
    if constexpr(PB==256 || PB==512 || PB==768) {
        static_assert(value_gemm_lockstep_fits<real_t<PB>>(),"Lockstep component size");
        const bool na=lsame(j.ta,"N"),nb=lsame(j.tb,"N");
        gemm_shape s{na,nb,j.m,j.n,j.k,j.lda,j.ldb,j.ldc,0,0};
        if(units>0 && !(j.alpha.re_.v.is_zero() && j.alpha.im_.v.is_zero()) &&
           complex_lockstep_grid_fits<mcomplex<PB>>(s.n) && value_gemm_lockstep_shape<real_t<PB>>(s)) {
            fixed_cgemm_rectangle<PB> t{j,na,nb,lsame(j.ta,"C"),lsame(j.tb,"C")};
            auto e=complex_lockstep_device(t,0);
            return e==cudaSuccess?cudaDeviceSynchronize():e;
        }
    }
    return job_device<decltype(j)>(j,units,scratch,pool);
}
#endif

#define MPLAPACK_MPFR_CBLAS_INSTANTIATE(PB) MPLAPACK_MPFR_CBLAS_JOBS(MPLAPACK_MPFR_CBLAS_FIXED_JOB, PB)
MPLAPACK_MPFR_CUDA_FIXED_PRECISIONS(MPLAPACK_MPFR_CBLAS_INSTANTIATE)
#undef MPLAPACK_MPFR_CBLAS_INSTANTIATE

} // namespace mplapack_blas_dev
