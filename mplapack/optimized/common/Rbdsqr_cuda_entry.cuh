// Host compiler only. The reference QR iteration sees compact matrices in
// their original orientation; only the resident representation changes.
#include "bdsqr_cuda_config.h"
namespace {
bool flag(const char *key, const char *value = "1") {
    const char *v = std::getenv(key);
    return v && !std::strcmp(v, value);
}
void require_shape(bool ok) {
    if (!ok) throw std::invalid_argument("BDSQR operand or event");
}
#ifdef MPLAPACK_BUILD_WITH_MPFR
template<class T> void check_finite(const std::vector<T> &v) {
    bdsqr_check(v.data(), v.size());
}
#else
void check_finite(const std::vector<REAL> &v) {
    for (const auto &x : v) for (double limb : x.x)
        if (!std::isfinite(limb)) throw std::domain_error("nonfinite BDSQR limb");
}

#ifdef MPLAPACK_BDSQR_COMPLEX
void check_finite(const std::vector<COMPLEX> &v) {
    for (const auto &z : v) for (const auto &x : {z.real(), z.imag()}) for (double limb : x.x)
        if (!std::isfinite(limb)) throw std::domain_error("nonfinite BDSQR limb");
}
#endif
#endif

// Each active column is a byte interval; padding may contain another slice.
struct Span {
    uintptr_t begin, end, step, width;
    Span(void *p, size_t rows, size_t cols = 1, size_t ld = 1, size_t unit = sizeof(REAL))
        : begin(reinterpret_cast<uintptr_t>(p)), end(begin), step(0), width(0) {
        if (!rows || !cols) return;
        if (cols == 1) ld = rows;
        require_shape(p && ld >= rows && ld <= PTRDIFF_MAX / unit / cols);
        step = ld * unit;
        width = rows * unit;
        const size_t bytes = (cols - 1) * step + width;
        require_shape(begin <= UINTPTR_MAX - bytes);
        end += bytes;
    }
    bool overlaps(const Span &b) const {
        if (!width || !b.width || end <= b.begin || b.end <= begin) return false;
        uintptr_t x = begin, y = b.begin;
        for (;;) {
            if (x + width <= y) {
                if (x + width == end) return false;
                x += step;
            } else if (y + b.width <= x) {
                if (y + b.width == b.end) return false;
                y += b.step;
            } else return true;
        }
    }
};

struct Matrix {
    BdsqrElement *caller;
    size_t stride, lanes, rows, cols;
    bool left;
    std::vector<BdsqrElement> shadow, stage;
    using Rows = std::unique_ptr<mplapack_rotations::Resident<REAL, BdsqrElement>>;
    Rows gpu;

#ifdef MPLAPACK_BUILD_WITH_MPFR
    struct Reservation { EigenRange range; const char *name; };
#else
    using Reservation = Rows;
#endif
    Matrix(BdsqrElement *a, size_t ld, size_t r, size_t n, bool transpose, Reservation &reserved)
        : caller(a), stride(ld), lanes(r), rows(transpose ? n : r), cols(transpose ? r : n), left(transpose) {
        if (!r) return;
#ifdef MPLAPACK_BUILD_WITH_MPFR
        // Assignment into a uniform shadow could hide mixed precision.
        for (size_t j = 0; j < cols; ++j) bdsqr_check(a + j * ld, rows, true, &reserved.range);
#else
        gpu = std::move(reserved);
#endif
        shadow.resize(rows * cols);
        for (size_t j = 0; j < cols; ++j) std::copy_n(a + j * ld, rows, shadow.data() + j * rows);
        check_finite(shadow);
        if (left) {
            stage.resize(shadow.size());
            transpose_tiles(true);
        }
#ifdef MPLAPACK_BUILD_WITH_MPFR
        gpu = mplapack_rotations::make_rows<REAL, BdsqrElement>(r, n, reserved.range, reserved.name);
#endif
    }
    INTEGER ld() const { return lanes ? rows : 1; }
    INTEGER inc() const { return left ? ld() : 1; }
    BdsqrElement *packed() { return left ? stage.data() : shadow.data(); }
    void transpose_tiles(bool pack) {
        for (size_t j0 = 0; j0 < cols; j0 += 32)
            for (size_t i0 = 0; i0 < rows; i0 += 32)
                for (size_t j = j0; j < std::min(cols, j0 + 32); ++j)
                    for (size_t i = i0; i < std::min(rows, i0 + 32); ++i) {
                        BdsqrElement &a = shadow[i + j * rows], &b = stage[j + i * cols];
                        if (pack) b = a; else a = b;
                    }
    }
    // Never subtract pointers to distinct shadows.
    bool owns(BdsqrElement *p) const {
        auto addr = reinterpret_cast<uintptr_t>(p);
        auto base = reinterpret_cast<uintptr_t>(shadow.data());
        return addr >= base && addr - base < shadow.size() * sizeof(BdsqrElement);
    }
    size_t index(BdsqrElement *p) const {
        require_shape(owns(p));
        size_t offset = p - shadow.data();
        require_shape(left ? offset < rows : offset % rows == 0);
        return left ? offset : offset / rows;
    }
    void commit() const {
        if (lanes) for (size_t j = 0; j < cols; ++j)
            std::copy_n(shadow.data() + j * rows, rows, caller + j * stride);
    }
};

// Bind private reference BLAS, never the accelerator dispatchers.
// CRscal constructs (factor * real, factor * imag), unlike the component
// compound products used by Clasr and CRrot. Replay it, not a sign flip.
#ifdef MPLAPACK_BDSQR_COMPLEX
#define CRscal host_scale
#define Cswap host_swap
#include "../../../mpblas/reference/CRscal.cpp"
#include "../../../mpblas/reference/Cswap.cpp"
#undef Cswap
#undef CRscal
#else
#define Rscal host_scale
#define Rswap host_swap
#include "../../../mpblas/reference/Rscal.cpp"
#include "../../../mpblas/reference/Rswap.cpp"
#undef Rswap
#undef Rscal
#endif
struct Replay {
    INTEGER count, inc;
    BdsqrElement *x, *y;
    void run() const {
        if (y) host_swap(count, x, inc, y, inc);
        else host_scale(count, REAL(-1.), x, inc);
    }
};
struct ResidentBdsqr {
    Matrix *targets;
    REAL *scratch;
    size_t h, lower_pending, written = 0, sweeps = 0, pairs = 0, rots = 0;
    std::vector<Replay> log_events{};

    Matrix &owner(BdsqrElement *a) {
        for (int i = 0; i < 3; ++i) if (targets[i].owns(a)) return targets[i];
        throw std::invalid_argument("BDSQR target");
    }
    void sweep(const char *side, const char *pivot, const char *direct, INTEGER m, INTEGER n,
               REAL *cosines, REAL *sines, BdsqrElement *a, INTEGER ld) {
        Matrix &t = owner(a);
        const bool forward = *direct == 'F';
        const size_t width = t.left ? m : n, first = t.index(a);
        require_shape(*side == (t.left ? 'L' : 'R') && *pivot == 'V' && (forward || *direct == 'B') &&
                      ld == t.ld() && size_t(t.left ? n : m) == t.lanes && width >= 2 && width <= h + 1);
        // Conversion uses A on U/C. In QR, A goes to VT forward and U/C backward.
        const bool vt = &t == targets;
        const bool conversion = lower_pending != 0;
        if (conversion) {
            require_shape(!vt && forward && !first && width == h + 1);
            --lower_pending;
        } else written = std::max(written, width - 1);
        REAL *expected = scratch + ((conversion || vt == forward) ? 0 : 2 * h);
        require_shape(cosines == expected && sines == expected + h);
        t.gpu->sweep(first, width, forward, cosines, sines);
        ++sweeps;
        pairs += width - 1;
    }
    void rot(INTEGER count, BdsqrElement *x, INTEGER ix, BdsqrElement *y, INTEGER iy, REAL cs, REAL sn) {
        Matrix &t = owner(x);
        const size_t first = t.index(x);
        require_shape(size_t(count) == t.lanes && ix == t.inc() && ix == iy && t.index(y) == first + 1);
        t.gpu->adjacent(first, cs, sn);
        ++rots;
    }
    void scale(INTEGER count, REAL factor, BdsqrElement *x, INTEGER inc) {
        Matrix &t = owner(x);
        t.index(x);
        require_shape(&t == targets && size_t(count) == t.lanes && inc == t.inc() && factor == REAL(-1.));
        log_events.push_back({count, inc, x, nullptr});
    }
    void exchange(INTEGER count, BdsqrElement *x, INTEGER ix, BdsqrElement *y, INTEGER iy) {
        Matrix &t = owner(x);
        require_shape(size_t(count) == t.lanes && ix == t.inc() && ix == iy && t.index(x) < t.index(y));
        log_events.push_back({count, ix, x, y});
    }
#ifdef MPLAPACK_BDSQR_COMPLEX
#define Cbdsqr solve
#define Clasr sweep
#define CRrot rot
#define CRscal scale
#define Cswap exchange
#include "../../reference/Cbdsqr.cpp"
#undef Cswap
#undef CRscal
#undef CRrot
#undef Clasr
#undef Cbdsqr
#else
#define Rbdsqr solve
#define Rlasr sweep
#define Rrot rot
#define Rscal scale
#define Rswap exchange
#include "../../reference/Rbdsqr.cpp"
#undef Rswap
#undef Rscal
#undef Rrot
#undef Rlasr
#undef Rbdsqr
#endif
};
}

bool BDSQR_ENTRY(const char *uplo, INTEGER n, INTEGER ncvt, INTEGER nru, INTEGER ncc, REAL *d, REAL *e,
                 BdsqrElement *vt, INTEGER ldvt, BdsqrElement *u, INTEGER ldu, BdsqrElement *c, INTEGER ldc, REAL *work, INTEGER &info) {
    if (!mplapack_eigen_cuda::eligible(mplapack_eigen_cuda::Routine::bdsqr, BDSQR_ENV, BDSQR_ENV "_MIN",
                                       BDSQR_PREFIX "CUDA", n, ncvt, nru, ncc, std::is_same_v<BdsqrElement,COMPLEX>) ||
        !mplapack_eigen_cuda::globals(BDSQR_PREFIX "CUDA_NGPUS", BDSQR_PREFIX "LAPACK_CUDA", true)) return false;
#ifdef MPLAPACK_BUILD_WITH_MPFR
    EigenRange range;
    if (!bdsqr_plan(n) || !mplapack_mpfr_cuda_host::eigen_limits(range)) return false;
#else
#if !defined(QD_BF_ADD) || !defined(QD_BF_MUL) || !defined(QD_FMS) || !defined(FLT_EVAL_METHOD) || FLT_EVAL_METHOD != 0 || defined(__FAST_MATH__)
    return false;
#endif
    if (std::fegetround() != FE_TONEAREST) return false;
#if (defined(__i386__) || defined(__x86_64__)) && defined(__SSE__)
    if (_mm_getcsr() & ((1u << 15) | (1u << 6) | (3u << 13))) return false;
#else
    return false;
#endif
#endif
    const bool lower = uplo && (*uplo == 'L' || *uplo == 'l');
    constexpr INTEGER limit = std::numeric_limits<INTEGER>::max();
    if (!uplo || (!lower && *uplo != 'U' && *uplo != 'u') || n < 2 || n > INT_MAX || n > limit / 1000 ||
        ncvt < 0 || nru < 0 || ncc < 0 || ncvt > INT_MAX || nru > INT_MAX || ncc > INT_MAX ||
        (!ncvt && !nru && !ncc) || ldvt < (ncvt ? n : 1) || ldu < 1 || ldu < nru || ldc < (ncc ? n : 1) ||
        (ncvt && (ldvt > (limit - n) / ncvt || uintmax_t(ldvt) > SIZE_MAX)) ||
        (nru && (ldu > limit / n || uintmax_t(ldu) > SIZE_MAX)) ||
        (ncc && (ldc > (limit - n) / ncc || uintmax_t(ldc) > SIZE_MAX)) ||
        size_t(n) > PTRDIFF_MAX / sizeof(REAL) / 4) return false;
    mplapack_eigen_cuda::Attempt attempt;
    const char *verbose_name = flag(BDSQR_ENV "_VERBOSE") ? BDSQR_STRING(BDSQR_PUBLIC_ENTRY) : nullptr;
#ifndef MPLAPACK_BUILD_WITH_MPFR
    // Only DD passed the BDSQR gate.
    const size_t depth = mplapack_rotations::wave_depth<REAL>(BDSQR_ENV "_WAVE", sizeof(REAL) == 16);
    // At most n sign corrections on VT and n-1 swaps on each target.
    if (size_t(n) > SIZE_MAX / sizeof(Replay) / 4) return false;
    const size_t records = 4 * size_t(n) - 3;
    if (!attempt.rotations(n, sizeof(BdsqrElement), ncvt, nru, ncc, verbose_name, depth, records * sizeof(Replay))) return false;
#endif
    try {
        using Clock = std::chrono::steady_clock;
        const auto start = Clock::now();
        const size_t h = n - 1;
        Span operands[] = {Span(d,n), Span(e,h), Span(work,4*h),
                           Span(vt,n,ncvt,ldvt,sizeof(BdsqrElement)),
                           Span(u,nru,n,ldu,sizeof(BdsqrElement)),
                           Span(c,n,ncc,ldc,sizeof(BdsqrElement)),
                           Span(&info,1,1,1,sizeof(info))};
#ifdef MPLAPACK_BUILD_WITH_MPFR
        Matrix::Reservation reserved[3] = {{range,"VT"}, {range,"U"}, {range,"C"}};
#else
        Matrix::Rows reserved[3];
        const INTEGER lanes[] = {ncvt, nru, ncc};
        for (int i = 0; i < 3; ++i) if (lanes[i])
            reserved[i] = mplapack_rotations::make_rows<REAL, BdsqrElement>(lanes[i], n, depth);
#endif
        for (auto &a : operands) for (auto &b : operands) if (&a < &b && a.overlaps(b)) return false;
#ifdef MPLAPACK_BUILD_WITH_MPFR
        std::lock_guard<std::mutex> lock(mplapack_mpfr_cuda_host::gpu_mutex());
        if (!bdsqr_fits(attempt,n,ncvt,nru,ncc,verbose_name)) return false;
        bdsqr_check(d, n, true, &range);
        bdsqr_check(e, h, true, &range);
        bdsqr_check(work, 4*h, false); // output only
#endif
        std::vector<REAL> diag(d, d + n), off(e, e + h), scratch(4 * h, REAL(0.));
        check_finite(diag);
        check_finite(off);
        Matrix t[] = {{vt, size_t(ldvt), size_t(ncvt), size_t(n), true, reserved[0]},
                      {u, size_t(ldu), size_t(nru), size_t(n), false, reserved[1]},
                      {c, size_t(ldc), size_t(ncc), size_t(n), true, reserved[2]}};
        ResidentBdsqr ctx{t, scratch.data(), h, lower ? size_t(!!nru + !!ncc) : 0};
#ifndef MPLAPACK_BUILD_WITH_MPFR
        ctx.log_events.reserve(records);
#endif
        const auto packed = Clock::now();
        for (auto &a : t) if (a.gpu) a.gpu->upload(a.packed());
        const auto uploaded = Clock::now();
        INTEGER result = 0;
        auto iterate = [&](auto &solver) {
            return solver.solve(uplo, n, ncvt, nru, ncc, diag.data(), off.data(), t[0].shadow.data(), t[0].ld(),
                                t[1].shadow.data(), t[1].ld(), t[2].shadow.data(), t[2].ld(), scratch.data(), result);
        };
#ifdef MPLAPACK_BUILD_WITH_MPFR
        if (bdsqr_fixed()) {
            frb512::BdsqrEvents<BdsqrElement> events{
                [&](auto... a){ ctx.sweep(a...); }, [&](auto... a){ ctx.rot(a...); },
                [&](auto... a){ ctx.scale(a...); }, [&](auto... a){ ctx.exchange(a...); },
#ifdef MPLAPACK_BDSQR_TEST_PROXY
                bdsqr_test::stats.limited
#else
                false
#endif
            };
            if (!iterate(events)) return false;
        } else
#endif
        iterate(ctx);
        if (result < 0 || ctx.lower_pending || (!ctx.sweeps && !ctx.rots)) return false;
        for (auto &a : t) if (a.gpu) a.gpu->drain();
        const auto applied = Clock::now();
        for (auto &a : t) if (a.gpu) a.gpu->download(a.packed());
        const auto downloaded = Clock::now();
        for (auto &a : t) if (a.gpu && a.left) a.transpose_tiles(false);
        for (const auto &event : ctx.log_events) event.run();
        for (auto &a : t) check_finite(a.shadow);
        check_finite(diag);
        check_finite(off);
        check_finite(scratch);
#ifdef MPLAPACK_BDSQR_TEST_HOOK
        MPLAPACK_BDSQR_TEST_HOOK();
        return false;
#endif
        for (auto &a : t) a.commit();
        std::copy_n(diag.data(), n, d);
        std::copy_n(off.data(), h, e);
        // Lower conversion writes both A prefixes even when only VT is active.
        for (size_t k = 0; k < 4; ++k)
            std::copy_n(scratch.data() + k*h, lower && k < 2 ? h : ctx.written, work + k*h);
        info = result;
        if (verbose_name) {
            using Seconds = std::chrono::duration<double>;
            std::fprintf(stderr, BDSQR_STRING(BDSQR_PUBLIC_ENTRY) " n=%lld sweeps=%zu pairs=%zu rot=%zu pack=%.6f upload=%.6f apply=%.6f download=%.6f replay=%.6f s\n",
                         (long long)n, ctx.sweeps, ctx.pairs, ctx.rots, Seconds(packed-start).count(),
                         Seconds(uploaded-packed).count(), Seconds(applied-uploaded).count(),
                         Seconds(downloaded-applied).count(), Seconds(Clock::now()-downloaded).count());
        }
        return true;
    } catch (const std::exception &ex) {
        if (verbose_name) std::fprintf(stderr, BDSQR_STRING(BDSQR_PUBLIC_ENTRY) " declined: %s\n", ex.what());
        return false;
    } catch (...) { return false; }
}
