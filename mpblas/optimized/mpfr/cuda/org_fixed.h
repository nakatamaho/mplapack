// Included in frb512. Reuse GEBRD's checked transport and CPU panel
// bindings. Only LARFB crosses to the device; leave the blocked schedules
// (including the crossover, zero fills and WORK(1)) to LAPACK.
extern "C" void mplapack_mpfr_org_panel_trace() __attribute__((weak, visibility("default")));
namespace gebrd_ns {
namespace {
#include "../../../../mplapack/reference/Rlacpy.cpp"
#include "../../../../mplapack/reference/Clacpy.cpp"
#include "../../../../mplapack/reference/Rlarft.cpp"
#include "../../../../mplapack/reference/Clarft.cpp"
#include "../../../../mplapack/reference/Rlarf1l.cpp"
#include "../../../../mplapack/reference/Clarf1l.cpp"
#include "../../../../mplapack/reference/Rorg2r.cpp"
#include "../../../../mplapack/reference/Rorg2l.cpp"
#include "../../../../mplapack/reference/Rorgl2.cpp"
#include "../../../../mplapack/reference/Cung2r.cpp"
#include "../../../../mplapack/reference/Cung2l.cpp"
#include "../../../../mplapack/reference/Cungl2.cpp"

template<class V> struct Formation : Reduction<V> {
    using D = Reduction<V>;
    using T = typename D::T;
    using D::D;
    using D::rows;
    using D::cols;
    using D::base;
    using D::matrix;
    using D::buf;
    static bool pipeline_enabled() {
        const char *p = std::getenv("MPLAPACK_MPFR_QR_CUDA_PIPELINE");
        return !(p && p[0] == '0' && !p[1]);
    }
    const bool pipeline = pipeline_enabled();
    bool pending = false;

    // The generated panel or next LARFT can throw. Drain the launch
    // stream before Reduction frees the arena, even on launch errors.
    ~Formation() {
        if (pending) cudaStreamSynchronize(nullptr);
    }
    void finish() {
        if (!pending) return;
        this->verify(); // blocking D2H of sticky status in the launch stream
        pending = false;
    }
    int previous = -1;
    V *last = nullptr;
    int height, width;

    void upload(bool row, int offset, int size) {
        for (int j = 0; j < size; j += 32) {
            int b = std::min(32, size-j);
            if (!row) {
                int h = offset + j*rows;
                this->send(matrix+h, base+h, rows, b, rows);
            } else {
                for (int l = 0; l < cols; ++l)
                    for (int i = 0; i < b; ++i)
                        encode(buf[i + l*b], base[offset + j + i + l*rows]);
                check(cudaMemcpy2D(matrix + offset + j, rows*sizeof(T), buf.data(), b*sizeof(T), b*sizeof(T), cols,
                                   cudaMemcpyHostToDevice));
            }
        }
    }

    // On entry C extends the previous device result by exactly one
    // host-formed panel. Include the zeros outside that panel as the
    // next block will expose them. The outermost panel stays on host.
    void apply(const char *, const char *, const char *direct, const char *store, INTEGER m, INTEGER n, INTEGER k,
               V *v, INTEGER lv, V *t, INTEGER lt, V *c, INTEGER ld, V *, INTEGER) {
        bool row = *store == 'R', back = *direct == 'B';
        int length = row ? n : m, count = row ? m : n;
        if (k != 32 || lv != rows || ld != rows || length <= k || !count) throw "ORG shape";
        finish(); // before extending C or recycling V, T and both W buffers
        if (previous < 0) {
            check(cudaMemset(this->bad, 0, sizeof(int)));
            upload(row, row ? (c-base)%rows : (c-base)/rows*rows, count);
        } else {
            upload(row, previous, k);
        }
        previous = row ? (v-base)%rows : (v-base)/rows*rows;
        last = c;
        height = m;
        width = n;
        // left and right form a contiguous 32*(rows+cols) arena;
        // products (rows*cols) holds both thin W buffers.
        T *u = this->left, *tri = u + k*length, *w = this->products, one, minus;
        this->send(u, v, row ? k : length, row ? length : k, lv);
        this->send(tri, t, k, k, lt);
        encode(one, V(1.));
        encode(minus, -V(1.));
        // V and T are now private device snapshots. The generated
        // unblocked panel and next LARFT touch no columns (LQ: rows)
        // of C. Keep those CPU calls on the original OpenMP caller.
        pending = true;
        mpfr_trd::reflect(row, back, length, count, k, u, tri, matrix + (c-base), rows, w, w + k*count,
                          one, minus, {this->bad, this->range});
        if (!pipeline) finish();
    }
    // Let device tests sample the verification count at each panel call,
    // excluding the initial unblocked tail (before the first apply).
    void trace_panel() const {
        if (previous >= 0 && mplapack_mpfr_org_panel_trace) mplapack_mpfr_org_panel_trace();
    }
#define Rorg2r(...) (trace_panel(), Rorg2r(__VA_ARGS__))
#define Rorg2l(...) (trace_panel(), Rorg2l(__VA_ARGS__))
#define Rorgl2(...) (trace_panel(), Rorgl2(__VA_ARGS__))
#define Cung2r(...) (trace_panel(), Cung2r(__VA_ARGS__))
#define Cung2l(...) (trace_panel(), Cung2l(__VA_ARGS__))
#define Cungl2(...) (trace_panel(), Cungl2(__VA_ARGS__))
#define Rlarfb apply
#define Clarfb apply
#include "../../../../mplapack/reference/Rorgqr.cpp"
#include "../../../../mplapack/reference/Rorgql.cpp"
#include "../../../../mplapack/reference/Rorglq.cpp"
#include "../../../../mplapack/reference/Cungqr.cpp"
#include "../../../../mplapack/reference/Cungql.cpp"
#include "../../../../mplapack/reference/Cunglq.cpp"
#undef Rlarfb
#undef Clarfb
#undef Rorg2r
#undef Rorg2l
#undef Rorgl2
#undef Cung2r
#undef Cung2l
#undef Cungl2
};
} // namespace
} // namespace gebrd_ns

template<class Host> __attribute__((visibility("hidden"))) bool form(char op, INTEGER m, INTEGER n, INTEGER k, Host *a, INTEGER ld, Host *tau, Host *work) {
    using V = typename value_of<Host>::type;
    INTEGER lw = (op == 'L' ? m : n)*32;
    for (INTEGER i = 0; i < lw; ++i)
        if (!prec_ok(work[i])) return false;
    fcall call(double(m)*n*k, 3);
    auto &A = call.mat(a,m,n,ld,rg_all(),F_INOUT);
    auto &P = call.vec(tau,k,1,F_IN);
    auto &W = call.vec(work,1,1,F_OUT);
    std::vector<V> scratch(lw);
    return call.run([&] {
        gebrd_ns::Formation<V> d(m,n,A.p);
        INTEGER info = 0;
        using G = decltype(d);
        if constexpr (std::is_same_v<V,REAL>) {
            auto fn = op == 'L' ? &G::Rorglq : op == 'B' ? &G::Rorgql : &G::Rorgqr;
            (d.*fn)(m,n,k,A.p,A.ld,P.p,scratch.data(),lw,info);
        } else {
            auto fn = op == 'L' ? &G::Cunglq : op == 'B' ? &G::Cungql : &G::Cungqr;
            (d.*fn)(m,n,k,A.p,A.ld,P.p,scratch.data(),lw,info);
        }
        if (info || !d.last) throw "ORG schedule";
        d.finish();
        d.fetch(d.last,d.height,d.width);
        d.release();
        W.p[0] = scratch[0];
    });
}
#define INSTANTIATE(H) template bool form(char, INTEGER, INTEGER, INTEGER, H*, INTEGER, H*, H*)
INSTANTIATE(mpfr_class);
INSTANTIATE(mpc_class);
#undef INSTANTIATE
