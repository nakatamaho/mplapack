// Included at the panel call site, with its CPU GEMVs and scalar types in scope.
// LATRD and LABRD both emit P1, A1, P2, A2 immediately after the long
// product. Keep P2 in the reference temporary (including its final contents),
// snapshot P1 and defer A1. A2 then runs normally. No worker thread or
// change to the calling thread's arithmetic/OMP context.
template<class V> struct PanelOverlap {
    struct Gemv {
        const char *op;
        INTEGER m, n;
        V alpha;
        V *a;
        INTEGER ld;
        V *x;
        INTEGER ix;
        V beta;
        V *y;
        INTEGER iy;
        void run() {
            if constexpr (std::is_same_v<V, COMPLEX>)
                Cgemv(op,m,n,alpha,a,ld,x,ix,beta,y,iy);
            else
                Rgemv(op,m,n,alpha,a,ld,x,ix,beta,y,iy);
        }
    } correction{};
    V first[32];
    V *input = nullptr, *result = nullptr, *temp = nullptr;
    int stage = 0;
    bool enabled = [] {
        auto s = std::getenv("MPLAPACK_MPFR_CUDA_PANEL_OVERLAP");
        return !s || s[0]!='0' || s[1];
    }();
    void begin(V *x, V *y) {
        if (stage) throw "unfinished panel product";
        input = x;
        result = y;
        stage = 1;
    }
    template<class Finish> void short_mv(Gemv g, Finish finish) {
        if (!stage) return g.run();
        if (stage == 2) {
            if (g.x != temp || g.ix != 1 || g.y != result) throw "panel correction";
            correction = g;
            correction.x = first;
            stage = 3;
            return;
        }
        if (g.x != input || g.iy != 1 || (*g.op == 'N' ? g.m : g.n) > 32 || g.beta != V(0))
            throw "panel projection";
        if (stage == 1) {
            temp = g.y;
            g.run();
            // LABRD can write i entries then only i-1. Preserve the last
            // entry in WORK even though the correction no longer needs it.
            INTEGER count = *g.op == 'N' ? g.m : g.n;
            for (INTEGER j=0; j<count; ++j) first[j] = temp[j];
            stage = 2;
            return;
        }
        if (g.y != temp) throw "panel scratch";
        g.run();
        finish(result);
        correction.run();
        stage = 0;
    }
};
