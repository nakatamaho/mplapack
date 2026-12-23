struct ResidentSteqr {
    mplapack_rotations::Resident<REAL, SteqrElement> &gpu;
    SteqrElement *base;
    std::vector<unsigned char> written;
    std::vector<std::pair<size_t, size_t>> swaps;
    size_t sweeps = 0, rotations = 0;

    void apply(const char *, const char *, const char *direct, INTEGER, INTEGER width,
               REAL *c, REAL *s, SteqrElement *a, INTEGER ld) {
        const size_t first = (a - base) / ld;
        gpu.sweep(first, width, *direct == 'F', c, s);
        // All four sites write exactly these entries of both WORK halves.
        std::fill_n(written.begin() + first, width - 1, 1);
        ++sweeps;
        rotations += width - 1;
    }
    void record(INTEGER, SteqrElement *x, INTEGER, SteqrElement *y, INTEGER) {
        swaps.emplace_back(x - base, y - base);
    }

    // The reference body never reads Z for convergence or sorting. Its only
    // uses for V are the two adapters, bound to this invocation (no TLS).
#ifdef MPLAPACK_STEQR_COMPLEX
#define Csteqr solve
#define Clasr apply
#define Cswap record
#include "../../reference/Csteqr.cpp"
#undef Cswap
#undef Clasr
#undef Csteqr
#else
#define Rsteqr solve
#define Rlasr apply
#define Rswap record
#include "../../reference/Rsteqr.cpp"
#undef Rswap
#undef Rlasr
#undef Rsteqr
#endif
};
