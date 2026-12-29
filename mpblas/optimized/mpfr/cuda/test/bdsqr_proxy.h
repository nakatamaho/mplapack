#pragma once
namespace bdsqr_test {
enum Fault { none, allocation, upload, packet, download };
struct Rotation {
    char target, kind;
    size_t first, width;
    REAL cs, sn;
};
struct Stats {
    std::vector<Rotation> cpu, gpu;
    Fault fault = none;
    bool limited = false, injected = false, expect_scalar_failure = false;
    size_t allocations = 0, uploads = 0, sweeps = 0, pairs = 0, rotations = 0, downloads = 0;
};
inline Stats stats;
#define PROXY_DECL(T) \
    bool direct(const char *, INTEGER, INTEGER, INTEGER, INTEGER, REAL *, REAL *, T *, INTEGER, T *, INTEGER, T *, INTEGER, REAL *, INTEGER &); \
    void oracle(const char *, INTEGER, INTEGER, INTEGER, INTEGER, REAL *, REAL *, T *, INTEGER, T *, INTEGER, T *, INTEGER, REAL *, INTEGER &)
PROXY_DECL(REAL);
PROXY_DECL(COMPLEX);
#undef PROXY_DECL
}
