#include "../eigen_cuda_policy.h"
#include "../cuda_host_memory.h"
#include <string>
#include <cstdio>
#include <initializer_list>

#define CHECK(expr) do { if (!(expr)) { std::fprintf(stderr, "line %d: %s\n", __LINE__, #expr); return 1; } } while (0)

int main() {
    using namespace mplapack_eigen_cuda;
    const auto available = parse_memavailable("MemFree: 2 kB\nMemAvailable:\t 147 kB\nCached: 90 kB\n");
    CHECK(available == 147 * 1024);
    CHECK(parse_memavailable("MemAvailable: 0 kB") == 0);
    for (auto bad : {"", "MemFree: 99 kB\nNotMemAvailable: 45 kB", "MemAvailable: kB",
                     "MemAvailable: -1 kB", "MemAvailable: 1.2 kB", "MemAvailable: 1 MB",
                     "MemAvailable: 1", "MemAvailable: 1kB", "MemAvailable: 1,024 kB",
                     "MemAvailable: 1 kB junk", "MemAvailable: 184467440737095516160 kB"})
        CHECK(!parse_memavailable(bad));
    CHECK(!parse_memavailable("MemAvailable: " + std::to_string(SIZE_MAX / 1024 + 1) + " kB"));
    CHECK(host_fits(147 * 512, 100000, available));
    CHECK(!host_fits(147 * 512 + 1, 100000, available));
    CHECK(!host_fits(100, 100, 199));
    CHECK(!host_fits(1, 100, 0));
    CHECK(!host_fits(101, 100, 1000));
    CHECK(host_fits(100, 100, std::nullopt));
    CHECK(!host_fits(101, 100, std::nullopt));

    const char *key = "TEST_ROUTINE_CUDA", *minimum = "TEST_ROUTINE_CUDA_MIN", *cuda = "TEST_CUDA";
    const char *mpfr_key="MPLAPACK_MPFR_SYTRD_CUDA";
    auto trd=[&](long n) {
        return eligible(Routine::sytrd,mpfr_key,minimum,"MPLAPACK_MPFR_CUDA",n);
    };
    unsetenv(mpfr_key);
    unsetenv("MPLAPACK_MPFR_CUDA");
    unsetenv(minimum);
#ifdef _OPENMP
    omp_set_num_threads(9); // no measured default: only the switch opts in
    CHECK(!trd(1024));
    setenv(minimum,"1",1);
    CHECK(!trd(1024));
    setenv(mpfr_key,"1",1);
    CHECK(trd(1));
    unsetenv(mpfr_key);
    unsetenv(minimum);
    omp_set_num_threads(4);
#endif
    CHECK(!trd(127) && trd(128));
    setenv(minimum,"200",1);
    CHECK(!trd(199) && trd(200));
    unsetenv(minimum);
    setenv(mpfr_key,"0",1);
    CHECK(!trd(1024));
    setenv(mpfr_key,"1",1);
    CHECK(!trd(32) && trd(33));
    unsetenv(mpfr_key);
    auto brd=[&](long n) {
        return eligible(Routine::gebrd,"MPLAPACK_MPFR_GEBRD_CUDA",minimum,"MPLAPACK_MPFR_CUDA",n);
    };
    unsetenv("MPLAPACK_MPFR_GEBRD_CUDA");
    CHECK(!brd(191) && brd(192));
    setenv(minimum,"150",1);
    CHECK(!brd(149) && brd(150));
    unsetenv(minimum);
    setenv("MPLAPACK_MPFR_GEBRD_CUDA","1",1);
    CHECK(!brd(128) && brd(129));
    unsetenv("MPLAPACK_MPFR_GEBRD_CUDA");
#ifdef _OPENMP
    omp_set_num_threads(9);
    CHECK(!brd(1024));
    omp_set_num_threads(4); // the checks below use the few-thread table
#endif
    for (auto r : {Routine::steqr, Routine::bdsqr, Routine::sytrd, Routine::gebrd, Routine::qr}) {
        auto on = [&](int n, int vt = 64, int u = 0, int c = 0) {
            return eligible(r, key, minimum, cuda, n, vt, u, c);
        };
        const bool rotations = r == Routine::steqr || r == Routine::bdsqr;
        const int automatic = rotations ? 64 : r == Routine::qr ? 192 : 160, forced = rotations ? 2 : 129;
        unsetenv(key);
        unsetenv(minimum);
        unsetenv(cuda);
        for (auto bad : {"", "yes", "2"}) {
            setenv(key,bad,1);
            CHECK(!on(256));
            unsetenv(key);
            setenv(cuda,bad,1);
            CHECK(on(256));
            unsetenv(cuda);
            setenv("TEST_NGPUS",bad,1);
            unsetenv("TEST_LAPACK");
            CHECK(!globals("TEST_NGPUS","TEST_LAPACK",rotations));
            setenv("TEST_NGPUS","1",1);
            setenv("TEST_LAPACK",bad,1);
            CHECK(globals("TEST_NGPUS","TEST_LAPACK",rotations) == rotations);
            setenv("TEST_LAPACK","0",1);
            CHECK(!globals("TEST_NGPUS","TEST_LAPACK",rotations));
        }
        CHECK(!on(automatic - 1) && on(automatic));
        if (r == Routine::bdsqr) {
            CHECK(!on(128, 0) && !on(128, 63) && !on(128, 128, 1) && !on(128, 0, 0, 63));
            CHECK(on(128, 0, 64) && on(128, 0, 0, 64) && on(128, 64, 64, 64));
        }
        setenv(minimum, "150", 1);
        CHECK(!on(149) && on(150));
        setenv(key, "0", 1);
        CHECK(!on(256));
        setenv(key, "1", 1);
        CHECK(!on(149) && on(150, 1));
        unsetenv(minimum);
        CHECK(!on(forced - 1) && on(forced, 1));
        setenv(cuda, "0", 1);
        CHECK(!on(256));
        unsetenv(cuda);
        unsetenv(key);
        setenv(minimum, "32", 1);
        CHECK(!on(31) && on(32, 32));
        if (r == Routine::bdsqr) CHECK(!on(32, 31));
        for (auto value : {"", "-1", "12x", "99999999999999999999999"}) {
            setenv(minimum, value, 1);
            CHECK(!on(256));
        }
    }
}
