// Race the first lookup with every contender using non-default rounding.
#include <mpblas.h>
#include <mplapack.h>
#include <mplapack_lartg.h>
#include <atomic>
#include <cstdio>
#include <thread>

int main() {
    using mplapack::detail::lartg_limits;
    constexpr int count = 4;
    std::atomic<int> ready{0};
    std::thread workers[count];
    const mplapack::detail::LartgLimits<REAL> *seen[count] = {};
    for (int i = 0; i < count; ++i) {
        workers[i] = std::thread([&, i] {
            const bool configured = std::fesetround(FE_DOWNWARD) == 0 && std::feclearexcept(FE_ALL_EXCEPT) == 0 && std::feraiseexcept(FE_INVALID) == 0;
            ++ready;
            while (ready.load() != count)
                std::this_thread::yield();
            const auto &limits = lartg_limits<REAL>();
            if (configured && std::fegetround() == FE_DOWNWARD && std::fetestexcept(FE_ALL_EXCEPT) == FE_INVALID)
                seen[i] = &limits;
        });
    }
    for (auto &worker : workers)
        worker.join();

    const auto &limits = lartg_limits<REAL>();
    for (auto p : seen) {
        if (p != &limits) {
            std::fprintf(stderr, "Lartg limits not shared or caller environment not preserved\n");
            return 1;
        }
    }
    const auto ap = mplapack::get_arithmetic_params<REAL>();
    if (limits.safmin != ap.safmin || limits.safmax != ap.safmax || limits.rtmin != sqrt(ap.safmin) ||
        limits.rtmax2 != sqrt(ap.safmax / 2) || limits.rtmax4 != sqrt(ap.safmax / 4) || limits.split_tol != sqrt(ap.eps)) {
        std::fprintf(stderr, "Lartg limits differ from default-rounding expressions\n");
        return 1;
    }
    return 0;
}
