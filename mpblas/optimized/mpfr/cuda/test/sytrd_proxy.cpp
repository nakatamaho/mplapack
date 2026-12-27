// Exercise the same schedule and transport with counters and late failures.
// Only the executable has hooks. The production entry tests the CPU plan.
#include "sytrd_proxy.h"
#include <cuda_runtime_api.h>
namespace trd_test {
Stats stats;
void record(Event e) {
    int calls = ++stats.count[e];
    if (stats.fault != e || calls != (e == multiply ? 37 : e == download ? 3 : 1))
        return;
    stats.injected = true;
    (void)cudaSetDevice(-1); // must not escape the transaction
    throw "injected failure";
}
} // namespace trd_test
bool test_plan(INTEGER) { return true; }
#define TRD_TEST_PROXY
#define TRD_EVENT(event) trd_test::record(trd_test::event)
#define bdsqr_plan test_plan
#define resident instrumented
#include "../../../../../mplapack/optimized/sytrd/host.cpp"
