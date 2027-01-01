#pragma once
#include <mpblas.h>
namespace trd_test {
enum Event { allocation, upload, pending, multiply, update, download, none };
struct Stats {
    int count[none]{};
    Event fault = none;
    bool injected = false;
};
extern Stats stats;
} // namespace trd_test
namespace mpfr_trd {
template <class T> bool instrumented(bool, INTEGER, T *, INTEGER, REAL *, REAL *, T *);
}
