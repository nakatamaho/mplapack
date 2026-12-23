#pragma once
// No QD headers required on the nvcc side. All pointers are private shadows.
namespace mplapack_qr {
struct phases {
    double panel = 0, triangular = 0, upload = 0, apply = 0, download = 0, tail = 0;
};
struct job {
    long m, n, b, split;
    bool form, verbose;
    void *matrix, *t, *context;
    bool (*host)(job &, long, bool);
    phases times;
};
bool fits(long, long, long) __attribute__((visibility("hidden")));
bool resident(job &) __attribute__((visibility("hidden")));
}
