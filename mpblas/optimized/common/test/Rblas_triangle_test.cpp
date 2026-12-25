// A discarded scratch result can hide even a signaling NaN. Put each column's
// unstored entries on an inaccessible page instead, including a unit diagonal.
#include <mpblas.h>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>
#include <new>
#if defined(__unix__) || defined(__APPLE__)
#include <sys/mman.h>
#include <unistd.h>
#endif

#if defined(MAP_ANONYMOUS)
template <class T, int n> struct triangle {
    const size_t page = sysconf(_SC_PAGESIZE);
    const size_t bytes = 2 * n * page;
    const int ld = 2 * page / sizeof(T) - 1;
    char *base;
    T *a;

    triangle(bool upper, bool unit = false)
    {
        base = static_cast<char *>(mmap(nullptr, bytes, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0));
        if (base == MAP_FAILED) {
            perror("mmap");
            exit(1);
        }
        // With ld one short of two pages, each diagonal lies at the same
        // offset relative to the boundary between its two pages.
        // The diagonal is just before the boundary for stored upper or
        // implicit lower, and just after it for the other two cases.
        a = reinterpret_cast<T *>(base + page) - (upper != unit);
        for (int j = 0; j < n; ++j) {
            if (mprotect(base + (2 * j + !upper) * page, page, PROT_READ | PROT_WRITE)) {
                perror("mprotect");
                exit(1);
            }
            for (int i = 0; i < n; ++i)
                if (i == j ? !unit : (upper ? i < j : i > j))
                    new (a + i + j * ld) T(1.0);
        }
    }
    ~triangle() { munmap(base, bytes); }
};

template <int n, int k> void check()
{
    REAL r[n * k];
    COMPLEX z[n * k];
    for (int i = 0; i < n * k; ++i) {
        r[i] = 0.25;
        z[i] = COMPLEX(0.25, 0.5);
    }
    for (auto u : {"U", "L"}) {
        const bool upper = *u == 'U';
        triangle<REAL, n> c(upper), t(upper, true);
        triangle<COMPLEX, n> h(upper), q(upper, true);
        for (auto tr : {"N", "T"}) {
            const int ld = *tr == 'N' ? n : k;
            Rsyr2k(u, tr, n, k, 1., r, ld, r, ld, 1., c.a, c.ld);
            Rsyrk(u, tr, n, k, 1., r, ld, 1., c.a, c.ld);
            Csyr2k(u, tr, n, k, 1., z, ld, z, ld, 1., h.a, h.ld);
            Csyrk(u, tr, n, k, 1., z, ld, 1., h.a, h.ld);
        }
        for (auto tr : {"N", "C"}) {
            const int ld = *tr == 'N' ? n : k;
            Cher2k(u, tr, n, k, 1., z, ld, z, ld, 1., h.a, h.ld);
            Cherk(u, tr, n, k, 1., z, ld, 1., h.a, h.ld);
        }
        for (auto s : {"L", "R"}) {
            const int rows = *s == 'L' ? n : k;
            const int cols = *s == 'L' ? k : n;
            REAL rout[n * k] = {};
            COMPLEX out[n * k] = {};
            Rsymm(s, u, rows, cols, 1., c.a, c.ld, r, rows, 0., rout, rows);
            Csymm(s, u, rows, cols, 1., h.a, h.ld, z, rows, 0., out, rows);
            Chemm(s, u, rows, cols, 1., h.a, h.ld, z, rows, 0., out, rows);
            for (auto tr : {"N", "T", "C"}) {
                Rtrmm(s, u, tr, "U", rows, cols, 1., t.a, t.ld, r, rows);
                Rtrsm(s, u, tr, "U", rows, cols, 1., t.a, t.ld, r, rows);
                Ctrmm(s, u, tr, "U", rows, cols, 1., q.a, q.ld, z, rows);
                Ctrsm(s, u, tr, "U", rows, cols, 1., q.a, q.ld, z, rows);
            }
        }
    }
}

int main()
{
    setenv("MPLAPACK_BLAS_BLOCK", "2", 1);
    setenv("MPLAPACK_BLAS_BLOCK_MIN", "1", 1);
    setenv("MPLAPACK_BLAS_OMP_MIN", "1", 1);
    check<9, 9>();
    check<129, 3>();
}
#else
int main()
{
    puts("Skipping triangle guards: no anonymous mmap");
    return 77;
}
#endif
