#pragma once
#include <cuda_runtime.h>
#include <climits>
#include <cstdint>
#include <vector>
#include <type_traits>
#include <stdexcept>
#include "resident_rotations.h"
#include "rotation_ring.cuh"
#include "eigen_cuda_policy.h"
#include <atomic>

#include <unistd.h>
namespace mplapack_eigen_cuda {
static std::atomic<size_t> staged{0};
static constexpr size_t cap = size_t(2) << 30;

Attempt::Attempt() : clean(cudaPeekAtLastError() == cudaSuccess) {}
Attempt::~Attempt() {
    if (held) staged.fetch_sub(held);
    // Outlive all streams and buffers, including on exceptional decline.
    if (clean) (void)cudaGetLastError();
}

static bool device_available() {
    // Visibility is fixed once the runtime initializes. Cache absence, not
    // transient errors; device selection and memory checks remain per call.
    static std::atomic<int> visible{-1};
    int count = visible.load(std::memory_order_relaxed);
    if (count < 0) {
        auto status = cudaGetDeviceCount(&count);
        if (status == cudaErrorNoDevice || status == cudaErrorInsufficientDriver) count = 0;
        else if (status != cudaSuccess) return false;
        visible.store(count, std::memory_order_relaxed);
    }
    return count > 0;
}

bool Attempt::reserve(size_t host, size_t device) {
    if (!clean || host > cap || !device_available()) return false;
    size_t avail, total;
    if (device && (cudaMemGetInfo(&avail, &total) != cudaSuccess || device > avail - avail/8)) return false;
    const long pages = sysconf(_SC_AVPHYS_PAGES), page = sysconf(_SC_PAGESIZE);
    if (pages > 0 && page > 0 && size_t(pages) <= SIZE_MAX / page && host > size_t(pages)*page/2) return false;
    size_t used = staged.load();
    do {
        if (used > cap - host) return false;
    } while (!staged.compare_exchange_weak(used, used + host));
    held = host;
    return true;
}

bool Attempt::rotations(size_t n, size_t element, size_t vt, size_t u, size_t c) {
    // As for MPFR BDSQR, charge all live operands before staging. Bound
    // D/E/work and replay growth; largest packet is two qd4 and a flag.
    constexpr size_t linear = 512, packet = 72;
    if (!n || n > cap / linear) return false;
    size_t host = n * linear, device = 0;
    auto charge = [&](size_t lanes, size_t copies) {
        if (!lanes) return true;
        if (n > (cap-host) / (8*packet)) return false;
        host += n*8*packet;
        if (lanes > (cap-host) / copies / element / n) return false;
        host += lanes*n*element*copies;
        device += lanes*n*element + n*packet; // bounded by host
        return true;
    };
    return charge(vt,3) && charge(u,2) && charge(c,3) && reserve(host,device);
}
}

namespace mplapack_rotations {
namespace {
template<class F> struct Pair { F c, s; };
// qd::comparison_difference additionally renormalizes before testing zero.
// Evaluate that predicate once per pair with the actual host operators.
template<> struct Pair<mplapack_gemm::qd4> {
    mplapack_gemm::qd4 c, s;
    int active;
};

// Carry the one element shared with the next pair. An identity advances
// the carry too, without even adding zero (signed zeros matter).
template<bool Forward, class Ops, class F = typename Ops::F>
__global__ void rotate_rows(F *z, size_t rows, size_t count, const Pair<F> *packet) {
    const size_t row = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (row >= rows) return;
    z += row;
    F carry = z[Forward ? 0 : count * rows];
    for (size_t k = 0; k < count; ++k) {
        const size_t j = Forward ? k : count - 1 - k;
        F x = Forward ? carry : z[j * rows];
        F y = Forward ? z[(j + 1) * rows] : carry;
        const F c = packet[j].c, s = packet[j].s;
        bool active;
        if constexpr (std::is_same_v<F, mplapack_gemm::qd4>) active = packet[j].active;
        else active = !Ops::eq(c, Ops::from_d(1)) || !Ops::eq(s, Ops::from_d(0));
        if (active) {
            const F right = Ops::sub(Ops::mul(c, y), Ops::mul(s, x));
            x = Ops::add(Ops::mul(s, y), Ops::mul(c, x));
            y = right;
        }
        z[(Forward ? j : j + 1) * rows] = Forward ? x : y;
        carry = Forward ? y : x;
    }
    z[Forward ? count * rows : 0] = carry;
}

// BLAS ROT differs from LASR even for identity coefficients.
template<class Ops, class F>
__global__ void rotate_adjacent(F *z, size_t rows, F c, F s) {
    const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= rows) return;
    const F x = z[i], y = z[i + rows];
    const F t = Ops::add(Ops::mul(c, x), Ops::mul(s, y));
    z[i + rows] = Ops::sub(Ops::mul(c, y), Ops::mul(s, x));
    z[i] = t;
}

// Real * complex copies the complex operand and calls component *= real.
// dd_real::operator*= is NOT dd_real::bf_mul (nor dd_sloppy_mul).
template<class Ops> struct ComponentOps : Ops {
    using F = typename Ops::F;
    static __device__ F mul(const F &c, const F &x) {
        if constexpr (std::is_same_v<Ops, mplapack_gemm::dd_ops>) {
            double err;
            double p = mplapack_gemm::two_prod(x.x[0], c.x[0], err);
            err += c.x[1] * x.x[0] + c.x[0] * x.x[1];
            F out;
            out.x[0] = mplapack_gemm::quick_two_sum(p, err, out.x[1]);
            return out;
        } else {
            return Ops::mul(x, c);
        }
    }
};

template<class Base, class Host, class Element> class ExpansionRows final : public Resident<Host, Element> {
    static constexpr bool complex_z = !std::is_same_v<Host, Element>;
    using Ops = std::conditional_t<complex_z, ComponentOps<Base>, Base>;
    using F = typename Ops::F;
    using Packet = Pair<F>;
    RotationRing<Packet> packets;
    const size_t rows, cols;
    std::vector<F> staging;
    cudaStream_t stream = nullptr;
    F *matrix = nullptr;

    static F pack(const Host &a) {
        F f;
        for (size_t i = 0; i < sizeof(f.x)/sizeof(double); ++i) f.x[i] = a.x[i];
        return f;
    }
public:
    // Each column is a vector of independent real lanes, interleaved for Z complex.
    ExpansionRows(size_t m, size_t n) : rows(complex_z ? 2*m : m), cols(n) {
        if (m > INT_MAX) throw std::length_error("rotation rows");
    }
    ExpansionRows(const ExpansionRows &) = delete;
    ~ExpansionRows() override {
        if (stream) cudaStreamSynchronize(stream);
        if (matrix) cudaFree(matrix);
        if (stream) cudaStreamDestroy(stream);
    }
    void reserve() {
        if (!rows || cols < 2 || rows > SIZE_MAX / cols / sizeof(F) ||
            rows > INT_MAX)
            throw std::length_error("rotation dimensions");
        check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
        check(cudaMalloc(&matrix, rows * cols * sizeof(F)));
        packets.reserve(cols);
    }
    void upload(const Element *a) override {
        packets.init(cols);
        staging.resize(rows * cols);
        for (size_t i = 0; i < staging.size(); ++i) {
            if constexpr (complex_z) staging[i] = pack(i % 2 ? a[i/2].imag() : a[i/2].real());
            else staging[i] = pack(a[i]);
        }
        check(cudaMemcpyAsync(matrix, staging.data(), staging.size() * sizeof(F), cudaMemcpyHostToDevice, stream));
        drain();
    }
    void sweep(size_t first, size_t width, bool forward, const Host *c, const Host *s) override {
        if (width < 2 || width > cols || first > cols - width) throw std::out_of_range("rotation sweep");
        const size_t count = width - 1;
        // Unrecorded events are complete. One stream orders reuse of device.
        Packet *p = packets.acquire();
        for (size_t j = 0; j < count; ++j) {
            if constexpr (std::is_same_v<F, mplapack_gemm::qd4>)
                p[j] = {pack(c[j]), pack(s[j]), c[j] != Host(1.) || s[j] != Host(0.)};
            else p[j] = {pack(c[j]), pack(s[j])};
        }
        Packet *device = packets.submit(count, stream);
        const unsigned blocks = (rows + 31) / 32;
        F *base = matrix + first * rows;
        if (forward) rotate_rows<true, Ops><<<blocks, 32, 0, stream>>>(base, rows, count, device);
        else rotate_rows<false, Ops><<<blocks, 32, 0, stream>>>(base, rows, count, device);
        check(cudaGetLastError());
    }
    void adjacent(size_t first, Host c, Host s) override {
        if (cols < 2 || first > cols - 2) throw std::out_of_range("adjacent rotation");
        rotate_adjacent<Ops><<<(rows + 31) / 32, 32, 0, stream>>>(matrix + first * rows, rows, pack(c), pack(s));
        check(cudaGetLastError());
    }
    void drain() override { check(cudaStreamSynchronize(stream)); }
    void download(Element *a) override {
        check(cudaMemcpyAsync(staging.data(), matrix, staging.size() * sizeof(F), cudaMemcpyDeviceToHost, stream));
        drain();
        for (size_t i = 0; i < staging.size(); ++i) {
            Host v;
            for (size_t q = 0; q < sizeof(staging[i].x)/sizeof(double); ++q) v.x[q] = staging[i].x[q];
            if constexpr (complex_z) (i % 2 ? a[i/2].imag() : a[i/2].real()) = v;
            else a[i] = v;
        }
    }
};
}

template<class Scalar> struct RotationOps;
template<class Scalar, class Element>
std::unique_ptr<Resident<Scalar, Element>> make_rows(size_t rows, size_t cols) {
    auto result = std::make_unique<ExpansionRows<typename RotationOps<Scalar>::type, Scalar, Element>>(rows, cols);
    result->reserve();
    return result;
}
}
