#pragma once
#include <cstddef>
#include <memory>

namespace mplapack_rotations {
// Host-facing interface: packed, column-major private matrix. A sweep
// consumes the coefficients before returning, not the host matrix.
template<class Scalar, class Element = Scalar> struct Resident {
    virtual ~Resident() = default;
    virtual void upload(const Element *) = 0;
    virtual void sweep(size_t first, size_t width, bool forward, const Scalar *c, const Scalar *s) = 0;
    virtual void drain() = 0;
    virtual void download(Element *) = 0;
};
#if defined(MPLAPACK_BUILD_WITH_DD)
std::unique_ptr<Resident<dd_real>> make_dd(size_t rows, size_t cols);
#endif
}
