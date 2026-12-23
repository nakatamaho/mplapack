#pragma once
#include <cstddef>
#include <memory>
#include <stdexcept>

namespace mplapack_rotations {
// Host-facing interface: packed, column-major private matrix. A sweep
// consumes the coefficients before returning, not the host matrix.
template<class Scalar, class Element = Scalar> struct Resident {
    virtual ~Resident() = default;
    virtual void upload(const Element *) = 0;
    virtual void sweep(size_t first, size_t width, bool forward, const Scalar *c, const Scalar *s) = 0;
    virtual void adjacent(size_t, Scalar, Scalar) {
        throw std::logic_error("adjacent rotations unsupported");
    }
    virtual void drain() = 0;
    virtual void download(Element *) = 0;
};
template<class Scalar, class Element>
std::unique_ptr<Resident<Scalar, Element>> make_rows(size_t rows, size_t cols);
}
