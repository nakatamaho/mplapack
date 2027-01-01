#pragma once
#include <cstddef>
#include <cstdint>
#include <limits>

namespace mpfr_org {
// Positive dimensions, m <= ld. Bound even the padded matrix for signed
// host indexing, but exclude trailing padding from the overlap check.
template<class I> constexpr size_t span(I m, I n, I ld, size_t bytes) {
    if (ld > std::numeric_limits<I>::max()/n || uintmax_t(ld) > PTRDIFF_MAX/bytes/n) return 0;
    return ((size_t(n)-1)*size_t(ld)+size_t(m))*bytes;
}
} // namespace mpfr_org
