#include "../org_bounds.h"
using mpfr_org::span;
constexpr int32_t ld32 = INT32_MAX/256;
constexpr int64_t ld64 = PTRDIFF_MAX/32/256;
static_assert(span<int32_t>(256,256,ld32,1) == size_t(ld32)*255+256);
static_assert(!span<int32_t>(256,256,ld32+1,1));
static_assert(!span<int32_t>(256,256,9000000,32));
static_assert(span<int64_t>(256,256,ld64,32) == (size_t(ld64)*255+256)*32);
static_assert(!span<int64_t>(256,256,ld64+1,32));
static_assert(!span<int64_t>(256,256,INT64_MAX,32));
// Reduction matrices: padded stride limit and the first overflowing column offset.
template<class I> constexpr bool reduction_bounds() {
    constexpr I n = 257, limit = std::numeric_limits<I>::max();
    return span<I>(n, n, limit/n, 1) && !span<I>(n-1, n, limit/n+1, 1) &&
           !span<I>(n, n, limit/(n-1)+1, 32);
}
static_assert(reduction_bounds<int32_t>() && reduction_bounds<int64_t>());
int main() {}
