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
int main() {}
