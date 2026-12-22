#ifndef MPLAPACK_BUILD_WITH_DD
#define MPLAPACK_BUILD_WITH_DD
#endif
#include <qd/dd_real.h>
#include "../../common/Rgemm_cuda_ops_common.h"
#include "../../../../mplapack/optimized/common/resident_rotations.cuh"

namespace mplapack_rotations {
std::unique_ptr<Resident<dd_real>> make_dd(size_t rows, size_t cols) {
    return std::make_unique<ExpansionRows<mplapack_gemm::dd_ops, dd_real>>(rows, cols);
}
}
