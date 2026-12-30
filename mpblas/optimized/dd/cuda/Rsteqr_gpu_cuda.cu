#define MPLAPACK_BUILD_WITH_DD 1
#include <qd/dd_complex.h>
#include "../../common/Rgemm_cuda_ops_common.h"
#include "../../../../mplapack/optimized/common/resident_rotations.cuh"

namespace mplapack_rotations {
template<> struct RotationOps<dd_real> { using type = mplapack_gemm::dd_ops; };
template std::unique_ptr<Resident<dd_real>> make_rows<dd_real, dd_real>(size_t, size_t, size_t);
template std::unique_ptr<Resident<dd_real, dd_complex>> make_rows<dd_real, dd_complex>(size_t, size_t, size_t);
}
