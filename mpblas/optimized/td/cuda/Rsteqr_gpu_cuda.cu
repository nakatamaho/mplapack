#define MPLAPACK_BUILD_WITH_TD 1
#include <qd/td_complex.h>
#include "../../common/Rgemm_cuda_ops_common.h"
#include "../../../../mplapack/optimized/common/resident_rotations.cuh"

namespace mplapack_rotations {
template<> struct RotationOps<td_real> { using type = mplapack_gemm::td_ops; };
template std::unique_ptr<Resident<td_real>> make_rows<td_real, td_real>(size_t, size_t, size_t);
template std::unique_ptr<Resident<td_real, td_complex>> make_rows<td_real, td_complex>(size_t, size_t, size_t);
}
