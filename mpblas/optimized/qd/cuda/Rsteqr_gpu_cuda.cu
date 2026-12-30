#define MPLAPACK_BUILD_WITH_QD 1
#include <qd/qd_complex.h>
#include "../../common/Rgemm_cuda_ops_common.h"
#include "../../../../mplapack/optimized/common/resident_rotations.cuh"

namespace mplapack_rotations {
template<> struct RotationOps<qd_real> { using type = mplapack_gemm::qd_ops; };
template std::unique_ptr<Resident<qd_real>> make_rows<qd_real, qd_real>(size_t, size_t, size_t);
template std::unique_ptr<Resident<qd_real, qd_complex>> make_rows<qd_real, qd_complex>(size_t, size_t, size_t);
}
