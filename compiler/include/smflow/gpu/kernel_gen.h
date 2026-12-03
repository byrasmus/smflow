// smflow GPU OpenCL C kernel generator (strict IEEE-754 FP64).
//
// Translates any table-based smflow::Solver into specialized OpenCL C source
// containing two entry points:
//   * smflow_solve_1d: 1 work-item per individual, coalesced SoA density layout
//     and single-pass fused hazard/cashflow/survival/shift loop.
//   * smflow_solve_2d: 1 work-group per individual, lanes cooperating across
//     duration cells with ping-pong coalesced density buffers and __local tree
//     reductions.
//
// All numeric values are read from packed read-only buffers so changing data or
// parameters reuses the compiled GPU binary without recompilation.

#ifndef SMFLOW_GPU_KERNEL_GEN_H
#define SMFLOW_GPU_KERNEL_GEN_H

#include "detail/kernel_source.h"

namespace smflow {
namespace gpu {

inline GeneratedKernel generate_opencl_kernel(const smflow::Solver& s, bool emit_2d = false,
                                              const IrRegistry* reg = &global_ir_registry()) {
  return generate_opencl_kernel(s, emit_2d ? LaunchMode::Gpu2DCoop : LaunchMode::Gpu1D,
                                Precision::Float64, reg);
}

// Register a host-specialized XGBoost row function pointer so the OpenCL GPU
// backend recognizes its packed forest parameter block.
inline void register_xgboost_fn(smflow::sm_row_fn fn) {
  detail::register_xgboost_fn(fn);
}

}  // namespace gpu
}  // namespace smflow

#endif  // SMFLOW_GPU_KERNEL_GEN_H
