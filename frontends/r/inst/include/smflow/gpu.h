// smflow GPU umbrella header (optional, zero build-time GPU SDK).
//
// Include this header alongside <smflow/solver.h> to discover OpenCL FP64
// GPUs across vendors (NVIDIA, AMD, Intel, Apple), choose the optimal
// CPU vs GPU execution plan for the current hardware and workload, and
// execute whole-horizon smflow::Solver batches with transparent CPU fallback.

#ifndef SMFLOW_GPU_H
#define SMFLOW_GPU_H

#include <smflow/gpu/ir_opencl.h>
#include <smflow/gpu/kernel_gen.h>

#include "gpu/device.h"
#include "gpu/opencl_loader.h"
#include "gpu/planner.h"
#include "gpu/runner.h"

#endif  // SMFLOW_GPU_H
