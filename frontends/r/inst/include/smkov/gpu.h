// smkov GPU umbrella header (optional, zero build-time GPU SDK).
//
// Include this header alongside <smkov/solver.h> to discover OpenCL FP64
// GPUs across vendors (NVIDIA, AMD, Intel, Apple), choose the optimal
// CPU vs GPU execution plan for the current hardware and workload, and
// execute whole-horizon smkov::Solver batches with transparent CPU fallback.

#ifndef SMKOV_GPU_H
#define SMKOV_GPU_H

#include <smkov/gpu/ir_opencl.h>
#include <smkov/gpu/kernel_gen.h>

#include "gpu/device.h"
#include "gpu/opencl_loader.h"
#include "gpu/planner.h"
#include "gpu/runner.h"

#endif  // SMKOV_GPU_H
