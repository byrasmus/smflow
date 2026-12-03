// smflow GPU runner: hardware-adaptive execution, program caching, VRAM
// chunking, and transparent CPU fallback.
//
// Executes any whole-horizon smflow::Solver via the optimal backend for the
// current host and GPU hardware:
//   * queries available OpenCL devices (zero build-time GPU SDK);
//   * chooses CPU vs GPU 1D (coalesced SoA) vs GPU 2D Cooperative (shared
//     memory duration reduction) using planner.h + driver kernel info;
//   * caches OpenCL contexts, command queues, and compiled binaries;
//   * chunks large portfolios automatically to fit within VRAM ceilings;
//   * falls back cleanly to smflow::solve_whole() on any GPU/driver error.

#ifndef SMFLOW_GPU_RUNNER_H
#define SMFLOW_GPU_RUNNER_H

#include "detail/runner_probe_device.h"
#include "detail/runner_solve.h"

#endif  // SMFLOW_GPU_RUNNER_H
