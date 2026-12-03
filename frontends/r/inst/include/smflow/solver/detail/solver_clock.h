#ifndef SMFLOW_SOLVER_DETAIL_SOLVER_CLOCK_H
#define SMFLOW_SOLVER_DETAIL_SOLVER_CLOCK_H

#include <chrono>

namespace smflow::detail {

inline double wall_time() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

}  // namespace smflow::detail

#endif  // SMFLOW_SOLVER_DETAIL_SOLVER_CLOCK_H
