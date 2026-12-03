// Size limit and eviction order for cached compiled modules.

#ifndef SMFLOW_DETAIL_COMPILED_MODULE_CACHE_H
#define SMFLOW_DETAIL_COMPILED_MODULE_CACHE_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace smflow {
namespace cache {

constexpr std::size_t kSessionModuleCount = 64;
constexpr double kSessionModuleBytes = 64.0 * 1024 * 1024;

// Keep the newest insertions within both limits. A borrowed symbol can still
// keep its module alive after the session index drops its reference.
inline std::size_t retained_module_count(const double* costs, std::size_t count,
                                         std::size_t entry_limit = kSessionModuleCount,
                                         double byte_limit = kSessionModuleBytes) {
  const std::size_t limit = std::min(count, entry_limit);
  std::size_t kept = 0;
  double remaining = byte_limit;
  while (kept < limit) {
    const double cost = costs[count - kept - 1];
    if (!(cost >= 0.0 && cost <= remaining))
      break;
    remaining -= cost;
    ++kept;
  }
  return kept;
}

// The caller collects metadata and removes files using its own filesystem and
// loaded-module registry. A failed or refused removal keeps the occupied bytes.
template <class Remove>
void prune_compiled_modules(const double* sizes, const double* modified, std::size_t count,
                            double byte_limit, Remove remove) {
  double occupied = 0.0;
  for (std::size_t index = 0; index < count; ++index) {
    if (std::isfinite(sizes[index]) && sizes[index] >= 0.0) {
      occupied += sizes[index];
    }
  }
  if (occupied <= byte_limit) {
    return;
  }

  std::vector<std::size_t> candidates;
  candidates.reserve(count);
  for (std::size_t index = 0; index < count; ++index) {
    if (std::isfinite(sizes[index]) && sizes[index] >= 0.0) {
      candidates.push_back(index);
    }
  }
  std::stable_sort(candidates.begin(), candidates.end(), [&](std::size_t left, std::size_t right) {
    if (std::isnan(modified[right])) {
      return !std::isnan(modified[left]);
    }
    return modified[left] < modified[right];
  });
  const double target = byte_limit * 0.75;
  for (std::size_t index : candidates) {
    if (occupied <= target) {
      return;
    }
    if (remove(index)) {
      occupied -= sizes[index];
    }
  }
}

}  // namespace cache
}  // namespace smflow

#endif  // SMFLOW_DETAIL_COMPILED_MODULE_CACHE_H
