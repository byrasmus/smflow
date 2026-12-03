// Workload and device plans with a calibration cache.

#ifndef SMFLOW_GPU_DETAIL_PLANNER_TYPES_H
#define SMFLOW_GPU_DETAIL_PLANNER_TYPES_H

#include <smflow/gpu/detail/kernel_contract.h>
#include <smflow/parallel.h>
#include <smflow/plugin.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <mutex>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "../device.h"

namespace smflow {
namespace gpu {

enum class DevicePreference {
  Auto,  // choose fastest backend for this hardware and workload
  Cpu,   // force CPU engine
  Gpu    // force GPU when an FP64 device and compatible model are available
};

inline const char* launch_mode_label(LaunchMode m) {
  switch (m) {
    case LaunchMode::Cpu:
      return "cpu";
    case LaunchMode::Gpu1D:
      return "gpu-1d";
    case LaunchMode::Gpu2DCoop:
      return "gpu-2d-coop";
    case LaunchMode::GpuCohort:
      return "gpu-cohort";
  }
  return "cpu";
}

// Parse a persisted GPU launch mode label ("gpu-1d", "gpu-2d-coop",
// "gpu-cohort"). Unrecognized labels default to LaunchMode::Gpu1D.
inline LaunchMode parse_gpu_launch_mode(std::string_view label) {
  if (label == "gpu-2d-coop") {
    return LaunchMode::Gpu2DCoop;
  }
  if (label == "gpu-cohort") {
    return LaunchMode::GpuCohort;
  }
  return LaunchMode::Gpu1D;
}

namespace detail {

struct CpuVectorization {
  const char* label;
  int lanes;
};

inline CpuVectorization cpu_vectorization() {
#if SM_X86_AVX512_DISPATCH
  if (smflow::detail::cpu_has_avx512()) {
    return {"AVX-512", 8};
  }
#endif
#if SM_X86_DISPATCH
  if (smflow::detail::cpu_has_avx2_fma()) {
    return {"AVX2+FMA", 4};
  }
#endif
#if !SM_HAVE_SIMD
  return {"portable", 1};
#elif defined(__AVX512F__)
  return {"AVX-512", 8};
#elif defined(__AVX2__) && defined(__FMA__)
  return {"AVX2+FMA", 4};
#elif defined(__AVX2__)
  return {"AVX2", 4};
#elif defined(__AVX__)
  return {"AVX", 4};
#elif defined(__aarch64__) || defined(_M_ARM64)
  return {"NEON", 2};
#elif defined(__SSE2__) || defined(_M_X64)
  return {"SSE2", 2};
#else
  return {"portable", 1};
#endif
}

}  // namespace detail

inline const char* cpu_isa_label() {
  return detail::cpu_vectorization().label;
}

struct HostInfo {
  int cpu_threads = 1;
  int simd_doubles = 2;
  double est_cpu_fp64_gflops = 10.0;
};

inline HostInfo probe_host(int requested_threads = 0) {
  HostInfo h;
  const int available = threading::max_threads();
  h.cpu_threads = requested_threads > 0 ? std::min(requested_threads, available) : available;
  h.simd_doubles = detail::cpu_vectorization().lanes;

  // Conservative effective FP64 GFLOP/s per hardware thread (accounting for
  // transcendentals, memory bandwidth, and HT scaling above physical cores).
  const double effective_cores = (h.cpu_threads <= 8)
                                     ? static_cast<double>(h.cpu_threads)
                                     : 8.0 + 0.65 * static_cast<double>(h.cpu_threads - 8);
  h.est_cpu_fp64_gflops = effective_cores * static_cast<double>(h.simd_doubles) * 3.5;
  return h;
}

struct ExecutionPlan {
  LaunchMode mode = LaunchMode::Cpu;
  Precision precision = Precision::Float64;
  int device_index = -1;
  int chunk_B = 0;
  std::size_t local_size = 64;
  double predicted_cpu_ms = 0.0;
  double predicted_gpu_ms = 0.0;
  std::string reason;
};

struct CalibrationEntry {
  double cpu_ms = 0.0;
  double gpu_ms = 0.0;
  LaunchMode best_gpu_mode = LaunchMode::Gpu1D;
  bool has_cpu = false;
  bool has_gpu = false;
};

struct CalibrationRecord {
  std::string key;
  CalibrationEntry entry;
};

class PlanCache {
 public:
  static constexpr std::size_t kMaxEntries = 256u;

  static std::string make_key(const std::string& device_fp, std::uint64_t struct_hash, int B, int N,
                              int Kr, Precision prec = Precision::Float64) {
    auto bucket = [](int v) -> int {
      if (v <= 16)
        return 16;
      int b = 16;
      while (b < v && b < (1 << 24))
        b <<= 1;
      return b;
    };
    const char* ptag = (prec == Precision::Float32) ? "f32#"
                       : (prec == Precision::Mixed) ? "mix#"
                                                    : "f64#";
    return device_fp + "#" + std::string(ptag) + std::to_string(struct_hash) + "#B" +
           std::to_string(bucket(B)) + "#N" + std::to_string(bucket(N)) + "#K" +
           std::to_string(bucket(Kr));
  }

  bool lookup(const std::string& key, CalibrationEntry& out) const {
    std::lock_guard<std::mutex> lock(mu_);
    const auto it = map_.find(key);
    if (it == map_.end())
      return false;
    out = it->second;
    return true;
  }

  void record_cpu(const std::string& key, double ms) {
    std::lock_guard<std::mutex> lock(mu_);
    CalibrationEntry& e = entry_for_measurement(key);
    if (!e.has_cpu) {
      ++revision_;
    }
    e.cpu_ms = e.has_cpu ? (0.5 * e.cpu_ms + 0.5 * ms) : ms;
    e.has_cpu = true;
  }

  void record_gpu(const std::string& key, LaunchMode mode, double ms) {
    std::lock_guard<std::mutex> lock(mu_);
    CalibrationEntry& e = entry_for_measurement(key);
    if (!e.has_gpu || ms < e.gpu_ms) {
      if (!e.has_gpu || mode != e.best_gpu_mode) {
        ++revision_;
      }
      e.gpu_ms = ms;
      e.best_gpu_mode = mode;
      e.has_gpu = true;
    }
  }

  std::size_t size() const {
    std::lock_guard<std::mutex> lock(mu_);
    return map_.size();
  }

  // A new backend measurement or a different winning GPU layout warrants a
  // disk snapshot. Timing refinements for the same backend stay in memory.
  std::uint64_t revision() const {
    std::lock_guard<std::mutex> lock(mu_);
    return revision_;
  }

  std::vector<CalibrationRecord> export_all() const {
    std::uint64_t revision;
    return export_snapshot(revision);
  }

  std::vector<CalibrationRecord> export_snapshot(std::uint64_t& revision) const {
    std::lock_guard<std::mutex> lock(mu_);
    std::vector<CalibrationRecord> out;
    out.reserve(map_.size());
    for (const auto& kv : map_)
      out.push_back({kv.first, kv.second});
    revision = revision_;
    return out;
  }

  void import_all(const std::vector<CalibrationRecord>& recs) {
    std::lock_guard<std::mutex> lock(mu_);
    for (const auto& r : recs) {
      if (map_.find(r.key) == map_.end() && map_.size() >= kMaxEntries)
        break;
      map_[r.key] = r.entry;
    }
  }

  void clear() {
    std::lock_guard<std::mutex> lock(mu_);
    map_.clear();
  }

 private:
  CalibrationEntry& entry_for_measurement(const std::string& key) {
    const auto [entry, inserted] = map_.try_emplace(key);
    if (inserted && map_.size() > kMaxEntries) {
      auto victim = map_.begin();
      if (victim == entry) {
        ++victim;
      }
      map_.erase(victim);
    }
    return entry->second;
  }

  mutable std::mutex mu_;
  std::unordered_map<std::string, CalibrationEntry> map_;
  std::uint64_t revision_ = 0;
};

inline PlanCache& global_plan_cache() {
  static PlanCache cache;
  return cache;
}

}  // namespace gpu
}  // namespace smflow

#endif  // SMFLOW_GPU_DETAIL_PLANNER_TYPES_H
