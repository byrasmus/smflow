// Column-major scatter, post-horizon masking, and finiteness validation for
// heterogeneous portfolio outputs across buckets.

#ifndef SMFLOW_DETAIL_PORTFOLIO_ASSEMBLE_H
#define SMFLOW_DETAIL_PORTFOLIO_ASSEMBLE_H

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>
#include <vector>

#include "../../error.h"
#include "../../parallel.h"

namespace smflow {
namespace portfolio {

// One bucket's contribution to an assembled column-major probability array
// [t_max, n, s_all, kr_max] (with s_all = 1, kr_max = 1 for 2D point-mass
// matrices, and kr_max = 1 for 3D occupancy/density_marginal/tail arrays).
// `data` may be nullptr when the bucket does not contain the target state
// (e.g. a point-mass state absent from that bucket); in-horizon cells are then
// zero-filled and post-horizon cells remain `na_sentinel`.
struct ProbabilityBucketView {
  const double* data = nullptr;    // [r_bk, count, s_bk, kr_bk] column-major, or nullptr
  const int* indices = nullptr;    // 0-based global individual indices (length count)
  int count = 0;                   // individuals in this bucket
  int r_bk = 0;                    // recorded rows in `data` (<= t_max)
  const int* state_map = nullptr;  // 0-based global state index for each local state (length s_bk)
  int s_bk = 0;                    // states in `data` (1 for 2D)
  int kr_bk = 1;                   // duration cells in `data` (1 for 2D/3D)
};

// One bucket's contribution to a streamed [r_max, n] or terminal [n] cashflow
// array. `data` may be nullptr when an unreachable component is absent from the
// bucket; those entries remain 0.0.
struct CashflowBucketView {
  const double* data = nullptr;  // [r_bk, count] or [count] column-major, or nullptr
  const int* indices = nullptr;  // 0-based global individual indices (length count)
  int count = 0;
  int r_bk = 0;  // recorded intervals in `data` (ignored for 1D terminal)
};

// Assemble bucket probability arrays into column-major `out` of shape
// [t_max, n, s_all, kr_max], zero-filling unreachable states and cells >= kr_bk
// within each individual's horizon `mv = min(t_max, n_steps[i] / rec_every + 1)`,
// setting post-horizon cells `[mv, t_max)` to `na_sentinel`, and validating that
// every in-horizon cell written from bucket data is finite.
// Returns true if all in-horizon values are finite; false otherwise.
inline bool assemble_probability_cm(const std::vector<ProbabilityBucketView>& buckets,
                                    const int* n_steps, int n, int rec_every, int t_max, int s_all,
                                    int kr_max, double na_sentinel, double* out) {
  if (n < 0 || t_max < 1 || s_all < 1 || kr_max < 1 || rec_every < 1) {
    fail("internal: invalid portfolio probability assembly dimensions");
  }
  const std::size_t t_u = static_cast<std::size_t>(t_max);
  const std::size_t n_u = static_cast<std::size_t>(n);
  const std::size_t s_u = static_cast<std::size_t>(s_all);
  const std::size_t k_u = static_cast<std::size_t>(kr_max);
  const std::size_t total = t_u * n_u * s_u * k_u;
  const auto recorded_rows = [=](int individual) {
    // Clamp the interval count before adding the row for time zero.
    return std::min(n_steps[individual] / rec_every, t_max - 1) + 1;
  };
  const int max_t = std::max(1, smflow::threading::max_threads());
  if (max_t > 1 && total >= 65536u) {
    smflow::threading::for_static(max_t, total, [&](int, std::size_t beg, std::size_t end) {
      std::fill(out + beg, out + end, na_sentinel);
    });
  } else {
    std::fill(out, out + total, na_sentinel);
  }

  // Validate all bucket metadata and global indices up front (no exceptions inside parallel regions).
  for (const auto& bk : buckets) {
    if (bk.count < 0)
      fail("internal: negative bucket individual count");
    if (bk.count == 0)
      continue;
    if (bk.indices == nullptr)
      fail("internal: missing bucket indices");
    if (bk.data != nullptr) {
      if (bk.r_bk < 0 || bk.r_bk > t_max || bk.s_bk < 0 || bk.s_bk > s_all || bk.kr_bk < 0 ||
          bk.kr_bk > kr_max) {
        fail("internal: bucket probability dimensions out of bounds");
      }
      if (bk.s_bk > 0 && bk.state_map == nullptr && s_all > 1) {
        fail("internal: missing bucket state map");
      }
      for (int ls = 0; ls < bk.s_bk; ++ls) {
        const int gs = bk.state_map != nullptr ? bk.state_map[ls] : ls;
        if (gs < 0 || gs >= s_all)
          fail("internal: bucket state index out of bounds");
      }
    }
    for (int m = 0; m < bk.count; ++m) {
      const int gi = bk.indices[m];
      if (gi < 0 || gi >= n)
        fail("internal: bucket individual index out of bounds");
    }
  }

  std::atomic<bool> all_ok{true};
  auto process_bucket = [&](const ProbabilityBucketView& bk) {
    if (bk.count == 0)
      return;
    const bool has_data = (bk.data != nullptr);
    std::vector<char> state_present(s_u, 0);
    if (has_data) {
      for (int ls = 0; ls < bk.s_bk; ++ls) {
        const int gs = bk.state_map != nullptr ? bk.state_map[ls] : ls;
        state_present[static_cast<std::size_t>(gs)] = 1;
      }
    }
    const std::size_t r_bk_u = static_cast<std::size_t>(bk.r_bk);
    const std::size_t cnt_u = static_cast<std::size_t>(bk.count);
    const std::size_t s_bk_u = static_cast<std::size_t>(bk.s_bk);
    bool local_ok = true;

    if (has_data) {
      for (int lk = 0; lk < bk.kr_bk; ++lk) {
        const std::size_t dst_k_base = static_cast<std::size_t>(lk) * s_u * n_u * t_u;
        const std::size_t src_k_base = static_cast<std::size_t>(lk) * s_bk_u * cnt_u * r_bk_u;
        for (int ls = 0; ls < bk.s_bk; ++ls) {
          const int gs = bk.state_map != nullptr ? bk.state_map[ls] : ls;
          const std::size_t dst_s_base = dst_k_base + static_cast<std::size_t>(gs) * n_u * t_u;
          const std::size_t src_s_base = src_k_base + static_cast<std::size_t>(ls) * cnt_u * r_bk_u;
          for (int m = 0; m < bk.count; ++m) {
            const int gi = bk.indices[m];
            const int mv = recorded_rows(gi);
            const int copy_rows = std::min(bk.r_bk, mv);
            double* dst = out + dst_s_base + static_cast<std::size_t>(gi) * t_u;
            const double* src = bk.data + src_s_base + static_cast<std::size_t>(m) * r_bk_u;
            double sum = 0.0;
            for (int r = 0; r < copy_rows; ++r) {
              const double v = src[r];
              dst[r] = v;
              sum += v;
            }
            if (!std::isfinite(sum)) {
              for (int r = 0; r < copy_rows; ++r) {
                if (!std::isfinite(dst[r])) {
                  local_ok = false;
                  break;
                }
              }
            }
            if (copy_rows < mv) {
              local_ok = false;
            }
          }
        }
      }
    }

    const int covered_k = has_data ? bk.kr_bk : 0;
    for (int lk = 0; lk < kr_max; ++lk) {
      const bool cell_uncovered = (lk >= covered_k);
      const std::size_t dst_k_base = static_cast<std::size_t>(lk) * s_u * n_u * t_u;
      for (int gs = 0; gs < s_all; ++gs) {
        if (!cell_uncovered && state_present[static_cast<std::size_t>(gs)])
          continue;
        const std::size_t dst_s_base = dst_k_base + static_cast<std::size_t>(gs) * n_u * t_u;
        for (int m = 0; m < bk.count; ++m) {
          const int gi = bk.indices[m];
          const int mv = recorded_rows(gi);
          double* dst = out + dst_s_base + static_cast<std::size_t>(gi) * t_u;
          std::fill(dst, dst + mv, 0.0);
        }
      }
    }
    if (!local_ok) {
      all_ok.store(false, std::memory_order_relaxed);
    }
  };

  if (max_t > 1 && buckets.size() >= 2u && total >= 65536u) {
    const int team = std::min(max_t, static_cast<int>(buckets.size()));
    smflow::threading::for_static(team, buckets.size(), [&](int, std::size_t beg, std::size_t end) {
      for (std::size_t bi = beg; bi < end; ++bi) {
        process_bucket(buckets[bi]);
      }
    });
  } else {
    for (const auto& bk : buckets) {
      process_bucket(bk);
    }
  }
  return all_ok.load(std::memory_order_relaxed);
}

// Assemble bucket streamed cashflow matrices [r_bk, count] into zero-initialized
// column-major `out` of shape [r_max, n]. Returns true if all copied values are
// finite.
inline bool assemble_cashflow_2d_cm(const std::vector<CashflowBucketView>& buckets, int r_max,
                                    int n, double* out) {
  if (r_max < 0 || n < 0)
    fail("internal: invalid portfolio cashflow dimensions");
  const std::size_t r_u = static_cast<std::size_t>(r_max);
  const std::size_t n_u = static_cast<std::size_t>(n);
  const std::size_t total = r_u * n_u;
  const int max_t = std::max(1, smflow::threading::max_threads());
  if (max_t > 1 && total >= 65536u) {
    smflow::threading::for_static(max_t, total, [&](int, std::size_t beg, std::size_t end) {
      std::fill(out + beg, out + end, 0.0);
    });
  } else {
    std::fill(out, out + total, 0.0);
  }
  for (const auto& bk : buckets) {
    if (bk.count == 0 || bk.data == nullptr)
      continue;
    if (bk.count < 0 || bk.r_bk < 0 || bk.r_bk > r_max || bk.indices == nullptr) {
      fail("internal: invalid cashflow bucket view");
    }
    for (int m = 0; m < bk.count; ++m) {
      const int gi = bk.indices[m];
      if (gi < 0 || gi >= n)
        fail("internal: bucket individual index out of bounds");
    }
  }
  std::atomic<bool> all_ok{true};
  auto process_bk = [&](const CashflowBucketView& bk) {
    if (bk.count == 0 || bk.data == nullptr)
      return;
    const std::size_t r_bk_u = static_cast<std::size_t>(bk.r_bk);
    bool local_ok = true;
    for (int m = 0; m < bk.count; ++m) {
      const int gi = bk.indices[m];
      double* dst = out + static_cast<std::size_t>(gi) * r_u;
      const double* src = bk.data + static_cast<std::size_t>(m) * r_bk_u;
      double sum = 0.0;
      for (int r = 0; r < bk.r_bk; ++r) {
        const double v = src[r];
        dst[r] = v;
        sum += v;
      }
      if (!std::isfinite(sum)) {
        for (int r = 0; r < bk.r_bk; ++r) {
          if (!std::isfinite(dst[r])) {
            local_ok = false;
            break;
          }
        }
      }
    }
    if (!local_ok)
      all_ok.store(false, std::memory_order_relaxed);
  };
  if (max_t > 1 && buckets.size() >= 2u && total >= 65536u) {
    const int team = std::min(max_t, static_cast<int>(buckets.size()));
    smflow::threading::for_static(team, buckets.size(), [&](int, std::size_t beg, std::size_t end) {
      for (std::size_t bi = beg; bi < end; ++bi)
        process_bk(buckets[bi]);
    });
  } else {
    for (const auto& bk : buckets)
      process_bk(bk);
  }
  return all_ok.load(std::memory_order_relaxed);
}

// Assemble bucket terminal cashflow vectors [count] into zero-initialized `out`
// of length `n`. Returns true if all copied values are finite.
inline bool assemble_cashflow_1d_cm(const std::vector<CashflowBucketView>& buckets, int n,
                                    double* out) {
  if (n < 0)
    fail("internal: invalid portfolio cashflow length");
  std::fill(out, out + static_cast<std::size_t>(n), 0.0);
  bool all_ok = true;
  for (const auto& bk : buckets) {
    if (bk.count == 0 || bk.data == nullptr)
      continue;
    if (bk.count < 0 || bk.indices == nullptr)
      fail("internal: invalid cashflow bucket view");
    double sum = 0.0;
    for (int m = 0; m < bk.count; ++m) {
      const int gi = bk.indices[m];
      if (gi < 0 || gi >= n)
        fail("internal: bucket individual index out of bounds");
      const double v = bk.data[m];
      out[gi] = v;
      sum += v;
    }
    if (!std::isfinite(sum)) {
      for (int m = 0; m < bk.count; ++m) {
        if (!std::isfinite(bk.data[m])) {
          all_ok = false;
          break;
        }
      }
    }
  }
  return all_ok;
}

}  // namespace portfolio
}  // namespace smflow

#endif  // SMFLOW_DETAIL_PORTFOLIO_ASSEMBLE_H
