// Dense model-matrix columns of a general GLM interaction term.
//
// Two-variable terms have structured design blocks (kCatNum, kCatCat,
// kNumNum). A term of three or more variables is materialised once as a
// kDense block: every combination of its parts' columns, with the first part
// varying fastest as in R's model.matrix(). Factor parts are read from their
// 1-based codes and expanded by one-hot coding or their contrast matrix; no
// indicator matrix is built.

#ifndef SMFLOW_DETAIL_GLM_INTERACTION_H
#define SMFLOW_DETAIL_GLM_INTERACTION_H

#include <climits>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "../../error.h"
#include "../../parallel.h"
#include "glm_design.h"

namespace smflow {
namespace glm {

// The persisted design-spec code of a general interaction term. It is not a
// BlockKind: the engine receives the materialised term as a kDense block.
inline constexpr int kInteractionSpecKind = 6;

// Variables one interaction term may combine (a fixed per-column workspace).
inline constexpr int kMaxInteractionParts = 32;

// One variable of an interaction term. A numeric part borrows its columns
// (each `n_source` long); a factor part borrows 1-based codes in
// [1, n_levels] and either a row-major n_levels x n_contrast_cols contrast
// matrix or, when `contrasts` is empty, one-hot coding with `ref_level`
// dropped (0 keeps every level).
struct InteractionPart {
  std::vector<const double*> columns;
  const std::int32_t* codes = nullptr;
  int n_levels = 0;
  int ref_level = 1;
  std::vector<double> contrasts;
  int n_contrast_cols = 0;

  bool is_factor() const {
    return codes != nullptr;
  }

  int width() const {
    if (!is_factor()) {
      return static_cast<int>(columns.size());
    }
    return contrasts.empty() ? onehot_width(n_levels, ref_level) : n_contrast_cols;
  }

  // Value of local column `c` at source row `row`.
  SM_INLINE double value(std::size_t row, int c) const {
    if (!is_factor()) {
      return columns[static_cast<std::size_t>(c)][row];
    }
    const std::int32_t code = codes[row];
    if (contrasts.empty()) {
      return onehot_col(code, ref_level) == c ? 1.0 : 0.0;
    }
    return contrasts[static_cast<std::size_t>(code - 1) *
                         static_cast<std::size_t>(n_contrast_cols) +
                     static_cast<std::size_t>(c)];
  }
};

// Number of columns of the term: the product of the parts' widths.
inline int interaction_width(const std::vector<InteractionPart>& parts) {
  if (parts.empty()) {
    fail("internal: an interaction term needs at least one part");
  }
  if (parts.size() > static_cast<std::size_t>(kMaxInteractionParts)) {
    fail("An interaction term may combine at most %d variables.", kMaxInteractionParts);
  }
  long long width = 1;
  for (const InteractionPart& part : parts) {
    const int part_width = part.width();
    if (part_width < 0) {
      fail("internal: negative interaction part width");
    }
    width *= part_width;
    if (width > INT_MAX) {
      fail("An interaction term has more than %d model-matrix columns.", INT_MAX);
    }
  }
  return static_cast<int>(width);
}

// Writes the term's n_out x interaction_width(parts) columns, column-major,
// into `out`. Output row i reads source row rows[i] (0-based), or row i when
// `rows` is null. Each value multiplies the parts left to right, the order
// R's model.matrix() uses, so the columns match it bit for bit.
inline void expand_interaction(const std::vector<InteractionPart>& parts, std::size_t n_source,
                               const std::int64_t* rows, std::size_t n_out, double* out,
                               int threads) {
  const int width = interaction_width(parts);
  if (n_out > 0 && width > 0 && out == nullptr) {
    fail("internal: interaction output buffer is null");
  }
  if (rows != nullptr) {
    for (std::size_t i = 0; i < n_out; ++i) {
      if (rows[i] < 0 || static_cast<std::uint64_t>(rows[i]) >= n_source) {
        fail("internal: interaction row index %.0f outside [0, %.0f)", static_cast<double>(rows[i]),
             static_cast<double>(n_source));
      }
    }
  } else if (n_out > n_source) {
    fail("internal: interaction output has more rows than its source");
  }
  for (const InteractionPart& part : parts) {
    if (!part.is_factor()) {
      for (const double* column : part.columns) {
        if (column == nullptr && n_source > 0) {
          fail("internal: interaction numeric column is null");
        }
      }
      continue;
    }
    detail::validate_factor_meta(part.codes, part.n_levels, part.ref_level, part.contrasts,
                                 part.n_contrast_cols);
    for (std::size_t i = 0; i < n_out; ++i) {
      const std::size_t row = rows != nullptr ? static_cast<std::size_t>(rows[i]) : i;
      const std::int32_t code = part.codes[row];
      if (code < 1 || code > part.n_levels) {
        fail("Factor code out of range [1, %d] at row %.0f (got %d).", part.n_levels,
             static_cast<double>(row) + 1.0, static_cast<int>(code));
      }
    }
  }
  if (n_out == 0 || width == 0) {
    return;
  }

  const std::size_t n_parts = parts.size();
  threading::for_dynamic(threads, width, 1, [&](int /*tid*/, int col) {
    // Local column of each part: the first part varies fastest.
    int local_cols[kMaxInteractionParts];
    int rest = col;
    for (std::size_t p = 0; p < n_parts; ++p) {
      const int part_width = parts[p].width();
      local_cols[p] = rest % part_width;
      rest /= part_width;
    }
    double* dst = out + static_cast<std::size_t>(col) * n_out;
    for (std::size_t i = 0; i < n_out; ++i) {
      const std::size_t row = rows != nullptr ? static_cast<std::size_t>(rows[i]) : i;
      double v = parts[0].value(row, local_cols[0]);
      for (std::size_t p = 1; p < n_parts; ++p) {
        v *= parts[p].value(row, local_cols[p]);
      }
      dst[i] = v;
    }
  });
}

}  // namespace glm
}  // namespace smflow

#endif  // SMFLOW_DETAIL_GLM_INTERACTION_H
