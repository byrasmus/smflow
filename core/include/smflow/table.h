// smflow grouped 1D/2D interpolation tables (sm_table).
//
// Packs per-group knot vectors and rectangular value grids into a single flat
// double buffer evaluated in-place with zero heap allocations and zero
// language-runtime callbacks:
//   * O(1) regular-grid indexing with exact IEEE-754 boundary knot checks;
//   * amortized O(1) monotone-cursor search for irregular knots;
//   * 1D (t or d) and 2D (t, d) linear, constant (right/left continuous),
//     mixed-axis interpolation, optional per-individual time offset, and
//     clamp / zero / linear / error extrapolation;
//   * group-deduplicated tabulation (tabulate_grouped()) so portfolios with
//     many individuals sharing a few strata evaluate each unique group once.

#ifndef SMFLOW_TABLE_H
#define SMFLOW_TABLE_H

#include "table/detail/table_eval.h"
#include "table/detail/table_groups.h"

#endif  // SMFLOW_TABLE_H
