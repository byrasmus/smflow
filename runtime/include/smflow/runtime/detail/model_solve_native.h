// Native row-function and IR/JIT tabulation and factor binding for smflow::model::solve().

#ifndef SMFLOW_DETAIL_MODEL_SOLVE_NATIVE_H
#define SMFLOW_DETAIL_MODEL_SOLVE_NATIVE_H

#include <smflow/batch.h>
#include <smflow/error.h>
#include <smflow/ir.h>
#include <smflow/ir_opt.h>
#include <smflow/plugin.h>
#include <smflow/solver.h>
#include <smflow/tabulate.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <deque>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "../ir_cache.h"
#include "../native_block.h"
#include "model_solve_types.h"

namespace smflow {
namespace model {
namespace detail {

struct SolveStorage {
  std::deque<std::vector<double>> tables;
  std::deque<std::vector<double>> par_blocks;
  std::vector<std::shared_ptr<const void>> owners;
  double zero = 0.0;
  double dummy_x = 0.0;
};

// Subsets of the batch axes retain the individual, step, duration order.
struct FactorLayout {
  int sizes[3];
  bool used[3];
  int rows[3];
};

inline FactorLayout resolve_factor_layout(const batch::Context& ctx, unsigned axes) {
  FactorLayout layout{
      {ctx.nb, ctx.nn, ctx.nk}, {bool(axes & Function::individual), false, false}, {}};
  if (axes & Function::time) {
    for (const auto& dim : ctx.t.dims) {
      layout.used[axis_index(dim)] = true;
    }
  }
  if (axes & Function::duration) {
    for (const auto& dim : ctx.d.dims) {
      layout.used[axis_index(dim)] = true;
    }
  }
  for (int axis = 0; axis < 3; ++axis) {
    layout.rows[axis] = layout.used[axis] ? layout.sizes[axis] : 1;
  }
  return layout;
}

inline long set_table_strides(FactorSpec& factor, const int (&rows)[3]) {
  long count = 1;
  long* strides[] = {&factor.sb, &factor.sn, &factor.sk};
  for (int axis = 2; axis >= 0; --axis) {
    if (rows[axis] < 1 || count > std::numeric_limits<long>::max() / rows[axis]) {
      fail("Model function table is too large. Reduce the number of individuals or grid steps.");
    }
    if (rows[axis] > 1) {
      *strides[axis] = count;
    }
    count *= rows[axis];
  }
  return count;
}

inline ArraySpec context_array(const batch::Coordinate& c, const int (&sizes)[3],
                               const double& zero) {
  ArraySpec out;
  if (!c.present || c.v.empty()) {
    out.v = &zero;
    out.len = 1;
    return out;
  }
  out.v = c.v.data();
  out.len = c.v.size();
  long stride = 1;
  for (int i = static_cast<int>(c.dims.size()) - 1; i >= 0; --i) {
    const int a = axis_index(c.dims[static_cast<std::size_t>(i)]);
    if (a == 0) {
      out.sb = stride;
    } else if (a == 1) {
      out.sn = stride;
    } else {
      out.sk = stride;
    }
    stride *= sizes[a];
  }
  return out;
}

inline smflow::table::TableCoord table_coord_from(const ArraySpec& a, const bool (&used)[3]) {
  smflow::table::TableCoord out;
  out.p = a.v;
  out.len = a.len;
  out.sb = used[0] ? static_cast<double>(a.sb) : 0.0;
  out.sn = used[1] ? static_cast<double>(a.sn) : 0.0;
  out.sk = used[2] ? static_cast<double>(a.sk) : 0.0;
  return out;
}

inline void coord_bounds(const batch::Coordinate& c, double& first, double& lo, double& hi) {
  if (!c.present || c.v.empty()) {
    first = 0.0;
    lo = 0.0;
    hi = 0.0;
    return;
  }
  first = c.v.front();
  lo = first;
  hi = first;
  for (double v : c.v) {
    if (v < lo) {
      lo = v;
    }
    if (v > hi) {
      hi = v;
    }
  }
}

inline FactorSpec bind_native_factor(sm_row_fn row_fn, sm_points_fn points_fn, const double* x,
                                     std::size_t x_len, int nx, const double* par,
                                     std::size_t par_len, unsigned axes,
                                     std::shared_ptr<const void> owner, const batch::Context& ctx,
                                     int threads, SolveStorage& storage,
                                     sm_row_fn x_batch_fn = nullptr) {
  if (row_fn == nullptr) {
    fail("Invalid native row function pointer.");
  }
  const auto [sizes, used, rows] = resolve_factor_layout(ctx, axes);
  const double* x_ptr = (x != nullptr && x_len > 0) ? x : &storage.dummy_x;
  const std::size_t x_sz = (x != nullptr && x_len > 0) ? x_len : 1u;
  if (nx > 0 && static_cast<std::size_t>(rows[0]) * static_cast<std::size_t>(nx) > x_sz) {
    fail("Native covariate buffer is shorter than individuals * nx.");
  }
  if (par == nullptr || par_len == 0) {
    fail("Native parameter buffer must not be empty.");
  }

  double t_first = 0.0;
  double t_min = 0.0;
  double t_max = 0.0;
  double d_first = 0.0;
  double d_min = 0.0;
  double d_max = 0.0;
  coord_bounds(ctx.t, t_first, t_min, t_max);
  coord_bounds(ctx.d, d_first, d_min, d_max);
  const auto probe = smflow::runtime::probe_native_schedule(
      row_fn, rows[0], t_first, t_min, t_max, d_first, d_min, d_max, false, x_ptr, nx, par);
  if (!probe.ok) {
    fail("Native model function returned a non-finite value at individual %d (t=%g, d=%g).",
         probe.row, probe.t, probe.d);
  }

  const ArraySpec t_arr = context_array(ctx.t, sizes, storage.zero);
  const ArraySpec d_arr = context_array(ctx.d, sizes, storage.zero);

  // When all three axes vary (> 1), pass the native function directly to the
  // solver kernel so rows evaluate on the fly with SIMD and zero 3D table RAM.
  if (rows[0] > 1 && rows[1] > 1 && rows[2] > 1) {
    if (owner) {
      storage.owners.push_back(std::move(owner));
    }
    FactorSpec factor;
    factor.fn = row_fn;
    factor.t = t_arr;
    factor.d = d_arr;
    factor.x = x_ptr;
    factor.x_len = x_sz;
    factor.nx = nx;
    factor.par = par;
    factor.par_len = par_len;
    factor.cache = -1;
    factor.slot = -1;
    return factor;
  }

  FactorSpec factor;
  const long count = set_table_strides(factor, rows);
  auto& values = storage.tables.emplace_back(static_cast<std::size_t>(count));
  const auto tc = table_coord_from(t_arr, used);
  const auto dc = table_coord_from(d_arr, used);
  smflow::table::tabulate_rows(row_fn, points_fn, tc, dc, x_ptr, x_sz, nx, par, par_len, rows[0],
                               rows[1], rows[2], std::max(1, threads), values.data(), nullptr, 0,
                               x_batch_fn);
  if (!smflow::all_finite(values.data(), values.size(), std::max(1, threads))) {
    fail("Native model function produced a non-finite tabulated value.");
  }
  factor.v = values.data();
  factor.len = values.size();
  return factor;
}

inline FactorSpec compile_and_bind_ir_node(const ir::Graph& g, int out,
                                           const Function::IrBinding& irb, unsigned part_axes,
                                           const batch::Context& ctx, int threads,
                                           SolveStorage& storage) {
  if (g.op[out] == "const") {
    if (!std::isfinite(g.val[out])) {
      fail("IR model expression has a non-finite constant.");
    }
    auto& c = storage.tables.emplace_back(1u, g.val[out]);
    FactorSpec f;
    f.v = c.data();
    f.len = 1;
    return f;
  }
  const std::string key =
      runtime::ir_compile_cache_key(g, out, irb.data_names, irb.param_names, irb.allow_jit);
  auto mod = smflow::runtime::compile_ir_cached(g, out, irb.data_names, irb.param_names,
                                                irb.allow_jit, smflow::jit::StageConfig{}, key);
  if (!mod || !mod->ok()) {
    fail("Failed to compile IR model expression.");
  }

  const std::size_t ng = irb.param_values.size();
  std::vector<const double*> grp_ptrs(ng);
  std::vector<std::size_t> grp_lens(ng);
  for (std::size_t i = 0; i < ng; ++i) {
    grp_ptrs[i] = irb.param_values[i].data();
    grp_lens[i] = irb.param_values[i].size();
  }
  const auto& par_block = storage.par_blocks.emplace_back(runtime::pack_compiled_ir_params(
      mod->is_jit(), grp_ptrs.data(), grp_lens.data(), ng, mod->bytecode()));

  const double* x_ptr = irb.x_packed.empty() ? &storage.dummy_x : irb.x_packed.data();
  const std::size_t x_len = irb.x_packed.empty() ? 1u : irb.x_packed.size();
  const int nx = static_cast<int>(irb.data_names.size());
  const sm_row_fn rfn = mod->row_fn();
  const sm_points_fn pfn = mod->points_fn();
  const sm_row_fn xbfn = mod->x_batch_fn();
  return bind_native_factor(rfn, pfn, x_ptr, x_len, nx, par_block.data(), par_block.size(),
                            part_axes, std::move(mod), ctx, threads, storage, xbfn);
}

inline ExprSpec evaluate_ir_function(const Function::IrBinding& irb, unsigned full_axes,
                                     const batch::Context& ctx, int threads,
                                     SolveStorage& storage) {
  const ir::OptimizedGraph opt = ir::optimize(irb.graph, {irb.out});
  ir::Graph g = opt.g;
  const int out = opt.outs[0];

  // Attempt exact sum-of-products axis splitting when all three axes are active.
  if (irb.split_axes && (full_axes & Function::duration) &&
      ((full_axes & Function::time) || (full_axes & Function::individual))) {
    const auto terms = ir::split(g, out, make_leaf_axes(irb.data_names));
    bool all_smaller = !terms.empty();
    for (const auto& term : terms) {
      if (term.empty()) {
        all_smaller = false;
        break;
      }
      for (const auto& part : term) {
        if (part.axes.size() >= 3u) {
          all_smaller = false;
          break;
        }
      }
    }
    if (all_smaller && (terms.size() > 1u || terms[0].size() > 1u)) {
      ExprSpec expr;
      expr.terms.reserve(terms.size());
      for (const auto& term : terms) {
        std::vector<FactorSpec> factors;
        factors.reserve(term.size());
        for (const auto& part : term) {
          int prod_id = -1;
          for (std::size_t j = 0; j < part.ids.size(); ++j) {
            int f_id = part.ids[j];
            if (part.inverse[j]) {
              const int one = g.add("const", {}, 1.0);
              f_id = g.add("/", {one, f_id});
            }
            prod_id = (prod_id < 0) ? f_id : g.add("*", {prod_id, f_id});
          }
          const unsigned p_axes = axes_to_mask(part.axes);
          factors.push_back(
              compile_and_bind_ir_node(g, prod_id, irb, p_axes, ctx, threads, storage));
        }
        expr.terms.push_back(std::move(factors));
      }
      return expr;
    }
  }

  return {{{compile_and_bind_ir_node(g, out, irb, full_axes, ctx, threads, storage)}}};
}

}  // namespace detail
}  // namespace model
}  // namespace smflow

#endif  // SMFLOW_DETAIL_MODEL_SOLVE_NATIVE_H
