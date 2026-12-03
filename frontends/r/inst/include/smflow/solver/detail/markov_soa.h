// Data-driven SoA SIMD Markov solver for arbitrary state count S.
//
// Processes W individuals simultaneously in SIMD packs (W = 4 on AVX2, W = 8
// on AVX-512, W = 2 on SSE2/NEON) using sparse edge iteration O(E) and zero
// template instantiation over S. Eliminates the scalar fallback for large
// Markov state spaces (S > 16 / S > 32) and toolchain-free solves.

#ifndef SMFLOW_SOLVER_DETAIL_MARKOV_SOA_H
#define SMFLOW_SOLVER_DETAIL_MARKOV_SOA_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "../../fastmath.h"
#include "../../kernel.h"
#include "../../parallel.h"
#include "../../plugin.h"
#include "../../simd.h"
#include "factor_kind.h"
#include "solver_model.h"
#include "view_fold.h"

namespace smflow {
namespace markov_soa {

namespace detail {

template <class SolverT>
inline bool is_pure_table_markov(const SolverT& s) {
  if (!s.whole || s.S <= 0 || s.B < 4 || s.N <= 0)
    return false;
  if ((s.rec_mask & 16) != 0)
    return false;  // full duration density not applicable to scalar/empty states
  for (int i = 0; i < s.S; ++i) {
    if (!s.st[i].empty && !s.st[i].scalar)
      return false;
  }
  for (const auto& ex : s.exits) {
    if (!smflow::detail::is_table_expression(ex.grid) ||
        !smflow::detail::is_table_expression(ex.point)) {
      return false;
    }
  }
  for (const auto& tk : s.tasks) {
    if (tk.kind == smflow::engine::DURATION)
      return false;
    if (!smflow::detail::is_table_expression(tk.grid) ||
        !smflow::detail::is_table_expression(tk.point) ||
        !smflow::detail::is_table_expression(tk.inflow) ||
        !smflow::detail::is_table_expression(tk.chain) ||
        !smflow::detail::is_table_expression(tk.value)) {
      return false;
    }
  }
  for (const auto& at : s.atts) {
    if (!smflow::detail::is_table_expression(at.weight))
      return false;
  }
  for (const auto& vw : s.views) {
    if (!smflow::detail::is_table_expression(vw.w_mid) ||
        !smflow::detail::is_table_expression(vw.w_left)) {
      return false;
    }
  }
  return true;
}

#if SM_HAVE_SIMD
template <int W>
SM_INLINE smflow::simd::pack<W> simd_transfer_factor(const smflow::simd::pack<W>& x) {
  using P = smflow::simd::pack<W>;
  const P zero(0.0);
  const P poly_max(smflow::scheme::kPolyMax);
  const auto in_poly = (x >= zero) & (x < poly_max);
  if (smflow::simd::all(in_poly))
    return smflow::scheme::transfer_poly(x);
  const P poly = smflow::scheme::transfer_poly(x);
  const P pos_mask_val = smflow::simd::select(x > zero, x, P(1.0));
  const P exact = (-smflow::math::expm1(-x)) / pos_mask_val;
  const P fallback = smflow::simd::select(x > zero, exact, P(1.0));
  return smflow::simd::select(in_poly, poly, fallback);
}

template <int W>
SM_INLINE void simd_survival_one(const smflow::simd::pack<W>& x, smflow::simd::pack<W>& em,
                                 smflow::simd::pack<W>& tf) {
  using P = smflow::simd::pack<W>;
  const P zero(0.0);
  const P poly_max(smflow::scheme::kPolyMax);
  const auto in_poly = (x >= zero) & (x < poly_max);
  if (smflow::simd::all(in_poly)) {
    tf = smflow::scheme::transfer_poly(x);
    em = (-x) * tf;
    return;
  }
  const P poly_tf = smflow::scheme::transfer_poly(x);
  const P poly_em = (-x) * poly_tf;
  const P ex_em = smflow::math::expm1(-x);
  const P safe_x = smflow::simd::select(x > zero, x, P(1.0));
  const P ex_tf = smflow::simd::select(x > zero, (-ex_em) / safe_x, P(1.0));
  em = smflow::simd::select(in_poly, poly_em, ex_em);
  tf = smflow::simd::select(in_poly, poly_tf, ex_tf);
}

template <int W>
SM_INLINE smflow::simd::pack<W> simd_half_survival(const smflow::simd::pack<W>& tot,
                                                   const smflow::simd::pack<W>& em) {
  using P = smflow::simd::pack<W>;
  const P zero(0.0);
  const P poly_max(smflow::scheme::kPolyMax);
  const auto in_poly = (tot >= zero) & (tot < poly_max);
  if (smflow::simd::all(in_poly))
    return smflow::math::sqrt(P(1.0) + em);
  const P fast = smflow::math::sqrt(smflow::simd::select(in_poly, P(1.0) + em, P(1.0)));
  const P slow = smflow::math::exp(P(-0.5) * tot);
  return smflow::simd::select(in_poly, fast, slow);
}

template <int W, class Expr>
SM_INLINE smflow::simd::pack<W> eval_expr_pack(const Expr& e, int b_base, int n) {
  using P = smflow::simd::pack<W>;
  P sum(0.0);
  for (const auto& term : e.terms) {
    P prod(1.0);
    for (const auto& f : term) {
      const std::size_t n_off = static_cast<std::size_t>(n) * static_cast<std::size_t>(f.sn);
      if (f.sb == 0) {
        prod = prod * P(f.p[n_off]);
      } else if (f.sb == 1) {
        prod = prod * P::load(f.p + static_cast<std::size_t>(b_base) + n_off);
      } else {
        double tmp[W];
        const std::size_t base =
            static_cast<std::size_t>(b_base) * static_cast<std::size_t>(f.sb) + n_off;
        for (int l = 0; l < W; ++l)
          tmp[l] = f.p[base + static_cast<std::size_t>(l) * static_cast<std::size_t>(f.sb)];
        prod = prod * P::load(tmp);
      }
    }
    sum = sum + prod;
  }
  return sum;
}

template <int W, class SolverT>
SM_INLINE void solve_pack_impl(SolverT& s, int b_base) {
  using P = smflow::simd::pack<W>;
  const int S = s.S;
  const int E = static_cast<int>(s.exits.size());
  const int NT = static_cast<int>(s.tasks.size());
  const int NA = static_cast<int>(s.atts.size());
  const int N = s.N;
  const int R = s.R;
  const int rec_every = s.rec_every;
  const int rec_mask = s.rec_mask;
  const double h = s.h;
  const P ph_scale(h);
  const P zero(0.0);
  const P half(0.5);
  const std::size_t T_rec = static_cast<std::size_t>(R) + 1u;
  const std::size_t B_sz = static_cast<std::size_t>(s.B);

  std::vector<P> D(S, zero), PV(S, zero), PI(S, zero), LS(S, zero);
  std::vector<P> tot(S, zero), em(S, zero), tf(S, P(1.0)), mf(S, P(1.0));
  std::vector<P> ptotal(S, zero), ptf(S, P(1.0));
  std::vector<P> dh(std::max(1, E), zero), ph(std::max(1, E), zero);
  std::vector<P> exit_sum(std::max(1, E), zero), chained(std::max(1, E), zero);
  std::vector<P> raw(S, zero), surv_in(S, zero), next0(S, zero), next1(S, zero);
  std::vector<P> task_c(std::max(1, NT), zero), att_c(std::max(1, NA), zero);
  std::vector<P> strm_buf(std::max(1, s.n_stream), zero);
  std::vector<P> term_buf(std::max(1, s.n_terminal), zero);

  for (int i = 0; i < S; ++i) {
    double init_v[W];
    for (int l = 0; l < W; ++l)
      init_v[l] = s.init0[static_cast<std::size_t>(b_base + l) * S + i];
    PI[i] = P::load(init_v);
    PV[i] = PI[i];
  }

  auto record_state = [&](int r_idx) {
    const std::size_t r_off = static_cast<std::size_t>(r_idx);
    for (int i = 0; i < S; ++i) {
      double p_tot[W], p_pt[W], p_dn[W];
      const P dn = s.st[i].empty ? zero : D[i];
      const P tot_p = s.st[i].has_point ? (dn + PV[i]) : dn;
      tot_p.store(p_tot);
      PV[i].store(p_pt);
      dn.store(p_dn);
      const std::size_t state_off = static_cast<std::size_t>(i) * T_rec * B_sz;
      for (int l = 0; l < W; ++l) {
        const std::size_t idx = state_off + static_cast<std::size_t>(b_base + l) * T_rec + r_off;
        if (rec_mask & 1)
          s.rec_ptr[0][idx] = p_tot[l];
        if (rec_mask & 2)
          s.rec_ptr[1][idx] = p_dn[l];
        if (rec_mask & 4)
          s.rec_ptr[2][idx] = p_pt[l];
        if (rec_mask & 8)
          s.rec_ptr[3][idx] = 0.0;
      }
    }
  };

  if (rec_mask != 0)
    record_state(0);

  for (int n = 0; n < N; ++n) {
    // 1. Hazards per source state (sparse over actual exits)
    for (int i = 0; i < S; ++i) {
      const auto& sd = s.st[i];
      ptotal[i] = zero;
      if (sd.exits.empty())
        continue;
      if (!sd.empty) {
        P tsum(0.0);
        for (int e : sd.exits) {
          P v = ph_scale * eval_expr_pack<W>(s.exits[e].grid, b_base, n);
          v = smflow::simd::select(v < zero, zero, v);
          dh[e] = v;
          tsum = tsum + v;
        }
        tot[i] = tsum;
        simd_survival_one<W>(tsum, em[i], tf[i]);
      }
      if (sd.has_point) {
        P ptsum(0.0);
        for (int e : sd.exits) {
          P v = ph_scale * eval_expr_pack<W>(s.exits[e].point, b_base, n);
          v = smflow::simd::select(v < zero, zero, v);
          ph[e] = v;
          ptsum = ptsum + v;
        }
        ptotal[i] = ptsum;
        ptf[i] = simd_transfer_factor<W>(ptsum);
      }
    }

    // 2. Same-step transfers (sparse O(E))
    std::fill(raw.begin(), raw.end(), zero);
    for (int i = 0; i < S; ++i) {
      const auto& sd = s.st[i];
      if (sd.exits.empty())
        continue;
      if (!sd.empty) {
        const P d_tf = D[i] * tf[i];
        for (int e : sd.exits) {
          const P acc = d_tf * dh[e];
          exit_sum[e] = acc;
          raw[s.exits[e].target] = raw[s.exits[e].target] + acc;
        }
      } else {
        for (int e : sd.exits)
          exit_sum[e] = zero;
      }
      if (sd.has_point) {
        const P pv_tf = PV[i] * ptf[i];
        for (int e : sd.exits) {
          const int tgt = s.exits[e].target;
          raw[tgt] = raw[tgt] + pv_tf * ph[e];
        }
      }
    }
    std::fill(surv_in.begin(), surv_in.end(), zero);
    std::fill(next0.begin(), next0.end(), zero);
    std::fill(next1.begin(), next1.end(), zero);
    for (int i = 0; i < S; ++i) {
      const auto& sd = s.st[i];
      if (!sd.incoming) {
        for (int e : sd.exits)
          chained[e] = zero;
        continue;
      }
      const P inflow = raw[i];
      if (!sd.exits.empty()) {
        const P ht = half * tot[i];
        const P hs = smflow::math::exp(-ht);
        const P htf = simd_transfer_factor<W>(ht);
        const P sv = inflow * hs;
        surv_in[i] = surv_in[i] + sv;
        const P z = half * sv;
        next0[i] = next0[i] + z;
        next1[i] = next1[i] + (sv - z);
        const P inf_htf = inflow * (half * htf);
        for (int e : sd.exits) {
          const P ch = inf_htf * dh[e];
          const int tgt = s.exits[e].target;
          next0[tgt] = next0[tgt] + ch;
          chained[e] = ch;
        }
      } else {
        surv_in[i] = surv_in[i] + inflow;
        const P z = half * inflow;
        next0[i] = next0[i] + z;
        next1[i] = next1[i] + (inflow - z);
      }
    }

    // 3. Cashflows
    if (NT > 0) {
      for (int i = 0; i < S; ++i) {
        if (!s.st[i].empty && !s.st[i].exits.empty())
          mf[i] = simd_half_survival<W>(tot[i], em[i]);
      }
      for (int ti = 0; ti < NT; ++ti) {
        const auto& tk = s.tasks[ti];
        const int si = tk.state;
        const auto& sd = s.st[si];
        P c(0.0);
        if (tk.kind == smflow::engine::STATE_RATE) {
          if (!sd.empty) {
            const P mid = sd.exits.empty() ? D[si] : (D[si] * mf[si]);
            c = ph_scale * mid * eval_expr_pack<W>(tk.grid, b_base, n);
          }
          if (sd.has_point) {
            const P pmid = PI[si] * smflow::math::exp(LS[si] - half * ptotal[si]);
            c = c + ph_scale * pmid * eval_expr_pack<W>(tk.point, b_base, n);
          }
          if (!sd.empty && sd.incoming) {
            c = c + (half * ph_scale) * surv_in[si] * eval_expr_pack<W>(tk.inflow, b_base, n);
          }
        } else if (tk.kind == smflow::engine::TRANSITION_LUMP) {
          const int e = tk.exit;
          if (!sd.empty)
            c = exit_sum[e] * eval_expr_pack<W>(tk.grid, b_base, n);
          if (sd.has_point)
            c = c + PV[si] * ph[e] * ptf[si] * eval_expr_pack<W>(tk.point, b_base, n);
          if (!sd.empty && sd.incoming)
            c = c + chained[e] * eval_expr_pack<W>(tk.chain, b_base, n);
        } else if (tk.kind == smflow::engine::SCHEDULED) {
          double mask_v[W];
          bool any = false;
          for (int l = 0; l < W; ++l) {
            const bool hit = (tk.ev_idx[b_base + l] == n);
            mask_v[l] = hit ? 1.0 : 0.0;
            if (hit)
              any = true;
          }
          if (any) {
            const P hit_m = P::load(mask_v);
            if (!sd.empty)
              c = D[si] * eval_expr_pack<W>(tk.grid, b_base, n);
            if (sd.has_point)
              c = c + PV[si] * eval_expr_pack<W>(tk.point, b_base, n);
            c = c * hit_m;
          }
        }
        task_c[ti] = c;
      }
      smflow::detail::fold_views<P>(
          s, [&](int ti) { return task_c[ti]; },
          [&](const auto& w) { return eval_expr_pack<W>(w, b_base, n); }, att_c.data(),
          strm_buf.data(), term_buf.data());
    }

    // 4. Advance point masses & scalar densities
    for (int i = 0; i < S; ++i) {
      const auto& sd = s.st[i];
      if (sd.has_point) {
        LS[i] = LS[i] - ptotal[i];
        PV[i] = PI[i] * smflow::math::exp(LS[i]);
      }
      if (!sd.empty) {
        if (sd.exits.empty()) {
          D[i] = D[i] + next0[i] + next1[i];
        } else {
          const P surv = D[i] + D[i] * em[i];
          D[i] = smflow::simd::select(surv >= zero, surv, zero) + next0[i] + next1[i];
        }
      }
    }

    // 5. Record outputs
    if ((n + 1) % rec_every == 0) {
      const int r_idx = (n + 1) / rec_every;
      if (rec_mask != 0)
        record_state(r_idx);
      if (s.n_stream > 0) {
        const std::size_t r_pos = static_cast<std::size_t>(r_idx - 1);
        for (int c = 0; c < s.n_stream; ++c) {
          double sv[W];
          strm_buf[c].store(sv);
          strm_buf[c] = zero;
          for (int l = 0; l < W; ++l) {
            s.stream_rec[(static_cast<std::size_t>(b_base + l) * R + r_pos) * s.n_stream + c] =
                sv[l];
          }
        }
      }
    }
  }

  if (s.n_terminal > 0) {
    for (int c = 0; c < s.n_terminal; ++c) {
      double tv[W];
      term_buf[c].store(tv);
      for (int l = 0; l < W; ++l) {
        s.terminal[static_cast<std::size_t>(b_base + l) * s.n_terminal + c] = tv[l];
      }
    }
  }
}

template <class SolverT>
inline void solve_pack_base(SolverT& s, int b_base) {
  solve_pack_impl<SM_NATIVE_WIDTH>(s, b_base);
}

#if SM_X86_DISPATCH
template <class SolverT>
__attribute__((target("avx2,fma"))) inline void solve_pack_avx2(SolverT& s, int b_base) {
  solve_pack_impl<4>(s, b_base);
}
#endif

#if SM_X86_AVX512_DISPATCH
template <class SolverT>
__attribute__((target("avx512f,avx512dq,avx512vl,fma"))) inline void solve_pack_avx512(SolverT& s,
                                                                                       int b_base) {
  solve_pack_impl<8>(s, b_base);
}
#endif
#endif  // SM_HAVE_SIMD

}  // namespace detail

template <class SolverT>
inline bool eligible(const SolverT& s, bool has_compiled_kernel) {
#if !SM_HAVE_SIMD
  (void)s;
  (void)has_compiled_kernel;
  return false;
#else
  if (!detail::is_pure_table_markov(s))
    return false;
  // Use data-driven SoA SIMD whenever running toolchain-free (no compiled
  // kernel) or when S > 16 (where fused kernels drop out of SIMD row lanes).
  if (!has_compiled_kernel)
    return true;
  return s.S > 16 && !s.shared_states;
#endif
}

template <class SolverT, class Interrupt>
inline void solve_parallel(SolverT& s, int threads, Interrupt&& interrupt) {
#if SM_HAVE_SIMD
  int width = SM_NATIVE_WIDTH;
  void (*pack_fn)(SolverT&, int) = &detail::solve_pack_base<SolverT>;
#if SM_X86_AVX512_DISPATCH
  if (smflow::detail::cpu_has_avx512()) {
    width = 8;
    pack_fn = &detail::solve_pack_avx512<SolverT>;
  } else
#endif
#if SM_X86_DISPATCH
      if (smflow::detail::cpu_has_avx2_fma()) {
    width = 4;
    pack_fn = &detail::solve_pack_avx2<SolverT>;
  }
#endif
  const int n_packs = s.B / width;
  const int rem_beg = n_packs * width;
  const int team = std::max(1, std::min(threads, std::max(1, n_packs)));
  const int chunk_packs = std::max(1, std::min(n_packs, std::max(team * 4, 256 / width)));
  for (int p0 = 0; p0 < n_packs; p0 += chunk_packs) {
    const int p1 = std::min(n_packs, p0 + chunk_packs);
    smflow::threading::for_static(std::min(team, p1 - p0), p1 - p0, [&](int, int beg, int end) {
      for (int idx = beg; idx < end; ++idx)
        pack_fn(s, (p0 + idx) * width);
    });
    interrupt();
  }
  if (rem_beg < s.B) {
    s.ensure_generic(1);
    for (int b = rem_beg; b < s.B; ++b)
      s.solve_one(b, 0);
  }
#else
  (void)s;
  (void)threads;
  (void)interrupt;
#endif
}

}  // namespace markov_soa
}  // namespace smflow

#endif  // SMFLOW_SOLVER_DETAIL_MARKOV_SOA_H
