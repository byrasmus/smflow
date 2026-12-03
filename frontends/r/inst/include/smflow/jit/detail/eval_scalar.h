// Scalar prologue and arithmetic shims for the IR evaluator.

#ifndef SMFLOW_JIT_DETAIL_EVAL_SCALAR_H
#define SMFLOW_JIT_DETAIL_EVAL_SCALAR_H

#include <smflow/fastmath.h>
#include <smflow/plugin.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

#include "../../ir/detail/lane_ops.h"
#include "../program.h"

namespace smflow {
namespace jit {
namespace detail {

constexpr int kEvalTile = 32;
constexpr int kStackScalarCap = 256;
constexpr int kStackVecSlotsCap = 64;

// Call `use` with the operation of a unary opcode, or of a binary one, and
// return true; false for any other opcode.
template <class Use>
SM_INLINE bool with_unary_op(Op op, const Use& use) {
  switch (op) {
    case OP_NEG:
      use(lanes::Neg());
      return true;
    case OP_ABS:
      use(lanes::Abs());
      return true;
    case OP_SQRT:
      use(lanes::Sqrt());
      return true;
    case OP_EXP:
      use(lanes::Exp());
      return true;
    case OP_EXPM1:
      use(lanes::Expm1());
      return true;
    case OP_LOG:
      use(lanes::Log());
      return true;
    case OP_LOG1P:
      use(lanes::Log1p());
      return true;
    case OP_SIN:
      use(lanes::Sin());
      return true;
    case OP_COS:
      use(lanes::Cos());
      return true;
    case OP_TANH:
      use(lanes::Tanh());
      return true;
    case OP_FLOOR:
      use(lanes::Floor());
      return true;
    case OP_CEIL:
      use(lanes::Ceil());
      return true;
    case OP_TRUNC:
      use(lanes::Trunc());
      return true;
    case OP_NOT:
      use(lanes::Not());
      return true;
    default:
      return false;
  }
}

template <class Use>
SM_INLINE bool with_binary_op(Op op, const Use& use) {
  switch (op) {
    case OP_ADD:
      use(lanes::Add());
      return true;
    case OP_SUB:
      use(lanes::Sub());
      return true;
    case OP_MUL:
      use(lanes::Mul());
      return true;
    case OP_DIV:
      use(lanes::Div());
      return true;
    case OP_POW:
      use(lanes::Pow());
      return true;
    case OP_MIN:
      use(lanes::Min());
      return true;
    case OP_MAX:
      use(lanes::Max());
      return true;
    case OP_MOD:
      use(lanes::Mod());
      return true;
    case OP_IDIV:
      use(lanes::IntDiv());
      return true;
    case OP_LT:
      use(lanes::Less());
      return true;
    case OP_LE:
      use(lanes::LessEqual());
      return true;
    case OP_GT:
      use(lanes::Greater());
      return true;
    case OP_GE:
      use(lanes::GreaterEqual());
      return true;
    case OP_EQ:
      use(lanes::Equal());
      return true;
    case OP_NE:
      use(lanes::NotEqual());
      return true;
    case OP_AND:
      use(lanes::And());
      return true;
    case OP_OR:
      use(lanes::Or());
      return true;
    default:
      return false;
  }
}

// The fused products. A double uses std::fma(); a pack is fused by the
// compiler where the target has FMA instructions.
struct MulAdd {
  template <class R>
  SM_INLINE R operator()(const R& a, const R& b, const R& c) const {
    return a * b + c;
  }
  SM_INLINE double operator()(const double& a, const double& b, const double& c) const {
    return std::fma(a, b, c);
  }
};
struct MulSub {
  template <class R>
  SM_INLINE R operator()(const R& a, const R& b, const R& c) const {
    return a * b - c;
  }
  SM_INLINE double operator()(const double& a, const double& b, const double& c) const {
    return std::fma(a, b, -c);
  }
};
struct NegMulAdd {
  template <class R>
  SM_INLINE R operator()(const R& a, const R& b, const R& c) const {
    return c - a * b;
  }
  SM_INLINE double operator()(const double& a, const double& b, const double& c) const {
    return std::fma(-a, b, c);
  }
};

// sm_lookup() or sm_interp() at each of the m positions in `at`.
inline void eval_table(Op op, const double* at, int m, const double* table, int len, double* out) {
  if (op == OP_LOOKUP) {
    for (int j = 0; j < m; ++j)
      out[j] = smflow::math::sm_lookup(table, at[j], len);
  } else {
    for (int j = 0; j < m; ++j)
      out[j] = smflow::math::sm_interp(table, at[j], len);
  }
}

// Room for n doubles: on the stack up to `Stack` of them, else on the heap.
template <int Stack>
class Scratch {
 public:
  explicit Scratch(int n) {
    if (n > Stack) {
      heap_.resize(static_cast<std::size_t>(n));
      data_ = heap_.data();
    }
  }
  Scratch(const Scratch&) = delete;
  Scratch& operator=(const Scratch&) = delete;
  double* data() {
    return data_;
  }

 private:
  alignas(32) double stack_[Stack];
  std::vector<double> heap_;
  double* data_ = stack_;
};

// Run prologue scalar instructions from a BytecodeView into `sval`.
inline void run_prologue_bc(const BytecodeView& bc, double t_scalar, const double* x,
                            const double* par, int par_head_base, double* sval) {
  for (int i = 0; i < bc.n_prologue; ++i) {
    const double* in = bc.prologue + static_cast<std::ptrdiff_t>(i) * 5;
    const Op op = static_cast<Op>(static_cast<int>(in[0]));
    const int dst = static_cast<int>(in[1]);
    const int a = static_cast<int>(in[2]);
    const int b = static_cast<int>(in[3]);
    const int c = static_cast<int>(in[4]);
    switch (op) {
      case OP_CONST:
        sval[dst] = bc.consts[a];
        break;
      case OP_T:
        sval[dst] = t_scalar;
        break;
      case OP_DATA:
        sval[dst] = x[a];
        break;
      case OP_PARAM: {
        const std::ptrdiff_t base = static_cast<std::ptrdiff_t>(par[par_head_base + a]);
        sval[dst] = par[base + b];
        break;
      }
      case OP_FMA:
        sval[dst] = MulAdd()(sval[a], sval[b], sval[c]);
        break;
      case OP_FMS:
        sval[dst] = MulSub()(sval[a], sval[b], sval[c]);
        break;
      case OP_FNMA:
        sval[dst] = NegMulAdd()(sval[a], sval[b], sval[c]);
        break;
      case OP_IFELSE:
        sval[dst] = lanes::IfElse()(sval[a], sval[b], sval[c]);
        break;
      case OP_DOT_SPAN: {
        const double* dp = bc.base + static_cast<std::ptrdiff_t>(bc.scalar_dots_off[a]);
        const int par_idx = static_cast<int>(dp[0]);
        const int init_slot = static_cast<int>(dp[2]);
        const int len = static_cast<int>(dp[3]);
        const double* args = dp + 4;
        const double* offs = args + len;
        const double* pbase = par + static_cast<std::ptrdiff_t>(par[par_head_base + par_idx]);
        double acc = (init_slot >= 0) ? sval[init_slot] : 0.0;
        for (int j = 0; j < len; ++j) {
          acc = std::fma(sval[static_cast<int>(args[j])], pbase[static_cast<int>(offs[j])], acc);
        }
        sval[dst] = acc;
        break;
      }
      case OP_LOOKUP:
      case OP_INTERP: {
        const double* tp = bc.base + static_cast<std::ptrdiff_t>(bc.tables_off[b]);
        const int par_idx = static_cast<int>(tp[0]);
        const int par_off = static_cast<int>(tp[1]);
        const int len = static_cast<int>(tp[2]);
        if (par_idx >= 0) {
          const double* tab =
              par + static_cast<std::ptrdiff_t>(par[par_head_base + par_idx]) + par_off;
          eval_table(op, &sval[a], 1, tab, len, &sval[dst]);
        } else {
          const int ne = static_cast<int>(tp[4]);
          const double* slots = tp + 5;
          Scratch<64> tab(ne);
          for (int j = 0; j < ne; ++j)
            tab.data()[j] = sval[static_cast<int>(slots[j])];
          eval_table(op, &sval[a], 1, tab.data(), ne, &sval[dst]);
        }
        break;
      }
      case OP_STAGE_TIME: {
        const double* tab = par + static_cast<std::ptrdiff_t>(par[par_head_base + a]);
        sval[dst] = smflow::math::sm_lookup(tab + 1, t_scalar, static_cast<int>(tab[0]));
        break;
      }
      case OP_STAGE_SCALAR: {
        const double* tab = par + static_cast<std::ptrdiff_t>(par[par_head_base + a]);
        const double idx = t_scalar * tab[1] + x[b] * tab[2];
        sval[dst] = smflow::math::sm_lookup(tab + 3, idx, static_cast<int>(tab[0]));
        break;
      }
      default:
        if (!with_unary_op(op, [&](const auto& f) { sval[dst] = f(sval[a]); }) &&
            !with_binary_op(op, [&](const auto& f) { sval[dst] = f(sval[a], sval[b]); }))
          sval[dst] = std::numeric_limits<double>::quiet_NaN();
        break;
    }
  }
}

// ---- C-ABI math and table helper shims for the in-process JIT --------------

#if defined(__x86_64__) && SM_HAVE_SIMD
#if defined(__AVX2__)
#define SM_JIT_AVX2_ATTR SM_FLATTEN
#elif SM_X86_DISPATCH
#define SM_JIT_AVX2_ATTR __attribute__((target("avx2,fma"), flatten))
#endif
#endif

#ifdef SM_JIT_AVX2_ATTR
// Unary 4-wide AVX2 math helpers: read 4 doubles from `in`, write 4 to `out`.
// Pointer-only C ABI avoids Win64 vs SysV YMM calling-convention differences.
SM_JIT_AVX2_ATTR inline void jit_exp_4(const double* in, double* out) {
  smflow::math::exp(smflow::simd::pack<4>::load(in)).store(out);
}
SM_JIT_AVX2_ATTR inline void jit_expm1_4(const double* in, double* out) {
  smflow::math::expm1(smflow::simd::pack<4>::load(in)).store(out);
}
SM_JIT_AVX2_ATTR inline void jit_log_4(const double* in, double* out) {
  smflow::math::log(smflow::simd::pack<4>::load(in)).store(out);
}
SM_JIT_AVX2_ATTR inline void jit_log1p_4(const double* in, double* out) {
  smflow::math::log1p(smflow::simd::pack<4>::load(in)).store(out);
}
SM_JIT_AVX2_ATTR inline void jit_sin_4(const double* in, double* out) {
  smflow::math::sin(smflow::simd::pack<4>::load(in)).store(out);
}
SM_JIT_AVX2_ATTR inline void jit_cos_4(const double* in, double* out) {
  smflow::math::cos(smflow::simd::pack<4>::load(in)).store(out);
}
SM_JIT_AVX2_ATTR inline void jit_tanh_4(const double* in, double* out) {
  smflow::math::tanh(smflow::simd::pack<4>::load(in)).store(out);
}
SM_JIT_AVX2_ATTR inline void jit_pow_4(const double* a, const double* b, double* out) {
  smflow::math::pow(smflow::simd::pack<4>::load(a), smflow::simd::pack<4>::load(b)).store(out);
}
SM_JIT_AVX2_ATTR inline void jit_mod_4(const double* a, const double* b, double* out) {
  sm_r_ops::mod(smflow::simd::pack<4>::load(a), smflow::simd::pack<4>::load(b)).store(out);
}
SM_JIT_AVX2_ATTR inline void jit_idiv_4(const double* a, const double* b, double* out) {
  sm_r_ops::intdiv(smflow::simd::pack<4>::load(a), smflow::simd::pack<4>::load(b)).store(out);
}
#endif  // SM_JIT_AVX2_ATTR

}  // namespace detail
}  // namespace jit
}  // namespace smflow

#endif  // SMFLOW_JIT_DETAIL_EVAL_SCALAR_H
