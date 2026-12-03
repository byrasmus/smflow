// The high-level C++ model, solve request, and result types.

#ifndef SMFLOW_DETAIL_MODEL_SOLVE_TYPES_H
#define SMFLOW_DETAIL_MODEL_SOLVE_TYPES_H

#include <smflow/batch.h>
#include <smflow/error.h>
#include <smflow/ir.h>
#include <smflow/model.h>
#include <smflow/plan.h>
#include <smflow/plugin.h>
#include <smflow/solver.h>

#include <cmath>
#include <deque>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "../native_block.h"

namespace smflow {
namespace model {

namespace detail {

inline int axis_index(const std::string& name) {
  return name == "b" ? 0 : name == "n" ? 1 : 2;
}

inline std::map<std::string, ir::Axes> make_leaf_axes(const std::vector<std::string>& data_names) {
  std::map<std::string, ir::Axes> leaf_axes{{"t", {"n"}}, {"d", {"k"}}};
  for (const auto& column : data_names) {
    leaf_axes.emplace(column, ir::Axes{"b"});
  }
  return leaf_axes;
}

inline unsigned axes_to_mask(const ir::Axes& axes);

}  // namespace detail

// A scalar, a native SIMD row function, a language-agnostic IR v2 graph, or a
// callback at time t, duration d and zero-based individual i.
struct Function {
  enum Axis : unsigned { time = 1, duration = 2, individual = 4, all = 7 };
  using Evaluate = std::function<double(double t, double d, int i)>;

  struct NativeBinding {
    sm_row_fn row_fn = nullptr;
    sm_points_fn points_fn = nullptr;
    const double* x = nullptr;
    std::size_t x_len = 0;
    int nx = 0;
    const double* par = nullptr;
    std::size_t par_len = 0;
    std::vector<double> x_owned;
    std::vector<double> par_owned;
    std::shared_ptr<const void> owner;
  };

  struct IrBinding {
    ir::Graph graph;
    int out = -1;
    std::vector<std::string> data_names;
    std::vector<double> x_packed;
    int individuals = 0;
    std::vector<std::string> param_names;
    std::vector<std::vector<double>> param_values;
    bool allow_jit = true;
    bool split_axes = true;
  };

  double value;
  Evaluate evaluate;
  std::shared_ptr<NativeBinding> native_binding;
  std::shared_ptr<IrBinding> ir_binding;
  unsigned axes = 0;

  Function(double constant = 0) : value(constant) {}
  Function(Evaluate fn, unsigned depends_on = all)
      : value(0), evaluate(std::move(fn)), axes(depends_on) {
    if (!evaluate || (axes & ~all))
      fail("Invalid model function or function axes.");
  }

  bool is_constant() const noexcept {
    return !evaluate && !native_binding && !ir_binding;
  }

  static Function native(sm_row_fn row_fn, sm_points_fn points_fn, const double* x,
                         std::size_t x_len, int nx, const double* par, std::size_t par_len,
                         unsigned depends_on = all, std::shared_ptr<const void> owner = {}) {
    if (row_fn == nullptr || (depends_on & ~all) != 0 || nx < 0) {
      fail("Invalid native model function or axes.");
    }
    if (nx > 0 && (x == nullptr || x_len == 0)) {
      fail("Native model function with data columns requires a non-empty covariate buffer.");
    }
    Function f(0.0);
    auto nb = std::make_shared<NativeBinding>();
    nb->row_fn = row_fn;
    nb->points_fn = points_fn;
    nb->x = x;
    nb->x_len = x_len;
    nb->nx = nx;
    if (par != nullptr && par_len > 0) {
      nb->par = par;
      nb->par_len = par_len;
    } else {
      nb->par_owned.assign(smflow::runtime::kParGuardSize,
                           std::numeric_limits<double>::quiet_NaN());
      nb->par = nb->par_owned.data();
      nb->par_len = nb->par_owned.size();
    }
    nb->owner = std::move(owner);
    f.native_binding = std::move(nb);
    f.axes = depends_on;
    return f;
  }

  template <class PointFn>
  static Function from_point(const double* x, std::size_t x_len, const double* par,
                             std::size_t par_len, unsigned depends_on = all) {
    const auto fns = smflow::point_functions<PointFn>();
    return native(fns.row, fns.points, x, x_len, PointFn::In::n_data, par, par_len, depends_on);
  }

  static Function from_ir(ir::Graph graph, int out, std::vector<std::string> data_names = {},
                          const std::vector<const double*>& data_cols = {}, int individuals = 0,
                          std::vector<std::string> param_names = {},
                          std::vector<std::vector<double>> param_values = {}, bool allow_jit = true,
                          bool split_axes = true) {
    if (out < 0 || out >= graph.size()) {
      fail("IR output node %d is out of range.", out);
    }
    if (data_names.size() != data_cols.size()) {
      fail("IR data_names and data_cols must have the same length.");
    }
    if (param_names.size() != param_values.size()) {
      fail("IR param_names and param_values must have the same length.");
    }
    if (!data_names.empty() && individuals < 1) {
      fail("IR function with data columns requires a positive individual count.");
    }
    for (std::size_t j = 0; j < data_cols.size(); ++j) {
      if (data_cols[j] == nullptr) {
        fail("Missing covariate column '%s' for IR function.", data_names[j].c_str());
      }
    }
    for (std::size_t p = 0; p < param_values.size(); ++p) {
      for (double v : param_values[p]) {
        if (!std::isfinite(v)) {
          fail("Non-finite parameter value in '%s' for IR function.", param_names[p].c_str());
        }
      }
    }
    auto irb = std::make_shared<IrBinding>();
    irb->graph = std::move(graph);
    irb->out = out;
    irb->data_names = std::move(data_names);
    irb->individuals = individuals;
    irb->param_names = std::move(param_names);
    irb->param_values = std::move(param_values);
    irb->allow_jit = allow_jit;
    irb->split_axes = split_axes;
    const int nx = static_cast<int>(irb->data_names.size());
    if (nx > 0) {
      irb->x_packed.resize(static_cast<std::size_t>(individuals) * static_cast<std::size_t>(nx));
      const auto err = smflow::runtime::pack_covariates(data_cols.data(), nx, individuals, false,
                                                        irb->x_packed.data());
      if (err != smflow::runtime::CovariateError::Ok) {
        fail("IR function covariates must be finite (no NA, NaN, or Inf).");
      }
    }
    const auto axes =
        ir::axes(irb->graph, detail::make_leaf_axes(irb->data_names), {"b", "n", "k"});
    Function f(0.0);
    f.ir_binding = std::move(irb);
    f.axes = detail::axes_to_mask(axes.at(static_cast<std::size_t>(out)));
    return f;
  }
};

inline unsigned detail::axes_to_mask(const ir::Axes& axes) {
  unsigned mask = 0;
  for (const auto& axis : axes) {
    if (axis == "b") {
      mask |= Function::individual;
    } else if (axis == "n") {
      mask |= Function::time;
    } else if (axis == "k") {
      mask |= Function::duration;
    }
  }
  return mask;
}

class Model {
 public:
  Model(std::vector<std::string> states, std::vector<Transition> transitions,
        std::map<Transition, Function> intensities)
      : space_(make_state_space(states, transitions)) {
    for (std::size_t i = 0; i < space_.from.size(); ++i) {
      const Transition edge{space_.states[space_.from[i]], space_.states[space_.to[i]]};
      const auto at = intensities.find(edge);
      if (at == intensities.end())
        fail("No intensity assigned to transition '%s -> %s'.", edge.from.c_str(), edge.to.c_str());
      intensities_.push_back(std::move(at->second));
      intensities.erase(at);
    }
    if (!intensities.empty()) {
      const Transition& edge = intensities.begin()->first;
      fail("Intensity assigned to undeclared transition '%s -> %s'.", edge.from.c_str(),
           edge.to.c_str());
    }
  }

  const StateSpace& state_space() const {
    return space_;
  }
  const Function& intensity(int transition) const {
    return intensities_.at(transition);
  }

 private:
  StateSpace space_;
  std::vector<Function> intensities_;
};

struct InitialState {
  std::string state;
  // scalar or one value per individual
  std::vector<double> mass{1.0};
  std::vector<double> duration{0.0};
};

struct CashflowPayment {
  std::variant<std::string, Transition> where;
  Function amount;
  std::vector<double> event;  // time or duration target, scalar or per individual
  std::string shared_core;
  Function weight{1.0};  // for a payment backed by a shared core
};

struct CashflowComponent {
  std::string name;
  Kind kind;
  std::vector<CashflowPayment> payments;
};

struct Cashflows {
  std::vector<CashflowComponent> components;
  std::map<std::string, Function> cores;
};

struct ProbabilityOutput {
  std::string name = "occupancy";
  plan::Output type = plan::OUTPUT_STATE;
};

struct CashflowOutput {
  std::string name;
  ViewType type = VIEW_TOTAL;
  std::vector<std::string> members;
  bool terminal = false;
  Function weight{1.0};
  std::vector<NamedColumn> columns{};  // the leaves of VIEW_TABLE
  bool frame = false;                  // also returned as a view frame (smflow/view_frame.h)
  std::vector<double> coeffs{};  // optional per-member coefficients for VIEW_GROUP (empty = 1)
};

inline CashflowOutput present_value(std::string name, double rate,
                                    std::vector<std::string> members = {}) {
  if (!std::isfinite(rate) || rate <= -1)
    fail("Present-value rate must be finite and greater than -1.");
  const double force = std::log1p(rate);
  const ViewType type = members.empty() ? VIEW_TOTAL : VIEW_GROUP;
  return {
      std::move(name), type, std::move(members), true,
      Function([force](double t, double, int) { return std::exp(-force * t); }, Function::time)};
}

using Output = std::variant<ProbabilityOutput, CashflowOutput>;

struct SolveRequest {
  std::vector<InitialState> initial;
  plan::GridInput grid;
  int individuals = 1;
  std::vector<Output> outputs{ProbabilityOutput{}};
};

struct Execution {
  int threads = 1;
  std::function<void()> interrupt;  // called on the calling thread, may throw
  const KernelEntry* kernel = nullptr;
  std::function<const KernelEntry*(const char* structure)> kernel_provider;
  bool group = true;

  Execution() = default;
  Execution(int threads_in, std::function<void()> interrupt_in = {})
      : threads(threads_in), interrupt(std::move(interrupt_in)) {}
};

struct ResultArray {
  std::string name;
  std::vector<std::string> axes;
  std::vector<int> dimensions;
  std::vector<double> values;  // column-major, first axis fastest
};

struct OutputResult {
  std::string name;
  std::vector<ResultArray> arrays;
};

struct Result {
  std::vector<std::string> states;
  std::vector<double> times;
  std::vector<double> durations;  // regular duration cell midpoints, when recorded
  std::vector<OutputResult> outputs;

  const OutputResult& at(const std::string& name) const {
    for (const auto& output : outputs)
      if (output.name == name)
        return output;
    fail("Unknown output '%s'.", name.c_str());
  }
};

}  // namespace model
}  // namespace smflow

#endif  // SMFLOW_DETAIL_MODEL_SOLVE_TYPES_H
