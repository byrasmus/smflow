#include "smflow/c_api.h"

#include <algorithm>
#include <cstring>
#include <exception>
#include <limits>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>

#include "smflow/ir.h"
#include "smflow/jit.h"
#include "smflow/runtime/builtin_kernels.h"
#include "smflow/runtime/compiler_diagnostics.h"
#include "smflow/runtime/ir_cache.h"
#include "smflow/runtime/native_block.h"
#include "smflow/solve.h"

SMFLOW_DEFINE_BUILTIN_KERNELS()

namespace model = smflow::model;

struct smflow_v1_model {
  explicit smflow_v1_model(model::Model prepared) : value(std::move(prepared)) {}

  model::Model value;
};
struct smflow_v1_result {
  explicit smflow_v1_result(model::Result solved) : value(std::move(solved)) {}

  model::Result value;
};
struct smflow_v1_ir {
  smflow::ir::Graph graph;
};
struct smflow_v1_compiled_fn {
  std::shared_ptr<smflow::jit::CompiledIr> mod;
  std::size_t data_count = 0;
  std::size_t param_count = 0;
};
struct smflow_v1_bound_fn {
  explicit smflow_v1_bound_fn(model::Function fn) : value(std::move(fn)) {}

  model::Function value;
};

namespace {

static_assert(std::is_same<int, int32_t>::value, "The C ABI requires 32-bit int dimensions.");
struct Cancelled {};

void report(char* message, size_t size, const char* text) noexcept {
  if (!message || size == 0)
    return;
  const size_t n = std::min(size - 1, std::strlen(text));
  std::memcpy(message, text, n);
  message[n] = '\0';
}

template <class Handle, class F>
int32_t invoke(Handle** out, char* message, size_t size, F create) noexcept {
  if (!out) {
    report(message, size, "A destination handle is required.");
    return SMFLOW_V1_ERROR;
  }
  *out = nullptr;
  try {
    *out = create().release();
    report(message, size, "");
    return SMFLOW_V1_OK;
  } catch (const Cancelled&) {
    report(message, size, "Solve cancelled.");
    return SMFLOW_V1_CANCELLED;
  } catch (const std::exception& e) {
    report(message, size, e.what());
  } catch (...) {
    report(message, size, "Unknown native error.");
  }
  return SMFLOW_V1_ERROR;
}

void check_array(const void* data, size_t count, const char* name) {
  if (count != 0 && !data)
    smflow::fail("Missing %s array.", name);
  if (count > static_cast<size_t>(std::numeric_limits<int>::max()))
    smflow::fail("Too many %s.", name);
}

std::string name(const char* text, const char* context) {
  if (!text || !*text)
    smflow::fail("Missing %s name.", context);
  return text;
}

std::vector<std::string> names(const char* const* text, size_t count, const char* context) {
  check_array(text, count, context);
  std::vector<std::string> out;
  out.reserve(count);
  for (size_t i = 0; i < count; ++i)
    out.push_back(name(text[i], context));
  return out;
}

std::vector<double> values(smflow_v1_values in, const char* context) {
  check_array(in.values, in.count, context);
  return in.count ? std::vector<double>(in.values, in.values + in.count) : std::vector<double>{};
}

int32_t bound_eval_sentinel(void*, double, double, int32_t, double*) noexcept {
  return SMFLOW_V1_ERROR;
}

model::Function function(smflow_v1_function in) {
  if (in.evaluate == &bound_eval_sentinel) {
    if (in.user == nullptr) {
      smflow::fail("Invalid bound function handle.");
    }
    return static_cast<const smflow_v1_bound_fn*>(in.user)->value;
  }
  if (!in.evaluate)
    return in.constant;
  return model::Function(
      [in](double t, double d, int i) {
        double value = std::numeric_limits<double>::quiet_NaN();
        if (in.evaluate(in.user, t, d, i, &value))
          smflow::fail("Model callback failed at individual %d.", i);
        return value;
      },
      in.axes);
}

model::Function weight(const smflow_v1_function* in) {
  return in ? function(*in) : model::Function(1);
}

bool flag(int32_t in, const char* context) {
  if (in != 0 && in != 1)
    smflow::fail("%s must be 0 or 1.", context);
  return in == 1;
}

smflow::plan::Limit limit(const smflow_v1_limit& in) {
  return {flag(in.set, "Limit set flag"), in.value};
}

model::SolveRequest solve_request(const smflow_v1_request& in) {
  model::SolveRequest out;
  out.grid = {in.horizon,
              in.steps_per_unit,
              in.record_every,
              limit(in.probability_limit),
              limit(in.intensity_limit),
              limit(in.payment_limit)};
  out.individuals = in.individuals;
  check_array(in.initial, in.initial_count, "initial states");
  for (size_t i = 0; i < in.initial_count; ++i) {
    const auto& x = in.initial[i];
    out.initial.push_back(
        {name(x.state, "initial state"), values(x.mass, "initial masses"),
         x.duration.count ? values(x.duration, "initial durations") : std::vector<double>{0}});
  }
  check_array(in.outputs, in.output_count, "outputs");
  if (in.output_count != 0)
    out.outputs.clear();
  for (size_t i = 0; i < in.output_count; ++i) {
    const auto& x = in.outputs[i];
    std::string id = name(x.name, "output");
    if (x.kind == SMFLOW_V1_PROBABILITY && x.type >= SMFLOW_V1_OCCUPANCY &&
        x.type <= SMFLOW_V1_FULL) {
      out.outputs.push_back(
          model::ProbabilityOutput{std::move(id), static_cast<smflow::plan::Output>(x.type)});
    } else if (x.kind == SMFLOW_V1_CASHFLOW && x.type >= SMFLOW_V1_RAW &&
               x.type <= SMFLOW_V1_BY_KIND) {
      out.outputs.push_back(
          model::CashflowOutput{std::move(id), static_cast<model::ViewType>(x.type),
                                names(x.members, x.member_count, "view component"),
                                flag(x.cumulate, "Cumulate"), weight(x.weight)});
    } else {
      smflow::fail("Unknown output kind or type for '%s'.", id.c_str());
    }
  }
  return out;
}

model::Cashflows cashflow_request(const smflow_v1_request& in) {
  model::Cashflows out;
  check_array(in.cores, in.core_count, "payment cores");
  for (size_t i = 0; i < in.core_count; ++i) {
    const auto& x = in.cores[i];
    const std::string id = name(x.name, "cashflow core");
    if (!out.cores.emplace(id, function(x.amount)).second)
      smflow::fail("Duplicate cashflow core '%s'.", id.c_str());
  }
  check_array(in.cashflows, in.cashflow_count, "cashflow components");
  for (size_t i = 0; i < in.cashflow_count; ++i) {
    const auto& x = in.cashflows[i];
    const std::string id = name(x.name, "cashflow component");
    if (x.kind < SMFLOW_V1_STATE_RATE || x.kind > SMFLOW_V1_DURATION_EVENT) {
      smflow::fail("Unknown cashflow kind for '%s'.", id.c_str());
    }
    model::CashflowComponent component{id, static_cast<model::Kind>(x.kind), {}};
    check_array(x.payments, x.count, "payments");
    for (size_t j = 0; j < x.count; ++j) {
      const auto& p = x.payments[j];
      model::CashflowPayment payment{
          name(p.state, "payment state"), function(p.amount), values(p.event, "payment events"),
          p.shared_core ? name(p.shared_core, "cashflow core") : "", weight(p.weight)};
      if (x.kind == SMFLOW_V1_TRANSITION_LUMP) {
        payment.where = model::Transition{std::get<std::string>(payment.where),
                                          name(p.target, "payment target")};
      }
      component.payments.push_back(std::move(payment));
    }
    out.components.push_back(std::move(component));
  }
  return out;
}

const model::OutputResult* output_at(const smflow_v1_result* result, size_t output) noexcept {
  return result && output < result->value.outputs.size() ? &result->value.outputs[output] : nullptr;
}

const model::ResultArray* array_at(const smflow_v1_result* result, size_t output,
                                   size_t array) noexcept {
  const auto* view = output_at(result, output);
  return view && array < view->arrays.size() ? &view->arrays[array] : nullptr;
}

smflow_v1_values borrow(const std::vector<double>& x) noexcept {
  return {x.data(), x.size()};
}

}  // namespace

int32_t smflow_v1_prepare(const char* const* states, size_t state_count,
                          const smflow_v1_transition* transitions, size_t transition_count,
                          smflow_v1_model** out, char* message, size_t message_size) {
  return invoke(out, message, message_size, [&] {
    auto state_names = names(states, state_count, "state");
    check_array(transitions, transition_count, "transitions");
    std::vector<model::Transition> edges;
    edges.reserve(transition_count);
    std::map<model::Transition, model::Function> intensities;
    for (size_t i = 0; i < transition_count; ++i) {
      const auto& x = transitions[i];
      model::Transition edge{name(x.from, "transition source"), name(x.to, "transition target")};
      intensities.emplace(edge, function(x.intensity));
      edges.push_back(std::move(edge));
    }
    return std::make_unique<smflow_v1_model>(
        model::Model(std::move(state_names), std::move(edges), std::move(intensities)));
  });
}

int32_t smflow_v1_solve(const smflow_v1_model* model, const smflow_v1_request* request,
                        smflow_v1_result** out, char* message, size_t message_size) {
  return invoke(out, message, message_size, [&] {
    if (!model || !request)
      smflow::fail("A prepared model and a solve request are required.");
    model::Execution execution{};
    execution.threads = request->threads;
    execution.kernel_provider = smflow::runtime::builtin_kernel_provider;
    if (request->cancel) {
      execution.interrupt = [request] {
        if (request->cancel(request->cancel_user))
          throw Cancelled{};
      };
      execution.interrupt();
    }
    auto solved =
        model::solve(model->value, solve_request(*request), cashflow_request(*request), execution);
    return std::make_unique<smflow_v1_result>(std::move(solved));
  });
}

void smflow_v1_free_model(smflow_v1_model* model) {
  std::unique_ptr<smflow_v1_model> owner(model);
}
void smflow_v1_free_result(smflow_v1_result* result) {
  std::unique_ptr<smflow_v1_result> owner(result);
}

smflow_v1_result_info smflow_v1_info(const smflow_v1_result* result) {
  if (!result)
    return {};
  const auto& x = result->value;
  return {x.states.size(), x.outputs.size(), borrow(x.times), borrow(x.durations)};
}

const char* smflow_v1_state(const smflow_v1_result* result, size_t state) {
  return result && state < result->value.states.size() ? result->value.states[state].c_str()
                                                       : nullptr;
}

const char* smflow_v1_output_name(const smflow_v1_result* result, size_t output) {
  const auto* x = output_at(result, output);
  return x ? x->name.c_str() : nullptr;
}

size_t smflow_v1_array_count(const smflow_v1_result* result, size_t output) {
  const auto* x = output_at(result, output);
  return x ? x->arrays.size() : 0;
}

int32_t smflow_v1_get_array(const smflow_v1_result* result, size_t output, size_t array,
                            smflow_v1_array* out) {
  const auto* x = array_at(result, output, array);
  if (!out)
    return 0;
  *out = x ? smflow_v1_array{x->name.c_str(), x->dimensions.data(), x->dimensions.size(),
                             borrow(x->values)}
           : smflow_v1_array{};
  return x ? 1 : 0;
}

const char* smflow_v1_axis(const smflow_v1_result* result, size_t output, size_t array,
                           size_t axis) {
  const auto* x = array_at(result, output, array);
  return x && axis < x->axes.size() ? x->axes[axis].c_str() : nullptr;
}

int32_t smflow_v1_ir_create(smflow_v1_ir** out, char* message, size_t message_size) {
  return invoke(out, message, message_size, [] { return std::make_unique<smflow_v1_ir>(); });
}

void smflow_v1_ir_free(smflow_v1_ir* ir) {
  std::unique_ptr<smflow_v1_ir> owner(ir);
}

int32_t smflow_v1_ir_const(smflow_v1_ir* ir, double value) {
  if (!ir) {
    return -1;
  }
  try {
    return ir->graph.add("const", {}, value);
  } catch (...) {
    return -1;
  }
}

int32_t smflow_v1_ir_leaf(smflow_v1_ir* ir, const char* nm) {
  if (!ir || !nm || !*nm) {
    return -1;
  }
  try {
    return ir->graph.add("leaf", {}, smflow::ir::missing_value(), nm);
  } catch (...) {
    return -1;
  }
}

int32_t smflow_v1_ir_ext(smflow_v1_ir* ir, const char* nm) {
  if (!ir || !nm || !*nm) {
    return -1;
  }
  try {
    return ir->graph.add("ext", {}, smflow::ir::missing_value(), nm);
  } catch (...) {
    return -1;
  }
}

int32_t smflow_v1_ir_op(smflow_v1_ir* ir, const char* op, const int32_t* args, size_t arg_count) {
  if (!ir || !op || !*op || (arg_count > 0 && !args)) {
    return -1;
  }
  try {
    std::vector<int> a;
    a.reserve(arg_count);
    for (size_t i = 0; i < arg_count; ++i) {
      a.push_back(args[i]);
    }
    return ir->graph.add(op, a);
  } catch (...) {
    return -1;
  }
}

int32_t smflow_v1_ir_compile(const smflow_v1_ir* ir, int32_t out_node,
                             const char* const* data_names, size_t data_count,
                             const char* const* param_names, size_t param_count, int32_t allow_jit,
                             smflow_v1_compiled_fn** out, char* message, size_t message_size) {
  return invoke(out, message, message_size, [&] {
    if (!ir) {
      smflow::fail("An IR graph handle is required.");
    }
    if (out_node < 0 || out_node >= ir->graph.size()) {
      smflow::fail("IR output node %d is out of range.", out_node);
    }
    const auto dnames = names(data_names, data_count, "data column");
    const auto pnames = names(param_names, param_count, "parameter");
    const bool jit_ok = allow_jit != 0;
    const std::string key =
        smflow::runtime::ir_compile_cache_key(ir->graph, out_node, dnames, pnames, jit_ok);
    auto mod = smflow::runtime::compile_ir_cached(ir->graph, out_node, dnames, pnames, jit_ok,
                                                  smflow::jit::StageConfig{}, key);
    if (!mod || !mod->ok()) {
      smflow::fail("Failed to compile IR graph.");
    }
    auto handle = std::make_unique<smflow_v1_compiled_fn>();
    handle->mod = std::move(mod);
    handle->data_count = dnames.size();
    handle->param_count = pnames.size();
    return handle;
  });
}

void smflow_v1_compiled_fn_free(smflow_v1_compiled_fn* fn) {
  std::unique_ptr<smflow_v1_compiled_fn> owner(fn);
}

int32_t smflow_v1_compiled_fn_is_jit(const smflow_v1_compiled_fn* fn) {
  return (fn && fn->mod && fn->mod->is_jit()) ? 1 : 0;
}

int32_t smflow_v1_compiled_fn_eval_row(const smflow_v1_compiled_fn* fn, double time,
                                       const double* duration, int32_t count, const double* data,
                                       const double* const* params, const size_t* param_lengths,
                                       size_t param_count, double* out, char* message,
                                       size_t message_size) {
  try {
    if (!fn || !fn->mod || !fn->mod->ok()) {
      smflow::fail("A valid compiled IR function handle is required.");
    }
    if (count < 0) {
      smflow::fail("Duration count must be non-negative.");
    }
    if (count > 0 && (!duration || !out)) {
      smflow::fail("Duration and output arrays are required.");
    }
    if (fn->data_count > 0 && !data) {
      smflow::fail("Covariate data row is required.");
    }
    if (param_count != fn->param_count) {
      smflow::fail("Expected %llu parameter vectors, got %llu.",
                   static_cast<unsigned long long>(fn->param_count),
                   static_cast<unsigned long long>(param_count));
    }
    const auto par_block = smflow::runtime::pack_compiled_ir_params(
        fn->mod->is_jit(), params, param_lengths, param_count, fn->mod->bytecode());
    if (count > 0) {
      const double zero = 0.0;
      fn->mod->row_fn()(time, duration, count, data ? data : &zero, par_block.data(), out);
    }
    report(message, message_size, "");
    return SMFLOW_V1_OK;
  } catch (const std::exception& e) {
    report(message, message_size, e.what());
  } catch (...) {
    report(message, message_size, "Unknown native error.");
  }
  return SMFLOW_V1_ERROR;
}

int32_t smflow_v1_bind_ir(const smflow_v1_ir* ir, int32_t out_node, const char* const* data_names,
                          const double* const* data_cols, size_t data_count, int32_t individuals,
                          const char* const* param_names, const double* const* param_vals,
                          const size_t* param_lengths, size_t param_count, int32_t allow_jit,
                          smflow_v1_bound_fn** out, char* message, size_t message_size) {
  return invoke(out, message, message_size, [&] {
    if (!ir) {
      smflow::fail("An IR graph handle is required.");
    }
    const auto dnames = names(data_names, data_count, "data column");
    check_array(data_cols, data_count, "data columns");
    std::vector<const double*> dcols(data_cols, data_cols + data_count);
    const auto pnames = names(param_names, param_count, "parameter");
    check_array(param_vals, param_count, "parameter values");
    check_array(param_lengths, param_count, "parameter lengths");
    std::vector<std::vector<double>> pvals;
    pvals.reserve(param_count);
    for (size_t i = 0; i < param_count; ++i) {
      if (param_lengths[i] > 0 && !param_vals[i]) {
        smflow::fail("Missing parameter vector '%s'.", pnames[i].c_str());
      }
      pvals.emplace_back(param_vals[i], param_vals[i] + param_lengths[i]);
    }
    return std::make_unique<smflow_v1_bound_fn>(model::Function::from_ir(
        ir->graph, out_node, dnames, dcols, individuals, pnames, std::move(pvals), allow_jit != 0));
  });
}

int32_t smflow_v1_bind_native(smflow_v1_row_fn row_fn, smflow_v1_points_fn points_fn,
                              const double* x, size_t x_count, int32_t nx, const double* par,
                              size_t par_count, uint32_t axes, smflow_v1_bound_fn** out,
                              char* message, size_t message_size) {
  return invoke(out, message, message_size, [&] {
    if (!row_fn) {
      smflow::fail("A native row function pointer is required.");
    }
    check_array(x, x_count, "covariates");
    check_array(par, par_count, "parameters");
    auto x_copy = std::make_shared<std::vector<double>>(
        x_count > 0 ? std::vector<double>(x, x + x_count) : std::vector<double>{0.0});
    auto par_copy = std::make_shared<std::vector<double>>(
        par_count + smflow::runtime::kParGuardSize, std::numeric_limits<double>::quiet_NaN());
    if (par_count > 0) {
      std::memcpy(par_copy->data(), par, par_count * sizeof(double));
    }
    struct OwnedBuffers {
      std::shared_ptr<std::vector<double>> x;
      std::shared_ptr<std::vector<double>> par;
    };
    auto keep = std::make_shared<OwnedBuffers>(OwnedBuffers{x_copy, par_copy});
    return std::make_unique<smflow_v1_bound_fn>(
        model::Function::native(row_fn, points_fn, x_copy->data(), x_copy->size(), nx,
                                par_copy->data(), par_copy->size(), axes, std::move(keep)));
  });
}

void smflow_v1_bound_fn_free(smflow_v1_bound_fn* fn) {
  std::unique_ptr<smflow_v1_bound_fn> owner(fn);
}

smflow_v1_function smflow_v1_bound_function(const smflow_v1_bound_fn* fn) {
  if (!fn) {
    return {0.0, 0u, nullptr, nullptr};
  }
  return {0.0, fn->value.axes, &bound_eval_sentinel, const_cast<smflow_v1_bound_fn*>(fn)};
}

const char* smflow_v1_jit_arch(void) {
  return smflow::jit::jit_arch();
}

const char* smflow_v1_simd_info(void) {
  static const std::string info = smflow::runtime::simd_info();
  return info.c_str();
}
