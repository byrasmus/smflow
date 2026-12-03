#include "smflow/c_api.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int32_t constant(void* user, double time, double duration, int32_t individual, double* out) {
  (void)time;
  (void)duration;
  (void)individual;
  *out = *(const double*)user;
  return 0;
}

static int32_t cancel(void* user) {
  (void)user;
  return 1;
}

static int within(double value, double expected) {
  return value > expected - 1e-12 && value < expected + 1e-12;
}

static void native_hazard_row(double t, const double* d, int32_t n, const double* x,
                              const double* par, double* out) {
  const double rate = par[0] * exp(0.05 * (x[0] + t - 40.0));
  for (int32_t k = 0; k < n; ++k) {
    out[k] = rate * (1.0 + 0.5 * exp(-d[k]));
  }
}

static int32_t callback_hazard(void* user, double t, double d, int32_t i, double* out) {
  const double* ages = (const double*)user;
  *out = 0.008 * exp(0.05 * (ages[i] + t - 40.0)) * (1.0 + 0.5 * exp(-d));
  return 0;
}

static int check_c_abi_ir_and_native(void) {
  char msg[256] = "";
  smflow_v1_ir* ir = NULL;
  if (smflow_v1_ir_create(&ir, msg, sizeof(msg)) != SMFLOW_V1_OK)
    return 0;

  const int32_t nt = smflow_v1_ir_leaf(ir, "t");
  const int32_t nd = smflow_v1_ir_leaf(ir, "d");
  const int32_t nage = smflow_v1_ir_leaf(ir, "age");
  const int32_t nrate = smflow_v1_ir_leaf(ir, "rate");
  const int32_t c005 = smflow_v1_ir_const(ir, 0.05);
  const int32_t c40 = smflow_v1_ir_const(ir, 40.0);
  const int32_t c1 = smflow_v1_ir_const(ir, 1.0);
  const int32_t c05 = smflow_v1_ir_const(ir, 0.5);

  const int32_t a_add1[2] = {nage, nt};
  const int32_t n_at = smflow_v1_ir_op(ir, "+", a_add1, 2);
  const int32_t a_sub1[2] = {n_at, c40};
  const int32_t n_diff = smflow_v1_ir_op(ir, "-", a_sub1, 2);
  const int32_t a_mul1[2] = {c005, n_diff};
  const int32_t n_arg1 = smflow_v1_ir_op(ir, "*", a_mul1, 2);
  const int32_t n_exp1 = smflow_v1_ir_op(ir, "exp", &n_arg1, 1);
  const int32_t a_mul2[2] = {nrate, n_exp1};
  const int32_t n_left = smflow_v1_ir_op(ir, "*", a_mul2, 2);

  const int32_t n_negd = smflow_v1_ir_op(ir, "neg", &nd, 1);
  const int32_t n_expd = smflow_v1_ir_op(ir, "exp", &n_negd, 1);
  const int32_t a_mul3[2] = {c05, n_expd};
  const int32_t n_scaled = smflow_v1_ir_op(ir, "*", a_mul3, 2);
  const int32_t a_add2[2] = {c1, n_scaled};
  const int32_t n_right = smflow_v1_ir_op(ir, "+", a_add2, 2);

  const int32_t a_out[2] = {n_left, n_right};
  const int32_t n_out = smflow_v1_ir_op(ir, "*", a_out, 2);
  if (n_out < 0) {
    smflow_v1_ir_free(ir);
    return 0;
  }

  /* Standalone IR JIT compile + row evaluation */
  const char* dnames[1] = {"age"};
  const char* pnames[1] = {"rate"};
  smflow_v1_compiled_fn* cfn = NULL;
  int ok = smflow_v1_ir_compile(ir, n_out, dnames, 1, pnames, 1, 1, &cfn, msg, sizeof(msg)) ==
           SMFLOW_V1_OK;
  if (ok) {
    const double durs[3] = {0.0, 1.0, 2.5};
    const double row_x[1] = {50.0};
    const double rate_v[1] = {0.008};
    const double* pvals[1] = {rate_v};
    const size_t plens[1] = {1};
    double out[3] = {0};
    ok = smflow_v1_compiled_fn_eval_row(cfn, 2.0, durs, 3, row_x, pvals, plens, 1, out, msg,
                                        sizeof(msg)) == SMFLOW_V1_OK;
    for (int i = 0; ok && i < 3; ++i) {
      const double expected = 0.008 * exp(0.05 * (50.0 + 2.0 - 40.0)) * (1.0 + 0.5 * exp(-durs[i]));
      ok = within(out[i], expected);
    }
    const size_t oversized[1] = {SIZE_MAX};
    ok = ok &&
         smflow_v1_compiled_fn_eval_row(cfn, 2.0, durs, 3, row_x, pvals, oversized, 1, out, msg,
                                        sizeof(msg)) == SMFLOW_V1_ERROR &&
         strstr(msg, "parameter block is too large") != NULL;
  }
  smflow_v1_compiled_fn_free(cfn);

  /* End-to-end model solve: IR JIT vs native row_fn vs scalar callback */
  double ages[3] = {35.0, 50.0, 65.0};
  const double* dcols[1] = {ages};
  const double rate_v[1] = {0.008};
  const double* pvals[1] = {rate_v};
  const size_t plens[1] = {1};
  smflow_v1_bound_fn* ir_bound = NULL;
  smflow_v1_bound_fn* nat_bound = NULL;
  if (ok) {
    ok = smflow_v1_bind_ir(ir, n_out, dnames, dcols, 1, 3, pnames, pvals, plens, 1, 1, &ir_bound,
                           msg, sizeof(msg)) == SMFLOW_V1_OK &&
         smflow_v1_bind_native(native_hazard_row, NULL, ages, 3, 1, rate_v, 1,
                               SMFLOW_V1_TIME | SMFLOW_V1_DURATION | SMFLOW_V1_INDIVIDUAL,
                               &nat_bound, msg, sizeof(msg)) == SMFLOW_V1_OK;
  }

  const char* states[3] = {"healthy", "disabled", "dead"};
  double full_mass = 1.0;
  const smflow_v1_initial initial = {"healthy", {&full_mass, 1}, {NULL, 0}};
  const smflow_v1_output out_occ = {
      "occupancy", SMFLOW_V1_PROBABILITY, SMFLOW_V1_OCCUPANCY, NULL, 0, 0, NULL};
  smflow_v1_request req = {0};
  req.horizon = 5;
  req.steps_per_unit = 6;
  req.record_every = 6;
  req.individuals = 3;
  req.threads = 2;
  req.initial = &initial;
  req.initial_count = 1;
  req.outputs = &out_occ;
  req.output_count = 1;

  smflow_v1_function variants[3] = {
      {0.0, SMFLOW_V1_TIME | SMFLOW_V1_DURATION | SMFLOW_V1_INDIVIDUAL, callback_hazard, ages},
      smflow_v1_bound_function(ir_bound),
      smflow_v1_bound_function(nat_bound)};
  smflow_v1_result* results[3] = {NULL, NULL, NULL};

  for (int v = 0; ok && v < 3; ++v) {
    const smflow_v1_transition trans[3] = {{"healthy", "disabled", {0.02, 0, NULL, NULL}},
                                           {"healthy", "dead", {0.005, 0, NULL, NULL}},
                                           {"disabled", "dead", variants[v]}};
    smflow_v1_model* m = NULL;
    ok = smflow_v1_prepare(states, 3, trans, 3, &m, msg, sizeof(msg)) == SMFLOW_V1_OK &&
         smflow_v1_solve(m, &req, &results[v], msg, sizeof(msg)) == SMFLOW_V1_OK;
    smflow_v1_free_model(m);
  }
  if (ok) {
    smflow_v1_array ref_arr;
    smflow_v1_array ir_arr;
    smflow_v1_array nat_arr;
    ok = smflow_v1_get_array(results[0], 0, 0, &ref_arr) &&
         smflow_v1_get_array(results[1], 0, 0, &ir_arr) &&
         smflow_v1_get_array(results[2], 0, 0, &nat_arr) &&
         ref_arr.data.count == ir_arr.data.count && ref_arr.data.count == nat_arr.data.count;
    for (size_t i = 0; ok && i < ref_arr.data.count; ++i) {
      ok = within(ir_arr.data.values[i], ref_arr.data.values[i]) &&
           within(nat_arr.data.values[i], ref_arr.data.values[i]);
    }
  }
  for (int v = 0; v < 3; ++v) {
    smflow_v1_free_result(results[v]);
  }
  smflow_v1_bound_fn_free(ir_bound);
  smflow_v1_bound_fn_free(nat_bound);
  smflow_v1_ir_free(ir);
  if (ok) {
    ok = smflow_v1_jit_arch() != NULL && smflow_v1_simd_info() != NULL &&
         smflow_v1_simd_info()[0] != '\0';
  }
  return ok;
}

int main(void) {
  const char* states[] = {"alive", "dead"};
  double mortality = 0.1;
  double full_mass = 1;
  const smflow_v1_transition death = {"alive", "dead", {0, 0, constant, &mortality}};
  const smflow_v1_initial initial = {"alive", {&full_mass, 1}, {NULL, 0}};
  const smflow_v1_payment claim = {"alive", "dead", {100, 0, NULL, NULL}, {NULL, 0}, NULL, NULL};
  const smflow_v1_component cashflows = {"claim", SMFLOW_V1_TRANSITION_LUMP, &claim, 1};
  const smflow_v1_output outputs[] = {
      {"value", SMFLOW_V1_CASHFLOW, SMFLOW_V1_TOTAL, NULL, 0, 1, NULL},
      {"probabilities", SMFLOW_V1_PROBABILITY, SMFLOW_V1_OCCUPANCY, NULL, 0, 0, NULL}};
  smflow_v1_request request = {0};
  request.horizon = 10;
  request.steps_per_unit = request.record_every = 12;
  request.individuals = request.threads = 1;
  request.initial = &initial;
  request.initial_count = 1;
  request.cashflows = &cashflows;
  request.cashflow_count = 1;
  request.outputs = outputs;
  request.output_count = sizeof(outputs) / sizeof(outputs[0]);

  smflow_v1_model* model = NULL;
  smflow_v1_result* result = NULL;
  char message[128] = "";
  int ok =
      smflow_v1_prepare(states, 2, &death, 1, &model, message, sizeof(message)) == SMFLOW_V1_OK &&
      smflow_v1_solve(model, &request, &result, message, sizeof(message)) == SMFLOW_V1_OK;
  if (ok) {
    const smflow_v1_result_info info = smflow_v1_info(result);
    smflow_v1_array pv;
    smflow_v1_array occupancy;
    ok = info.states == 2 && info.outputs == 2 && info.times.count == 11 &&
         info.times.values[10] == 10 && strcmp(smflow_v1_state(result, 0), "alive") == 0 &&
         smflow_v1_state(result, 2) == NULL &&
         strcmp(smflow_v1_output_name(result, 1), "probabilities") == 0 &&
         smflow_v1_array_count(result, 0) == 1 && smflow_v1_get_array(result, 0, 0, &pv) &&
         pv.rank == 1 && pv.dimensions[0] == 1 && within(pv.data.values[0], 63.21205588285577) &&
         smflow_v1_get_array(result, 1, 0, &occupancy) && occupancy.rank == 3 &&
         occupancy.dimensions[0] == 11 && occupancy.dimensions[1] == 1 &&
         occupancy.dimensions[2] == 2 && strcmp(smflow_v1_axis(result, 1, 0, 2), "state") == 0 &&
         within(occupancy.data.values[10], 0.36787944117144233);
  }
  smflow_v1_free_result(result);

  if (ok) {
    request.cancel = cancel;
    ok = smflow_v1_solve(model, &request, &result, message, sizeof(message)) ==
             SMFLOW_V1_CANCELLED &&
         result == NULL && strstr(message, "cancelled") != NULL;
  }
  if (ok) {
    request.cancel = NULL;
    request.initial = NULL;
    ok = smflow_v1_solve(model, &request, &result, message, sizeof(message)) == SMFLOW_V1_ERROR &&
         result == NULL && strstr(message, "initial states") != NULL;
  }
  smflow_v1_free_result(result);
  smflow_v1_free_model(model);
  if (ok) {
    ok = check_c_abi_ir_and_native();
  }
  if (!ok)
    fprintf(stderr, "C ABI check failed (%s).\n", message);
  return !ok;
}
