// Compiled intensities and payments for smflow.
//
// Each function gives the value at ONE point: clock time `t` and duration `d`
// (both of type `real`), for one individual. smflow evaluates it for
// several durations at a time with SIMD instructions and calls it directly
// from its parallel solver, so nothing here deals with loops, threads or
// instruction sets.
//
// SM_POINT_SOURCE(name, N_DATA, N_PARAMS, ...) fixes how many data columns and
// parameters the function may read and attaches the source text to the pointer
// so smflow treats it as tier A-opaque: in.x<I>() / in.par<I>() outside that
// range is a compile error, so the package refuses to install instead of
// reading the wrong number. The sizes and names are stamped into the pointer
// and checked again by smflow when a model is solved.
//
// Rules for the function body:
//   * values that depend on t or d are declared `real` (or `auto`);
//     covariates and parameters are plain `double`;
//   * write select(condition, a, b) instead of condition ? a : b;
//   * SM_USING_MATH gives fast, accurate exp, log, log1p, expm1, tanh,
//     sigmoid, softplus, sin, cos, sqrt, fabs, fmin, fmax and pow.

#include <Rcpp.h>
#include <smflow_plugin.h>

// Mortality of the disabled: a * exp(b * (age + t - 20)) * (1 + c * exp(-d)).
// data = {age}; params = {mort_a, mort_b, mort_c}
SM_POINT_SOURCE(disabled_mortality, 1, 3, SM_USING_MATH; const double age = in.x<0>();
                const double a = in.par<0>(); const double b = in.par<1>();
                const double c = in.par<2>();
                return a * exp(b * (age + t - 20.0)) * (1.0 + c * exp(-d)););

// Recovery: a * exp(-b * d) + c. data = {}; params = {rec_a, rec_b, rec_c}
SM_POINT_SOURCE(recovery, 0, 3, SM_USING_MATH;
                return in.par<0>() * exp(-in.par<1>() * d) + in.par<2>(););

// Disability annuity: replacement * salary after the waiting period.
// data = {salary}; params = {replacement, waiting}
SM_POINT_SOURCE(annuity, 1, 2, SM_USING_MATH; const double amount = in.par<0>() * in.x<0>();
                return select(d >= in.par<1>(), amount, 0.0););

// The names (data columns first, then parameters) are compiled into the
// pointers; the compiler checks there is exactly one name per input.

// [[Rcpp::export(.disabled_mortality_pointer)]]
SEXP disabled_mortality_pointer() {
  return smflow::sm_point<disabled_mortality>("age", "mort_a", "mort_b", "mort_c");
}

// [[Rcpp::export(.recovery_pointer)]]
SEXP recovery_pointer() {
  return smflow::sm_point<recovery>("rec_a", "rec_b", "rec_c");
}

// [[Rcpp::export(.annuity_pointer)]]
SEXP annuity_pointer() {
  return smflow::sm_point<annuity>("salary", "replacement", "waiting");
}
