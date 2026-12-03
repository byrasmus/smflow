// R adapter for built-in fused kernels (runtime/include/smflow/runtime/builtin_kernels.h).

#include <Rcpp.h>
#include <smflow/runtime/builtin_kernels.h>

#include <string>

#include "../inst/include/smflow_plugin.h"

SMFLOW_DEFINE_BUILTIN_KERNELS()

namespace {

template <class F>
Rcpp::RObject fn_xptr(F f) {
  return Rcpp::RObject(R_MakeExternalPtrFn(smflow::sm_dl_func(f), R_NilValue, R_NilValue));
}

}  // namespace

// Look up a built-in fused kernel compiled into smflow at install time.
// Returns NULL if `structure` is not in the built-in set.
// [[Rcpp::export(.sm_builtin_kernel, rng = false)]]
SEXP sm_builtin_kernel(const std::string& structure) {
  const smflow::runtime::BuiltinKernelEntry* entry =
      smflow::runtime::find_builtin_kernel(structure);
  if (entry == nullptr) {
    return R_NilValue;
  }
  return Rcpp::List::create(
      Rcpp::Named("solve") = fn_xptr(entry->solve), Rcpp::Named("work") = fn_xptr(entry->work),
      Rcpp::Named("lanes") = fn_xptr(entry->lanes), Rcpp::Named("check") = fn_xptr(entry->check),
      Rcpp::Named("builtin") = true);
}
