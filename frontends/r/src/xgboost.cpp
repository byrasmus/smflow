// R binding of the XGBoost forests (smflow/xgboost_forest.h): R/xgboost.R
// reads the JSON and hands each tree's arrays to the engine, which checks,
// packs and evaluates them.

#include <Rcpp.h>

#include <string>
#include <vector>

#include "../inst/include/smflow/xgboost_forest.h"
#include "../inst/include/smflow_plugin.h"
#include "r_errors.h"

using namespace Rcpp;
namespace xgb = smflow::xgboost;

// Check, pack, and build a forest parameter block and optional specialized C++
// source in a single pass without round-tripping through R node matrices.
// [[Rcpp::export(.sm_xgboost_build, rng = false)]]
List sm_xgboost_build(List trees, std::vector<std::string> features, double base, bool log_link,
                      std::string label) {
  std::vector<xgb::Tree> in(trees.size());
  std::vector<List> keep(trees.size());
  for (R_xlen_t i = 0; i < trees.size(); ++i) {
    keep[i] = as<List>(trees[i]);
    const List& tree = keep[i];
    const NumericVector left = tree["left"], right = tree["right"], feature = tree["feature"],
                        default_left = tree["default"], value = tree["value"];
    const R_xlen_t size = left.size();
    if (right.size() != size || feature.size() != size || default_left.size() != size ||
        value.size() != size) {
      stop("%s: tree %d: node arrays differ in length.", label, static_cast<int>(i));
    }
    in[i].left = left.begin();
    in[i].right = right.begin();
    in[i].feature = feature.begin();
    in[i].default_left = default_left.begin();
    in[i].value = value.begin();
    in[i].size = static_cast<int>(size);
    in[i].deleted = as<int>(tree["deleted"]);
  }
  xgb::BuiltForest built;
  SM_R_ERRORS(built = xgb::build_forest(in, features, base, log_link, label.c_str());)
  return List::create(_["params"] = wrap(built.params), _["data"] = wrap(built.data_names),
                      _["uses_t"] = built.uses_t, _["uses_d"] = built.uses_d,
                      _["n_jumps"] = built.n_jumps,
                      _["code"] = built.code.empty() ? R_NilValue : wrap(built.code));
}

// [[Rcpp::export(.sm_xgboost_pointers, rng = false)]]
List sm_xgboost_pointers() {
  RObject row(R_MakeExternalPtrFn(smflow::sm_dl_func(&xgb::forest_row), R_NilValue, R_NilValue));
  RObject points(
      R_MakeExternalPtrFn(smflow::sm_dl_func(&xgb::forest_points), R_NilValue, R_NilValue));
  return List::create(_["ptr"] = row, _["points"] = points);
}

// [[Rcpp::export(.sm_xgboost_paths, rng = false)]]
NumericVector sm_xgboost_paths(NumericVector x, NumericVector par, int nb, int nx, int threads) {
  std::size_t cells = 0;
  SM_R_ERRORS(cells =
                  xgb::paths_output_size(par.begin(), static_cast<std::size_t>(par.size()), nb);)
  NumericVector paths = no_init(static_cast<R_xlen_t>(cells));
  SM_R_ERRORS(xgb::prepare_paths(par.begin(), x.begin(), static_cast<std::size_t>(x.size()), nb, nx,
                                 threads, paths.begin());)
  return paths;
}
