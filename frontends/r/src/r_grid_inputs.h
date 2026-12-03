#ifndef SMFLOW_R_GRID_INPUTS_H
#define SMFLOW_R_GRID_INPUTS_H

#include <Rcpp.h>

#include <cstddef>

#include "../inst/include/smflow/plan.h"
#include "../inst/include/smflow/tabulate.h"

namespace smflow_r {

inline smflow::plan::Limit limit_from_r(SEXP value) {
  if (Rf_isNull(value)) {
    return {};
  }
  smflow::plan::Limit limit;
  limit.set = true;
  limit.value = Rcpp::as<double>(value);
  return limit;
}

class TableCoordinate {
 public:
  explicit TableCoordinate(const Rcpp::List& input)
      : values_(input["v"]),
        view_{values_.begin(), static_cast<std::size_t>(values_.size()),
              Rcpp::as<double>(input["sb"]), Rcpp::as<double>(input["sn"]),
              Rcpp::as<double>(input["sk"])} {}

  const smflow::table::TableCoord& view() const {
    return view_;
  }

 private:
  // Keep the coerced vector alive while the engine borrows its buffer.
  Rcpp::NumericVector values_;
  smflow::table::TableCoord view_;
};

}  // namespace smflow_r

#endif  // SMFLOW_R_GRID_INPUTS_H
