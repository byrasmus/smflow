#ifndef SMFLOW_R_OWNED_EXTERNAL_POINTER_H
#define SMFLOW_R_OWNED_EXTERNAL_POINTER_H

#include <Rcpp.h>

#include <memory>

namespace smflow_r {

template <class Object>
Rcpp::XPtr<Object> owned_external_pointer(std::unique_ptr<Object> object, SEXP tag = R_NilValue) {
  Rcpp::XPtr<Object> handle(object.get(), true, tag);
  object.release();
  return handle;
}

}  // namespace smflow_r

#endif  // SMFLOW_R_OWNED_EXTERNAL_POINTER_H
