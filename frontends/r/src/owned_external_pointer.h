#ifndef SMKOV_R_OWNED_EXTERNAL_POINTER_H
#define SMKOV_R_OWNED_EXTERNAL_POINTER_H

#include <Rcpp.h>

#include <memory>

namespace smkov_r {

template <class Object>
Rcpp::XPtr<Object> owned_external_pointer(std::unique_ptr<Object> object, SEXP tag = R_NilValue) {
  Rcpp::XPtr<Object> handle(object.get(), true, tag);
  object.release();
  return handle;
}

}  // namespace smkov_r

#endif  // SMKOV_R_OWNED_EXTERNAL_POINTER_H
