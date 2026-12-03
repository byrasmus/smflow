// Whether two model descriptions have the same structure (R/solve.R,
// plan_lookup()): the objects a solve is planned from, built again, compare
// equal here when they describe the same model, so the plan made for the
// first can be used for the second with the second's functions.
//
// Two objects have the same structure when they are identical() except that
//   - a function's environment is not compared (its body, formals and
//     attributes are), and the functions are returned so that the plan uses
//     the new ones: they are evaluated, probed and checked in every solve;
//   - the identities the package makes when it builds an object
//     (new_identity() in R/state_space.R) are compared by pattern: equal
//     identities in one object must be equal in the other, in the same
//     places. They are a leaf's `uid` (a list with `fn` and `uid`), a state
//     space's `id` (a list with `states`, `keys` and `id`), a scheduled
//     event's `when_id` (a list with `when` and `when_id`) and the elements
//     of a duration event's `at_ids` (a list with `at` and `at_ids`). Every
//     other element is compared by value, whatever its name;
//   - functions are compared by pattern too: one function object used in
//     several places must be one object in the other, in the same places.
// Lists compare their names, class, dim and dimnames; the package's model
// objects carry no other attributes on lists.

#include <Rcpp.h>

#include <array>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <vector>

namespace {

struct Walk {
  // Identities and functions map to their order of first appearance.
  std::map<std::string, int> id_a;
  std::map<std::string, int> id_b;
  std::map<SEXP, int> fn_a;
  std::map<SEXP, int> fn_b;
  std::vector<SEXP> functions;  // the functions of `a` in that order
};

// identical() with num.eq = FALSE, and ignore.environment for functions. The
// flags are those of do_identical(): bit 1 compares numbers bitwise, bit 16
// compares environments; byte code and srcrefs are ignored.
bool same_value(SEXP a, SEXP b, bool function) {
  return R_compute_identical(a, b, 1 | (function ? 0 : 16));
}

bool same_attr(SEXP a, SEXP b, SEXP name) {
  return same_value(Rf_getAttrib(a, name), Rf_getAttrib(b, name), false);
}

bool has_name(SEXP names, const char* name) {
  const R_xlen_t name_count = Rf_xlength(names);
  for (R_xlen_t i = 0; i < name_count; ++i) {
    if (std::strcmp(CHAR(STRING_ELT(names, i)), name) == 0)
      return true;
  }
  return false;
}

// The identity in `x` as text (a number or a string), or false when `x` is
// not a single number or string.
bool identity_of(SEXP x, std::string& out) {
  if (Rf_xlength(x) != 1)
    return false;
  char buf[64];
  switch (TYPEOF(x)) {
    case INTSXP:
      std::snprintf(buf, sizeof buf, "i%d", INTEGER(x)[0]);
      out = buf;
      return true;
    case REALSXP:
      std::snprintf(buf, sizeof buf, "r%.17g", REAL(x)[0]);
      out = buf;
      return true;
    case STRSXP:
      if (STRING_ELT(x, 0) == NA_STRING)
        return false;
      out = std::string("s") + CHAR(STRING_ELT(x, 0));
      return true;
    default:
      return false;
  }
}

// Equal identities in the same places of both objects.
bool same_identity(Walk& w, SEXP a, SEXP b) {
  if (Rf_isNull(a) || Rf_isNull(b))
    return Rf_isNull(a) && Rf_isNull(b);
  std::string ka;
  std::string kb;
  if (!identity_of(a, ka) || !identity_of(b, kb))
    return false;
  auto ia = w.id_a.find(ka);
  auto ib = w.id_b.find(kb);
  if ((ia == w.id_a.end()) != (ib == w.id_b.end()))
    return false;
  if (ia != w.id_a.end())
    return ia->second == ib->second;
  const int order = static_cast<int>(w.id_a.size());
  w.id_a.emplace(ka, order);
  w.id_b.emplace(kb, order);
  return true;
}

// Whether element `name` of a list with names `names` is one of the
// package's identities (see the top of the file); `all` when every element
// of it is one.
bool identity_field(SEXP names, const char* name, bool& all) {
  all = false;
  if (std::strcmp(name, "uid") == 0)
    return has_name(names, "fn");
  if (std::strcmp(name, "id") == 0)
    return has_name(names, "states") && has_name(names, "keys");
  if (std::strcmp(name, "when_id") == 0)
    return has_name(names, "when");
  if (std::strcmp(name, "at_ids") == 0 && has_name(names, "at")) {
    all = true;
    return true;
  }
  return false;
}

bool walk(SEXP a, SEXP b, Walk& w, bool compare);

// The elements of `a` (and `b`), each an identity.
bool walk_identities(SEXP a, SEXP b, Walk& w, bool compare) {
  if (!compare)
    return true;
  if (TYPEOF(a) != VECSXP || TYPEOF(b) != VECSXP || Rf_xlength(a) != Rf_xlength(b) ||
      !same_attr(a, b, R_NamesSymbol)) {
    return false;
  }
  const R_xlen_t identity_count = Rf_xlength(a);
  for (R_xlen_t i = 0; i < identity_count; ++i) {
    if (!same_identity(w, VECTOR_ELT(a, i), VECTOR_ELT(b, i)))
      return false;
  }
  return true;
}

bool walk(SEXP a, SEXP b, Walk& w, bool compare) {
  if (TYPEOF(a) == CLOSXP) {
    auto ia = w.fn_a.find(a);
    if (ia == w.fn_a.end()) {
      w.fn_a.emplace(a, static_cast<int>(w.functions.size()));
      w.functions.push_back(a);
    }
    if (!compare)
      return true;
    if (TYPEOF(b) != CLOSXP || !same_value(a, b, true))
      return false;
    auto ib = w.fn_b.find(b);
    const int order_a = w.fn_a[a];
    if (ib == w.fn_b.end()) {
      w.fn_b.emplace(b, order_a);
      return ia == w.fn_a.end();  // both seen for the first time
    }
    return ib->second == order_a;
  }
  if (TYPEOF(a) == VECSXP) {
    if (compare && (TYPEOF(b) != VECSXP || Rf_xlength(a) != Rf_xlength(b) ||
                    !same_attr(a, b, R_NamesSymbol) || !same_attr(a, b, R_ClassSymbol) ||
                    !same_attr(a, b, R_DimSymbol) || !same_attr(a, b, R_DimNamesSymbol))) {
      return false;
    }
    SEXP names = Rf_getAttrib(a, R_NamesSymbol);
    const R_xlen_t element_count = Rf_xlength(a);
    for (R_xlen_t i = 0; i < element_count; ++i) {
      SEXP x = VECTOR_ELT(a, i);
      SEXP y = compare ? VECTOR_ELT(b, i) : R_NilValue;
      bool all = false;
      if (!Rf_isNull(names) && identity_field(names, CHAR(STRING_ELT(names, i)), all)) {
        if (all) {
          if (!walk_identities(x, y, w, compare))
            return false;
        } else if (compare && !same_identity(w, x, y)) {
          return false;
        }
        continue;
      }
      if (!walk(x, y, w, compare))
        return false;
    }
    return true;
  }
  return !compare || same_value(a, b, false);
}

}  // namespace

// Bound the number of nodes expanded by the R inliner. A call contributes its
// own node and its present arguments, and skips the function position.
// [[Rcpp::export(.sm_r_ast_fits, rng = false)]]
bool sm_r_ast_fits(SEXP expression) {
  constexpr int kMaxInlineNodes = 2048;
  constexpr unsigned kInterruptInterval = 8192;
  std::array<SEXP, kMaxInlineNodes> siblings;
  int depth = 0;
  int visited = 0;
  unsigned argument_count = 0;
  SEXP current = expression;
  for (;;) {
    if (++visited > kMaxInlineNodes)
      return false;
    if (TYPEOF(current) == LANGSXP)
      siblings[depth++] = CDR(current);  // depth is bounded by the visited calls
    current = R_NilValue;
    while (depth > 0 && current == R_NilValue) {
      SEXP& next = siblings[depth - 1];
      if (next == R_NilValue) {
        --depth;
      } else {
        if (++argument_count % kInterruptInterval == 0)
          Rcpp::checkUserInterrupt();
        current = CAR(next);
        next = CDR(next);
        if (current == R_MissingArg)
          current = R_NilValue;
      }
    }
    if (current == R_NilValue)
      return true;
  }
}

// Compare `a` with `b` (NULL: no comparison) and list the functions of `a`
// in the order of first appearance: list(same, functions). `same` is NA
// without `b`.
// [[Rcpp::export(.sm_structure_walk, rng = false)]]
SEXP sm_structure_walk(SEXP a, SEXP b) {
  Walk w;
  const bool compare = !Rf_isNull(b);
  const bool same = walk(a, b, w, compare);
  SEXP fns = PROTECT(Rf_allocVector(VECSXP, static_cast<R_xlen_t>(w.functions.size())));
  for (std::size_t i = 0; i < w.functions.size(); ++i)
    SET_VECTOR_ELT(fns, static_cast<R_xlen_t>(i), w.functions[i]);
  const char* fields[] = {"same", "functions", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, fields));
  SET_VECTOR_ELT(out, 0, Rf_ScalarLogical(compare ? (same ? TRUE : FALSE) : NA_LOGICAL));
  SET_VECTOR_ELT(out, 1, fns);
  UNPROTECT(2);
  return out;
}
