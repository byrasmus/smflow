#' Fast exponential
#'
#' A vectorised exponential with full double accuracy (within about one unit
#' in the last place of [base::exp()]), which is several times faster than
#' the C library's `exp()` on some platforms, notably Windows.
#'
#' When [solve_model()] evaluates an intensity, payment, weight or derived
#' field, it evaluates a copy of the function in which `exp()`, `log()`,
#' `log1p()`, `expm1()`, `sin()`, `cos()` and `tanh()` are replaced by equally
#' accurate fast versions, as long as those names refer to the base R
#' functions. The user's function is not modified. Set
#' `options(smflow.fast_math = FALSE)` to always use base R.
#'
#' @param x A numeric vector, matrix or array.
#' @return `exp(x)` with the attributes of `x`.
#' @examples
#' x <- seq(-5, 5, by = 0.5)
#' max(abs(sm_exp(x) / exp(x) - 1))
#' @export
sm_exp <- function(x) fast_unary(0L, base::exp)(x)

#' Look up values in a regularly spaced table
#'
#' `sm_lookup()` looks up the entry at `floor(index)`. `sm_interp()`
#' interpolates linearly between neighbouring entries. Both use zero-based
#' indices, as in [sm_cpp()], and clamp indices to the range of the table.
#' When used in an intensity or payment, pass the table in `params` or take
#' it from the function's environment. Its values can change between solves.
#'
#' @param table A non-empty numeric vector of table entries.
#' @param index A numeric vector of positions. Missing positions give missing values.
#' @return A numeric vector with one value per position.
#' @examples
#' q <- c(0.001, 0.0012, 0.0015)
#' sm_lookup(q, c(-1, 0.5, 2, 3))
#' sm_interp(q, c(0, 0.5, 1.5, 2))
#' @name sm_lookup
#' @export
sm_lookup <- function(table, index) sm_table_eval("sm_lookup", table, index)

#' @rdname sm_lookup
#' @export
sm_interp <- function(table, index) sm_table_eval("sm_interp", table, index)

sm_table_eval <- function(op, table, index) {
  if (is_sym(table) || is_sym(index)) {
    return(trace_table(op, table, index))
  }
  if (!is.numeric(table) || !length(table) || !is.null(dim(table))) {
    sm_abort("`table` must be a non-empty numeric vector.")
  }
  if (!is.numeric(index)) {
    sm_abort("`index` must be numeric.")
  }
  table <- as.numeric(table)
  x <- pmin(pmax(as.numeric(index), 0), length(table) - 1)
  if (op == "sm_lookup" || length(table) == 1L) {
    return(table[floor(x) + 1])
  }
  i <- pmin(floor(x), length(table) - 2)
  table[i + 1] + (x - i) * (table[i + 2] - table[i + 1])
}

fast_unary <- function(id, fallback) {
  force(id)
  force(fallback)
  function(x) {
    if (is.double(x) && !is.object(x)) {
      .sm_math(x, id)
    } else {
      fallback(x)
    }
  }
}

fast_math_table <- function() {
  list(
    exp = fast_unary(0L, base::exp),
    log = function(x, base = exp(1)) {
      if (!missing(base)) {
        return(base::log(x, base))
      }
      if (is.double(x) && !is.object(x)) {
        .sm_math(x, 1L)
      } else {
        base::log(x)
      }
    },
    log1p = fast_unary(2L, base::log1p),
    expm1 = fast_unary(3L, base::expm1),
    sin = fast_unary(4L, base::sin),
    cos = fast_unary(5L, base::cos),
    tanh = fast_unary(6L, base::tanh)
  )
}

use_fast_math <- function() {
  v <- getOption("smflow.fast_math")
  if (is.null(v)) {
    v <- getOption("smflow.fast_exp", TRUE)
  }
  isTRUE(v)
}

# Return `fn` evaluated with the fast functions in place of the base ones it
# would otherwise call. A name can only be looked up through the function's
# environment if the function, one of its default arguments or a function
# defined inside it mentions that name, so only those names are examined;
# most intensities mention none or one of them.
with_fast_math <- function(fn) {
  if (!use_fast_math()) {
    return(fn)
  }
  env <- environment(fn)
  if (is.null(env)) {
    return(fn)
  }
  if (is.null(.sm_env$fast)) {
    .sm_env$fast <- fast_math_table()
    .sm_env$fast_base <- lapply(stats::setNames(nm = names(.sm_env$fast)), get, envir = baseenv())
  }
  fast <- .sm_env$fast
  mentioned <- all.names(body(fn), unique = TRUE)
  fm <- formals(fn)
  # the names in the default arguments (an argument without a default adds none)
  if (length(fm)) {
    mentioned <- c(mentioned, all.names(as.call(c(as.name("{"), fm))))
  }
  shim <- NULL
  for (nm in names(fast)[names(fast) %in% mentioned]) {
    target <- get0(nm, envir = env, mode = "function")
    if (identical(target, .sm_env$fast_base[[nm]])) {
      if (is.null(shim)) {
        shim <- new.env(parent = env)
      }
      assign(nm, fast[[nm]], envir = shim)
    }
  }
  if (is.null(shim)) {
    return(fn)
  }
  environment(fn) <- shim
  fn
}
