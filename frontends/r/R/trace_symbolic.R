# Tracing R functions into the IR.
#
# A function is called once with symbolic arguments; the arithmetic it does
# is recorded as a graph of nodes. The automatic compiler uses
# this front end when syntax translation fails. The IR text form and the
# comparison with the R function also serve the development checks.
#
# A symbolic value is a list of node ids (class "sm_sym"), so that R cannot
# read it as a condition: `if (x > 0)` on one is an error and the function is
# not traced, never a branch taken in silence. Its arithmetic dispatches
# through the group generics Ops, Math and Summary; ifelse(), pmin(), pmax(),
# matrix(), cbind(), rbind(), outer() and %*%, which are not generic in every
# R the package supports, are masked in the function's environment. Nodes are
# hash-consed: the same operation on the same arguments is one node.

# ---- the graph ----------------------------------------------------------------

ir_graph <- function() {
  g <- new.env(parent = emptyenv())
  cap <- 64L
  g$n <- 0L
  g$cap <- cap
  g$op <- character(cap)
  g$args <- vector("list", cap)
  g$val <- rep(NA_real_, cap)
  g$name <- rep(NA_character_, cap)
  g$keys <- new.env(hash = TRUE, parent = emptyenv())
  g
}

ir_node <- function(g, op, args = integer(), val = NA_real_, name = NA_character_) {
  na <- length(args)
  akey <- if (na == 0L) {
    ""
  } else if (na == 1L) {
    as.character(args[1L])
  } else if (na == 2L) {
    paste0(args[1L], ",", args[2L])
  } else {
    paste(args, collapse = ",")
  }
  vkey <- if (is.na(val)) {
    if (is.nan(val)) {
      "NaN"
    } else if (op == "const") {
      "NA"
    } else {
      ""
    }
  } else {
    sprintf("%a", val)
  }
  key <- paste0(
    op,
    "|",
    akey,
    "|",
    vkey,
    "|",
    if (is.na(name)) {
      ""
    } else {
      name
    }
  )
  id <- g$keys[[key]]
  if (!is.null(id)) {
    return(id)
  }
  id <- g$n + 1L
  if (id > g$cap) {
    ncap <- g$cap * 2L
    length(g$op) <- ncap
    length(g$args) <- ncap
    length(g$val) <- ncap
    length(g$name) <- ncap
    g$cap <- ncap
  }
  g$n <- id
  g$op[id] <- op
  g$args[[id]] <- if (na) {
    as.integer(args)
  } else {
    integer()
  }
  g$val[id] <- val
  g$name[id] <- name
  g$keys[[key]] <- id
  id
}

sym <- function(ids, dim = NULL) structure(list(ids = as.integer(ids), dim = dim), class = "sm_sym")
is_sym <- function(x) inherits(x, "sm_sym")
sym_ids <- function(x) {
  if (is_sym(x)) {
    return(x$ids)
  }
  if (is.logical(x)) {
    x <- as.numeric(x)
  }
  if (!is.numeric(x)) {
    stop("not a number: ", class(x)[1L], call. = FALSE)
  }
  vapply(as.vector(x), function(v) ir_node(.sm_env$trace_graph, "const", val = v), integer(1))
}
sym_dim <- function(x) {
  if (is_sym(x)) {
    x$dim
  } else {
    dim(x)
  }
}
sym_array <- function(x) {
  v <- sym_ids(x)
  if (!is.null(sym_dim(x))) {
    dim(v) <- sym_dim(x)
  }
  v
}
sym_map <- function(op, ...) {
  ids <- lapply(list(...), sym_ids)
  n <- max(lengths(ids))
  if (n > 0L && any(n %% lengths(ids) != 0L)) {
    stop("lengths do not recycle", call. = FALSE)
  }
  vapply(
    seq_len(n),
    function(i) {
      ir_node(
        .sm_env$trace_graph,
        op,
        vapply(ids, function(v) v[(i - 1L) %% length(v) + 1L], integer(1))
      )
    },
    integer(1)
  )
}

# A table is shared by all points. A bare column, t or d is a value at the
# current point, so it cannot represent the whole table during a trace.
trace_table <- function(op, table, index) {
  g <- .sm_env$trace_graph
  entries <- sym_ids(table)
  if (
    !length(entries) ||
      !is.null(sym_dim(table)) ||
      any(!g$op[entries] %in% c("const", "ext", "leaf")) ||
      any(g$op[entries] == "leaf" & !grepl("[", g$name[entries], fixed = TRUE))
  ) {
    stop(
      "the lookup table must be a vector from params or the function's environment",
      call. = FALSE
    )
  }
  sym(vapply(sym_ids(index), function(i) ir_node(g, op, c(i, entries)), integer(1)))
}

# ---- the group generics ---------------------------------------------------------

#' @export
Ops.sm_sym <- function(e1, e2) {
  generic <- .Generic # nolint: object_usage_linter. Supplied by S3.
  if (missing(e2)) {
    if (generic == "+") {
      return(e1)
    }
    op <- switch(generic, "-" = "neg", "!" = "not", stop("unary ", generic, call. = FALSE))
    return(sym(sym_map(op, e1), sym_dim(e1)))
  }
  d1 <- sym_dim(e1)
  d2 <- sym_dim(e2)
  if (!is.null(d1) && !is.null(d2) && !identical(as.integer(d1), as.integer(d2))) {
    stop("non-conformable arrays", call. = FALSE)
  }
  sym(sym_map(generic, e1, e2), d1 %||% d2)
}

#' @export
Math.sm_sym <- function(x, ...) {
  generic <- .Generic # nolint: object_usage_linter. Supplied by S3.
  g <- .sm_env$trace_graph
  a <- sym_ids(x)
  extra <- list(...)
  if (generic %in% c("cumsum", "cumprod", "cummax", "cummin")) {
    op <- c(cumsum = "+", cumprod = "*", cummax = "max", cummin = "min")[[generic]]
    for (i in seq_along(a)[-1L]) {
      a[i] <- ir_node(g, op, c(a[i - 1L], a[i]))
    }
    return(sym(a))
  }
  if (generic %in% c("log2", "log10")) {
    base <- if (generic == "log2") {
      2
    } else {
      10
    }
    lb <- ir_node(g, "log", ir_node(g, "const", val = base))
    return(sym(
      vapply(a, function(i) ir_node(g, "/", c(ir_node(g, "log", i), lb)), integer(1)),
      sym_dim(x)
    ))
  }
  if (generic == "log" && length(extra)) {
    lb <- sym_map("log", extra[[1L]])
    return(sym(sym_map("/", sym(sym_map("log", x)), sym(lb)), sym_dim(x) %||% sym_dim(extra[[1L]])))
  }
  if (generic == "tan") {
    return(sym(
      vapply(
        a,
        function(i) ir_node(g, "/", c(ir_node(g, "sin", i), ir_node(g, "cos", i))),
        integer(1)
      ),
      sym_dim(x)
    ))
  }
  if (generic == "sinh") {
    half <- ir_node(g, "const", val = 0.5)
    return(sym(
      vapply(
        a,
        function(i) {
          e_pos <- ir_node(g, "expm1", i)
          e_neg <- ir_node(g, "expm1", ir_node(g, "neg", i))
          ir_node(g, "*", c(half, ir_node(g, "-", c(e_pos, e_neg))))
        },
        integer(1)
      ),
      sym_dim(x)
    ))
  }
  if (generic == "cosh") {
    half <- ir_node(g, "const", val = 0.5)
    return(sym(
      vapply(
        a,
        function(i) {
          e_pos <- ir_node(g, "exp", i)
          e_neg <- ir_node(g, "exp", ir_node(g, "neg", i))
          ir_node(g, "*", c(half, ir_node(g, "+", c(e_pos, e_neg))))
        },
        integer(1)
      ),
      sym_dim(x)
    ))
  }
  if (generic == "sign") {
    zero <- ir_node(g, "const", val = 0)
    one <- ir_node(g, "const", val = 1)
    mone <- ir_node(g, "const", val = -1)
    return(sym(
      vapply(
        a,
        function(i) {
          lt <- ir_node(g, "<", c(i, zero))
          gt <- ir_node(g, ">", c(i, zero))
          ir_node(g, "ifelse", c(gt, one, ir_node(g, "ifelse", c(lt, mone, i))))
        },
        integer(1)
      ),
      sym_dim(x)
    ))
  }
  if (generic %in% c("asinh", "acosh", "atanh", "round")) {
    return(trace_math_derived(generic, x, extra))
  }
  if (!generic %in% ir_math) {
    trace_unsupported(generic, get(".GenericCallEnv", inherits = FALSE))
  }
  sym(vapply(a, function(i) ir_node(g, generic, i), integer(1)), sym_dim(x))
}

trace_math_derived <- function(generic, x, extra) {
  if (generic == "asinh") {
    ax <- abs(x)
    small <- log1p(ax + (ax * ax) / (1 + sqrt(1 + ax * ax)))
    mag <- trace_masks$ifelse(ax > 1e8, log(2 * ax), small)
    return(trace_masks$ifelse(x < 0, -mag, mag))
  }
  if (generic == "acosh") {
    xm1 <- trace_masks$pmax(x - 1, 0)
    small <- log1p(xm1 + sqrt(xm1 * (x + 1)))
    val <- trace_masks$ifelse(x > 1e8, log(2 * x), small)
    return(trace_masks$ifelse(x < 1, NaN, val))
  }
  if (generic == "atanh") {
    ax <- abs(x)
    safe <- trace_masks$pmin(ax, 0.9999999999999999)
    mag <- 0.5 * log1p((2 * safe) / (1 - safe))
    signed <- trace_masks$ifelse(x < 0, -mag, mag)
    edge <- trace_masks$ifelse(x < 0, -Inf, Inf)
    return(trace_masks$ifelse(ax > 1, NaN, trace_masks$ifelse(ax == 1, edge, signed)))
  }
  digits <- if (length(extra)) {
    extra[[1L]]
  } else {
    0
  }
  if (
    is_sym(digits) ||
      !is.numeric(digits) ||
      length(digits) != 1L ||
      !is.finite(digits) ||
      digits != trunc(digits)
  ) {
    stop("round() digits must be a finite scalar integer", call. = FALSE)
  }
  y <- if (digits == 0) {
    x
  } else if (digits > 0) {
    x * (10^digits)
  } else {
    x / (10^(-digits))
  }
  lo <- floor(y)
  frac <- y - lo
  lo_even <- (lo %% 2) == 0
  half <- trace_masks$ifelse(lo_even, lo, lo + 1)
  r <- trace_masks$ifelse(frac > 0.5, lo + 1, trace_masks$ifelse(frac == 0.5, half, lo))
  if (digits == 0) {
    r
  } else if (digits > 0) {
    r / (10^digits)
  } else {
    r * (10^(-digits))
  }
}
ir_math <- c(
  "exp",
  "expm1",
  "log",
  "log1p",
  "sqrt",
  "sin",
  "cos",
  "tanh",
  "abs",
  "floor",
  "ceiling",
  "trunc"
)

#' @export
Summary.sm_sym <- function(
  ...,
  na.rm = FALSE # nolint: object_name_linter.
) {
  generic <- .Generic # nolint: object_usage_linter. Supplied by S3.
  if (!generic %in% c("sum", "prod", "max", "min")) {
    trace_unsupported(generic, get(".GenericCallEnv", inherits = FALSE))
  }
  if (!identical(na.rm, FALSE)) {
    stop("na.rm cannot be compiled", call. = FALSE)
  }
  sym(ir_node(.sm_env$trace_graph, generic, unlist(lapply(list(...), sym_ids))))
}

trace_is_const_table <- function(x) {
  g <- .sm_env$trace_graph
  entries <- sym_ids(x)
  length(entries) > 0L &&
    all(g$op[entries] %in% c("const", "ext", "leaf")) &&
    !any(g$op[entries] == "leaf" & !grepl("[", g$name[entries], fixed = TRUE))
}

#' @export
`[.sm_sym` <- function(x, ...) {
  call <- sys.call()
  call[[1L]] <- as.name("[")
  dots <- tryCatch(list(...), error = function(e) NULL)
  if (!is.null(dots) && any(vapply(dots, is_sym, logical(1)))) {
    d <- sym_dim(x)
    if (length(dots) == 1L && is.null(d) && trace_is_const_table(x)) {
      idx <- trunc(dots[[1L]])
      val <- trace_table("sm_lookup", x, idx - 1)
      return(trace_masks$ifelse((idx >= 1) & (idx <= length(x$ids)), val, NA_real_))
    }
    if (length(dots) == 1L && length(d) == 2L && trace_is_const_table(x)) {
      idx_m <- dots[[1L]]
      md <- sym_dim(idx_m)
      if (length(md) == 2L && md[2L] == 2L) {
        nr <- d[1L]
        nc <- d[2L]
        arr_idx <- sym_array(idx_m)
        ki <- trunc(sym(arr_idx[, 1L]))
        kj <- trunc(sym(arr_idx[, 2L]))
        flat <- sym(x$ids)
        val <- trace_table("sm_lookup", flat, (ki - 1) + nr * (kj - 1))
        ok <- (ki >= 1) & (ki <= nr) & (kj >= 1) & (kj <= nc)
        return(trace_masks$ifelse(ok, val, NA_real_))
      }
    }
    if (length(dots) == 2L && length(d) == 2L && trace_is_const_table(x)) {
      nr <- d[1L]
      nc <- d[2L]
      ki <- trunc(dots[[1L]])
      kj <- trunc(dots[[2L]])
      flat <- sym(x$ids)
      val <- trace_table("sm_lookup", flat, (ki - 1) + nr * (kj - 1))
      ok <- (ki >= 1) & (ki <= nr) & (kj >= 1) & (kj <= nc)
      return(trace_masks$ifelse(ok, val, NA_real_))
    }
  }
  r <- tryCatch(sym_array(x)[...], error = function(e) {
    stop(simpleError(conditionMessage(e), call))
  })
  if (!length(r) || anyNA(r)) {
    stop(simpleError("subscript out of bounds", call))
  }
  sym(as.vector(r), dim(r))
}
#' @export
`[[.sm_sym` <- function(x, ...) {
  call <- sys.call()
  call[[1L]] <- as.name("[[")
  r <- tryCatch(sym_array(x)[[...]], error = function(e) {
    stop(simpleError(conditionMessage(e), call))
  })
  if (length(r) != 1L || is.na(r)) {
    stop(simpleError("subscript out of bounds", call))
  }
  sym(as.vector(r))
}
#' @export
`[<-.sm_sym` <- function(x, ..., value) {
  call <- sys.call()
  call[[1L]] <- as.name("[<-")
  arr <- sym_array(x)
  vals <- sym_ids(value)
  r <- tryCatch(
    {
      arr[...] <- vals
      arr
    },
    error = function(e) stop(simpleError(conditionMessage(e), call))
  )
  if (anyNA(r)) {
    stop(simpleError("subscript out of bounds", call))
  }
  sym(as.vector(r), dim(r))
}
#' @export
`[[<-.sm_sym` <- function(x, ..., value) {
  call <- sys.call()
  call[[1L]] <- as.name("[[<-")
  arr <- sym_array(x)
  vals <- sym_ids(value)
  if (length(vals) != 1L) {
    stop(simpleError("replacement has length != 1", call))
  }
  r <- tryCatch(
    {
      arr[[...]] <- vals
      arr
    },
    error = function(e) stop(simpleError(conditionMessage(e), call))
  )
  if (anyNA(r)) {
    stop(simpleError("subscript out of bounds", call))
  }
  sym(as.vector(r), dim(r))
}
#' @export
length.sm_sym <- function(x) length(x$ids)
#' @export
dim.sm_sym <- function(x) x$dim
#' @export
c.sm_sym <- function(...) sym(unlist(lapply(list(...), sym_ids)))
#' @export
rep.sm_sym <- function(x, ...) sym(rep(x$ids, ...))
#' @export
rev.sm_sym <- function(x) sym(rev(x$ids))
#' @export
t.sm_sym <- function(x) {
  v <- sym_array(x)
  if (is.null(dim(v))) {
    dim(v) <- c(length(v), 1L)
  }
  r <- t(v)
  sym(as.vector(r), dim(r))
}
# a comparison is already 1 or 0 in the graph; `if` does not dispatch and fails
#' @export
as.double.sm_sym <- function(x, ...) sym(x$ids)
#' @export
as.integer.sm_sym <- function(x, ...) {
  sym(vapply(x$ids, function(i) ir_node(.sm_env$trace_graph, "trunc", i), integer(1)))
}
#' @export
as.logical.sm_sym <- function(x, ...) sym(x$ids)
#' @export
print.sm_sym <- function(x, ...) {
  cat("<symbolic value, ", length(x), " node(s)>\n", sep = "")
  invisible(x)
}
