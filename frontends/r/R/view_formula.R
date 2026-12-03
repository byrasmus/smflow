# Formula views: linear combinations of cashflow components using `+`, `-`,
# parentheses, and numeric scalar `*` or `/` (for example `~ benefits - premiums`
# or `~ 0.5 * annuity - premium`). A formula can also name a bare formula
# earlier in the same list, a column before it in the same table, or a formula
# held in a variable. Formulas are read, never evaluated.

# Replace every formula in a list of views with its resolved component names
# and (when any coefficient differs from 1) numeric coefficients.
resolve_view_formulas <- function(views, components) {
  defined <- list()
  for (i in seq_along(views)) {
    view <- views[[i]]
    table <- is_table_view(view)
    bare <- inherits(view, "formula")
    if (!table && !bare && !(inherits(view, "sm_view") && inherits(view$members, "formula"))) {
      next
    }
    output <- names(views)[[i]]
    scope <- list(
      output = output,
      label = paste0("The formula in output '", output, "'"),
      outputs = names(views),
      components = components,
      defined = defined
    )
    if (table) {
      views[[i]] <- resolve_table(view, scope)
    } else if (bare) {
      weights <- formula_weights(view, scope)
      views[[i]] <- weighted_group_view(weights)
      defined[[output]] <- weights
    } else {
      weights <- formula_weights(view$members, scope)
      views[[i]] <- apply_group_weights(views[[i]], weights)
    }
  }
  views
}

weighted_group_view <- function(weights) {
  view <- new_view("group", NULL, FALSE, members = names(weights), as_df = FALSE)
  apply_group_weights(view, weights)
}

apply_group_weights <- function(view, weights) {
  view$members <- names(weights)
  view$coeffs <- if (any(weights != 1)) {
    unname(weights)
  }
  view
}

# A table's columns in order, each able to name those before it. All are
# resolved; only the kept ones are planned.
resolve_table <- function(view, scope) {
  columns <- view$columns
  scope$columns <- names(columns)
  for (name in names(columns)) {
    scope$label <- paste0("Column '", name, "' of output '", scope$output, "'")
    weights <- formula_weights(columns[[name]], scope)
    columns[[name]] <- if (any(weights != 1)) {
      list(members = names(weights), coeffs = unname(weights))
    } else {
      names(weights)
    }
    # a column that is one component under its own name is just that component
    same_comp <- length(weights) == 1L && identical(names(weights), name) && weights[[1L]] == 1
    scope$defined[[name]] <- if (!same_comp) {
      weights
    }
  }
  view$columns <- columns[view$keep %||% names(columns)]
  view$keep <- NULL
  view
}

# Named numeric vector of component coefficients for a one-sided formula.
# `seen` holds the formula variables currently being expanded.
formula_weights <- function(formula, scope, seen = character()) {
  if (length(formula) != 2L) {
    formula_abort(scope, " must be one-sided, such as ~ a + b.")
  }
  weights <- formula_terms(formula[[2L]], environment(formula), scope, seen)
  formula_compact(weights)
}

formula_compact <- function(weights) {
  if (!length(weights)) {
    return(stats::setNames(numeric(), character()))
  }
  nms <- unique(names(weights))
  out <- vapply(
    nms,
    function(nm) sum(weights[names(weights) == nm]),
    numeric(1L)
  )
  out[out != 0]
}

formula_scalar <- function(expr) {
  if (is.numeric(expr) && length(expr) == 1L && is.finite(expr)) {
    return(as.numeric(expr))
  }
  if (!is.call(expr)) {
    return(NULL)
  }
  op <- expr[[1L]]
  if (identical(op, quote(`(`)) && length(expr) == 2L) {
    return(formula_scalar(expr[[2L]]))
  }
  if (length(expr) == 2L && (identical(op, quote(`+`)) || identical(op, quote(`-`)))) {
    v <- formula_scalar(expr[[2L]])
    if (is.null(v)) {
      return(NULL)
    }
    return(if (identical(op, quote(`-`))) -v else v)
  }
  if (length(expr) == 3L && is.name(op) && as.character(op) %in% c("+", "-", "*", "/")) {
    a <- formula_scalar(expr[[2L]])
    b <- formula_scalar(expr[[3L]])
    if (is.null(a) || is.null(b)) {
      return(NULL)
    }
    res <- switch(
      as.character(op),
      "+" = a + b,
      "-" = a - b,
      "*" = a * b,
      "/" = if (b != 0) a / b else NA_real_
    )
    if (is.finite(res)) {
      return(res)
    }
  }
  NULL
}

formula_terms <- function(expr, env, scope, seen) {
  if (is.name(expr)) {
    return(formula_name(as.character(expr), env, scope, seen))
  }
  if (!is.call(expr)) {
    formula_bad_expr(scope, expr)
  }
  op <- expr[[1L]]
  if (identical(op, quote(`(`)) && length(expr) == 2L) {
    return(formula_terms(expr[[2L]], env, scope, seen))
  }
  if (identical(op, quote(`+`)) && length(expr) == 2L) {
    return(formula_terms(expr[[2L]], env, scope, seen))
  }
  if (identical(op, quote(`-`)) && length(expr) == 2L) {
    return(-formula_terms(expr[[2L]], env, scope, seen))
  }
  if (identical(op, quote(`+`)) && length(expr) == 3L) {
    return(c(
      formula_terms(expr[[2L]], env, scope, seen),
      formula_terms(expr[[3L]], env, scope, seen)
    ))
  }
  if (identical(op, quote(`-`)) && length(expr) == 3L) {
    return(c(
      formula_terms(expr[[2L]], env, scope, seen),
      -formula_terms(expr[[3L]], env, scope, seen)
    ))
  }
  if (identical(op, quote(`*`)) && length(expr) == 3L) {
    return(formula_mul(expr, env, scope, seen))
  }
  if (identical(op, quote(`/`)) && length(expr) == 3L) {
    return(formula_div(expr, env, scope, seen))
  }
  formula_bad_expr(scope, expr)
}

formula_mul <- function(expr, env, scope, seen) {
  lhs <- formula_scalar(expr[[2L]])
  rhs <- formula_scalar(expr[[3L]])
  if (!is.null(lhs) && is.null(rhs)) {
    return(lhs * formula_terms(expr[[3L]], env, scope, seen))
  }
  if (is.null(lhs) && !is.null(rhs)) {
    return(rhs * formula_terms(expr[[2L]], env, scope, seen))
  }
  formula_bad_expr(scope, expr)
}

formula_div <- function(expr, env, scope, seen) {
  rhs <- formula_scalar(expr[[3L]])
  if (is.null(rhs)) {
    formula_bad_expr(scope, expr)
  }
  if (rhs == 0) {
    formula_abort(scope, " divides by zero in `", deparse1(expr), "`.")
  }
  formula_terms(expr[[2L]], env, scope, seen) / rhs
}

formula_bad_expr <- function(scope, expr) {
  formula_abort(
    scope,
    " can only combine components linearly with `+`, `-`, and numeric scalar `*` or `/`, ",
    "but it contains `",
    deparse1(expr),
    "`. Compute non-linear combinations from view_raw() results."
  )
}

# A name is a component, a formula or column defined before, or a formula in a
# variable. A name that is both a component and a formula is refused rather
# than guessed.
formula_name <- function(name, env, scope, seen) {
  component <- name %in% scope$components
  above <- name %in% names(scope$defined)
  held <- if (!above) {
    get0(name, envir = env)
  }
  if (component && (above || inherits(held, "formula"))) {
    formula_abort(scope, ": '", name, "' is both a component and a formula. Rename one of them.")
  }
  if (component) {
    return(stats::setNames(1, name))
  }
  if (above) {
    return(scope$defined[[name]])
  }
  if (name %in% scope$columns) {
    formula_abort(scope, " names column '", name, "', which does not come before it.")
  }
  if (name %in% scope$outputs) {
    formula_abort(
      scope,
      " names output '",
      name,
      "', which is not a formula above it. A formula can name components and ",
      "formulas defined before it."
    )
  }
  if (!inherits(held, "formula")) {
    formula_abort(
      scope,
      " names '",
      name,
      "', which is not a component or a formula. Components: ",
      paste(scope$components, collapse = ", "),
      "."
    )
  }
  if (name %in% seen) {
    formula_abort(scope, ": formula '", name, "' refers to itself.")
  }
  formula_weights(held, scope, c(seen, name))
}

formula_abort <- function(scope, ...) {
  sm_abort(scope$label, ...)
}
