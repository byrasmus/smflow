report_expression <- function(expr) {
  if (!is.character(expr)) {
    return(r_show(expr))
  }
  code <- trimws(gsub("[[:space:]]+", " ", expr))
  if (nchar(code) > 100L) {
    code <- paste0(substr(code, 1L, 97L), "...")
  }
  paste0("`", code, "`")
}

report_reason <- function(code, advice, expr = NULL, traceable = FALSE) {
  if (!is.null(expr)) {
    advice <- paste0("Expression ", report_expression(expr), ". ", advice)
  }
  list(traceable = traceable, code = code, advice = advice)
}

report_trace_mismatch <- function(detail = NULL, expr = NULL) {
  report_reason(
    "N05",
    paste0(
      if (!is.null(detail)) {
        paste0("The compiled check differed (", detail, "). ")
      },
      "Write the function so each point depends only on its own inputs, ",
      "for example use pmax() instead of max() over points. See ?sm_report."
    ),
    expr
  )
}

report_vector_shape <- function(expr = NULL) {
  report_reason(
    "N04",
    paste0(
      "Return one value per input point as a vector, or one number shared by every point. ",
      "See ?solve_model."
    ),
    expr
  )
}

report_r_binding <- function(error, fn) {
  expr <- if (inherits(error, "sm_r_derived_field")) {
    as.name(error$arg)
  } else {
    body(fn)
  }
  report_reason(
    "N15",
    paste0(
      "The compiled function's inputs could not be bound. ",
      conditionMessage(error),
      " See ?sm_r."
    ),
    expr,
    traceable = TRUE
  )
}

report_r_compilation <- function(error, fn) {
  if (inherits(error, "sm_cpp_toolchain")) {
    return(report_reason(
      "N12",
      paste0(
        "No working C++ compiler was found, so the function runs in R. ",
        "Install a C++ toolchain (Rtools on Windows). See ?sm_r."
      ),
      body(fn),
      traceable = TRUE
    ))
  }
  report_reason(
    "N16",
    paste0(
      "The translated function could not be compiled or loaded. It runs in R. ",
      "Report this package error with the function and compiler output. See ?sm_r.\n",
      conditionMessage(error)
    ),
    body(fn),
    traceable = TRUE
  )
}

report_signature_reason <- function(fn) {
  if (isTRUE(attr(fn, "sm_fitted_model", exact = TRUE))) {
    return(report_reason(
      "N13",
      paste0(
        "intensity_from_model() uses predict() in R. For compilation, ",
        "express the fitted calculation as a plain R model function. See ?intensity_from_model."
      ),
      quote(stats::predict)
    ))
  }
  if ("..." %in% names(formals(fn))) {
    return(report_reason(
      "N06",
      "Name every input as an argument instead of `...`. See ?sm_r.",
      quote(...)
    ))
  }
  NULL
}

# Use the existing trace on the automatic path. No extra evaluation of the
# user's function is needed to diagnose a failure.
report_trace_reason <- function(tr, fn, grouped = FALSE) {
  expr <- tr$call %||% body(fn)
  if (isTRUE(tr$ok)) {
    if (!grouped && length(tr$out) != 1L) {
      return(report_vector_shape(expr))
    }
    size <- ir_size(tr)
    if (size > engine_const("max_compiled")) {
      return(report_reason(
        "N14",
        sprintf(
          paste0(
            "The trace has %d operations, above the unrolled limit of %d. ",
            "Use a closed-form expression in R if one exists, or write the loop in sm_cpp(). ",
            "See ?sm_cpp."
          ),
          size,
          engine_const("max_compiled")
        ),
        expr,
        traceable = TRUE
      ))
    }
    return(NULL)
  }
  reason <- tr$reason
  if (grepl("invalid subscript type 'list'", reason, fixed = TRUE)) {
    return(report_reason(
      "N03",
      paste0(
        "Use sm_lookup(table, index - 1) for one-based integer indices, ",
        "or sm_interp() for interpolation. See ?sm_lookup."
      ),
      expr
    ))
  }
  if (grepl("symbolic loop bound|symbolic range", reason, ignore.case = TRUE)) {
    return(report_reason(
      "N01",
      paste0(
        "Loop bound or sequence depends on a varying input (`t`, `d`, or a data column). ",
        "Use a constant or scalar parameter bound, or express the calculation with ifelse(). ",
        "See ?sm_r."
      ),
      expr
    ))
  }
  if (grepl("condition|invalid.*[xy].*type.*(&&|[|][|])", reason)) {
    if (r_is_call(expr, "if") || r_is_call(expr, "while")) {
      expr <- expr[[2L]]
    }
    return(report_reason(
      "N01",
      paste0(
        "Use ifelse(), pmin() or pmax(), or multiply by a comparison ",
        "for a condition on values. See ?sm_r."
      ),
      expr
    ))
  }
  if (grepl("is not in the IR", reason, fixed = TRUE)) {
    return(report_reason(
      "N07",
      paste0(reason, ". Rewrite it using supported operations or write it in sm_cpp(). See ?sm_r."),
      expr
    ))
  }
  report_reason(
    "N02",
    paste0(
      "Tracing stopped with: ",
      reason,
      ". Write the arithmetic in R using supported operations, or use sm_cpp(). See ?sm_r."
    ),
    expr
  )
}

# Give a source-based reason on the short path for eager base arithmetic.
# Bindings must match base R before using the name of a primitive.
.unlowered_axis_math <- c(
  "signif",
  "gamma",
  "lgamma",
  "digamma",
  "trigamma",
  "acos",
  "asin",
  "atan",
  "cospi",
  "sinpi",
  "tanpi"
)

report_axis_math_reason <- function(fn) {
  calls <- r_calls(body(fn))
  unsupported <- intersect(calls, .unlowered_axis_math)
  if (
    !length(unsupported) ||
      !all(calls %in% c(ir_axis_calls(), .unlowered_axis_math)) ||
      !r_auto_fits(list(calls = calls, consts = list()), environment(fn))
  ) {
    return(NULL)
  }
  expr <- trace_named_calls(body(fn), unsupported)[[1L]]
  tr <- list(
    ok = FALSE,
    reason = paste0(as.character(expr[[1L]]), "() is not in the IR"),
    call = expr
  )
  reason <- report_trace_reason(tr, fn)
  reason$base_calls <- calls
  reason
}

hint_reason <- function(label, reason) {
  if (!is.null(reason)) {
    sm_hint(reason$code, reason$code, ": ", label, ". ", reason$advice)
  }
}

report_unlowered_reason <- function(fn, per_step) {
  path <- if (per_step) {
    "It runs in R at every time step because it uses individuals, time and duration together."
  } else {
    "It runs in R on its input grid because no compiled expression could be used."
  }
  report_reason(
    "N02",
    paste(
      path,
      "Write the calculation at one point using the arithmetic in ?sm_r.",
      "For an intensity or payment, sm_cpp() can also supply the pointwise calculation."
    ),
    body(fn),
    traceable = NA
  )
}

# Reports may also check plain functions that never went through auto tracing.
report_classify <- function(fn, grouped = FALSE) {
  signature <- report_signature_reason(fn)
  if (!is.null(signature)) {
    return(signature)
  }
  args <- names(formals(fn)) %||% character()
  kinds <- trace_arg_kinds(args)
  tr <- tryCatch(trace_function(fn, kinds), error = trace_error)
  reason <- report_trace_reason(tr, fn, grouped)
  if (!is.null(reason)) {
    return(reason)
  }
  point_count <- 25L
  pts <- list(
    t = seq(0.1, 30, length.out = point_count),
    d = seq(0.05, 15, length.out = point_count)
  )
  for (nm in setdiff(args, c("t", "d"))) {
    pts[[nm]] <- seq(20, 70, length.out = point_count)
  }
  if (!isTRUE(tryCatch(trace_check(tr, pts, point_count), error = function(e) FALSE))) {
    return(report_trace_mismatch(expr = body(fn)))
  }
  list(traceable = TRUE, code = "", advice = "")
}
