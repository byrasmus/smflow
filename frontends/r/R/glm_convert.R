# Conversion of stats::glm() and MASS::glm.nb() fits into compact sm_glm objects.
#
# Nothing is fitted again. The design description that sm_glm() records while
# fitting is rebuilt from the fit's terms, factor levels and contrasts, with one
# stand-in row for each predictor, and is checked against the names of the
# coefficients.

#' Convert a `stats::glm()` fit for fast low-memory predictions
#'
#' Turns a fit from [stats::glm()] or `MASS::glm.nb()` into an `sm_glm` object
#' without fitting again. [predict.sm_glm()] then computes predictions in the
#' C++ engine, without the model matrix of `newdata`. The coefficients, the
#' deviance, the AIC and the covariance matrix are those of the fit. The model
#' frame, the data and the full QR decomposition are left out, so the object is
#' also smaller to store.
#'
#' Classes that build on `"glm"` and predict in their own way, such as
#' `"gam"`, are rejected. Fit a model from [stats::lm()] with
#' `glm(family = gaussian())` first.
#'
#' The formula keeps its environment, which can hold functions that the formula
#' calls. [saveRDS()] stores a local environment with all its objects.
#'
#' @param object A fit from [stats::glm()] or `MASS::glm.nb()`. An `sm_glm`
#'   object is returned as it is.
#' @param keep_fitted Logical or `"auto"` (default). When `TRUE` (or `"auto"`
#'   with at most 10,000 rows), keeps the fitted values, linear predictors,
#'   weights, residuals and offset. `predict()` without `newdata` needs them.
#' @return An object of class `c("sm_glm", "glm", "lm")`. Predictions with
#'   `type = "terms"` need the column means of the model matrix, which are
#'   computed from the model frame that `stats::glm()` stores by default.
#' @seealso [predict.sm_glm()], [sm_glm()], [glm_to_r()]
#' @examples
#' fit <- stats::glm(cyl ~ wt + factor(gear), family = poisson(), data = mtcars)
#' fast <- as_sm_glm(fit)
#' cars <- data.frame(wt = c(2.5, 3.5), gear = c(4, 5))
#' predict(fast, cars, type = "response", threads = 1)
#' stats::predict(fit, cars, type = "response")
#' @export
as_sm_glm <- function(object, keep_fitted = "auto") {
  if (inherits(object, "sm_glm")) {
    return(object)
  }
  glm_check_convertible(object)
  n_obs <- length(object$residuals)
  keep_fit <- glm_resolve_keep_fitted(keep_fitted, n_obs)

  family <- object$family
  negbin <- inherits(object, "negbin")
  if (negbin) {
    family$theta <- object$theta
  }
  fam_spec <- glm_parse_family(family)$spec
  design <- glm_design_from_terms(object)
  coefs <- stats::coef(object)
  if (!identical(design$col_names, names(coefs))) {
    bad <- which(design$col_names[seq_along(coefs)] != names(coefs) | is.na(design$col_names))[1L]
    sm_abort(
      "as_sm_glm() cannot match the coefficients of `object` to its formula, first at '",
      names(coefs)[if (is.na(bad)) length(coefs) else bad],
      "'. Fit with `model = TRUE`, or refit with sm_glm()."
    )
  }
  design$spec$estimated_theta <- negbin
  design$spec$estimated_dispersion <- !negbin && !object$family$family %in% c("poisson", "binomial")

  p <- length(coefs)
  raw <- list(
    coefficients = coefs,
    R = glm_square_r(object$qr$qr, p),
    pivot = object$qr$pivot,
    rank = object$rank,
    col_means = glm_fitted_col_means(object, design$spec$has_intercept, p),
    dispersion = glm_fitted_dispersion(object),
    theta = object$theta,
    deviance = object$deviance,
    aic = object$aic,
    null_deviance = object$null.deviance,
    iter = object$iter,
    df_residual = object$df.residual,
    df_null = object$df.null,
    converged = object$converged,
    boundary = object$boundary,
    n_obs_positive = sum(object$prior.weights != 0),
    n_effective_rows = n_obs,
    was_compressed = FALSE,
    device_name = NA_character_
  )
  if (keep_fit) {
    raw$working_residuals <- object$residuals
    raw$fitted_values <- object$fitted.values
    raw$linear_predictors <- object$linear.predictors
    raw$working_weights <- object$weights
  }
  out <- glm_construct_object(
    raw = raw,
    col_names = names(coefs),
    assign_vec = design$assign,
    fam_obj = object$family,
    fam_spec = fam_spec,
    ctrl = c(object$control[c("epsilon", "maxit", "trace")], rank_tol = object$qr$tol),
    call = object$call,
    formula = object$formula %||% stats::formula(object),
    terms = object$terms,
    xlevels = object$xlevels,
    contrasts = object$contrasts,
    na_action = object$na.action,
    spec = design$spec,
    prior_weights = if (keep_fit) object$prior.weights,
    y_vec = NULL,
    has_offset = !is.null(object$offset),
    offset_vec = if (keep_fit) object$offset,
    method = object$method,
    alpha = 0,
    lambda = 0
  )
  # The terms of a stats::glm() fit can call functions of their environment.
  environment(out$terms) <- environment(object$terms)
  environment(out$formula) <- environment(object$formula %||% object$terms)
  out
}

glm_check_convertible <- function(object) {
  cls <- class(object)
  if (identical(cls, "lm")) {
    sm_abort(
      "as_sm_glm() needs a glm() fit and `object` is an lm() fit. ",
      "Fit the same formula with glm(family = gaussian())."
    )
  }
  if (!identical(cls, c("glm", "lm")) && !identical(cls, c("negbin", "glm", "lm"))) {
    sm_abort(
      "as_sm_glm() converts fits from stats::glm() and MASS::glm.nb(). `object` has class ",
      paste0("'", cls, "'", collapse = ", "),
      ". Use the predict() method of its own package, or refit with sm_glm()."
    )
  }
  if (!length(object$coefficients)) {
    sm_abort("as_sm_glm() needs a model with at least one coefficient.")
  }
  if (is.null(object$qr$qr) || is.null(attr(object$terms, "dataClasses"))) {
    sm_abort(
      "`object` has no `",
      if (is.null(object$qr$qr)) "qr" else "terms",
      "` component. Pass the fit as glm() returned it."
    )
  }
}

# The design description of sm_glm() for the terms of a fit. Each predictor is
# represented by one row of the type it had in the model frame.
glm_design_from_terms <- function(object) {
  tt <- object$terms
  var_exprs <- as.list(attr(tt, "variables"))[-1L]
  var_names <- glm_terms_variable_names(tt, var_exprs)
  resp_idx <- attr(tt, "response")
  offset_idxs <- attr(tt, "offset")
  pred_info <- vector("list", length(var_exprs))
  for (i in setdiff(seq_along(var_exprs), c(resp_idx, offset_idxs))) {
    pred_info[[i]] <- glm_stand_in_predictor(object, var_names[i])
  }
  assembled <- glm_assemble_blocks(
    tt = tt,
    var_names = var_names,
    pred_info = pred_info,
    contrasts_arg = object$contrasts,
    n_obs = 1L
  )
  list(
    col_names = assembled$col_names,
    assign = assembled$assign,
    spec = glm_design_spec(
      tt,
      var_names,
      var_exprs,
      assembled,
      glm_predictor_meta(pred_info)
    )
  )
}

glm_stand_in_predictor <- function(object, name) {
  data_class <- attr(object$terms, "dataClasses")[[name]]
  if (data_class %in% c("factor", "ordered", "character")) {
    return(list(
      kind = "factor",
      codes = 1L,
      levels = object$xlevels[[name]],
      ordered = identical(data_class, "ordered")
    ))
  }
  value <- if (identical(data_class, "logical")) {
    FALSE
  } else if (identical(data_class, "numeric")) {
    0
  } else if (startsWith(data_class, "nmatrix.")) {
    n_cols <- as.integer(substring(data_class, 9L))
    matrix(0, 1L, n_cols, dimnames = list(NULL, glm_fitted_matrix_names(object, name, n_cols)))
  } else {
    sm_abort(
      "as_sm_glm() supports numeric, logical, character, factor and matrix predictors. '",
      name,
      "' is of another type. Convert it to a number and fit again."
    )
  }
  glm_prepare_var_train(value, name)
}

# The column names of a matrix predictor: from the model frame, or else from the
# coefficients of its main effect. A wrong guess is caught by as_sm_glm(), which
# compares all names with the coefficients.
glm_fitted_matrix_names <- function(object, name, n_cols) {
  if (!is.null(object$model)) {
    return(colnames(object$model[[name]]))
  }
  coef_names <- names(object$coefficients)
  suffixes <- substring(coef_names[startsWith(coef_names, name)], nchar(name) + 1L)
  if (length(suffixes) >= n_cols) {
    suffixes[seq_len(n_cols)]
  }
}

# stats::glm() stores R above the Householder vectors of all rows.
glm_square_r <- function(qr, p) {
  out <- matrix(0, p, p)
  rows <- seq_len(min(nrow(qr), p))
  out[rows, ] <- qr[rows, , drop = FALSE]
  out[lower.tri(out)] <- 0
  out
}

# The dispersion that summary() and predict() use for the fit. summary.glm()
# warns about observations with zero weight, which do not change it.
glm_fitted_dispersion <- function(object) {
  if (inherits(object, "negbin")) {
    return(1)
  }
  suppressWarnings(stats::summary.glm(object))$dispersion
}

# The means at which predictions with type = "terms" are centred, in chunks of
# rows so that the model matrix is never held as a whole.
glm_fitted_col_means <- function(object, has_intercept, p) {
  if (!has_intercept) {
    return(numeric(p))
  }
  # `object$x` would also match `xlevels`
  if (!is.null(object[["x"]])) {
    return(unname(colMeans(object[["x"]])))
  }
  frame <- object$model
  if (is.null(frame)) {
    return(NULL)
  }
  n_obs <- nrow(frame)
  chunk <- max(1L, 2^20 %/% p)
  sums <- numeric(p)
  for (first in seq(1L, n_obs, by = chunk)) {
    rows <- first:min(first + chunk - 1L, n_obs)
    sums <- sums +
      colSums(stats::model.matrix(
        object$terms,
        frame[rows, , drop = FALSE],
        contrasts.arg = object$contrasts
      ))
  }
  unname(sums / n_obs)
}
