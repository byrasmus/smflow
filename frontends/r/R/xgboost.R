#' Use a saved XGBoost model as a transition intensity
#'
#' Import a single-output XGBoost `gbtree` model with numeric splits from a
#' JSON model file. In R, save the model with `xgboost::xgb.save()`. The solver
#' evaluates its trees in C++ on the grid required by their inputs, or within
#' the kernel when the inputs span individual, time and duration. Prediction
#' uses all saved trees, the model intercept and its objective's response
#' scale. Missing feature values follow the trees' saved default branches.
#' Import shares identical subtrees and removes splits with equal outcomes.
#' The solver resolves covariate-only paths once per individual in each batch
#' and reuses them across times and durations. It also reuses a score
#' while successive cells follow the same time and duration splits.
#' For duration grids with varying time or covariates, the fused solver can
#' compile a model-specific evaluator. The first solve can build and cache
#' this evaluator. Larger forests and systems without a C++ toolchain use
#' the bundled evaluator with the same prediction rules.
#'
#' Supported objectives are `count:poisson`, `reg:squarederror` and
#' `survival:cox`. For Poisson or squared-error regression, train the model
#' so its response is a rate per unit of the solver's time. For Cox, supply a
#' baseline hazard estimated on the scale of the model's hazard ratios.
#'
#' @param file Path to a saved XGBoost model ending in `.json`.
#' @param features Character vector of solver input names, in the model's
#'   feature order. The default uses the names saved in the model. Supply
#'   this vector for an unnamed model or to rename its inputs. Each name
#'   refers to a numeric data column, `t` (time) or `d` (duration).
#' @param baseline Optional baseline intensity to multiply by the model's
#'   prediction, as a number, function or intensity spec. Required for a
#'   `survival:cox` model.
#' @return An `sm_spec` usable in `transitions` in [build_model()].
#' @seealso [sm_product()], [sm_native()]
#' @examples
#' if (requireNamespace("jsonlite", quietly = TRUE)) {
#'   old <- options(smflow.kernel = "generic")  # no compiling (see ?solve_model)
#'   file <- system.file("examples", "xgboost-cox.json", package = "smflow")
#'   hazard <- sm_xgboost(file, baseline = 0.02)
#'   ss <- state_space(c("healthy", "dead"), "healthy -> dead")
#'   model <- build_model(ss, transitions = list("healthy -> dead" = hazard))
#'   result <- solve_model(model, "healthy", horizon = 2, steps_per_unit = 12,
#'                         data = data.frame(age = c(45, 65)), record_interval = 1,
#'                         threads = 1)
#'   result$probability[, , "healthy"]
#'   options(old)
#' }
#' @export
sm_xgboost <- function(file, features = NULL, baseline = NULL) {
  check_name(file, "`file`")
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    sm_abort("sm_xgboost() requires the 'jsonlite' package to read the model.")
  }
  label <- paste0("XGBoost model '", file, "'")
  fail <- function(...) sm_abort(label, ": ", ...)
  doc <- tryCatch(jsonlite::read_json(file), error = function(e) {
    fail("could not read JSON. ", conditionMessage(e))
  })
  learner <- if (is.list(doc)) {
    doc[["learner"]]
  }
  booster <- if (is.list(learner)) {
    learner[["gradient_booster"]]
  }
  if (!is.list(booster)) {
    fail("expected a saved model from xgb.save() or Booster.save_model().")
  }
  if (!identical(booster[["name"]], "gbtree")) {
    fail("the booster must be 'gbtree'.")
  }
  model <- booster[["model"]]
  meta <- learner[["learner_model_param"]]
  objective <- learner[["objective"]]
  if (!is.list(model) || !is.list(meta) || !is.list(objective)) {
    fail("missing model, model parameters or objective.")
  }
  objective <- objective[["name"]]
  if (
    !is.character(objective) ||
      length(objective) != 1L ||
      !objective %in% c("count:poisson", "reg:squarederror", "survival:cox")
  ) {
    fail("supported objectives are count:poisson, reg:squarederror and survival:cox.")
  }
  if (objective == "survival:cox" && is.null(baseline)) {
    fail("survival:cox predicts a hazard ratio. Supply its baseline hazard in `baseline`.")
  }
  if (
    xgb_int(meta[["num_class"]], "num_class", fail) != 0 ||
      xgb_int(meta[["num_target"]] %||% "1", "num_target", fail) != 1
  ) {
    fail("only single-output regression models are supported.")
  }
  n_features <- xgb_int(meta[["num_feature"]], "num_feature", fail)
  base <- meta[["base_score"]]
  if (is.character(base) && length(base) == 1L) {
    # XGBoost 3.1 added a vector intercept, even for one output.
    base <- sub("^\\[([^,]+)\\]$", "\\1", base)
  }
  base <- if (is.character(base) || is.numeric(base)) {
    suppressWarnings(as.numeric(base))
  }
  log_link <- objective != "reg:squarederror"
  if (
    length(base) != 1L ||
      !is.finite(base) ||
      abs(base) >= .xgb_float_limit ||
      (log_link && base <= 2^-150)
  ) {
    fail("invalid scalar base_score for ", objective, ".")
  }
  if (is.null(features)) {
    features <- as.character(learner[["feature_names"]])
  }
  if (
    !is.character(features) ||
      length(features) != n_features ||
      anyNA(features) ||
      any(!nzchar(features))
  ) {
    fail("supply `features` with ", n_features, " input name(s) in model order.")
  }

  trees <- model[["trees"]]
  tree_meta <- model[["gbtree_model_param"]]
  if (
    !is.list(tree_meta) ||
      !is.list(trees) ||
      !is.null(names(trees)) ||
      xgb_int(tree_meta[["num_trees"]], "num_trees", fail) != length(trees)
  ) {
    fail("invalid tree list or tree count.")
  }
  if (any(xgb_array(model[["tree_info"]], length(trees), "tree_info", fail) != 0)) {
    fail("only single-output trees are supported.")
  }
  trees <- lapply(seq_along(trees), function(i) {
    xgb_tree(trees[[i]], function(...) fail("tree ", i - 1L, ": ", ...))
  })
  packed <- .sm_xgboost_build(trees, features, base, log_link, label)
  native <- list(
    xgboost = TRUE,
    data = packed$data,
    params = ".forest",
    values = list(.forest = packed$params),
    n_jumps = packed$n_jumps,
    uses_t = isTRUE(packed$uses_t),
    uses_d = isTRUE(packed$uses_d),
    xgb_code = packed$code
  )
  spec <- spec_of_leaf(new_leaf(native = native, label = label))
  if (is.null(baseline)) {
    spec
  } else {
    sm_product(baseline, spec)
  }
}

.xgb_float_limit <- (2 - 2^-24) * 2^127

xgb_specialized_pointers <- function(native) {
  compiled <- list(
    code = native$xgb_code,
    xgb_specialized = TRUE,
    module = TRUE,
    flags = cpp_compile_flags()
  )
  tryCatch(native_module(compiled, simd = FALSE), error = function(e) {
    sm_hint(
      "xgb_compile",
      "Specializing an XGBoost model failed. Using the native tree evaluator. ",
      conditionMessage(e)
    )
    NULL
  })
}

xgb_int <- function(x, name, fail) {
  n <- if (is.character(x) || is.numeric(x)) {
    suppressWarnings(as.numeric(x))
  }
  if (length(n) != 1L || !is.finite(n) || n < 0 || n > .Machine$integer.max || n != floor(n)) {
    fail("invalid ", name, ".")
  }
  as.integer(n)
}

xgb_array <- function(x, n, name, fail, flag = FALSE) {
  v <- unlist(x, use.names = FALSE)
  if (
    !is.list(x) ||
      !is.null(names(x)) ||
      length(x) != n ||
      length(v) != n ||
      any(lengths(x) != 1L) ||
      (n > 0 && (!(is.numeric(v) || (flag && is.logical(v))) || any(!is.finite(v))))
  ) {
    fail("invalid ", name, " array.")
  }
  as.numeric(v)
}

xgb_tree <- function(tree, fail) {
  if (!is.list(tree) || !is.list(tree[["tree_param"]])) {
    fail("missing tree parameters.")
  }
  meta <- tree[["tree_param"]]
  n <- xgb_int(meta[["num_nodes"]], "num_nodes", fail)
  deleted <- xgb_int(meta[["num_deleted"]], "num_deleted", fail)
  if (n == 0 || deleted >= n) {
    fail("invalid node count.")
  }
  if (xgb_int(meta[["size_leaf_vector"]], "size_leaf_vector", fail) > 1) {
    fail("only scalar leaves are supported.")
  }
  field <- function(name, flag = FALSE) xgb_array(tree[[name]], n, name, fail, flag = flag)
  if (
    length(tree[["categories"]]) ||
      (!is.null(tree[["split_type"]]) && any(field("split_type") != 0))
  ) {
    fail("categorical splits are unsupported.")
  }
  left <- field("left_children")
  right <- field("right_children")
  feature <- field("split_indices")
  default <- field("default_left", flag = TRUE)
  value <- field("split_conditions")
  if (any(abs(value) >= .xgb_float_limit) || any(!default %in% 0:1)) {
    fail("invalid split threshold, leaf value or default branch.")
  }

  list(
    left = left,
    right = right,
    feature = feature,
    default = default,
    value = value,
    deleted = deleted
  )
}
