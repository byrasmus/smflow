# Formula variables and supplementary inputs share the same subset and NA mask.
glm_prepare_formula_rows <- function(
  expressions,
  variable_names,
  offset_indices,
  data,
  env,
  inputs,
  subset,
  na_action,
  threads = 1L
) {
  variables <- vector("list", length(expressions))
  for (i in seq_along(expressions)) {
    value <- glm_eval_var(expressions[[i]], data, env, threads = threads)
    matrix_column <- is.matrix(value)
    count <- if (matrix_column) {
      nrow(value)
    } else {
      length(value)
    }
    if (i == 1L) {
      source_count <- count
    } else if (count != source_count) {
      sm_abort(
        "`",
        variable_names[i],
        "` must have one value per observation (",
        source_count,
        " rows)."
      )
    }
    variables[[i]] <- glm_take_rows(value, subset)
  }
  count <- if (is.null(subset)) {
    source_count
  } else {
    NROW(variables[[1L]])
  }
  if (count == 0L) {
    sm_abort("`data` has zero observations after applying `subset`.")
  }

  if (length(inputs)) {
    inputs <- glm_subset_formula_inputs(inputs, source_count, subset)
  }
  for (i in offset_indices) {
    offset <- as.numeric(variables[[i]])
    inputs$offset <- if (is.null(inputs$offset)) {
      offset
    } else {
      inputs$offset + offset
    }
  }

  keep <- glm_complete_formula_rows(variables, inputs, count)
  selected <- glm_apply_na_action(keep, na_action)
  if (!is.null(selected$keep_idx)) {
    variables <- lapply(variables, glm_take_rows, indices = selected$keep_idx)
    inputs <- lapply(inputs, `[`, selected$keep_idx)
    count <- length(selected$keep_idx)
    if (count == 0L) {
      sm_abort("`data` has zero complete observations. Check the inputs or `na.action`.")
    }
  }
  list(variables = variables, inputs = inputs, count = count, na_action = selected$na_action)
}

glm_complete_formula_rows <- function(variables, inputs, count) {
  keep <- NULL
  for (value in variables) {
    if (anyNA(value)) {
      ok <- if (is.matrix(value)) {
        stats::complete.cases(value)
      } else {
        !is.na(value)
      }
      keep <- if (is.null(keep)) {
        ok
      } else {
        keep & ok
      }
    }
  }
  for (value in inputs) {
    if (anyNA(value)) {
      ok <- !is.na(value)
      keep <- if (is.null(keep)) {
        ok
      } else {
        keep & ok
      }
    }
  }

  keep
}

# The selected rows of a vector or matrix column, or all of them for NULL.
glm_take_rows <- function(value, indices) {
  if (is.null(indices)) {
    return(value)
  }
  if (is.matrix(value)) {
    return(value[indices, , drop = FALSE])
  }
  value[indices]
}

glm_subset_formula_inputs <- function(inputs, count, subset) {
  for (name in names(inputs)) {
    value <- inputs[[name]]
    if (is.null(value)) {
      next
    }
    if (!is.null(dim(value)) || length(value) != count) {
      sm_abort("`", name, "` must have one value per observation (", count, " rows).")
    }
    if (!is.numeric(value) && !is.logical(value)) {
      sm_abort("`", name, "` must be a numeric vector.")
    }
    if (!is.null(subset)) {
      value <- value[subset]
    }
    inputs[[name]] <- as.numeric(value)
  }
  inputs
}
