# Term-level structured design blocks for sm_glm().

# The engine's design block codes (smflow::glm::BlockKind) and the spec code
# of a general interaction term, read once per session.
glm_block_kind <- function(name) {
  kinds <- .sm_env$glm_block_kinds
  if (is.null(kinds)) {
    kinds <- .sm_glm_block_kinds()
    .sm_env$glm_block_kinds <- kinds
  }
  kinds[[name]]
}

glm_build_term_block <- function(
  active_vars,
  codes_fmat,
  var_names,
  pred_info,
  contrasts_arg,
  used_full_indicator,
  col_off,
  term_index,
  n_obs,
  threads = 1L
) {
  size <- length(active_vars)
  if (size == 1L) {
    first <- active_vars[1L]
    return(glm_build_main_block(
      first,
      var_names[first],
      pred_info[[first]],
      codes_fmat[1L],
      contrasts_arg,
      used_full_indicator,
      col_off,
      term_index
    ))
  }

  if (size == 2L) {
    paired <- glm_build_pair_block(
      active_vars,
      codes_fmat,
      var_names,
      pred_info,
      contrasts_arg,
      used_full_indicator,
      col_off,
      term_index
    )
    if (!is.null(paired)) {
      return(paired)
    }
  }

  parts <- glm_prepare_interaction_parts(
    active_vars,
    codes_fmat,
    var_names,
    pred_info,
    contrasts_arg
  )
  glm_build_general_block(parts, used_full_indicator, col_off, term_index, n_obs, threads)
}

glm_build_pair_block <- function(
  indices,
  codes,
  var_names,
  pred_info,
  contrasts_arg,
  used_full_indicator,
  col_off,
  term_index
) {
  first <- pred_info[[indices[1L]]]
  second <- pred_info[[indices[2L]]]
  first_factor <- identical(first$kind, "factor")
  second_factor <- identical(second$kind, "factor")
  if (!first_factor && !second_factor) {
    return(glm_build_numeric_pair(
      indices,
      var_names[indices],
      first,
      second,
      used_full_indicator,
      col_off,
      term_index
    ))
  }
  if (first_factor && second_factor) {
    return(glm_build_factor_pair(
      indices,
      var_names[indices],
      first,
      second,
      codes,
      contrasts_arg,
      used_full_indicator,
      col_off,
      term_index
    ))
  }
  factor_slot <- if (first_factor) {
    1L
  } else {
    2L
  }
  glm_build_factor_numeric_pair(
    indices,
    var_names,
    pred_info,
    codes,
    contrasts_arg,
    factor_slot,
    used_full_indicator,
    col_off,
    term_index
  )
}

glm_code_predictor <- function(predictor, name, contrasts_arg, full_indicator) {
  factor_class <- if (predictor$ordered) {
    c("ordered", "factor")
  } else {
    "factor"
  }
  glm_factor_coding(
    structure(predictor$codes, levels = predictor$levels, class = factor_class),
    name,
    contrasts_arg,
    full_indicator = full_indicator
  )
}

glm_build_main_block <- function(
  index,
  name,
  predictor,
  code,
  contrasts_arg,
  used_full_indicator,
  col_off,
  term_index
) {
  if (!identical(predictor$kind, "factor")) {
    col_names <- if (identical(predictor$kind, "matrix")) {
      paste0(name, predictor$col_suffixes)
    } else {
      name
    }
    dense <- glm_block_kind("dense")
    return(list(
      block = list(
        kind = dense,
        col_offset = col_off,
        n_cols = predictor$n_cols,
        term_index = term_index,
        num = predictor$values
      ),
      spec = list(
        kind = dense,
        col_offset = col_off,
        n_cols = predictor$n_cols,
        term_index = term_index,
        var_idx = index
      ),
      col_names = col_names,
      n_cols = predictor$n_cols,
      used_full_indicator = used_full_indicator,
      contrasts_used = list()
    ))
  }

  full_indicator <- !used_full_indicator || code == 2L
  coding <- glm_code_predictor(predictor, name, contrasts_arg, full_indicator)
  contrasts_used <- list()
  if (!is.null(coding$contrast_attr)) {
    contrasts_used[[name]] <- coding$contrast_attr
  }
  n_levels <- length(predictor$levels)
  categorical <- glm_block_kind("categorical")
  list(
    block = list(
      kind = categorical,
      col_offset = col_off,
      n_cols = coding$n_cols,
      term_index = term_index,
      codes = predictor$codes,
      n_levels = n_levels,
      ref_level = coding$ref_level,
      contrasts = coding$contrasts_mat
    ),
    spec = list(
      kind = categorical,
      col_offset = col_off,
      n_cols = coding$n_cols,
      term_index = term_index,
      var_idx = index,
      levels = predictor$levels,
      n_levels = n_levels,
      ref_level = coding$ref_level,
      contrasts = coding$contrasts_mat
    ),
    col_names = paste0(name, coding$col_suffixes),
    n_cols = coding$n_cols,
    used_full_indicator = used_full_indicator || full_indicator,
    contrasts_used = contrasts_used
  )
}

glm_numeric_columns <- function(predictor) {
  if (identical(predictor$kind, "matrix")) {
    return(lapply(seq_len(predictor$n_cols), function(j) predictor$values[, j]))
  }
  list(predictor$values)
}

glm_build_numeric_pair <- function(
  indices,
  variable_names,
  first,
  second,
  used_full_indicator,
  col_off,
  term_index
) {
  columns_a <- glm_numeric_columns(first)
  columns_b <- glm_numeric_columns(second)
  names_a <- paste0(variable_names[1L], first$col_suffixes)
  names_b <- paste0(variable_names[2L], second$col_suffixes)

  # The first variable varies fastest in R's interaction columns.
  indices_a <- rep(seq_along(columns_a), times = length(columns_b))
  indices_b <- rep(seq_along(columns_b), each = length(columns_a))
  n_cols <- length(indices_a)
  num_num <- glm_block_kind("num_num")
  list(
    block = list(
      kind = num_num,
      col_offset = col_off,
      n_cols = n_cols,
      term_index = term_index,
      num_a = columns_a[indices_a],
      num_b = columns_b[indices_b]
    ),
    spec = list(
      kind = num_num,
      col_offset = col_off,
      n_cols = n_cols,
      term_index = term_index,
      var_idx_a = indices[1L],
      var_idx_b = indices[2L],
      idx_a = indices_a,
      idx_b = indices_b
    ),
    col_names = paste0(names_a[indices_a], ":", names_b[indices_b], recycle0 = TRUE),
    n_cols = n_cols,
    used_full_indicator = used_full_indicator,
    contrasts_used = list()
  )
}

glm_build_factor_numeric_pair <- function(
  indices,
  var_names,
  pred_info,
  codes,
  contrasts_arg,
  factor_slot,
  used_full_indicator,
  col_off,
  term_index
) {
  factor_index <- indices[factor_slot]
  numeric_index <- indices[3L - factor_slot]
  factor_info <- pred_info[[factor_index]]
  numeric_info <- pred_info[[numeric_index]]
  factor_name <- var_names[factor_index]
  coding <- glm_code_predictor(factor_info, factor_name, contrasts_arg, codes[factor_slot] == 2L)
  contrasts_used <- list()
  if (!is.null(coding$contrast_attr)) {
    contrasts_used[[factor_name]] <- coding$contrast_attr
  }
  factor_names <- paste0(factor_name, coding$col_suffixes)
  numeric_names <- paste0(var_names[numeric_index], numeric_info$col_suffixes)
  cat_first <- factor_slot == 1L
  col_names <- if (cat_first) {
    as.vector(outer(factor_names, numeric_names, paste, sep = ":"))
  } else {
    as.vector(outer(numeric_names, factor_names, paste, sep = ":"))
  }
  n_cols <- coding$n_cols * numeric_info$n_cols
  n_levels <- length(factor_info$levels)
  cat_num <- glm_block_kind("cat_num")
  list(
    block = list(
      kind = cat_num,
      col_offset = col_off,
      n_cols = n_cols,
      term_index = term_index,
      codes = factor_info$codes,
      n_levels = n_levels,
      ref_level = coding$ref_level,
      contrasts = coding$contrasts_mat,
      cat_fastest = cat_first,
      num = numeric_info$values
    ),
    spec = list(
      kind = cat_num,
      col_offset = col_off,
      n_cols = n_cols,
      term_index = term_index,
      var_idx_cat = factor_index,
      var_idx_num = numeric_index,
      cat_first = cat_first,
      levels = factor_info$levels,
      n_levels = n_levels,
      ref_level = coding$ref_level,
      contrasts = coding$contrasts_mat
    ),
    col_names = col_names,
    n_cols = n_cols,
    used_full_indicator = used_full_indicator,
    contrasts_used = contrasts_used
  )
}

glm_build_factor_pair <- function(
  indices,
  variable_names,
  first,
  second,
  codes,
  contrasts_arg,
  used_full_indicator,
  col_off,
  term_index
) {
  coding_a <- glm_code_predictor(first, variable_names[1L], contrasts_arg, codes[1L] == 2L)
  coding_b <- glm_code_predictor(second, variable_names[2L], contrasts_arg, codes[2L] == 2L)
  contrasts_used <- list()
  if (!is.null(coding_a$contrast_attr)) {
    contrasts_used[[variable_names[1L]]] <- coding_a$contrast_attr
  }
  if (!is.null(coding_b$contrast_attr)) {
    contrasts_used[[variable_names[2L]]] <- coding_b$contrast_attr
  }
  names_a <- paste0(variable_names[1L], coding_a$col_suffixes)
  names_b <- paste0(variable_names[2L], coding_b$col_suffixes)
  n_cols <- coding_a$n_cols * coding_b$n_cols
  n_levels_a <- length(first$levels)
  n_levels_b <- length(second$levels)
  cat_cat <- glm_block_kind("cat_cat")
  list(
    block = list(
      kind = cat_cat,
      col_offset = col_off,
      n_cols = n_cols,
      term_index = term_index,
      codes = first$codes,
      n_levels = n_levels_a,
      ref_level = coding_a$ref_level,
      contrasts = coding_a$contrasts_mat,
      codes_b = second$codes,
      n_levels_b = n_levels_b,
      ref_level_b = coding_b$ref_level,
      contrasts_b = coding_b$contrasts_mat
    ),
    spec = list(
      kind = cat_cat,
      col_offset = col_off,
      n_cols = n_cols,
      term_index = term_index,
      var_idx_a = indices[1L],
      var_idx_b = indices[2L],
      levels_a = first$levels,
      levels_b = second$levels,
      n_levels = n_levels_a,
      ref_level = coding_a$ref_level,
      contrasts = coding_a$contrasts_mat,
      n_levels_b = n_levels_b,
      ref_level_b = coding_b$ref_level,
      contrasts_b = coding_b$contrasts_mat
    ),
    col_names = as.vector(outer(names_a, names_b, paste, sep = ":")),
    n_cols = n_cols,
    used_full_indicator = used_full_indicator,
    contrasts_used = contrasts_used
  )
}

glm_prepare_interaction_parts <- function(indices, codes, var_names, pred_info, contrasts_arg) {
  size <- length(indices)
  parts <- vector("list", size)
  column_names <- vector("list", size)
  specs <- vector("list", size)
  contrasts_used <- list()
  for (i in seq_along(indices)) {
    index <- indices[i]
    name <- var_names[index]
    predictor <- pred_info[[index]]
    if (identical(predictor$kind, "factor")) {
      coding <- glm_code_predictor(predictor, name, contrasts_arg, codes[i] == 2L)
      if (!is.null(coding$contrast_attr)) {
        contrasts_used[[name]] <- coding$contrast_attr
      }
      parts[[i]] <- glm_factor_part(
        predictor$codes,
        length(predictor$levels),
        coding$ref_level,
        coding$contrasts_mat
      )
      column_names[[i]] <- paste0(name, coding$col_suffixes)
      specs[[i]] <- list(
        var_idx = index,
        kind = "factor",
        levels = predictor$levels,
        ref_level = coding$ref_level,
        contrasts = coding$contrasts_mat
      )
    } else if (identical(predictor$kind, "matrix")) {
      parts[[i]] <- list(values = predictor$values)
      column_names[[i]] <- paste0(name, predictor$col_suffixes)
      specs[[i]] <- list(var_idx = index, kind = "matrix")
    } else {
      parts[[i]] <- list(values = predictor$values)
      column_names[[i]] <- name
      specs[[i]] <- list(var_idx = index, kind = "numeric")
    }
  }
  list(
    parts = parts,
    column_names = column_names,
    specs = specs,
    contrasts_used = contrasts_used
  )
}

# A factor part of an interaction for smflow::glm::expand_interaction().
glm_factor_part <- function(codes, n_levels, ref_level, contrasts_mat) {
  list(
    codes = codes,
    n_levels = as.integer(n_levels),
    ref_level = as.integer(ref_level),
    contrasts = contrasts_mat
  )
}

# Column names of an interaction term, the first part varying fastest.
glm_interaction_names <- function(column_names) {
  Reduce(
    function(current, next_names) {
      paste(
        rep(current, times = length(next_names)),
        rep(next_names, each = length(current)),
        sep = ":"
      )
    },
    column_names[-1L],
    column_names[[1L]]
  )
}

glm_build_general_block <- function(
  parts,
  used_full_indicator,
  col_off,
  term_index,
  n_obs,
  threads = 1L
) {
  values <- .sm_glm_expand_interaction(parts$parts, n_obs, NULL, as.integer(threads))
  n_cols <- ncol(values)
  list(
    block = list(
      kind = glm_block_kind("dense"),
      col_offset = col_off,
      n_cols = n_cols,
      term_index = term_index,
      num = values
    ),
    spec = list(
      kind = glm_block_kind("interaction"),
      col_offset = col_off,
      n_cols = n_cols,
      term_index = term_index,
      part_specs = parts$specs
    ),
    col_names = glm_interaction_names(parts$column_names),
    n_cols = n_cols,
    used_full_indicator = used_full_indicator,
    contrasts_used = parts$contrasts_used
  )
}
