# Probability outputs as data frames, for prob_*(as_df = TRUE) in `outputs`,
# written directly by the core engine (smflow/prob_frame.h).

# Whether `outputs` asks for the probability output as a data frame.
frames_probability <- function(selection) {
  any(selection$probability_name %in% selection$frames)
}

# The times or durations that select rows of a probability data frame.
check_selection <- function(x, what, as_df) {
  if (is.null(x)) {
    return(invisible())
  }
  if (!is.numeric(x) || !length(x) || !all(is.finite(x)) || any(x < 0)) {
    sm_abort(what, " must be NULL or finite, non-negative numbers.")
  }
  if (!as_df) {
    sm_abort(what, " selects rows of a data frame; set `as_df = TRUE`.")
  }
}

check_state_selection <- function(state, as_df) {
  if (is.null(state)) {
    return(invisible())
  }
  if (!is.character(state) || !length(state) || anyNA(state) || any(!nzchar(state))) {
    sm_abort("`state` must be NULL or non-empty state names.")
  }
  if (!as_df) {
    sm_abort("`state` selects rows of a data frame; set `as_df = TRUE`.")
  }
}

check_id_selection <- function(id, as_df) {
  if (is.null(id)) {
    return(invisible())
  }
  keys <- if (is.factor(id)) as.character(id) else id
  if (!is.atomic(keys) || !length(keys) || anyNA(keys)) {
    sm_abort("`id` must be NULL or non-missing individual identifiers.")
  }
  if (!as_df) {
    sm_abort("`id` selects rows of a data frame; set `as_df = TRUE`.")
  }
}

# The probability output a solve is planned with: what is recorded, without how
# `outputs` returns it, so that the same plan serves every selection of rows.
plan_probability <- function(probability) {
  if (!inherits(probability, "sm_prob")) {
    return(probability)
  }
  if (
    !is.null(probability$time) ||
      !is.null(probability$duration) ||
      !is.null(probability$state) ||
      !is.null(probability$id)
  ) {
    sm_abort(
      "`time`, `duration`, `state` and `id` select rows of a data frame, which only `outputs` ",
      "returns; use outputs = list(name = prob_",
      probability$type,
      "(as_df = TRUE, ...))."
    )
  }
  new_prob(probability$type)
}

# Resolve a character vector of state names to sorted unique one-based indices
# into `available`. Empty integer vector means "all states".
resolve_state_selection <- function(state, available) {
  if (is.null(state)) {
    return(integer())
  }
  if (!is.character(state) || !length(state) || anyNA(state) || any(!nzchar(state))) {
    sm_abort("`state` must be NULL or non-empty state names.")
  }
  idx <- match(state, available)
  if (anyNA(idx)) {
    sm_abort(
      "Unknown state '",
      state[which(is.na(idx))[1L]],
      "'; available states: ",
      paste(available, collapse = ", "),
      "."
    )
  }
  sort(unique(as.integer(idx)))
}

# Resolve individual selection to sorted unique one-based indices into 1..n.
# Empty integer vector means "all individuals".
resolve_id_selection <- function(id, n, ids, aggregated) {
  if (is.null(id)) {
    return(integer())
  }
  if (aggregated) {
    sm_abort("`id` cannot be used with `aggregate = TRUE` (aggregated results have no `id`).")
  }
  keys <- if (is.factor(id)) as.character(id) else id
  if (!is.atomic(keys) || !length(keys) || anyNA(keys)) {
    sm_abort("`id` must be NULL or non-missing individual identifiers.")
  }
  if (is.null(ids)) {
    if (!is.numeric(keys) || !all(is.finite(keys) & keys == round(keys) & keys >= 1 & keys <= n)) {
      sm_abort("`id` must be whole numbers from 1 to ", n, ".")
    }
    return(sort(unique(as.integer(keys))))
  }
  labels <- as.character(keys)
  idx <- match(labels, as.character(ids))
  if (anyNA(idx)) {
    sm_abort("Unknown `id` '", labels[which(is.na(idx))[1L]], "'.")
  }
  sort(unique(as.integer(idx)))
}

# What the table needs from the solve's inputs, or NULL when `outputs` asks for
# no probability data frame. Made before the solve so invalid selections fail
# before running the solver.
prob_frame_context <- function(
  selection,
  init,
  grid,
  aggregate,
  states = NULL,
  n = NULL,
  ids = NULL
) {
  if (!frames_probability(selection)) {
    return(NULL)
  }
  spec <- selection$frame
  steps_per_unit <- round(1 / grid$h) # a whole number
  intervals <- recording_intervals(grid$N, grid$record_every)
  recordings <- .sm_prob_recordings(
    (0:intervals) * as.double(grid$record_every) * grid$h,
    as.double(spec$time),
    steps_per_unit
  )
  if (!is.null(spec$state) && !is.null(states)) {
    resolve_state_selection(spec$state, states)
  }
  ind_sel <- if (!is.null(n)) {
    resolve_id_selection(spec$id, n, ids, aggregate)
  } else {
    integer()
  }
  list(
    type = spec$type,
    steps_per_unit = steps_per_unit,
    tail_duration = as.double(grid$P %||% 0),
    times = recordings$time,
    rows = if (is.null(spec$time)) integer() else recordings$rows,
    durations = as.double(spec$duration),
    state_names = spec$state,
    individuals = ind_sel,
    starts = if (spec$type %in% c("point_mass", "full")) {
      prob_frame_starts(selection$probability_name, init, aggregate)
    }
  )
}

# The starting duration(s) of each initial state, which the table needs to place
# the point masses and the result does not hold.
prob_frame_starts <- function(name, init, aggregate) {
  indices <- init$indices
  starts <- lapply(seq_along(init$states), function(j) {
    durations <- as.numeric(
      if (is.null(indices)) {
        init$durations[[j]]
      } else {
        init$duration
      }
    )
    if (!aggregate || length(durations) == 1L) {
      return(durations)
    }
    starting <- if (is.null(indices)) {
      rep_len(init$masses[[j]], length(durations)) > 0
    } else {
      indices == j - 1L
    }
    durations <- unique(durations[starting])
    if (length(durations) > 1L) {
      sm_abort(
        "Output '",
        name,
        "': with `aggregate = TRUE`, as_df needs the individuals of a state to start at ",
        "the same duration, but '",
        init$states[j],
        "' has several. Use `aggregate = FALSE`, or `as_df = FALSE`."
      )
    }
    if (length(durations)) {
      durations
    } else {
      0
    }
  })
  names(starts) <- init$states
  starts
}

# The table of the result's probability output, as `context`
# (prob_frame_context()) describes it. Aggregated results have no `id`.
prob_frame <- function(result, context) {
  p <- result$probability
  aggregated <- !is.null(attr(result, "aggregated", exact = TRUE))
  states_sel <- resolve_state_selection(context$state_names, result$states)
  by_duration <- function(density = NULL, points = NULL, tail = NULL) {
    duration_frame(result, context, !aggregated, density, points, tail, states_sel)
  }
  switch(
    context$type,
    state = ,
    density_marginal = state_frame(result, context, p, !aggregated, states_sel),
    components = components_frame(result, context, !aggregated, states_sel),
    density = by_duration(density = p),
    point_mass = by_duration(points = p),
    tail = by_duration(tail = p$mass),
    full = by_duration(p$density, p$point_mass, p$tail$mass),
    sm_abort("internal: unknown probability output '", context$type, "'")
  )
}

state_frame <- function(result, context, p, with_id, states_sel) {
  ids <- if (with_id) dimnames(p)[[2L]]
  columns <- .sm_state_frame(
    context$times,
    as.integer(dim(p)[2L]),
    result$states,
    ids,
    with_id,
    p,
    list(),
    NULL,
    FALSE,
    context$rows,
    context$individuals,
    states_sel,
    TRUE
  )
  structure(columns, class = "data.frame", row.names = .set_row_names(length(columns[[1L]])))
}

components_frame <- function(result, context, with_id, states_sel) {
  density <- result$probability$density
  masses <- result$probability$point_mass
  states <- result$states
  ids <- if (with_id) dimnames(density)[[2L]]
  points <- if (length(masses)) unname(masses[states]) else vector("list", length(states))
  columns <- .sm_state_frame(
    context$times,
    as.integer(dim(density)[2L]),
    states,
    ids,
    with_id,
    density,
    points,
    NULL,
    FALSE,
    context$rows,
    context$individuals,
    states_sel,
    TRUE
  )
  structure(columns, class = "data.frame", row.names = .set_row_names(length(columns[[1L]])))
}

duration_frame <- function(result, context, with_id, density, points, tail, states_sel) {
  first <- density %||% tail %||% points[[1L]]
  individuals <- attr(result, "individuals", exact = TRUE)
  states <- result$states
  columns <- .sm_prob_frame(
    context$times,
    as.integer(individuals),
    states,
    if (with_id) dimnames(first)[[2L]],
    with_id,
    context$steps_per_unit,
    density,
    tail,
    context$tail_duration,
    if (is.null(points)) list() else unname(points[states]),
    if (is.null(points)) list() else unname(context$starts[states]),
    context$rows,
    context$durations,
    context$individuals,
    states_sel
  )
  structure(columns, class = "data.frame", row.names = .set_row_names(length(columns[[1L]])))
}
