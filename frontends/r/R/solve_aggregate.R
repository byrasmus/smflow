# ---- pre-solve linear portfolio aggregation -----------------------------------

ir_used_data <- function(ir, data_names) {
  if (!length(data_names)) {
    return(character(0))
  }
  used <- character(0)
  for (node in ir$nodes) {
    if (identical(node$op, "input")) {
      if (is.function(node$input)) {
        a <- names(formals(node$input))
        if ("..." %in% a) {
          return(data_names)
        }
        used <- c(used, a)
      }
    } else if (identical(node$op, "factor")) {
      leaf <- node$leaf
      if (!is.null(leaf$native)) {
        used <- c(used, leaf$native$data)
      } else if (is.function(leaf$fn)) {
        a <- names(formals(leaf$fn))
        if ("..." %in% a) {
          return(data_names)
        }
        used <- c(used, a)
      }
    }
  }
  fields <- ir$fields
  if (length(fields)) {
    seen <- character(0)
    queue <- intersect(unique(used), names(fields))
    while (length(queue)) {
      nm <- queue[[1L]]
      queue <- queue[-1L]
      if (nm %in% seen) {
        next
      }
      seen <- c(seen, nm)
      a <- names(formals(fields[[nm]]))
      if ("..." %in% a) {
        return(data_names)
      }
      used <- c(used, a)
      more <- setdiff(intersect(a, names(fields)), seen)
      if (length(more)) {
        queue <- c(queue, more)
      }
    }
  }
  intersect(data_names, unique(used))
}

# Group individuals with equal values in the `used` columns of `data`, an equal
# initial distribution and equal `steps` (their own horizons): the groups'
# representatives, summed masses and total weight.
aggregate_individuals <- function(data, used, init, n, weights, steps = NULL) {
  if (!is.null(weights)) {
    if (!is.numeric(weights) || !(length(weights) %in% c(1L, n))) {
      sm_abort("`weights` must be one number or one number per individual (", n, ").")
    }
    if (!all(is.finite(weights)) || any(weights < 0)) {
      sm_abort("`weights` must contain finite non-negative numbers when `aggregate = TRUE`.")
    }
    weights <- as.numeric(weights)
  }
  columns <- unname(lapply(data[used], function(column) {
    if (is.double(column)) {
      as.numeric(column)
    } else if (is.integer(column) || is.logical(column) || is.factor(column)) {
      as.integer(column)
    } else {
      match(column, unique(column))
    }
  }))
  if (!is.null(steps)) {
    columns <- c(list(as.integer(steps)), columns)
  }
  is_number <- vapply(columns, is.double, TRUE)
  groups <- .sm_aggregate_groups(
    as.integer(n),
    columns[is_number],
    columns[!is_number],
    weights,
    init$masses %||% list(),
    if (is.null(init$indices)) {
      init$durations
    } else {
      rep(list(init$duration), length(init$states))
    },
    init$indices
  )
  list(
    rows = groups$rep,
    n = groups$n_groups,
    init = list(
      states = init$states,
      masses = groups$masses,
      durations = groups$durations,
      n = groups$n_groups
    ),
    info = list(
      individuals = as.integer(n),
      groups = as.integer(groups$n_groups),
      weight = groups$total_weight
    )
  )
}

aggregate_plan <- function(plan, weights) {
  used <- ir_used_data(plan$ir, names(plan$data))
  groups <- aggregate_individuals(plan$data, used, plan$init, plan$n, weights)
  # Input errors name the representative's row of the user's `data`.
  plan$data <- with_data_rows(
    lapply(plan$data, function(column) column[groups$rows]),
    NULL,
    groups$rows
  )
  plan$init <- groups$init
  plan$n <- groups$n
  list(plan = plan, info = groups$info)
}

# Sum every array of a result's tree over the individuals. `na_rm` leaves out
# the probabilities after an individual's own horizon, which are missing.
aggregate_tree <- function(x, na_rm = FALSE) {
  if (is.null(x)) {
    return(NULL)
  }
  if (!is.list(x)) {
    return(.sm_sum_individuals(x, NULL, na_rm))
  }
  if (identical(names(x), c("mass", "duration"))) {
    m <- .sm_sum_individuals(x$mass, NULL, na_rm)
    d <- x$duration[, 1L, , drop = FALSE]
    dimnames(d) <- dimnames(m)
    return(list(mass = m, duration = d))
  }
  out <- lapply(x, aggregate_tree, na_rm = na_rm)
  names(out) <- names(x)
  out
}

aggregate_result <- function(res, info, na_rm = FALSE) {
  res["probability"] <- list(aggregate_tree(res$probability, na_rm))
  res["cashflows"] <- list(aggregate_tree(res$cashflows))
  attr(res, "individuals") <- 1L
  attr(res, "aggregated") <- info
  res
}
