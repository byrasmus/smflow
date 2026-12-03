#' Initial distributions
#'
#' An initial distribution has two jobs at `t = 0`: it declares the
#' *structural* set of initial states (which drives the reduction to
#' reachable states), and it provides the runtime mass and starting duration
#' per individual within that set. Initial mass is carried as exact point
#' masses at the individual starting durations.
#'
#' * `initial_at(state, duration)`: everyone starts in `state`.
#' * `initial_distribution(components)`: a mixture over several declared
#'   states, `list(healthy = list(mass = m1, duration = d1), disabled = ...)`.
#'   Masses are normalised per individual unless `normalise = FALSE`.
#' * `initial_per_individual(states, duration, initial_states)`: one starting
#'   state per individual, given as names or one-based indices into
#'   `initial_states` (or into all model states when `initial_states = NULL`,
#'   in which case no reduction is performed).
#'
#' Masses and durations are scalars or vectors with one value per individual.
#' A declared state with zero mass still counts structurally.
#'
#' @param state A state name.
#' @param duration Starting duration(s) in the state, scalar or one per
#'   individual.
#' @param components Named list of `list(mass = , duration = )` per state.
#' @param normalise `TRUE` to normalise masses per individual to sum to one,
#'   or `FALSE` to use the masses as supplied.
#' @param states Per-individual starting states (character names, a factor
#'   of names, or one-based integer indices).
#' @param initial_states Declared initial-state set for `states`, or `NULL`
#'   to index into all model states. Supply a non-empty character vector of
#'   unique state names without `NA` to declare a set.
#' @return An object of class `sm_initial`.
#' @examples
#' initial_at("disabled", duration = c(0, 0.5, 2))
#' initial_distribution(list(
#'   healthy = list(mass = 0.9, duration = 0),
#'   disabled = list(mass = 0.1, duration = 1)
#' ))
#' initial_per_individual(c("healthy", "disabled", "healthy"),
#'                        initial_states = c("healthy", "disabled"))
#' @name initial_distributions
NULL

#' @rdname initial_distributions
#' @export
initial_at <- function(state, duration = 0) {
  check_name(state, "`state`")
  check_nonneg(duration, "`duration`")
  structure(
    list(
      kind = "components",
      states = state,
      masses = list(1),
      durations = list(as.numeric(duration)),
      normalise = FALSE
    ),
    class = "sm_initial"
  )
}

#' @rdname initial_distributions
#' @export
initial_distribution <- function(components, normalise = TRUE) {
  check_flag(normalise, "`normalise`")
  if (
    !is.list(components) ||
      !length(components) ||
      is.null(names(components)) ||
      anyNA(names(components)) ||
      any(!nzchar(names(components)))
  ) {
    sm_abort("`components` must be a non-empty named list of list(mass =, duration =).")
  }
  if (anyDuplicated(names(components)) > 0L) {
    sm_abort("Duplicate state in `components`.")
  }
  masses <- durations <- list()
  for (nm in names(components)) {
    comp <- components[[nm]]
    if (!is.list(comp) || is.null(comp$mass) || is.null(comp$duration)) {
      sm_abort("Component '", nm, "' must contain both `mass` and `duration`.")
    }
    check_nonneg(comp$mass, paste0("Mass for '", nm, "'"))
    check_nonneg(comp$duration, paste0("Duration for '", nm, "'"))
    masses[[nm]] <- as.numeric(comp$mass)
    durations[[nm]] <- as.numeric(comp$duration)
  }
  structure(
    list(
      kind = "components",
      states = names(components),
      masses = unname(masses),
      durations = unname(durations),
      normalise = isTRUE(normalise)
    ),
    class = "sm_initial"
  )
}

#' @rdname initial_distributions
#' @export
initial_per_individual <- function(states, duration = 0, initial_states = NULL) {
  # A factor names its states by label; its integer codes follow the levels.
  if (is.factor(states)) {
    states <- as.character(states)
  }
  if (
    !(is.character(states) || is.numeric(states)) ||
      !is.null(dim(states)) ||
      !length(states) ||
      anyNA(states)
  ) {
    sm_abort("`states` must be a non-empty vector of state names or one-based indices without NA.")
  }
  if (!is.null(initial_states)) {
    if (
      !is.character(initial_states) ||
        !is.null(dim(initial_states)) ||
        !length(initial_states) ||
        anyNA(initial_states) ||
        any(!nzchar(initial_states)) ||
        anyDuplicated(initial_states) > 0L
    ) {
      sm_abort("`initial_states` must be a non-empty vector of unique state names without NA.")
    }
  }
  check_nonneg(duration, "`duration`")
  structure(
    list(
      kind = "per_individual",
      states = initial_states,
      values = states,
      duration = as.numeric(duration)
    ),
    class = "sm_initial"
  )
}

check_nonneg <- function(x, what) {
  if (!is.numeric(x) || !length(x) || anyNA(x) || any(!is.finite(x)) || any(x < 0)) {
    sm_abort(what, " must be finite and non-negative.")
  }
  invisible(x)
}

#' @export
print.sm_initial <- function(x, ...) {
  if (x$kind == "components") {
    cat("<sm_initial> components: ", paste(x$states, collapse = ", "), "\n", sep = "")
  } else {
    cat("<sm_initial> per individual (", length(x$values), " individuals)\n", sep = "")
  }
  invisible(x)
}

as_initial <- function(initial, initial_duration) {
  if (inherits(initial, "sm_initial")) {
    if (!is.numeric(initial_duration) || anyNA(initial_duration) || any(initial_duration != 0)) {
      sm_abort("`initial_duration` cannot be combined with an sm_initial object.")
    }
    return(initial)
  }
  if (is.factor(initial)) {
    initial <- as.character(initial)
  }
  if (is.character(initial) && length(initial) == 1L) {
    return(initial_at(initial, initial_duration))
  }
  if ((is.character(initial) || is.numeric(initial)) && length(initial) >= 1L) {
    return(initial_per_individual(initial, initial_duration, initial_states = NULL))
  }
  sm_abort("`initial` must be a state name, a per-individual vector of states or an sm_initial.")
}

# Canonical form: declared states with mass columns or compact starting indices.
canonical_initial <- function(init, model_states) {
  if (init$kind == "components") {
    for (s in init$states) {
      if (!s %in% model_states) {
        sm_abort("Unknown state '", s, "' in the initial distribution.")
      }
    }
    lens <- c(lengths(init$masses), lengths(init$durations))
    n <- unique(lens[lens > 1L])
    if (length(n) > 1L) {
      sm_abort("Initial distribution batch dimensions must match.")
    }
    masses <- init$masses
    if (isTRUE(init$normalise)) {
      masses <- .sm_normalise_masses(masses)
    }
    return(list(
      states = init$states,
      masses = masses,
      durations = init$durations,
      n = if (length(n)) {
        n
      } else {
        NA_integer_
      }
    ))
  }
  declared <- init$states %||% model_states
  for (s in declared) {
    if (!s %in% model_states) {
      sm_abort("Unknown state '", s, "' in the initial distribution.")
    }
  }
  vals <- init$values
  idx <- if (is.character(vals)) {
    m <- match(vals, declared)
    if (anyNA(m)) {
      sm_abort("Unknown initial state '", vals[is.na(m)][1L], "'.")
    }
    m
  } else {
    if (any(vals != round(vals)) || any(vals < 1) || any(vals > length(declared))) {
      sm_abort("Per-individual state indices must be in 1..", length(declared), ".")
    }
    as.integer(vals)
  }
  n <- length(idx)
  if (length(init$duration) != 1L && length(init$duration) != n) {
    sm_abort("`duration` must have length 1 or one value per individual.")
  }
  list(states = declared, indices = idx - 1L, duration = init$duration, n = n)
}

# Resolve one starting duration per individual when unambiguous, or NULL for a
# multi-state mixture whose active states carry differing starting durations.
resolve_initial_duration_vec <- function(init, n) {
  expand_d <- function(v) {
    v <- as.numeric(v)
    if (length(v) == 1L) {
      rep(v, n)
    } else {
      v
    }
  }
  if (!is.null(init$indices)) {
    return(expand_d(init$duration))
  }
  durs <- init$durations
  if (!length(durs)) {
    return(rep(0, n))
  }
  d1 <- expand_d(durs[[1L]])
  if (length(durs) == 1L) {
    return(d1)
  }
  same <- TRUE
  for (j in seq.int(2L, length(durs))) {
    if (!all(expand_d(durs[[j]]) == d1)) {
      same <- FALSE
      break
    }
  }
  if (same) {
    return(d1)
  }
  out <- rep(NA_real_, n)
  for (j in seq_along(durs)) {
    mj <- expand_d(init$masses[[j]])
    dj <- expand_d(durs[[j]])
    active <- mj > 0
    if (!any(active)) {
      next
    }
    set_already <- active & !is.na(out)
    if (any(set_already) && any(out[set_already] != dj[set_already])) {
      return(NULL)
    }
    out[active] <- dj[active]
  }
  out[is.na(out)] <- 0
  out
}

spec_uses_arg <- function(x, arg) {
  if (is.null(x)) {
    return(FALSE)
  }
  if (is.function(x)) {
    return(arg %in% names(formals(x)))
  }
  if (inherits(x, "sm_scaled")) {
    return(spec_uses_arg(x$weight, arg))
  }
  if (inherits(x, "sm_glm")) {
    return(arg %in% all.vars(stats::delete.response(stats::terms(x))))
  }
  if (inherits(x, "sm_spec")) {
    for (term in x$terms) {
      for (leaf in term) {
        if (is.function(leaf$fn) && arg %in% names(formals(leaf$fn))) {
          return(TRUE)
        }
        if (!is.null(leaf$native) && arg %in% leaf$native$data) {
          return(TRUE)
        }
      }
    }
  }
  FALSE
}

model_uses_initial_duration <- function(model, cashflows, views, derived) {
  arg <- "initial_duration"
  for (scope in list(
    model$derived,
    if (!is.null(cashflows)) {
      cashflows$derived
    },
    derived
  )) {
    for (fn in scope) {
      if (spec_uses_arg(fn, arg)) {
        return(TRUE)
      }
    }
  }
  for (sp in model$intensity) {
    if (spec_uses_arg(sp, arg)) {
      return(TRUE)
    }
  }
  if (!is.null(cashflows)) {
    for (core in cashflows$cores) {
      if (spec_uses_arg(core, arg)) {
        return(TRUE)
      }
    }
    for (comp in cashflows$components) {
      if (spec_uses_arg(comp$when, arg)) {
        return(TRUE)
      }
      for (at in comp$at) {
        if (spec_uses_arg(at, arg)) {
          return(TRUE)
        }
      }
      for (pay in comp$payments) {
        if (spec_uses_arg(pay, arg)) {
          return(TRUE)
        }
      }
    }
  }
  for (v in views) {
    if (spec_uses_arg(v$weight, arg)) {
      return(TRUE)
    }
  }
  FALSE
}

bind_initial_duration_data <- function(data, init, n) {
  d0_vec <- resolve_initial_duration_vec(init, n)
  if (is.null(d0_vec)) {
    sm_abort(
      "`initial_duration` cannot be bound as a function argument when `initial` is a ",
      "multi-state initial_distribution() with differing starting durations across active ",
      "states. Use initial_at(), initial_per_individual(), or equal starting durations."
    )
  }
  data[["initial_duration"]] <- d0_vec
  data
}
