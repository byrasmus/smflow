#' Bind intensities to a state space
#'
#' Every declared transition must receive exactly one intensity, through one
#' of three assignment modes:
#'
#' * `transitions`: a named list `list("from -> to" = f, ...)` with one
#'   intensity per transition. Values may be functions, single numbers or
#'   combinators such as [sm_product()].
#' * `exits`: a named list `list(from = f)` where `f` returns one column per
#'   exit of `from`, ordered as [ss_targets()]; a matrix or a list of vectors.
#' * `groups`: a list of [intensity_group()] objects, each binding one
#'   multi-output function to an arbitrary set of transitions.
#'
#' Intensity functions follow the conventions in [smflow-package]: their
#' argument names (`t`, `d`, data columns, `params` entries, derived fields)
#' declare their inputs, and they are evaluated on aligned vectors. Negative
#' values returned by a function are clamped to zero by the solver; a negative
#' constant is an error.
#'
#' @param ss An `sm_state_space`.
#' @param transitions,exits,groups Intensity assignments, see Details.
#' @param derived Named list of derived field functions shared by all
#'   intensities and payments (e.g. `list(attained_age = function(t, age) age + t)`).
#' @return An object of class `sm_model`.
#' @examples
#' ss <- state_space(c("healthy", "disabled", "dead"),
#'                   c("healthy -> disabled", "healthy -> dead", "disabled -> dead"))
#' model <- build_model(ss,
#'   transitions = list(
#'     "healthy -> disabled" = function(attained_age) 0.0004 * exp(0.06 * (attained_age - 20)),
#'     "healthy -> dead"     = function(attained_age) 0.00005 * exp(0.09 * (attained_age - 20)),
#'     "disabled -> dead"    = function(d, attained_age) 0.0002 * exp(0.08 * (attained_age - 20)) *
#'       (1 + 0.5 * exp(-d))
#'   ),
#'   derived = list(attained_age = function(t, age) age + t)
#' )
#' model
#' @export
build_model <- function(ss, transitions = NULL, exits = NULL, groups = NULL, derived = NULL) {
  check_ss(ss)
  intensity <- list()
  info <- list()
  model_frame <- environment() # nolint: object_usage_linter. Written by register().
  register <- function(key, spec, assignment, index) {
    if (!key %in% ss$keys) {
      sm_abort("Transition '", key, "' is not declared in the state space.")
    }
    if (!is.null(info[[key]])) {
      if (identical(info[[key]]$assignment, assignment)) {
        sm_abort("Transition '", key, "' is assigned more than once in `", assignment, "`.")
      }
      sm_abort(
        "Transition '",
        key,
        "' is assigned more than once (via '",
        info[[key]]$assignment,
        "' and '",
        assignment,
        "')."
      )
    }
    parts <- split_arrow(key)
    model_frame$intensity[[key]] <- spec
    model_frame$info[[key]] <- list(
      source = parts[1L],
      target = parts[2L],
      assignment = assignment,
      index = index
    )
  }

  if (!is.null(transitions)) {
    if (!is.list(transitions) || is.null(names(transitions)) || any(!nzchar(names(transitions)))) {
      sm_abort("`transitions` must be a named list like list(\"a -> b\" = f).")
    }
    for (nm in names(transitions)) {
      parts <- split_arrow(nm)
      key <- transition_key(parts[1L], parts[2L])
      value <- transitions[[nm]]
      # The solver clamps negative intensities to zero, so a negative constant
      # would silently switch the transition off.
      if (is.numeric(value) && length(value) == 1L && !is.na(value) && value < 0) {
        sm_abort(
          "Intensity '",
          key,
          "' is the constant ",
          format(value),
          "; an intensity must be non-negative."
        )
      }
      register(
        key,
        as_spec(value, paste0("Intensity '", key, "'")),
        "transitions",
        NULL
      )
    }
  }
  if (!is.null(exits)) {
    if (!is.list(exits) || is.null(names(exits))) {
      sm_abort("`exits` must be a named list by source state.")
    }
    for (src in names(exits)) {
      check_state(ss, src)
      fn <- check_user_function(exits[[src]], paste0("Exit intensity for '", src, "'"))
      tg <- ss_targets(ss, src)
      if (!length(tg)) {
        sm_abort("State '", src, "' has no exits.")
      }
      uid <- new_identity()
      for (i in seq_along(tg)) {
        key <- transition_key(src, tg[i])
        register(
          key,
          as_spec(
            fn,
            paste0("Intensity '", key, "'"),
            uid = uid,
            output = i,
            outputs = length(tg)
          ),
          "exits",
          i
        )
      }
    }
  }
  if (!is.null(groups)) {
    if (inherits(groups, "sm_intensity_group")) {
      groups <- list(groups)
    }
    for (g in groups) {
      if (!inherits(g, "sm_intensity_group")) {
        sm_abort("`groups` must contain intensity_group() objects.")
      }
      uid <- new_identity()
      for (i in seq_along(g$transitions)) {
        key <- g$transitions[i]
        register(
          key,
          as_spec(
            g$intensity,
            paste0("Intensity '", key, "'"),
            uid = uid,
            output = i,
            outputs = length(g$transitions)
          ),
          "groups",
          i
        )
      }
    }
  }
  missing <- setdiff(ss$keys, names(info))
  if (length(missing)) {
    sm_abort("No intensity assigned to transition '", missing[1L], "'.")
  }
  derived <- check_derived(derived, "model")
  structure(
    list(state_space = ss, intensity = intensity[ss$keys], info = info[ss$keys], derived = derived),
    class = "sm_model"
  )
}

#' Bind one multi-output intensity to several transitions
#'
#' @param intensity A function returning one column per transition (a matrix,
#'   or a list of vectors), in the order of `transitions`.
#' @param transitions Transitions as `"from -> to"` strings.
#' @return An object of class `sm_intensity_group` for [build_model()].
#' @examples
#' grp <- intensity_group(
#'   function(t, age) cbind(0.001 * exp(0.05 * (age + t - 40)), 0.0005),
#'   c("healthy -> disabled", "healthy -> dead")
#' )
#' @export
intensity_group <- function(intensity, transitions) {
  check_user_function(intensity, "`intensity`")
  tr <- parse_transitions(transitions)
  if (!nrow(tr)) {
    sm_abort("An intensity group needs at least one transition.")
  }
  structure(
    list(intensity = intensity, transitions = transition_key(tr[, 1L], tr[, 2L])),
    class = "sm_intensity_group"
  )
}

#' @export
print.sm_model <- function(x, ...) {
  cat("<sm_model> on ", length(x$state_space$states), " states\n", sep = "")
  for (key in names(x$info)) {
    cat("  ", key, "  [", x$info[[key]]$assignment, "]\n", sep = "")
  }
  if (length(x$derived)) {
    cat("  derived: ", paste(names(x$derived), collapse = ", "), "\n", sep = "")
  }
  invisible(x)
}

check_model <- function(model) {
  if (!inherits(model, "sm_model")) {
    sm_abort("Expected an `sm_model` (see build_model()).")
  }
  invisible(model)
}

#' Reduce a model to the states reachable from an initial set
#'
#' @param model An `sm_model`.
#' @param initial_states Character vector of declared initial states.
#' @return A list with `initial_states`, `reachable_states` (initial states
#'   first, in state order, followed by the remaining reachable states) and
#'   `transitions` (the reachable transitions).
#' @examples
#' ss <- state_space(c("a", "b", "c", "d"), c("a -> b", "c -> d"))
#' model <- build_model(ss, transitions = list("a -> b" = 0.1, "c -> d" = 0.2))
#' reduce_model(model, "a")$reachable_states
#' @export
reduce_model <- function(model, initial_states) {
  check_model(model)
  ss <- model$state_space
  if (!is.character(initial_states) || !length(initial_states)) {
    sm_abort("`initial_states` must be a non-empty character vector.")
  }
  for (s in initial_states) {
    check_state(ss, s)
  }
  if (anyDuplicated(initial_states) > 0L) {
    sm_abort("The initial state set must not contain duplicates.")
  }
  r <- .sm_reduce(
    length(ss$states),
    match(ss$transitions[, 1L], ss$states) - 1L,
    match(ss$transitions[, 2L], ss$states) - 1L,
    match(initial_states, ss$states) - 1L
  )
  list(
    initial_states = ss$states[ss$states %in% initial_states],
    reachable_states = ss$states[r$states + 1L],
    transitions = ss$keys[r$transitions + 1L]
  )
}

#' Inspect how a transition's intensity was assigned
#'
#' @param model An `sm_model`.
#' @param from,to State names.
#' @return A list with `source`, `target`, `assignment` (`"transitions"`,
#'   `"exits"` or `"groups"`), `intensity` and `index` (output column for
#'   grouped assignments, otherwise `NULL`).
#' @examples
#' ss <- state_space(c("a", "b"), "a -> b")
#' transition_info(build_model(ss, transitions = list("a -> b" = 0.1)), "a", "b")
#' @export
transition_info <- function(model, from, to) {
  check_model(model)
  check_name(from, "`from`")
  check_name(to, "`to`")
  key <- transition_key(from, to)
  if (is.null(model$info[[key]])) {
    sm_abort("Transition '", key, "' is not declared.")
  }
  c(model$info[[key]], list(intensity = model$intensity[[key]]))
}

#' Pre-trace and JIT-compile a model or cashflows for immediate warm solves
#'
#' `sm_warm()` traces and lowers every eligible R intensity or payment function
#' on an `sm_model` or `sm_cashflows`, freezes the optimized IR graphs and
#' staging plans inside the returned object, and emits in-process SIMD machine
#' code into the session cache. No C++ compiler or `src/` folder is required.
#'
#' @details
#' `sm_warm()` supports two workflows for packages and scripts that hold models:
#'
#' * **Install-time / serialized warming:** call `my_model <- sm_warm(model, params = ...)`
#'   when building package data or saving with [saveRDS()]. The returned object
#'   contains plain R lists (no external pointers), so it survives serialization
#'   and package lazy-loading. In a fresh R session, the first [solve_model()]
#'   skips all R tracing and IR lowering and emits machine code directly from
#'   the frozen IR in sub-millisecond time.
#' * **Load-time warming:** call `sm_warm(my_model, params = ...)` inside a
#'   package's `.onLoad()` (or once before a parameter sweep) so machine code
#'   is already resident in memory before the first [solve_model()].
#'
#' Changing numeric values inside `params` reuses the warmed IR and machine code
#' without re-tracing or recompiling. Changing a parameter's vector length or a
#' static control-flow flag (`if (...)`) is detected automatically and triggers
#' a transparent re-trace at solve time.
#'
#' @param x An `sm_model` (from [build_model()]) or `sm_cashflows` (from
#'   [cashflows()]).
#' @param data Optional example `data.frame` or named list whose column names
#'   identify individual-level covariate arguments. When `NULL` (the default),
#'   every argument other than `t`, `d`, `params` entries and derived fields is
#'   treated as a covariate column.
#' @param params Optional named list of parameters matching the shapes (vector
#'   lengths) and any static control-flow values used when solving.
#' @param derived Optional named list of additional derived field functions
#'   passed to [solve_model()].
#' @return `x` of the same class, with frozen IR graphs attached to traceable
#'   leaves and in-process machine code warmed in the current session.
#' @examples
#' ss <- state_space(c("healthy", "disabled", "dead"),
#'                   c("healthy -> disabled", "healthy -> dead", "disabled -> dead"))
#' model <- build_model(ss,
#'   transitions = list(
#'     "healthy -> disabled" = function(t, age, w) w[1] * exp(w[2] * (age + t - 20)),
#'     "healthy -> dead"     = function(t, age) 0.00005 * exp(0.09 * (age + t - 20)),
#'     "disabled -> dead"    = function(t, d, age) 0.0002 * exp(0.08 * (age + t - 20)) *
#'       (1 + 0.5 * exp(-d))
#'   )
#' )
#' warm_model <- sm_warm(model, params = list(w = c(0.0004, 0.06)))
#' solve_model(warm_model, "healthy", horizon = 2, steps_per_unit = 6,
#'             data = data.frame(age = c(35, 50)),
#'             params = list(w = c(0.0004, 0.06)), threads = 1L)
#' @export
sm_warm <- function(x, data = NULL, params = list(), derived = NULL) {
  if (!inherits(x, "sm_model") && !inherits(x, "sm_cashflows")) {
    sm_abort("`x` must be an `sm_model` or `sm_cashflows`.")
  }
  if (!is.null(data) && !is.data.frame(data) && !is.list(data)) {
    sm_abort("`data` must be a data.frame, named list, or NULL.")
  }
  if (is.null(params)) {
    params <- list()
  }
  if (
    !is.list(params) || (length(params) && (is.null(names(params)) || any(!nzchar(names(params)))))
  ) {
    sm_abort("`params` must be a named list.")
  }
  data_names <- if (!is.null(data)) {
    names(data)
  } else {
    NULL
  }
  extra_derived <- check_derived(derived, "sm_warm()")
  fields <- c(x$derived, extra_derived)
  if (inherits(x, "sm_model")) {
    x$intensity <- lapply(
      x$intensity,
      r_warm_spec,
      data_names = data_names,
      params = params,
      fields = fields
    )
    return(x)
  }
  x$cores <- lapply(x$cores, r_warm_spec, data_names = data_names, params = params, fields = fields)
  comp_names <- names(x$components)
  x$components <- stats::setNames(
    lapply(comp_names, function(nm) {
      comp <- x$components[[nm]]
      comp$payments <- lapply(comp$payments, function(p) {
        if (inherits(p, "sm_spec")) {
          return(r_warm_spec(p, data_names, params, fields))
        }
        if (inherits(p, "sm_scaled") && is.function(p$weight)) {
          p$weight <- as_spec(p$weight, paste0("Weight for '", nm, "'"), table_only = TRUE)
        }
        p
      })
      comp
    }),
    comp_names
  )
  x
}
