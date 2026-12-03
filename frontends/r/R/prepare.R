#' Prepare a model for fast repeated solves
#'
#' Runs model planning, expression binding, and (when enabled) kernel lookup or
#' compilation once and returns an `sm_prepared` handle that holds only the
#' model's structure — never numeric values from `data`, `params`, or prior
#' solves. Passing the returned object as the first argument to [solve_model()]
#' skips repeated R-side planning and dispatches eligible models in a single C++
#' call on fresh `data`, `params`, and `initial` values.
#'
#' This is designed for calibration, optimization, sensitivity analysis, and
#' stress testing where the same model structure is solved many times on small
#' or medium portfolios.
#'
#' @inheritParams solve_model
#' @param horizon One positive integer number of time units. For per-individual
#'   horizons, call [solve_model()] directly.
#' @return An object of class `sm_prepared` to pass to [solve_model()] in the same R
#'   session. It holds native state that [saveRDS()] does not keep; save the model
#'   and call `sm_prepare()` again after loading it.
#' @examples
#' old <- options(smflow.kernel = "generic", smflow.auto_r = FALSE)
#' ss <- state_space(c("alive", "dead"), "alive -> dead")
#' m <- build_model(ss, transitions = list(
#'   "alive -> dead" = function(t, age, scale) scale * 0.001 * exp(0.08 * (age + t - 30))
#' ))
#' cf <- cashflows(ss, benefit = cf_state_rate(alive = 100))
#' df <- data.frame(age = c(35, 45, 55))
#' prep <- sm_prepare(m, "alive", horizon = 5, steps_per_unit = 12,
#'                    data = df, params = list(scale = 1.0),
#'                    cashflows = cf, views = list(pv = view_pv(0.02)),
#'                    record_interval = 1, threads = 1)
#' r1 <- solve_model(prep, data = df, params = list(scale = 1.0))
#' r2 <- solve_model(prep, data = df, params = list(scale = 1.5))
#' r1$cashflows$pv
#' r2$cashflows$pv
#' options(old)
#' @seealso [solve_model()]
#' @export
sm_prepare <- function(
  model,
  initial,
  horizon,
  steps_per_unit,
  data = NULL,
  params = list(),
  initial_duration = 0,
  probability = prob_state(),
  cashflows = NULL,
  views = NULL,
  record_interval = NULL,
  derived = NULL,
  duration_limits = NULL,
  batch_size = 2000L,
  threads = NULL,
  device = NULL,
  outputs = NULL
) {
  selection <- select_outputs(outputs, cashflows, !missing(probability) || !missing(views))
  if (!is.null(selection)) {
    probability <- selection$probability
    views <- selection$views
  }
  batch_size <- as_int_param(batch_size, "`batch_size`")
  device <- check_device(device)
  threads <- resolve_threads(threads)
  if (is.numeric(horizon) && length(horizon) > 1L) {
    sm_abort(
      "sm_prepare() takes one `horizon`; for per-individual horizons ",
      "call solve_model() directly."
    )
  }
  st <- solve_settings(horizon, steps_per_unit, record_interval, duration_limits)
  plan <- prepare_plan(
    model,
    initial,
    horizon,
    steps_per_unit,
    data,
    params,
    initial_duration,
    probability,
    cashflows,
    views,
    st,
    derived,
    batch_size
  )

  binds_initial_duration <- isTRUE(plan$binds_initial_duration)
  data_names <- names(plan$data) %||% character(0)
  if (binds_initial_duration) {
    data_names <- setdiff(data_names, "initial_duration")
  }
  param_names <- names(plan$params) %||% character(0)
  grid <- plan$grid
  state_count <- plan$S
  ir <- plan$ir
  cf <- ir$cf
  interval_count <- grid$N %/% grid$record_every
  times <- (0:interval_count) * grid$record_every * grid$h
  tnames <- as.character(times)
  stream_rows <- if (interval_count > 0L) {
    as.character(seq_len(interval_count) * grid$record_every * grid$h)
  } else {
    character(0)
  }
  initial_index <- match(plan$states, plan$init$states)

  pr <- plan$probability
  callback <- is.function(pr)
  records <- if (!is.null(pr) && !callback) {
    probability_record(pr$type, !is.null(grid$P))
  }
  need_density <- callback || isTRUE(records$density)
  rec_mask <- if (is.null(records)) {
    0L
  } else {
    as.integer(records$mask)
  }

  # Build answer graph and expression roots once (schema only; no data values).
  ev <- new_evaluator(plan$data, plan$params, ir$fields, plan$n, new.env(parent = emptyenv()))
  ev$ir <- ir
  graph <- answer_graph(ev)
  roots <- answer_roots(ir)

  # Determine eligibility for the single-call C++ prepared fast path:
  # whole-horizon, non-callback probability, no event inputs, and every active
  # factor is either a scalar number or a ready engine-evaluated table program.
  fast_cpp <- !callback && all(vapply(ir$nodes, function(nd) !identical(nd$op, "input"), TRUE))
  if (fast_cpp) {
    for (id in seq_along(ir$nodes)) {
      nd <- ir$nodes[[id]]
      if (!identical(nd$op, "factor")) {
        next
      }
      leaf <- nd$leaf
      if (!is.null(leaf$value)) {
        if (length(leaf$value) != 1L) {
          fast_cpp <- FALSE
          break
        }
        next
      }
      if (!is.null(leaf$native) || !is.function(leaf$fn)) {
        fast_cpp <- FALSE
        break
      }
      lp <- leaf_shape(leaf, leaf_meta(leaf, ev), ev)
      if (!(lp$axis && lp$plain && lp$need_t == lp$t && lp$need_d == lp$d)) {
        fast_cpp <- FALSE
        break
      }
      if (
        is.null(leaf$axis_ir) ||
          is.null(answer_program(leaf$axis_ir, ev)) ||
          is.null(answer_ready(id, ev))
      ) {
        fast_cpp <- FALSE
        break
      }
    }
  }

  reuse_opt <- reuse_enabled()
  cpp_ptr <- if (fast_cpp) {
    .sm_prepare_cpp(grid, engine_model(plan), graph, roots, need_density, rec_mask, reuse_opt)
  }

  # Pre-resolve compiled fused kernel once (using a 1-row structural probe) so
  # the first timed solve_model(prep, ...) pays zero lookup or compile cost.
  kernel <- NULL
  kernel_opt <- getOption("smflow.kernel", "auto")
  if (!callback && !identical(kernel_opt, "generic")) {
    probe_plan <- plan
    probe_plan$clock <- new_clock()
    probe_plan$device <- device
    probe_plan$count_kernel <- FALSE
    probe_plan$report <- NULL
    probe_plan$global_cache <- new.env(parent = emptyenv())
    probe_plan$global_cache$answers <- .sm_answers(graph)
    # Build a 1-individual solver handle solely to query/compile the structural kernel
    probe_ptr <- tryCatch(
      probe_solver_ptr(probe_plan, threads),
      error = function(e) NULL
    )
    if (!is.null(probe_ptr)) {
      k <- whole_kernel(probe_ptr, FALSE)
      if (is.null(k$reason)) {
        kernel <- k
      }
    }
  }

  # Keep only scalar default initial distribution (never retain per-individual
  # numeric vectors from the template call).
  init_states <- plan$init$states
  scalar_init <- if (is.null(plan$init$indices)) {
    all(lengths(plan$init$masses) == 1L) && all(lengths(plan$init$durations) == 1L)
  } else {
    length(plan$init$indices) == 1L
  }
  default_init <- if (scalar_init) {
    initial_blocks <- prepared_initial_blocks(plan$init, seq_along(init_states))
    list(
      states = init_states,
      masses = initial_blocks$masses,
      durations = initial_blocks$durations,
      n = NA_integer_
    )
  }

  cf_layout <- if (!is.null(cf)) {
    prepared_cashflow_layout(cf$views)
  }

  # Strip all numeric data/params from stored plan (zero numeric state kept).
  plan$data <- NULL
  plan$params <- NULL
  plan$init <- NULL
  plan$n <- NULL
  plan$global_cache <- NULL

  structure(
    list(
      plan = plan,
      model_states = model$state_space$states,
      init_states = init_states,
      default_init = default_init,
      initial_index = initial_index,
      data_names = data_names,
      param_names = param_names,
      binds_initial_duration = binds_initial_duration,
      states = plan$states,
      S = state_count,
      times = times,
      tnames = tnames,
      stream_rows = stream_rows,
      batch_size = batch_size,
      threads = threads,
      device = device,
      prob_type = if (!is.null(pr) && !callback) {
        pr$type
      } else {
        NULL
      },
      output_selection = if (!is.null(selection)) {
        selection[c("keys", "probability_name", "frame", "frames", "view_filters")]
      },
      cf_layout = cf_layout,
      graph = graph,
      cpp_ptr = cpp_ptr,
      kernel = kernel,
      kernel_opt = kernel_opt,
      reuse_opt = reuse_opt,
      fast_math_opt = use_fast_math(),
      fast_cpp = fast_cpp
    ),
    class = "sm_prepared"
  )
}

# Borrow mass and duration columns for the prepared solver's state order.
prepared_initial_blocks <- function(init, indices, slice = identity) {
  masses <- vector("list", length(indices))
  durations <- vector("list", length(indices))
  positions <- init$indices
  if (!is.null(positions)) {
    positions <- slice(positions)
    duration <- as.numeric(slice(init$duration))
  }
  for (state in which(!is.na(indices))) {
    j <- indices[state]
    if (is.null(positions)) {
      masses[[state]] <- as.numeric(slice(init$masses[[j]]))
      durations[[state]] <- as.numeric(slice(init$durations[[j]]))
    } else {
      masses[[state]] <- .sm_indexed_initial_mass(positions, j - 1L)
      durations[[state]] <- duration
    }
  }
  list(masses = masses, durations = durations)
}

# Streamed and terminal leaves have independent column indices in the engine's output.
prepared_cashflow_layout <- function(views) {
  layout <- vector("list", length(views))
  names(layout) <- names(views)
  stream_count <- 0L
  terminal_count <- 0L
  for (i in seq_along(views)) {
    view <- views[[i]]
    leaves <- seq_along(view$leaves)
    if (view$terminal) {
      indices <- terminal_count + leaves
      terminal_count <- terminal_count + length(leaves)
    } else {
      indices <- stream_count + leaves
      stream_count <- stream_count + length(leaves)
    }
    layout[[i]] <- list(
      name = view$name,
      leaves = view$leaves,
      output = view$output,
      terminal = view$terminal,
      idx = indices
    )
  }
  layout
}

# Build a 1-individual whole-horizon solver handle to resolve the structural
# fused kernel during sm_prepare(). Returns NULL if step-major.
probe_solver_ptr <- function(plan, threads) {
  first <- function(v) v[1L]
  initial <- prepared_initial_blocks(plan$init, match(plan$states, plan$init$states), first)
  ev <- batch_evaluator(plan, 1L, plan$n == 1L, threads)
  answered <- answer_batch(plan, ev, initial)
  if (!length(answered$dyn$leaves)) {
    answered_solver(plan, answered, 1L)
  }
}

#' @export
print.sm_prepared <- function(x, ...) {
  cat(
    "<sm_prepared> ",
    x$S,
    " states, ",
    x$plan$grid$N,
    " steps",
    " | fast C++ path: ",
    if (x$fast_cpp) {
      "yes"
    } else {
      "no"
    },
    " | kernel: ",
    if (is.null(x$kernel)) {
      "generic"
    } else {
      "fused"
    },
    "\n",
    sep = ""
  )
  if (length(x$data_names)) {
    cat("  data: ", paste(x$data_names, collapse = ", "), "\n", sep = "")
  }
  if (length(x$param_names)) {
    cat("  params: ", paste(x$param_names, collapse = ", "), "\n", sep = "")
  }
  invisible(x)
}
