# Match a validated list against the prepared schema and restore column order.
match_prepared_list <- function(x, expected, what) {
  if (!length(expected)) {
    if (length(x)) {
      sm_abort(what, " has unexpected entries for this prepared model.")
    }
    return(list())
  }
  nms <- names(x)
  if (length(x) != length(expected)) {
    sm_abort(what, " must contain exactly: ", paste(expected, collapse = ", "), ".")
  }
  if (identical(nms, expected)) {
    return(x)
  }
  ord <- match(expected, nms)
  if (anyNA(ord)) {
    missing_nms <- expected[is.na(ord)]
    sm_abort(what, " is missing: ", paste(missing_nms, collapse = ", "), ".")
  }
  x[ord]
}

# Format recorded probability arrays returned by .sm_solve_prepared().
format_prepared_prob <- function(rec, prep) {
  p_type <- prep$prob_type
  if (is.null(p_type)) {
    return(NULL)
  }
  duration_limit <- prep$plan$grid$P
  # `rec` holds every record type in the order of its zero-based code
  names(rec) <- names(sort(engine_const("record_type")))
  build_probability_tree(
    p_type,
    duration_limit,
    rec[["state"]],
    rec[["density_marginal"]],
    rec[["density"]],
    point = {
      v <- rec[["point"]]
      out <- lapply(which(prep$plan$has_point), function(s) {
        m <- array(v[,, s], dim(v)[1:2])
        dimnames(m) <- list(prep$tnames, NULL)
        m
      })
      names(out) <- prep$states[prep$plan$has_point]
      out
    },
    tail = {
      mass <- rec[["tail"]]
      dur <- array(duration_limit %||% 0, dim(mass), dimnames(mass))
      list(mass = mass, duration = dur)
    }
  )
}

# Format cashflows returned by .sm_solve_prepared().
format_prepared_cf <- function(stream_mats, term_list, layout) {
  if (is.null(layout)) {
    return(NULL)
  }
  out <- vector("list", length(layout))
  names(out) <- vapply(layout, `[[`, "", "name")
  for (i in seq_along(layout)) {
    v <- layout[[i]]
    src <- if (v$terminal) {
      term_list
    } else {
      stream_mats
    }
    if (v$output == "single") {
      out[[i]] <- src[[v$idx[1L]]]
    } else {
      leaves <- src[v$idx]
      names(leaves) <- v$leaves
      out[[i]] <- leaves
    }
  }
  out
}

solve_prepared <- function(
  prep,
  initial,
  has_initial,
  initial_duration,
  has_init_dur,
  data,
  params,
  threads,
  id,
  device,
  aggregate,
  weights
) {
  clock <- new_clock()
  # Native handles do not survive saveRDS()/readRDS() or a new R session.
  if (!.sm_ptr_valid(prep$graph)) {
    sm_abort(
      "This `sm_prepared` object was saved and loaded again, so its native state is gone. ",
      "Call sm_prepare() again in this session; save the model instead of the prepared object."
    )
  }
  check_aggregate_args(aggregate, weights, id, prep$plan$probability)

  inputs <- normalize_solve_data(data)
  data_list <- match_prepared_list(inputs$data, prep$data_names, "`data`")
  params <- params %||% list()
  check_solve_params(params)
  params_list <- match_prepared_list(params, prep$param_names, "`params`")

  init <- if (!has_initial) {
    if (is.null(prep$default_init)) {
      sm_abort(
        "`initial` must be supplied because the prepared model was built ",
        "with a per-individual initial distribution."
      )
    }
    if (has_init_dur) {
      d <- as.numeric(initial_duration)
      if (anyNA(d) || any(d < 0)) {
        sm_abort("`initial_duration` must be non-negative.")
      }
      init_tmp <- prep$default_init
      init_tmp$durations <- rep(list(d), length(init_tmp$states))
      if (length(d) > 1L) {
        init_tmp$n <- length(d)
      }
      init_tmp
    } else {
      prep$default_init
    }
  } else {
    ci <- canonical_initial(
      as_initial(
        initial,
        if (has_init_dur) {
          initial_duration
        } else {
          0
        }
      ),
      prep$model_states
    )
    if (!identical(ci$states, prep$init_states)) {
      sm_abort(
        "`initial` must declare the same initial states as the prepared model: ",
        paste(prep$init_states, collapse = ", "),
        "."
      )
    }
    ci
  }

  n <- c(inputs$n, init$n)
  n <- unique(n[!is.na(n)])
  if (length(n) > 1L) {
    sm_abort("Initial distribution and `data` have different numbers of individuals.")
  }
  n <- if (length(n)) {
    as.integer(n)
  } else {
    1L
  }
  check_initial_lengths(init, n)
  if (isTRUE(prep$binds_initial_duration)) {
    data_list <- bind_initial_duration_data(data_list, init, n)
  }

  frame <- prob_frame_context(
    prep$output_selection,
    init,
    prep$plan$grid,
    aggregate,
    prep$states,
    n,
    id
  )
  view_filters <- if (!is.null(prep$output_selection)) {
    view_frame_context(prep$output_selection, prep$plan$grid, aggregate, n, id)
  }
  threads <- if (is.null(threads)) {
    prep$threads
  } else {
    as_int_param(threads, "`threads`")
  }
  dev <- if (is.null(device)) {
    prep$device
  } else {
    check_device(device)
  }
  record_report <- isTRUE(getOption("smflow.report", FALSE))
  strict <- isTRUE(getOption("smflow.strict", FALSE))
  count_kernel <- isTRUE(getOption("smflow.kernel_counters", FALSE))
  opts_match <- identical(getOption("smflow.kernel", "auto"), prep$kernel_opt) &&
    identical(reuse_enabled(), prep$reuse_opt) &&
    identical(use_fast_math(), prep$fast_math_opt)

  if (length(prep$plan$glm_domains)) {
    check_glm_domains(prep$plan$glm_domains, data_list, params_list)
  }

  # Single-call C++ fast path: zero R planning, zero R closures, zero extra copies.
  if (
    !is.null(prep$cpp_ptr) &&
      is.null(id) &&
      !record_report &&
      !strict &&
      !count_kernel &&
      opts_match
  ) {
    cpp_data <- data_list
    cpp_init <- init
    cpp_n <- n
    cpp_agg_info <- NULL
    if (aggregate) {
      tmp_plan <- prep$plan
      tmp_plan$data <- data_list
      tmp_plan$params <- params_list
      tmp_plan$init <- init
      tmp_plan$n <- n
      agg <- aggregate_plan(tmp_plan, weights)
      cpp_data <- agg$plan$data
      cpp_init <- agg$plan$init
      cpp_n <- agg$plan$n
      cpp_agg_info <- agg$info
    }
    if (cpp_n <= prep$batch_size) {
      initial_blocks <- prepared_initial_blocks(cpp_init, prep$initial_index)
      clock$lap("plan")
      raw <- .sm_solve_prepared(
        prep$cpp_ptr,
        cpp_data,
        params_list,
        initial_blocks$masses,
        initial_blocks$durations,
        cpp_n,
        as.integer(threads),
        prep$kernel,
        dev,
        prep$tnames,
        prep$states,
        prep$stream_rows
      )
      if (!is.null(raw)) {
        clock$lap("solve")
        prob <- format_prepared_prob(raw$rec, prep)
        cf_out <- format_prepared_cf(raw$stream_mats, raw$terminal_list, prep$cf_layout)
        check_finite_tree(prob, "probability", as.integer(threads))
        check_finite_tree(cf_out, "cashflows", as.integer(threads))
        out <- structure(
          list(states = prep$states, times = prep$times, probability = prob, cashflows = cf_out),
          class = "sm_result",
          kernel = if (is.null(prep$kernel)) {
            "generic"
          } else {
            "fused"
          },
          device = raw$device %||% "cpu",
          device_name = raw$device_name %||% paste0("CPU (", threads, " threads)"),
          individuals = cpp_n
        )
        if (!is.null(cpp_agg_info)) {
          out <- aggregate_result(out, cpp_agg_info)
        }
        clock$lap("assemble")
        if (clock$on) {
          attr(out, "timing") <- clock$report()
        }
        return(attach_outputs(out, prep$output_selection, frame, view_filters))
      }
    }
  }

  # Prepared R fallback path (handles aggregate = TRUE, sm_cpp, sm_xgboost,
  # closures with ext:, multi-batch, id, report, strict, or non-double columns)
  # while still bypassing prepare_plan() / plan_key() / structure_walk().
  plan <- prep$plan
  plan$data <- data_list
  plan$params <- params_list
  plan$init <- init
  plan$n <- n
  plan$global_cache <- new.env(parent = emptyenv())
  plan$global_cache$answers <- .sm_answers(prep$graph)
  agg_info <- NULL
  if (aggregate) {
    agg <- aggregate_plan(plan, weights)
    plan <- agg$plan
    agg_info <- agg$info
  }
  fused_outline_option()
  if (opts_match && !count_kernel && !is.null(prep$kernel)) {
    plan$prepared_kernel <- prep$kernel
  }
  out <- execute_plan(plan, clock, dev, threads, prep$batch_size, id, agg_info)
  attach_outputs(out, prep$output_selection, frame, view_filters)
}
