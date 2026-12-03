# Build active (n, k) evaluation map for a (N x Wt) grid, skipping unreachable
# upper-triangle cells (k > n) and deduplicating repeated durations from
# duration_limits.
batch_predict_active_map <- function(t_vals, d_vals, grid) {
  time_steps <- length(t_vals)
  duration_cells <- length(d_vals)
  triangular <- !is.null(grid) && time_steps == grid$N && duration_cells == grid$Wt
  regular_cells <- if (triangular) {
    as.integer(grid$Kr)
  } else {
    as.integer(duration_cells)
  }
  has_tail <- triangular && isTRUE(grid$has_tail)
  .sm_build_active_map(as.numeric(t_vals), as.numeric(d_vals), triangular, regular_cells, has_tail)
}

# Evaluate an sm_predict() leaf on 0, 1, 2, or 3 axes into a kernel Factor.
batch_predict_factor <- function(leaf, ctx, ev, need, label) {
  bp <- leaf$batch_predict
  sizes <- ctx$sizes
  t0 <- if (!is.null(ev$report)) {
    report_clock()
  }

  # Reuse within batch (or across batches when individual-free).
  vk <- if (ev$reuse) {
    uses <- c(t = "t" %in% bp$arg_names, d = "d" %in% bp$arg_names)
    value_key(sprintf("bp:%d", leaf$uid), uses, need, ctx)
  }
  store <- if (is.null(vk)) {
    NULL
  } else if (vk$global) {
    ev$global
  } else {
    ev$cache
  }
  v <- if (!is.null(store)) {
    store[[vk$key]]
  }

  if (is.null(v)) {
    det_key <- sprintf("bp_det:%d", leaf$uid)
    need_det <- isTRUE(bp$check_deterministic) && !isTRUE(ev$global[[det_key]])
    if (length(need) == 3L) {
      v <- batch_predict_eval_3d(bp, ctx, ev, label, need_det)
    } else {
      v <- batch_predict_eval_low(bp, ctx, ev, need, label, need_det)
    }
    if (need_det) {
      ev$global[[det_key]] <- TRUE
    }
    if (!is.null(store)) {
      store[[vk$key]] <- v
    }
  }
  if (!is.null(ev$report)) {
    leaf$trace_failure <- NULL
    report_leaf(ev, leaf, need, sizes, report_clock() - t0, tier = "C")
  }
  factor_from_values(v, need, sizes)
}

batch_predict_eval_3d <- function(bp, ctx, ev, label, check_det) {
  sizes <- ctx$sizes
  individuals <- as.integer(sizes[["b"]])
  time_steps <- as.integer(sizes[["n"]])
  duration_cells <- as.integer(sizes[["k"]])
  stride_b <- time_steps * duration_cells
  out <- numeric(as.double(individuals) * as.double(stride_b))

  # Collect covariate/field sources declared by features.
  sources <- list()
  for (nm in bp$arg_names) {
    src <- arg_source(nm, ctx, ev)
    if (is.null(src)) {
      sm_abort(label, ": input '", nm, "' is not available in data, params, or derived fields.")
    }
    sources[[nm]] <- src
  }

  amap <- batch_predict_active_map(ctx$t$v, ctx$d$v, ev$grid)
  n_act <- amap$n_active
  if (n_act == 0L) {
    return(out)
  }

  # Precompute active coordinates for derived fields that depend on (b, n) etc.
  b_per_blk <- max(1L, as.integer(bp$block_size %/% n_act))
  first_blk <- TRUE
  for (b0 in seq.int(1L, individuals, by = b_per_blk)) {
    b1 <- min(individuals, b0 + b_per_blk - 1L)
    m <- b1 - b0 + 1L
    n_pts <- m * n_act
    args <- vector("list", length(bp$arg_names))
    names(args) <- bp$arg_names
    for (nm in bp$arg_names) {
      if (nm == "t") {
        args[[nm]] <- .sm_rep_times(amap$t, m)
      } else if (nm == "d") {
        args[[nm]] <- .sm_rep_times(amap$d, m)
      } else {
        src <- sources[[nm]]
        args[[nm]] <- batch_predict_slice_3d(
          src,
          b0,
          b1,
          n_act,
          time_steps,
          duration_cells,
          amap,
          label,
          nm
        )
      }
    }
    vals <- batch_predict_call(bp, args, n_pts, label, check_det = check_det && first_blk)
    .sm_scatter_active_3d(out, vals, b0 - 1L, m, stride_b, n_act, amap$src_idx, amap$dst_idx)
    first_blk <- FALSE
  }
  out
}

batch_predict_slice_3d <- function(
  src,
  b0,
  b1,
  n_act,
  time_steps,
  duration_cells,
  amap,
  label,
  nm
) {
  v <- src$v
  if (isTRUE(src$const) || !length(src$dims) || length(v) == 1L) {
    return(rep(v, (b1 - b0 + 1L) * n_act))
  }
  dims <- src$dims
  m <- b1 - b0 + 1L
  if (identical(dims, "b")) {
    if (is.double(v) && is.null(attributes(v))) {
      return(.sm_rep_each(v, b0, b1, n_act))
    }
    return(rep(v[b0:b1], each = n_act))
  }
  axis_mask <- if (identical(dims, "n")) {
    1L
  } else if (identical(dims, "k")) {
    2L
  } else if (identical(dims, c("n", "k"))) {
    3L
  } else if (identical(dims, c("b", "n"))) {
    5L
  } else if (identical(dims, c("b", "k"))) {
    6L
  } else {
    sm_abort(label, ": unsupported derived field axes for '", nm, "'.")
  }
  if (is.double(v) && is.null(attributes(v))) {
    return(.sm_gather_active_3d(
      v,
      axis_mask,
      b0,
      m,
      time_steps,
      duration_cells,
      amap$act_n,
      amap$act_k,
      amap$act_dst,
      n_act
    ))
  }
  act_n <- amap$act_n
  act_k <- amap$act_k
  act_dst <- amap$act_dst
  if (axis_mask == 1L) {
    return(rep(v[act_n + 1L], times = m))
  }
  if (axis_mask == 2L) {
    return(rep(v[act_k + 1L], times = m))
  }
  if (axis_mask == 3L) {
    return(rep(v[act_dst + 1L], times = m))
  }
  if (axis_mask == 5L) {
    idx <- unlist(lapply(b0:b1, function(b) (b - 1L) * time_steps + act_n + 1L), use.names = FALSE)
    return(v[idx])
  }
  idx <- unlist(
    lapply(b0:b1, function(b) (b - 1L) * duration_cells + act_k + 1L),
    use.names = FALSE
  )
  v[idx]
}

batch_predict_eval_low <- function(bp, ctx, ev, need, label, check_det) {
  sizes <- ctx$sizes
  fast <- if (length(need)) {
    need[length(need)]
  }
  slow <- if (length(need) == 2L) {
    need[1L]
  }
  n_fast <- if (is.null(fast)) {
    1L
  } else {
    as.integer(sizes[[fast]])
  }
  n_slow <- if (is.null(slow)) {
    1L
  } else {
    as.integer(sizes[[slow]])
  }
  sources <- list()
  for (nm in bp$arg_names) {
    src <- arg_source(nm, ctx, ev)
    if (is.null(src)) {
      sm_abort(label, ": input '", nm, "' is not available in data, params, or derived fields.")
    }
    sources[[nm]] <- src
  }
  rows <- max(1L, as.integer(bp$block_size %/% n_fast))
  total <- as.double(n_slow) * as.double(n_fast)
  if (rows >= n_slow) {
    args <- lapply(
      sources,
      expand_arg,
      fast = fast,
      slow = slow,
      n_fast = n_fast,
      n_slow = n_slow,
      i0 = 1L,
      i1 = n_slow
    )
    return(batch_predict_call(bp, args, as.integer(total), label, check_det = check_det))
  }
  out <- .sm_numeric_uninit(total)
  first_blk <- TRUE
  for (i0 in seq.int(1L, n_slow, by = rows)) {
    i1 <- min(n_slow, i0 + rows - 1L)
    m <- (i1 - i0 + 1L) * n_fast
    args <- lapply(
      sources,
      expand_arg,
      fast = fast,
      slow = slow,
      n_fast = n_fast,
      n_slow = n_slow,
      i0 = i0,
      i1 = i1
    )
    blk <- batch_predict_call(bp, args, m, label, check_det = check_det && first_blk)
    .sm_block_store(out, blk, as.double(i0 - 1L) * as.double(n_fast))
    first_blk <- FALSE
  }
  out
}
