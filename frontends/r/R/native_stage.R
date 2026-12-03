# Bind the staged row to the actual grid. The callback receives a time
# index and, when it reads duration tables, an index into distinct durations.
ir_stage_inputs <- function(leaf, ctx, ev, whole) {
  stage <- leaf$native$stage
  whole$recompute <- recompute_by_caller(leaf$native$recompute %||% 0L)
  if (
    !identical(ctx$t$dims, "n") ||
      !identical(ctx$d$dims, "k") ||
      ctx$sizes[["k"]] < engine_const("stage_min_cells")
  ) {
    return(whole)
  }
  # Supplying different row indices would hide identical covariate rows
  # from the kernel's shared-state optimization.
  if (ev$B > 1L && .sm_native_rows_identical(whole$x, as.integer(whole$nx), as.integer(ev$B))) {
    return(whole)
  }
  key <- paste0("si:", leaf$uid, "|", ctx$id)
  hit <- ev$cache[[key]]
  if (!is.null(hit)) {
    return(hit)
  }
  tried_extension <- FALSE
  stage_frame <- environment()
  build <- function(use_extended, stage) {
    time <- ctx$t$v
    interval <- seq_along(time) - 1
    duration <- ctx$d$v
    duration_index <- duration
    duration_values <- NULL
    table_ctx <- ctx
    if (any(stage$row$stage_duration)) {
      zeros <- duration[duration == 0]
      if (length(unique(1 / zeros)) > 1L) {
        return(NULL)
      }
      duration_values <- unique(duration)
      duration_index <- match(duration, duration_values) - 1
      if (length(duration_values) < length(duration)) {
        table_ctx$d <- coord(
          "k",
          duration_values,
          if (!is.null(ctx$d$key)) {
            paste0("stage-compact:", ctx$d$key)
          },
          inv = ctx$d$inv
        )
        table_ctx$sizes[["k"]] <- length(duration_values)
      }
    }
    axes <- lapply(stage$tables, native_dims, ctx = table_ctx)
    counts <- vapply(axes, function(a) prod(table_ctx$sizes[a]), numeric(1))
    extended <- if (!is.null(duration_values) && use_extended) {
      stage$extended
    }
    extended_axes <- if (!is.null(extended)) {
      lapply(extended$tables, native_dims, ctx = table_ctx)
    }
    extended_counts <- if (!is.null(extended_axes)) {
      vapply(extended_axes, function(a) prod(table_ctx$sizes[a]), numeric(1))
    } else {
      numeric(0)
    }
    decision <- .sm_staged_budget(
      as.integer(ev$B),
      as.integer(length(time)),
      as.numeric(duration_index),
      !is.null(duration_values),
      as.numeric(counts),
      !is.null(extended),
      as.numeric(extended_counts)
    )
    if (decision == 0L) {
      return(NULL)
    }
    if (decision == 2L) {
      stage <- extended
      axes <- extended_axes
      assign("tried_extension", TRUE, envir = stage_frame)
    }
    extra <- c(
      list(c(length(time), time)),
      Map(
        function(part, need) {
          tbl <- native_table(part, table_ctx, ev, need, validate = FALSE)
          c(length(tbl$v), tbl$sn, tbl$sb, tbl$v)
        },
        stage$tables,
        axes
      ),
      if (!is.null(duration_values)) {
        list(c(length(duration_values), duration_values))
      }
    )
    nat <- stage$row
    blk <- native_block(nat, ev$data, ev$params, ev$B, leaf$label, extra = extra, rows = ev$rows)
    if (length(blk$par) > .Machine$integer.max) {
      return(NULL)
    }
    nx <- length(nat$data)
    x <- .sm_native_append_row_index(blk$x, as.integer(nx), as.integer(ev$B))
    ptrs <- native_pointer(nat)
    ptr <- ptrs$ptr
    if (!is.null(ptrs$ir_counter)) {
      ptrs$ir_counter$nodes <- nat$ir_nodes
    }
    if (
      !.sm_staged_parity(
        whole$ptr,
        whole$x,
        as.integer(whole$nx),
        whole$par,
        ptr,
        x,
        as.integer(nx + 1L),
        blk$par,
        as.numeric(time),
        as.numeric(duration),
        as.numeric(duration_index),
        as.integer(ev$B)
      )
    ) {
      return(NULL)
    }
    layout_code <- native_par_layout(nat)
    par_meta <- if (length(nat$ir_cuts)) {
      .sm_native_par_gpu_meta(blk$par, layout_code, 0L)
    }
    list(
      ptr = ptr,
      ir_counter = ptrs$ir_counter,
      x = x,
      nx = nx + 1L,
      par = blk$par,
      recompute = stage$recompute,
      t = coord_strides(coord("n", interval), ctx$sizes),
      d = if (!is.null(duration_values)) {
        coord_strides(coord("k", duration_index), ctx$sizes)
      },
      stage_ir = if (length(nat$ir_cuts)) {
        list(
          stage_par_start = as.integer(length(nat$params)),
          b_data_col = as.integer(nx),
          par_head_base = as.integer(par_meta$head_base),
          cuts = as.integer(nat$ir_cuts),
          cut_varies_d = as.logical(nat$stage_duration),
          row_native = nat
        )
      }
    )
  }
  out <- tryCatch(build(TRUE, stage), error = function(e) NULL)
  if (is.null(out) && tried_extension) {
    out <- tryCatch(build(FALSE, stage), error = function(e) NULL)
  }
  out <- out %||% whole
  ev$cache[[key]] <- out
  out
}

native_factor <- function(leaf, ctx, ev) {
  inp <- native_inputs(leaf, ctx, ev, specialize = TRUE)
  if (isTRUE(leaf$native$xgboost) && isTRUE(inp$specialized) && .sm_gpu_enabled()) {
    .sm_gpu_register_xgboost(inp$ptr)
  }
  if (!is.null(leaf$native$stage)) {
    inp <- ir_stage_inputs(leaf, ctx, ev, inp)
  }
  can_gpu_reg <- !is.null(leaf$native$gpu_ir) &&
    .sm_gpu_enabled() &&
    ((is.null(inp$t) && is.null(inp$d)) || !is.null(inp$stage_ir))
  if (can_gpu_reg) {
    nat <- leaf$native
    reg_nat <- if (!is.null(inp$stage_ir)) {
      inp$stage_ir$row_native
    } else {
      nat
    }
    n_p <- length(reg_nat$params)
    layout_code <- native_par_layout(reg_nat)
    par_meta <- .sm_native_par_gpu_meta(inp$par, layout_code, as.integer(n_p))
    p_names <- character()
    p_offs <- integer()
    if (n_p > 0L) {
      head_offs <- par_meta$offsets
      cmap <- reg_nat$gpu_const_map %||% nat$gpu_const_map
      for (i in seq_len(n_p)) {
        nm <- reg_nat$params[i]
        orig <- if (!is.null(cmap) && nm %in% names(cmap)) {
          unname(cmap[[nm]])
        } else {
          nm
        }
        p_names <- c(p_names, orig)
        p_offs <- c(p_offs, head_offs[i])
      }
    }
    par_len <- as.integer(par_meta$par_len)
    par_key <- if (isTRUE(reg_nat$ir_interp)) {
      inp$par
    } else {
      NULL
    }
    .sm_gpu_register_ir(
      inp$ptr,
      nat$gpu_ir$graph,
      nat$gpu_ir$out,
      reg_nat$data %||% character(),
      p_names,
      p_offs,
      par_len,
      par_key,
      inp$stage_ir
    )
  }
  recompute <- inp$recompute %||% leaf$native$recompute
  if (!is.null(inp$ir_counter)) {
    ir_register_row(inp$ir_counter, leaf, ctx, ev, recompute %||% 0L)
  }
  report_recompute(ev, leaf, recompute)
  # Rows on the same (t, d) grid are identical wherever the function is used,
  # so the kernel evaluates them once per individual and step: `cache` is the
  # row's slot, shared by all rows with equal values. `slot` is the same row's
  # slot as part of a compiled kernel's structure, decided by `share` (coord()
  # in R/evaluate.R), which never depends on values; the host maps each `slot`
  # to its `cache` at run time (ev$native_map), so rows on grids that are equal
  # only by value (two equal limits) are still evaluated once.
  cache <- -1L
  slot <- -1L
  if (
    reuse_enabled() &&
      !is.null(ctx$d) &&
      identical(ctx$d$dims, "k") &&
      !is.null(ctx$d$key) &&
      (is.null(ctx$t) || !is.null(ctx$t$key))
  ) {
    id_of <- function(env, key) {
      id <- env[[key]]
      if (is.null(id)) {
        id <- length(ls(env))
        env[[key]] <- id
      }
      id
    }
    cache <- id_of(ev$native_cache, sprintf("%d|%s|%s", leaf$uid, ctx$t$key %||% "", ctx$d$key))
    slot <- id_of(
      ev$native_slots,
      sprintf("%d|%s|%s", leaf$uid, ctx$t$key %||% "", ctx$d$share %||% ctx$d$key)
    )
    ev$native_map[slot + 1L] <- cache
  }
  list(
    v = NULL,
    dyn = -1L,
    sb = 0,
    sn = 0,
    sk = 0,
    cache = as.integer(cache),
    slot = as.integer(slot),
    native = list(
      ptr = inp$ptr,
      t = inp$t %||% coord_strides(ctx$t, ctx$sizes),
      d = inp$d %||% coord_strides(ctx$d, ctx$sizes),
      x = inp$x,
      nx = inp$nx,
      par = inp$par
    )
  )
}
