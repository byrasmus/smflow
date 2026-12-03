# Evaluation engine.
#
# User functions declare their inputs through argument names. For a given
# evaluation context (a set of (individual b, time step n, duration cell k)
# points with coordinate arrays for t and d) the engine works out which of
# the three axes a function actually depends on, evaluates it once on that
# reduced grid with aligned "long format" vectors, and returns a strided
# factor that the C++ kernel broadcasts over the remaining axes.
#
# Layout: values over several axes are stored with the duration axis running
# fastest, then time, then individuals. The kernel solves one individual at
# a time and sweeps duration cells, so its rows are contiguous blocks.

.reserved_names <- c("t", "d", "initial", "initial_duration")
.dims_all <- c("b", "n", "k")

check_derived <- function(derived, scope) {
  if (is.null(derived) || !length(derived)) {
    return(list())
  }
  if (!is.list(derived) || is.null(names(derived)) || any(!nzchar(names(derived)))) {
    sm_abort("`derived` (", scope, ") must be a named list of functions.")
  }
  duplicate <- anyDuplicated(names(derived))
  if (duplicate) {
    sm_abort("Duplicate derived field name '", names(derived)[duplicate], "'.")
  }
  for (nm in names(derived)) {
    if (nm %in% .reserved_names) {
      sm_abort("Derived field name '", nm, "' is reserved.")
    }
    if (make.names(nm) != nm) {
      sm_abort("Invalid derived field name '", nm, "'.")
    }
    fn <- check_user_function(derived[[nm]], paste0("Derived field '", nm, "'"))
    if ("..." %in% names(formals(fn))) {
      sm_abort("Derived field '", nm, "' must name its dependencies; `...` is not allowed.")
    }
  }
  derived
}

# Combine derived scopes and validate the dependency graph.
build_field_graph <- function(scopes, data_names, param_names) {
  defs <- list()
  for (scope in names(scopes)) {
    for (nm in names(scopes[[scope]])) {
      if (!is.null(defs[[nm]])) {
        sm_abort("Duplicate derived field name '", nm, "'.")
      }
      if (nm %in% data_names) {
        sm_abort("Derived field '", nm, "' collides with a data column.")
      }
      if (nm %in% param_names) {
        sm_abort("Derived field '", nm, "' collides with a parameter.")
      }
      defs[[nm]] <- scopes[[scope]][[nm]]
    }
  }
  known <- c("t", "d", data_names, param_names, names(defs))
  state <- new.env(parent = emptyenv())
  visit <- function(nm, stack) {
    if (nm %in% stack) {
      sm_abort("Cycle in derived fields involving '", nm, "'.")
    }
    if (isTRUE(state[[nm]])) {
      return(invisible())
    }
    fm <- formals(defs[[nm]])
    for (arg in names(fm)) {
      if (arg %in% names(defs)) {
        visit(arg, c(stack, nm))
      } else if (!arg %in% known && identical(fm[[arg]], quote(expr = ))) {
        sm_abort("Derived field '", nm, "' has missing dependency '", arg, "'.")
      }
    }
    assign(nm, TRUE, envir = state)
  }
  for (nm in names(defs)) {
    visit(nm, character(0))
  }
  defs
}

new_evaluator <- function(data, params, fields, individuals, global_cache) {
  ev <- new.env(parent = emptyenv())
  ev$data <- data
  ev$params <- params
  ev$fields <- fields
  ev$B <- individuals
  ev$hints <- !isFALSE(getOption("smflow.hints", TRUE))
  ev$cache <- new.env(parent = emptyenv())
  ev$global <- global_cache
  ev$native_cache <- new.env(parent = emptyenv())
  # compiled rows: slots as structure, and each one's run-time cache slot (native_factor())
  ev$native_slots <- new.env(parent = emptyenv())
  ev$native_map <- integer()
  ev$leaf_plans <- new.env(parent = emptyenv()) # leaf_plan()
  ev$axis_rejected <- new.env(parent = emptyenv()) # answer_table()
  ev$ready_of <- new.env(parent = emptyenv()) # answer_table()
  ev$reuse <- reuse_enabled() # read once per batch: the answers run per request
  ev
}

# ---- contexts -------------------------------------------------------------

# coord = list(dims = <subset of b,n,k in order>, v = values laid out
# column-major over dims). A coordinate with no dims is a scalar.
# `key` identifies the coordinate values (equal keys mean equal values) and
# `inv` marks values that are the same for every batch.
# `key` identifies the values (equal keys: equal values); `share`, when given,
# is what decides that compiled rows on this coordinate are shared in the
# kernel's row cache (native_factor()). It must depend on the model's
# structure only, never on values, because the cache slots are part of a
# compiled kernel's structure (R/kernel_cache.R).
coord <- function(dims = character(0), v, key = NULL, inv = FALSE, share = NULL) {
  list(dims = dims, v = v, key = key, inv = inv, share = share)
}

new_context <- function(id, sizes, t = NULL, d = NULL, invariant = FALSE) {
  list(id = id, sizes = sizes, t = t, d = d, invariant = invariant)
}

# Which axes does argument `nm` of a function vary over in `ctx`?
arg_dims <- function(nm, ctx, ev, label) {
  if (nm == "t") {
    if (is.null(ctx$t)) {
      sm_abort(label, " cannot depend on `t` here.")
    }
    return(ctx$t$dims)
  }
  if (nm == "d") {
    if (is.null(ctx$d)) {
      sm_abort(label, " cannot depend on `d` (duration) here.")
    }
    return(ctx$d$dims)
  }
  if (nm %in% names(ev$data)) {
    return("b")
  }
  if (nm %in% names(ev$params)) {
    return(character(0))
  }
  if (nm %in% names(ev$fields)) {
    return(field_dims(nm, ctx, ev))
  }
  NULL
}

# (`formals` is kept so that whether an argument has a default is only looked
# up for an unknown argument; this runs for every leaf at every solve)
fn_args <- function(fn) {
  fm <- formals(fn)
  nm <- names(fm)
  dots <- nm == "..."
  list(
    names = if (any(dots)) {
      unique(nm[!dots])
    } else {
      nm
    },
    dots = any(dots),
    formals = fm
  )
}

arg_required <- function(a, nm) identical(a$formals[[nm]], quote(expr = ))

# Does a function depend (directly or through derived fields) on t and d?
# The argument list and the use of t and d of a leaf's function. Both are
# properties of the function, not results, and are worked out once per solve.
# list(args, uses), looked up once per leaf and passed on.
leaf_meta <- function(leaf, ev) {
  key <- sprintf("fa:%d", leaf$uid)
  hit <- ev$global[[key]]
  if (is.null(hit)) {
    a <- fn_args(leaf$fn)
    unused <- leaf$unused
    if (!is.null(unused) && r_unused_fits(unused, leaf$fn, a$names, ev$data, ev$params)) {
      a$unused <- unused$args
      a$names <- setdiff(a$names, a$unused)
    }
    hit <- list(args = a, uses = fn_uses(leaf$fn, ev, a))
    ev$global[[key]] <- hit
  }
  hit
}

fn_uses <- function(fn, ev, a = fn_args(fn)) {
  if (a$dots) {
    return(c(t = TRUE, d = TRUE))
  }
  ut <- "t" %in% a$names
  ud <- "d" %in% a$names
  for (nm in intersect(a$names, names(ev$fields))) {
    u <- field_uses(nm, ev)
    ut <- ut || u[["t"]]
    ud <- ud || u[["d"]]
  }
  c(t = ut, d = ud)
}

field_uses <- function(nm, ev) {
  key <- paste0("fu:", nm)
  hit <- ev$cache[[key]]
  if (!is.null(hit)) {
    return(hit)
  }
  out <- fn_uses(ev$fields[[nm]], ev)
  ev$cache[[key]] <- out
  out
}

# Cache key from the coordinates a function actually reads. Returns
# list(key, global) where `global` means the value is valid for every batch.
# (sprintf() rather than paste0(): this runs for every leaf in every context;
# sizes are whole numbers, and the key reads "<prefix>|<axes>|<sizes>|...")
value_key <- function(prefix, uses, need, ctx) {
  sz <- ctx$sizes
  key <- switch(
    length(need) + 1L,
    paste0(prefix, "||"),
    sprintf("%s|%s|%d", prefix, need, sz[[need]]),
    sprintf("%s|%s%s|%dx%d", prefix, need[1L], need[2L], sz[[need[1L]]], sz[[need[2L]]]),
    paste0(prefix, "|", paste0(need, collapse = ""), "|", paste0(sz[need], collapse = "x"))
  )
  inv <- !"b" %in% need
  tk <- dk <- NULL
  if (uses[["t"]] && !is.null(co <- ctx$t)) {
    if (is.null(co$key)) {
      return(list(key = sprintf("%s|%s", key, ctx$id), global = FALSE))
    }
    tk <- co$key
    inv <- inv && isTRUE(co$inv)
  }
  if (uses[["d"]] && !is.null(co <- ctx$d)) {
    if (is.null(co$key)) {
      return(list(key = paste(c(key, tk, ctx$id), collapse = "|"), global = FALSE))
    }
    dk <- co$key
    inv <- inv && isTRUE(co$inv)
  }
  if (!is.null(tk) || !is.null(dk)) {
    key <- paste(c(key, tk, dk), collapse = "|")
  }
  list(key = key, global = inv)
}

fn_dims <- function(fn, ctx, ev, label, a = fn_args(fn)) {
  for (nm in a$unused) {
    if (is.null(arg_dims(nm, ctx, ev, label))) {
      unknown_function_argument(label, nm)
    }
  }
  dims <- character(0)
  for (nm in a$names) {
    dm <- arg_dims(nm, ctx, ev, label)
    if (is.null(dm)) {
      if (arg_required(a, nm)) {
        unknown_function_argument(label, nm)
      }
      next
    }
    dims <- c(dims, dm)
  }
  if (a$dots) {
    dims <- c(dims, "b", ctx$t$dims, ctx$d$dims)
    for (nm in names(ev$fields)) {
      dims <- c(dims, field_dims(nm, ctx, ev))
    }
  }
  .dims_all[.dims_all %in% dims]
}

unknown_function_argument <- function(label, nm) {
  sm_abort(
    label,
    ": unknown argument '",
    nm,
    "'. Arguments must be `t`, `d`, ",
    "a data column, a `params` entry or a derived field."
  )
}

field_dims <- function(nm, ctx, ev) {
  key <- sprintf("fd:%s:%s", ctx$id, nm)
  hit <- ev$cache[[key]]
  if (!is.null(hit)) {
    return(hit)
  }
  out <- fn_dims(ev$fields[[nm]], ctx, ev, paste0("Derived field '", nm, "'"))
  ev$cache[[key]] <- out
  out
}

# Number of elements a user function is evaluated on per call. Large grids
# are evaluated block by block along the slowest axis, which keeps R's
# temporary vectors small enough to stay in the CPU cache.
eval_block <- function() {
  x <- getOption("smflow.eval_block", 32768L)
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 1) {
    return(32768L)
  }
  as.integer(min(x, .Machine$integer.max))
}
