# ---- plans kept for later solves of the same structure -------------------------

# A solve plans its model from the model objects, the shapes of `data` and
# `params` and the solve's settings. When the model is built again (the same
# code, new objects) or solved again with new data, the plan of an earlier
# solve with the same structure (.sm_structure_walk(), src/structure.cpp) is
# used with this solve's functions. What a plan keeps is structure only: the
# bound expressions. Every table is computed again in
# every solve, with this solve's functions, data and parameters, so values a
# function reads from its environment are read anew (nothing numeric is
# kept). Only a model that depends on its objects alone is kept
# (ir_bind_model()'s `structural`); one whose functions were compiled or
# checked against this solve's data is planned anew in every solve.
plan_key <- function(
  model,
  cashflows,
  views,
  probability,
  derived,
  init_states,
  grid,
  data,
  params,
  batch_size
) {
  list(
    model = model,
    cashflows = cashflows,
    views = views,
    probability = probability,
    derived = derived,
    init = init_states,
    grid = grid,
    data = list(names(data), vapply(data, typeof, "", USE.NAMES = FALSE)),
    params = list(
      names(params),
      vapply(params, typeof, "", USE.NAMES = FALSE),
      lengths(params, use.names = FALSE),
      lapply(params, dim)
    ),
    batch_size = batch_size,
    # the options that planning reads
    options = lapply(
      c(
        "smflow.reuse",
        "smflow.auto_r",
        "smflow.ir_axis_tables",
        "smflow.ir_jit",
        "smflow.fast_math",
        "smflow.fast_exp",
        "smflow.kernel_counters",
        "smflow.report",
        "smflow.hints",
        "smflow.strict"
      ),
      getOption
    )
  )
}

# The kept plan with the structure of `key` and the functions of `key` in the
# order the plan refers to them, or NULL.
plan_lookup <- function(key) {
  for (entry in .sm_env$plans) {
    w <- .sm_structure_walk(key, entry$key)
    if (isTRUE(w$same)) {
      return(list(entry = entry, functions = w$functions))
    }
  }
  NULL
}

# Keep the plan of `key` (at most four plans, the most recent ones). The
# functions of the bound model are found among the functions of `key`; a
# model with a function from anywhere else is not kept. Returns the entry or
# NULL.
plan_store <- function(key, plan) {
  fns <- .sm_structure_walk(key, NULL)$functions
  # by object, not by identical(): two closures with the same code and
  # environment are still two places of the structure
  addresses <- vapply(fns, .sm_address, "")
  index <- function(f) match(.sm_address(f), addresses)
  nodes <- plan$ir$nodes
  at <- list(
    leaf = integer(),
    leaf_fn = integer(),
    input = integer(),
    input_fn = integer(),
    field = integer(),
    field_fn = integer()
  )
  for (i in seq_along(nodes)) {
    f <- nodes[[i]]$leaf$fn
    if (is.function(f)) {
      at$leaf <- c(at$leaf, i)
      at$leaf_fn <- c(at$leaf_fn, index(f))
    }
    f <- nodes[[i]]$input
    if (is.function(f)) {
      at$input <- c(at$input, i)
      at$input_fn <- c(at$input_fn, index(f))
    }
  }
  for (i in seq_along(plan$ir$fields)) {
    at$field <- c(at$field, i)
    at$field_fn <- c(at$field_fn, index(plan$ir$fields[[i]]))
  }
  if (anyNA(c(at$leaf_fn, at$input_fn, at$field_fn))) {
    return(NULL)
  }
  # every function the bound model holds is at one of those places, or is the package's own
  held <- .sm_structure_walk(plan$ir, NULL)$functions
  placed <- c(
    lapply(at$leaf, function(i) nodes[[i]]$leaf$fn),
    lapply(at$input, function(i) nodes[[i]]$input),
    plan$ir$fields
  )
  placed <- vapply(placed, .sm_address, "")
  for (f in held) {
    if (!.sm_address(f) %in% placed && !isNamespace(environment(f))) {
      return(NULL)
    }
  }
  entry <- list(
    key = key,
    states = plan$states,
    S = plan$S,
    has_point = plan$has_point,
    ir = plan$ir,
    glm_domains = plan$glm_domains,
    at = at
  )
  cache_append("plans", entry, limit = 4L)
  entry
}

# The kept plan's bound model with this solve's functions.
plan_rebind <- function(entry, fns) {
  ir <- entry$ir
  at <- entry$at
  for (k in seq_along(at$leaf)) {
    ir$nodes[[at$leaf[k]]]$leaf$fn <- fns[[at$leaf_fn[k]]]
  }
  for (k in seq_along(at$input)) {
    ir$nodes[[at$input[k]]]$input <- fns[[at$input_fn[k]]]
  }
  for (k in seq_along(at$field)) {
    ir$fields[[at$field[k]]] <- fns[[at$field_fn[k]]]
  }
  ir
}
