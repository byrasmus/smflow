# ---- the engine's solver for one batch ----------------------------------------
# The engine plans a batch (smflow::batch::Batch): the contexts each expression
# is evaluated in and the requests, in the order below. It answers every request
# from the bound model (smflow::answer::Answers), asking R for a leaf's table or
# factor (answer_table(), answer_factor()), and assembles the model the solver
# takes. run_batch() solves it, and sm_prepare() looks up its fused kernel.

# The bound model's topology as the engine reads it (smflow::batch::Model),
# without initial values. The indices are zero-based. Made once per bound model
# and kept with it, like answer_roots().
engine_model <- function(plan) {
  ir <- plan$ir
  kept <- ir$cache
  if (!is.null(kept$model)) {
    return(kept$model)
  }
  cf <- ir$cf
  kind_codes <- engine_const("cashflow_kind")
  model <- list(
    states = lapply(seq_len(plan$S), function(s) {
      list(
        has_point = plan$has_point[s],
        incoming = ir$incoming[s],
        exit_target = vapply(ir$exits[[s]], function(e) as.integer(e$target - 1L), 0L)
      )
    }),
    tasks = lapply(cf$tasks, function(tk) {
      list(
        kind = kind_codes[[tk$kind]],
        state = tk$state - 1L,
        exit = as.integer(tk$exit),
        input = if (tk$kind %in% c("scheduled_event", "duration_event")) {
          as.integer(tk$input)
        } else {
          -1L
        }
      )
    }),
    atts = lapply(cf$atts, function(a) {
      list(task = as.integer(a$task), event = a$event, weighted = !is.null(a$weight))
    }),
    views = lapply(cf$views, function(v) {
      list(
        weighted = !is.null(v$weight),
        terminal = v$terminal,
        sources = v$sources,
        coeffs = v$coeffs
      )
    })
  )
  if (is.environment(kept)) {
    kept$model <- model
  }
  model
}

# The evaluator of the individuals `rows` of a plan.
batch_evaluator <- function(plan, rows, full_batch, threads) {
  data <- if (full_batch) {
    plan$data
  } else {
    lapply(plan$data, function(x) x[rows])
  }
  ev <- new_evaluator(data, plan$params, plan$ir$fields, length(rows), plan$global_cache)
  # Rows of the user's `data` in this batch (a portfolio bucket holds a subset
  # of them), so input errors name the user's row.
  ev$rows <- data_origin_rows(plan$data, rows, full_batch)
  ev$ir <- plan$ir
  ev$grid <- plan$grid
  ev$report <- plan$report
  ev$count_kernel <- plan$count_kernel
  ev$threads <- threads
  ev$device <- plan$device
  ev
}

# What owns a request, by its slot (smflow::batch::Slot).
.request_owner <- c(rep("exit", 2L), rep("task", 5L), "attachment", rep("view", 2L))

# The expression a request of the engine is for.
request_expression <- function(requests, i, ir) {
  owner <- requests$owner[i] + 1L
  switch(
    .request_owner[requests$slot[i] + 1L],
    exit = ir$exits[[owner]][[requests$index[i] + 1L]]$spec,
    task = ir$cf$tasks[[owner]]$spec,
    attachment = ir$cf$atts[[owner]]$weight,
    view = ir$cf$views[[owner]]$weight
  )
}

# Answer every request of a batch and place its events. `initial` holds the
# masses and durations per state (prepared_initial_blocks()). Returns the batch
# and its answers, the registry of leaves evaluated at every step, and the
# evaluator they share.
answer_batch <- function(plan, ev, initial) {
  ir <- plan$ir
  batch <- .sm_batch(
    plan$grid,
    engine_model(plan),
    initial$masses,
    initial$durations,
    ev$B,
    ev$reuse
  )
  contexts <- batch$contexts
  current <- batch$requests # the requests being answered, for the expressions' labels
  dyn <- new_dynamic_registry()
  kinds <- c("haz", "pay")
  # the graph of the bound model, once per solve (answer_graph())
  answers <- plan$global_cache$answers
  if (is.null(answers)) {
    answers <- plan$global_cache$answers <- .sm_answers(answer_graph(ev))
  }
  roots <- answer_roots(ir)
  table_of <- function(id, context, axes, i) answer_table(id, contexts[[context]], axes, ev)
  factor_of <- function(id, context, dynamic, i) {
    answer_factor(
      id,
      contexts[[context]],
      request_expression(current, i, ir)$label,
      ev,
      dyn,
      if (dynamic >= 0L) {
        kinds[[dynamic + 1L]]
      }
    )
  }
  ready_of <- function(id) answer_ready(id, ev)$reference
  reject_of <- function(id, context) answer_reject(id, contexts[[context]], ev)
  answer <- function(stage) {
    .sm_answer(
      batch$ptr,
      answers,
      stage,
      roots,
      table_of,
      factor_of,
      ready_of,
      reject_of,
      ev$reuse
    )
  }
  # the batch's columns and parameters for the engine's tables; with the
  # report or the kernel counters on, R makes every table (they count it)
  .sm_answer_inputs(
    answers,
    table_data(ev),
    plan$params,
    eval_block(),
    is.null(ev$report) && !isTRUE(ev$count_kernel),
    as.integer(ev$threads)
  )
  answer("state")
  # Each event function is evaluated once per batch, labelled by its first use.
  inputs <- lapply(batch$inputs, function(id) {
    first <- Filter(function(tk) identical(tk$input, id), ir$cf$tasks)[[1L]]
    as.numeric(eval_input(
      ir$nodes[[id]]$input,
      ev,
      if (first$kind == "scheduled_event") {
        "`when`"
      } else {
        "Duration target"
      }
    ))
  })
  placed <- .sm_batch_place(batch$ptr, as.integer(batch$inputs), inputs)
  contexts <- c(contexts, placed$contexts)
  current <- placed$requests
  answer("task")
  list(ptr = batch$ptr, answers = answers, dyn = dyn, ev = ev)
}

# The solver of an answered batch. A model with a leaf evaluated at every step,
# or with a probability function, is solved one step at a time.
answered_solver <- function(plan, answered, rows = NULL) {
  ev <- answered$ev
  probability <- plan$probability
  callback <- is.function(probability)
  # Which records the engine keeps for a prob_*() output
  # (smflow::plan::Output); a probability function reads every density cell.
  records <- if (!is.null(probability) && !callback) {
    probability_record(probability$type, !is.null(plan$grid$P))
  }
  step_count <- length(answered$dyn$leaves)
  stop_step <- plan$stop_step
  if (!is.null(stop_step) && !is.null(rows)) {
    stop_step <- stop_step[rows]
  }
  options <- list(
    n_dyn = step_count,
    n_cache = length(ls(ev$native_cache)),
    n_slots = length(ls(ev$native_slots)),
    slot_cache = as.integer(ev$native_map),
    need_density = callback || isTRUE(records$density),
    whole = !step_count && !callback,
    track_active = !isTRUE(plan$count_kernel),
    slots = as.integer(ev$threads),
    rec_mask = records$mask %||% 0L,
    stop_step = if (!is.null(stop_step)) {
      as.integer(stop_step)
    }
  )
  .sm_create_batch_answered(answered$ptr, answered$answers, options)
}
