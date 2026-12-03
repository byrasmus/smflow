# A slow, obvious implementation of the solver's numerical scheme, used as an
# independent check (test-oracle.R). It shares no code with the package:
#   - one individual at a time, one step at a time;
#   - every cell is evaluated, with no optimisation and plain R arithmetic.
#
# Scheme (step n, h = 1 / steps_per_unit, t = (n + 1/2) h, cell k has duration
# (k + 1/2) h, its mass is D[s, k]):
#   1. Exit probabilities over the step:
#      - x_e = h mu_e(t, d_k), clipped at 0, and tot = sum_e x_e;
#      - mass leaving by exit e is D * x_e * (1 - exp(-tot)) / tot.
#   2. Mass entering a state in this step:
#      - it survives half a step (the hazard of cell 0) and is split
#        evenly between cells 0 and 1;
#      - the half-step exits are chained straight into the target's cell 0.
#   3. Payments use the occupancy at the start of the step:
#      - rates use mid-step survival;
#      - lumps use the exit probabilities;
#      - scheduled events use the start-of-step mass at the step's left
#        time and left durations.
#   4. Point masses (initial masses at duration d0) leave with the hazard at
#      duration d0 + t.
#   5. Cells survive, move one cell up (the last cell accumulates), and the
#      new inflow is written to cells 0 and 1.
#
# Covers: densities, point masses with starting durations, same-step transfers,
# state rates, transition lumps, scheduled events, weighted views. Not covered
# here: duration limits and duration events. test-edge-limits.R and
# test-edge-cashflows.R check those by equivalence.

oracle_solve <- function(
  states,
  transitions,
  initial,
  data,
  horizon,
  spu,
  record_steps = 1L,
  cashflows = list(),
  weight = NULL
) {
  # transitions: list of list(from, to, fn(t, d, x)); x = one row of `data` as a list
  # initial: named list per state of list(mass, duration), each length nrow(data) or 1
  # cashflows: list of list(name, kind = "rate" | "lump" | "event", state, from, to, fn, when)
  state_count <- length(states)
  time_steps <- round(horizon * spu)
  h <- 1 / spu
  duration_cells <- time_steps
  individuals <- nrow(data)
  idx <- function(s) match(s, states)
  incoming <- vapply(
    seq_len(state_count),
    function(s) any(vapply(transitions, function(tr) idx(tr$to) == s, TRUE)),
    TRUE
  )
  exits <- lapply(seq_len(state_count), function(s) {
    Filter(function(tr) idx(tr$from) == s, transitions)
  })
  interval_count <- time_steps %/% record_steps
  times <- seq.int(0L, interval_count) * record_steps / spu
  prob <- array(
    0,
    c(interval_count + 1L, individuals, state_count),
    dimnames = list(NULL, NULL, states)
  )
  comps <- vapply(cashflows, function(cf) cf$name, "")
  terminal <- matrix(0, individuals, length(unique(comps)), dimnames = list(NULL, unique(comps)))
  weighted <- numeric(individuals)
  wfun <- if (is.null(weight)) function(t) 1 else weight
  d_mid <- (seq_len(duration_cells) - 0.5) * h
  d_left <- (seq_len(duration_cells) - 1) * h
  tf_of <- function(x) ifelse(x > 0, -expm1(-x) / x, 1)
  for (b in seq_len(individuals)) {
    x <- lapply(data[b, , drop = FALSE], function(v) v[[1L]])
    density <- matrix(0, state_count, duration_cells)
    initial_mass <- numeric(state_count)
    d0 <- numeric(state_count)
    for (nm in names(initial)) {
      s <- idx(nm)
      initial_mass[s] <- rep_len(initial[[nm]]$mass, individuals)[b]
      d0[s] <- rep_len(initial[[nm]]$duration, individuals)[b]
    }
    log_survival <- numeric(state_count)
    point_mass <- initial_mass
    prob[1L, b, ] <- point_mass
    for (n in 0:(time_steps - 1L)) {
      t <- (n + 0.5) * h
      tl <- n * h
      active_cells <- min(n + 1L, duration_cells)
      # 1. exits from densities and point masses
      dh <- list()
      tot <- matrix(0, state_count, duration_cells)
      ph <- list()
      ptot <- numeric(state_count)
      for (s in seq_len(state_count)) {
        for (j in seq_along(exits[[s]])) {
          tr <- exits[[s]][[j]]
          key <- paste(tr$from, tr$to)
          v <- numeric(duration_cells)
          v[seq_len(active_cells)] <- pmax(0, h * tr$fn(t, d_mid[seq_len(active_cells)], x))
          dh[[key]] <- v
          tot[s, ] <- tot[s, ] + v
          p <- max(0, h * tr$fn(t, d0[s] + t, x))
          ph[[key]] <- p
          ptot[s] <- ptot[s] + p
        }
      }
      tf <- tf_of(tot)
      ptf <- tf_of(ptot)
      # 2. same-step transfers
      raw <- numeric(state_count)
      exit_mass <- list()
      for (s in seq_len(state_count)) {
        for (tr in exits[[s]]) {
          key <- paste(tr$from, tr$to)
          m <- sum(density[s, ] * dh[[key]] * tf[s, ]) + point_mass[s] * ph[[key]] * ptf[s]
          exit_mass[[key]] <- m
          raw[idx(tr$to)] <- raw[idx(tr$to)] + m
        }
      }
      next0 <- numeric(state_count)
      next1 <- numeric(state_count)
      surv_in <- numeric(state_count)
      chained <- list()
      for (s in seq_len(state_count)) {
        if (!incoming[s]) {
          next
        }
        inflow <- raw[s]
        if (length(exits[[s]])) {
          half <- 0.5 * tot[s, 1L]
          survived <- inflow * exp(-half)
          surv_in[s] <- survived
          next0[s] <- next0[s] + 0.5 * survived
          next1[s] <- next1[s] + (survived - 0.5 * survived)
          for (tr in exits[[s]]) {
            key <- paste(tr$from, tr$to)
            ch <- inflow * (0.5 * dh[[key]][1L]) * tf_of(half)
            chained[[key]] <- ch
            next0[idx(tr$to)] <- next0[idx(tr$to)] + ch
          }
        } else {
          surv_in[s] <- inflow
          next0[s] <- next0[s] + 0.5 * inflow
          next1[s] <- next1[s] + (inflow - 0.5 * inflow)
        }
      }
      # 3. payments
      for (cf in cashflows) {
        c <- 0
        if (cf$kind == "rate") {
          s <- idx(cf$state)
          mf <- exp(-0.5 * tot[s, ])
          c <- h * sum(density[s, ] * mf * cf$fn(t, d_mid, x))
          c <- c +
            h * initial_mass[s] * exp(log_survival[s] - 0.5 * ptot[s]) * cf$fn(t, d0[s] + t, x)
          if (incoming[s]) {
            c <- c + 0.5 * h * surv_in[s] * cf$fn(t, 0.5 * h, x)
          }
          w <- wfun(t)
        } else if (cf$kind == "lump") {
          s <- idx(cf$from)
          key <- paste(cf$from, cf$to)
          c <- sum(density[s, ] * dh[[key]] * tf[s, ] * cf$fn(t, d_mid, x))
          c <- c + point_mass[s] * ph[[key]] * ptf[s] * cf$fn(t, d0[s] + t, x)
          if (incoming[s]) {
            c <- c + chained[[key]] * cf$fn(t, 0, x)
          }
          w <- wfun(t)
        } else {
          s <- idx(cf$state)
          when <- cf$when(x)
          y <- when / h
          ev <- if (abs(y - round(y)) <= sqrt(.Machine$double.eps)) round(y) else floor(y)
          if (when >= 0 && ev < time_steps && ev == n) {
            c <- sum(density[s, ] * cf$fn(tl, d_left, x)) + point_mass[s] * cf$fn(tl, d0[s] + tl, x)
          }
          w <- wfun(tl)
        }
        terminal[b, cf$name] <- terminal[b, cf$name] + c
        weighted[b] <- weighted[b] + c * w
      }
      # 4. point masses
      log_survival <- log_survival - ptot
      point_mass <- initial_mass * exp(log_survival)
      # 5. densities: survive, move up one cell, add the inflow
      for (s in seq_len(state_count)) {
        sur <- pmax(0, density[s, ] * exp(-tot[s, ]))
        next_density <- numeric(duration_cells)
        if (duration_cells == 1L) {
          next_density[1L] <- sur[1L] + next0[s] + next1[s]
        } else {
          upto <- min(active_cells, duration_cells - 1L)
          next_density[2:(upto + 1L)] <- sur[seq_len(upto)]
          if (active_cells == duration_cells) {
            next_density[duration_cells] <- next_density[duration_cells] + sur[duration_cells]
          } # the last cell accumulates
          next_density[1L] <- next0[s]
          next_density[2L] <- next_density[2L] + next1[s]
        }
        density[s, ] <- next_density
      }
      if ((n + 1L) %% record_steps == 0L) {
        prob[(n + 1L) %/% record_steps + 1L, b, ] <- rowSums(density) + point_mass
      }
    }
  }
  # Declared initial states count structurally, including those with zero mass.
  reachable <- names(initial)
  repeat {
    outgoing <- Filter(function(tr) tr$from %in% reachable, transitions)
    next_states <- union(reachable, vapply(outgoing, function(tr) tr$to, ""))
    if (length(next_states) == length(reachable)) {
      break
    }
    reachable <- next_states
  }
  list(
    times = times,
    probability = prob[,, reachable, drop = FALSE],
    terminal = terminal,
    weighted = weighted
  )
}

# ---- the package and the oracle on one model ---------------------------------

# `spec` turns each R function into what the package's model gets (for
# example sm_r()); the oracle always evaluates the R function itself.
# `params` go to the package's solve and to the oracle's functions alike.
# With `oracle = FALSE` only the package solves (`orc` is NULL), for another
# path through the package compared with an oracle result already computed.
# `threads = NULL` solves with the package's default (all cores).
oracle_case <- function(
  states,
  trans,
  initial,
  data,
  horizon,
  spu,
  record_interval,
  cfs,
  weight,
  intensity_limit = NULL,
  payment_limit = NULL,
  spec = identity,
  params = list(),
  oracle = TRUE,
  threads = 2
) {
  # the package's version of the same model
  ss <- state_space(states, vapply(trans, function(tr) paste(tr$from, "->", tr$to), ""))
  tr_fns <- lapply(trans, function(tr) spec(tr$f))
  names(tr_fns) <- vapply(trans, function(tr) paste(tr$from, "->", tr$to), "")
  model <- build_model(ss, transitions = tr_fns)
  comps <- list()
  for (cf in cfs) {
    comps[[cf$name]] <- switch(
      cf$kind,
      rate = do.call(cf_state_rate, stats::setNames(list(spec(cf$f)), cf$state)),
      lump = do.call(
        cf_transition_lump,
        stats::setNames(list(spec(cf$f)), paste(cf$from, "->", cf$to))
      ),
      event = do.call(
        cf_scheduled_event,
        c(list(when = cf$when_f), stats::setNames(list(spec(cf$f)), cf$state))
      )
    )
  }
  cf_decl <- do.call(cashflows, c(list(ss), comps))
  views <- lapply(names(comps), function(nm) view_group(nm, cumulate = TRUE))
  names(views) <- names(comps)
  views$weighted <- view_total(weight = weight, cumulate = TRUE)
  init <- initial_distribution(lapply(initial, function(i) {
    list(mass = i$mass, duration = i$duration)
  }))
  res <- solve_model(
    model,
    init,
    horizon = horizon,
    steps_per_unit = spu,
    record_interval = record_interval,
    data = data,
    params = params,
    cashflows = cf_decl,
    views = views,
    threads = threads,
    duration_limits = duration_limits(intensity = intensity_limit, payment = payment_limit)
  )
  if (!oracle) {
    return(list(res = res, orc = NULL))
  }
  # the oracle's version: functions of (t, d, x) with x a list of one individual's data
  # A duration limit L evaluates a function at min(d, L): the oracle gets the
  # clipped function and no limit.
  wrap <- function(f, limit = NULL) {
    function(t, d, x) {
      if (!is.null(limit)) {
        d <- pmin(d, limit)
      }
      args <- c(list(t = t, d = d), x, params)
      do.call(f, args[intersect(names(args), names(formals(f)))])
    }
  }
  o_tr <- lapply(trans, function(tr) {
    list(from = tr$from, to = tr$to, fn = wrap(tr$f, intensity_limit))
  })
  o_cf <- lapply(cfs, function(cf) {
    out <- cf
    out$fn <- wrap(cf$f, payment_limit)
    if (!is.null(cf$when_f)) {
      out$when <- function(x) do.call(cf$when_f, x[names(formals(cf$when_f))])
    }
    out
  })
  orc <- oracle_solve(
    states,
    o_tr,
    initial,
    data,
    horizon,
    spu,
    round(record_interval * spu),
    o_cf,
    weight
  )
  list(res = res, orc = orc)
}

expect_matches_oracle <- function(case, tol = 1e-11) {
  res <- case$res
  orc <- case$orc
  states <- dimnames(orc$probability)[[3L]]
  same_states <- identical(sort(res$states, na.last = TRUE), sort(states))
  state_axis <- dimnames(res$probability)[[3L]]
  expect_true(same_states, info = "reachable states")
  expect_tree_equal(res$times, orc$times, tol = 1e-14, path = "recording times")
  expect_identical(state_axis, res$states, info = "state axis")
  if (same_states && identical(state_axis, res$states)) {
    expect_tree_equal(
      res$probability[,, states, drop = FALSE],
      orc$probability,
      tol = tol,
      path = "state probabilities"
    )
  }
  groups <- colnames(orc$terminal)
  payments <- stats::setNames(lapply(groups, function(nm) orc$terminal[, nm]), groups)
  payments$weighted <- orc$weighted
  expect_tree_equal(res$cashflows, payments, tol = tol, path = "terminal cashflows")
}
