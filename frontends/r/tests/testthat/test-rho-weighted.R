# A value factor locked in at a transition, as in rho-modified probabilities of
# paid-up policies: the transition is split in proportions rho and 1 - rho
# between two copies of its target states. The first copy then holds
# E[1{state} rho(time of the latest such transition)], and the two copies
# together hold the ordinary probability. See
# vignette("policyholder-behaviour").

# rho is linear, so linear interpolation of its table is exact.
rho_at <- function(t) 0.3 + 0.1 * t
rho_table <- function(value) {
  knots <- c(0, 6)
  sm_table(data.frame(t = knots, value = value(knots)), t = "t")
}

test_that("split conversions give rho-weighted values when the paid-up blocks form cycles", {
  # Premium paying a, paid-up f and g (with a way back to a or f), dead, and
  # rho(t) = 1 - 0.7 exp(-0.2 t). With r = exp(-0.2 t) p, the ordinary p, r and
  # the weighted q solve one linear system with a constant matrix. The last row
  # accumulates a benefit rate of 1 in f and a sum of 5 on f -> dead.
  flow <- rbind(c(-0.45, 0.3, 0), c(0.4, -0.6, 0.6), c(0, 0.2, -0.75))
  system <- matrix(0, 9, 9)
  system[1:3, 1:3] <- flow
  system[4:6, 4:6] <- flow - diag(0.2, 3)
  system[7:8, 7:8] <- flow[2:3, 2:3]
  system[7, c(1, 4)] <- 0.4 * c(1, -0.7)
  system[9, 7] <- 1 + 5 * 0.1
  parts <- eigen(system)
  weights <- solve(parts$vectors, c(1, 0, 0, 1, 0, 0, 0, 0, 0))
  exact <- t(vapply(
    0:6,
    function(time) Re(drop(parts$vectors %*% (exp(time * parts$values) * weights))),
    numeric(9)
  ))
  expect_lt(max(abs(system %*% parts$vectors - parts$vectors %*% diag(parts$values))), 1e-10)

  transitions <- list(
    "a -> dead" = 0.05,
    "a -> f" = function(t) 0.4 * (1 - 0.7 * exp(-0.2 * t)),
    "a -> f_forgone" = function(t) 0.4 * 0.7 * exp(-0.2 * t),
    "f -> a" = 0.3,
    "f -> g" = 0.2,
    "g -> f" = 0.6,
    "f -> dead" = 0.1,
    "g -> dead" = 0.15,
    "f_forgone -> a" = 0.3,
    "f_forgone -> g_forgone" = 0.2,
    "g_forgone -> f_forgone" = 0.6,
    "f_forgone -> dead" = 0.1,
    "g_forgone -> dead" = 0.15
  )
  states <- c("a", "f", "g", "f_forgone", "g_forgone", "dead")
  ss <- state_space(states, names(transitions))
  paid_up <- cashflows(
    ss,
    annuity = cf_state_rate(f = 1),
    lump = cf_transition_lump("f -> dead" = 5)
  )
  r <- solve_model(
    build_model(ss, transitions = transitions),
    "a",
    horizon = 6,
    steps_per_unit = 192,
    record_interval = 1,
    cashflows = paid_up,
    views = list(total = view_total(cumulate = TRUE))
  )

  p <- r$probability[, 1L, ]
  expect_equal(unname(p[, "a"]), exact[, 1L], tolerance = 1e-5)
  expect_equal(unname(p[, "f"] + p[, "f_forgone"]), exact[, 2L], tolerance = 1e-5)
  expect_equal(unname(p[, "g"] + p[, "g_forgone"]), exact[, 3L], tolerance = 1e-5)
  expect_equal(unname(p[, "f"]), exact[, 7L], tolerance = 1e-5)
  expect_equal(unname(p[, "g"]), exact[, 8L], tolerance = 1e-5)
  expect_equal(as.numeric(r$cashflows$total), exact[7L, 9L], tolerance = 1e-5)
})

test_that("split conversions agree with a sum over conversion times when a cycle depends on d", {
  # The paid-up rates depend on duration only, with f <-> g and a way back to a.
  # Without any splitting: take the conversions in each step from a model that
  # has one paid-up block, weight each by rho at that time, and follow it
  # through the block until it first leaves.
  block <- list(
    "f -> g" = function(d) 0.1 + 0.2 * d,
    "g -> f" = function(d) 0.9 * exp(-d),
    "f -> a" = function(d) 0.5 * exp(-0.8 * d) + 0.05
  )
  spu <- 96
  steps <- 4 * spu
  single <- c(list("a -> f" = 0.4, "a -> dead" = 0.05), block)
  single_ss <- state_space(c("a", "f", "g", "dead"), names(single))
  conversions <- solve_model(
    build_model(single_ss, transitions = single),
    "a",
    horizon = 4,
    steps_per_unit = spu,
    record_interval = 1 / spu,
    probability = NULL,
    cashflows = cashflows(single_ss, count = cf_transition_lump("a -> f" = 1)),
    views = list(count = view_total())
  )$cashflows$count
  once <- stats::setNames(block, c("f -> g", "g -> f", "f -> left"))
  stay <- solve_model(
    build_model(state_space(c("f", "g", "left"), names(once)), transitions = once),
    "f",
    horizon = 4,
    steps_per_unit = 2 * spu,
    record_interval = 1 / (2 * spu)
  )$probability[, 1L, ]
  # A conversion in step n happens at its midpoint, 2 (N - n) - 1 half steps
  # before the end of N steps.
  expected <- function(state, end) {
    n <- seq_len(end) - 1
    sum(conversions[n + 1L] * rho_at((n + 0.5) / spu) * stay[2 * (end - n), state])
  }

  split <- c(
    list(
      "a -> dead" = 0.05,
      "a -> f" = sm_product(rho_table(rho_at), 0.4),
      "a -> f_forgone" = sm_product(rho_table(function(t) 1 - rho_at(t)), 0.4)
    ),
    block,
    stats::setNames(block, c("f_forgone -> g_forgone", "g_forgone -> f_forgone", "f_forgone -> a"))
  )
  p <- solve_model(
    build_model(
      state_space(c("a", "f", "g", "f_forgone", "g_forgone", "dead"), names(split)),
      transitions = split
    ),
    "a",
    horizon = 4,
    steps_per_unit = spu,
    record_interval = 2
  )$probability[, 1L, ]

  for (state in c("f", "g")) {
    expect_equal(
      unname(p[-1L, state]),
      c(expected(state, steps / 2), expected(state, steps)),
      tolerance = 5e-5
    )
  }
})

test_that("split conversions keep rho when the paid-up exit depends on duration", {
  # a -> paid-up at rate 0.4, a -> dead at 0.05; paid-up lasts u with survival
  # exp(-(0.2 u + 0.15 u^2)).
  survival_a <- function(s) exp(-0.45 * s)
  survival_f <- function(u) exp(-(0.2 * u + 0.15 * u^2))
  weighted <- function(s) {
    stats::integrate(
      function(tau) survival_a(tau) * 0.4 * rho_at(tau) * survival_f(s - tau),
      0,
      s,
      rel.tol = 1e-12
    )$value
  }
  exit_f <- function(d) 0.2 + 0.3 * d
  transitions <- list(
    "a -> dead" = 0.05,
    "a -> f" = sm_product(rho_table(rho_at), 0.4),
    "a -> f_forgone" = sm_product(rho_table(function(t) 1 - rho_at(t)), 0.4),
    "f -> dead" = exit_f,
    "f_forgone -> dead" = exit_f
  )
  ss <- state_space(c("a", "f", "f_forgone", "dead"), names(transitions))
  r <- solve_model(
    build_model(ss, transitions = transitions),
    "a",
    horizon = 4,
    steps_per_unit = 96,
    record_interval = 1
  )

  expect_equal(
    unname(r$probability[-1L, 1L, "f"]),
    vapply(1:4, weighted, numeric(1)),
    tolerance = 1e-5
  )
})
