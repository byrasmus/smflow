# When scheduled and duration events pay, and how much, checked against
# closed forms.

one_way <- function(rate, states = c("alive", "dead")) {
  ss <- state_space(states, paste(states[1], "->", states[2]))
  moves <- stats::setNames(list(rate), paste(states[1], "->", states[2]))
  list(ss = ss, model = build_model(ss, transitions = moves))
}

# the 1-based step in which each individual's stream pays, NA when it never does
paying_step <- function(stream) {
  unname(apply(stream, 2, function(x) if (any(x > 0)) which(x > 0) else NA))
}

test_that("a scheduled time pays in the step that contains it, and only before the horizon", {
  ss <- state_space("alive", character(0))
  h <- 1 / 8
  times <- c(
    -0.5,
    -1e-12,
    0,
    1e-12,
    5 * h - 1e-12,
    5 * h + 1e-12,
    5 * h - 1e-4,
    10.25 * h,
    3 - 1e-13,
    3,
    4.5,
    23 * h
  )
  cf <- cashflows(ss, count = cf_scheduled_event(when = function(due) due, alive = 1))
  r <- solve_model(
    build_model(ss),
    "alive",
    horizon = 3,
    steps_per_unit = 8,
    record_interval = h,
    data = data.frame(due = times),
    cashflows = cf,
    views = list(stream = view_total(), total = view_total(cumulate = TRUE))
  )
  expect_equal(unname(r$cashflows$total), c(0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 1))
  expect_equal(paying_step(r$cashflows$stream), c(NA, NA, 1, 1, 6, 6, 5, 11, NA, NA, NA, 24))
  expect_stored(r, "edge-events", "scheduled_times")
})

test_that("event times that cannot be placed on the grid are named errors", {
  ss <- state_space("a", character(0))
  solve_events <- function(cf) {
    solve_model(build_model(ss), "a", 2, 12, data = data.frame(tau = c(0.5, Inf)), cashflows = cf)
  }
  expect_error(
    solve_events(cashflows(ss, ev = cf_scheduled_event(when = function(tau) tau, a = 1))),
    "`when` gave inf, a time too large",
    fixed = TRUE
  )
  expect_error(
    solve_events(cashflows(ss, ev = cf_duration_event(at = list(a = function(tau) tau), a = 1))),
    "A duration target gave inf, a duration too large",
    fixed = TRUE
  )
  # minus infinity lies before the start, so it never pays
  r <- solve_model(
    build_model(ss),
    "a",
    2,
    12,
    data = data.frame(tau = c(0.5, -Inf)),
    cashflows = cashflows(ss, ev = cf_scheduled_event(when = function(tau) tau, a = 1)),
    views = list(t = view_total(cumulate = TRUE))
  )
  expect_equal(unname(r$cashflows$t), c(1, 0))
})

test_that("a scheduled event pays on the survivors at the start of its step", {
  mu <- 0.22
  delta <- 0.035
  unit <- one_way(mu)
  cf <- cashflows(
    unit$ss,
    inspection = cf_scheduled_event(
      when = function(due) due,
      alive = function(t, d) 3 + 2 * t + d
    ),
    estate = cf_scheduled_event(when = 1.75, dead = 1)
  )
  r <- solve_model(
    unit$model,
    "alive",
    horizon = 4,
    steps_per_unit = 8,
    initial_duration = 0.4,
    data = data.frame(due = c(0.75, 2.5)),
    cashflows = cf,
    views = list(
      paid = view_raw(cumulate = TRUE),
      value = view_raw(
        "inspection",
        weight = function(t) exp(-delta * t),
        cumulate = TRUE
      )
    )
  )
  due <- c(0.75, 2.5)
  amount <- 3 + 2 * due + 0.4 + due
  expect_equal(unname(r$cashflows$paid$inspection), amount * exp(-mu * due), tolerance = 1e-13)
  expect_equal(unname(r$cashflows$value), amount * exp(-(mu + delta) * due), tolerance = 1e-13)
  expect_equal(unname(r$cashflows$paid$estate), rep(1 - exp(-mu * 1.75), 2), tolerance = 1e-13)
  expect_stored(r, "edge-events", "survivors")
})

test_that("per-state and per-kind event totals equal the recorded occupancy times the amounts", {
  ss <- state_space(c("healthy", "ill", "dead"), c("healthy -> ill", "ill -> dead"))
  m <- build_model(
    ss,
    transitions = list("healthy -> ill" = 0.35, "ill -> dead" = function(d) 0.1 + 0.4 * d)
  )
  amounts <- c(2, 3, 5)
  cf <- cashflows(ss, review = cf_scheduled_event(when = 1.5, healthy = 2, ill = 3, dead = 5))
  r <- solve_model(
    m,
    "healthy",
    horizon = 2,
    steps_per_unit = 8,
    record_interval = 0.5,
    cashflows = cf,
    views = list(state = view_by_state(cumulate = TRUE), kind = view_by_kind(cumulate = TRUE))
  )
  # the fourth recording is at 1.5
  expected <- unname(r$probability[4, 1, ]) * amounts
  expect_equal(unname(unlist(r$cashflows$state)), expected, tolerance = 1e-14)
  expect_equal(unname(r$cashflows$kind$scheduled_event), sum(expected), tolerance = 1e-14)
  expect_equal(unname(r$cashflows$kind$state_rate), 0)
  expect_stored(r, "edge-events", "by_state_and_kind")
})

test_that("shared scheduled times use each state's initial duration", {
  ss <- state_space(c("a", "b"), character(0))
  initial <- initial_distribution(list(
    a = list(mass = 0.25, duration = 0.5),
    b = list(mass = 0.75, duration = 2)
  ))
  when <- function(tau) tau
  amount <- function(t, d) t + 2 * d
  cf <- cashflows(
    ss,
    both = cf_scheduled_event(when = when, a = amount, b = amount),
    extra = cf_scheduled_event(when = when, a = 2)
  )
  time <- c(0.5, 1.25, 2)
  result <- solve_model(
    build_model(ss),
    initial,
    2,
    4,
    data = data.frame(tau = time),
    cashflows = cf,
    views = list(by_state = view_by_state(cumulate = TRUE))
  )
  expect_equal(unname(result$cashflows$by_state$a), c(0.25 * (3 * time[1:2] + 3), 0))
  expect_equal(unname(result$cashflows$by_state$b), c(0.75 * (3 * time[1:2] + 4), 0))
  expect_stored(result, "edge-events", "shared_times")
})

test_that("a duration event pays once, in the step where the target is reached", {
  ss <- state_space("healthy", character(0))
  h <- 1 / 8
  run <- function(at, ...) {
    cf <- cashflows(ss, bonus = cf_duration_event(at = list(healthy = at), healthy = 1))
    solve_model(
      build_model(ss),
      "healthy",
      horizon = 2,
      steps_per_unit = 8,
      record_interval = h,
      cashflows = cf,
      views = list(stream = view_total(), total = view_total(cumulate = TRUE)),
      ...
    )$cashflows
  }
  # the last starting duration is a rounding error past the target: it still pays at once
  r <- run(0.75, initial_duration = c(0, 0.25, 0.4, 0.75, 1.1, 0.75 + 1e-12))
  expect_equal(unname(r$total), c(1, 1, 1, 1, 0, 1))
  expect_equal(paying_step(r$stream), c(7, 5, 3, 1, NA, 1))
  # targets snap like scheduled times
  for (at in c(0.75 + 1e-12, 0.75 + 0.3 * h)) {
    expect_equal(paying_step(run(at)$stream), 7)
  }
  # targets at or snapping to the horizon never pay
  late <- run(
    function(due) due,
    initial_duration = c(0, 0.5, 2, 0.5),
    data = data.frame(due = c(2, 2, 2, 2 - 1e-13))
  )
  expect_equal(unname(late$total), c(0, 0, 0, 0))
  expect_stored(list(cashflows = r), "edge-events", "duration_targets", parts = "cashflows")
  expect_stored(
    list(cashflows = run(0.75 + 1e-12)),
    "edge-events",
    "duration_snap_near",
    parts = "cashflows"
  )
  expect_stored(
    list(cashflows = run(0.75 + 0.3 * h)),
    "edge-events",
    "duration_snap_between",
    parts = "cashflows"
  )
  expect_stored(list(cashflows = late), "edge-events", "duration_at_horizon", parts = "cashflows")
})

test_that("duration events follow survival, discounting and later arrivals", {
  mu <- 0.15
  delta <- 0.025
  unit <- one_way(mu)
  cf <- cashflows(
    unit$ss,
    bonus = cf_duration_event(at = list(alive = 1.5), alive = 1)
  )
  r <- solve_model(
    unit$model,
    "alive",
    horizon = 4,
    steps_per_unit = 8,
    cashflows = cf,
    views = list(
      total = view_total(cumulate = TRUE),
      value = view_total(weight = function(t) exp(-delta * t), cumulate = TRUE)
    )
  )
  expect_equal(unname(r$cashflows$total), exp(-mu * 1.5), tolerance = 1e-13)
  expect_equal(unname(r$cashflows$value), exp(-(mu + delta) * 1.5), tolerance = 1e-13)
  # arrivals in "disabled" are paid once each has stayed half a year (there is no way out)
  lam <- 0.7
  onset <- one_way(lam, c("healthy", "disabled"))
  delayed <- cashflows(
    onset$ss,
    benefit = cf_duration_event(at = list(disabled = 0.5), disabled = 1)
  )
  run <- function(spu) {
    unname(
      solve_model(
        onset$model,
        "healthy",
        horizon = 2,
        steps_per_unit = spu,
        cashflows = delayed,
        views = list(total = view_total(cumulate = TRUE))
      )$cashflows$total
    )
  }
  exact <- 1 - exp(-lam * 1.5)
  expect_equal(run(96), exact, tolerance = 1e-2)
  expect_lt(abs(run(96) - exact), abs(run(8) - exact))
  expect_stored(r, "edge-events", "duration_survival")
  expect_stored(
    list(cashflows = list(total = run(8))),
    "edge-events",
    "duration_arrivals_8",
    parts = "cashflows"
  )
  expect_stored(
    list(cashflows = list(total = run(96))),
    "edge-events",
    "duration_arrivals_96",
    parts = "cashflows"
  )
})
