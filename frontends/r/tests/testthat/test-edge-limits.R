# What duration_limits() promises for intensities, payments and recorded
# densities, in an illness model with recovery.

illness_model <- function(rate) {
  ss <- state_space(
    c("healthy", "ill", "dead"),
    c("healthy -> ill", "ill -> healthy", "ill -> dead")
  )
  moves <- list("healthy -> ill" = rate, "ill -> healthy" = rate, "ill -> dead" = rate)
  list(ss = ss, model = build_model(ss, transitions = moves))
}

hazard <- function(t, d, x) {
  0.15 + 0.03 * x * (1 - exp(-d)) + 0.004 * t + 0.02 * cos(2 * d)
}
payment <- function(t, d, x) 2 + 3 * hazard(t, d, x)

run_illness <- function(rate, pay, ..., event = FALSE) {
  im <- illness_model(rate)
  parts <- list(
    benefit = cf_state_rate(healthy = pay, ill = pay),
    onset = cf_transition_lump("healthy -> ill" = pay, "ill -> healthy" = pay)
  )
  if (event) {
    # one target below the payment cutoff and one above it
    parts$milestone <- cf_duration_event(
      at = list(healthy = 0.5, ill = 2),
      healthy = pay,
      ill = pay
    )
  }
  cf <- do.call(cashflows, c(list(im$ss), parts))
  solve_model(
    im$model,
    "healthy",
    horizon = 5,
    steps_per_unit = 8,
    data = data.frame(x = c(0.2, 1, 1.8)),
    record_interval = 0.5,
    cashflows = cf,
    views = list(total = view_total(cumulate = TRUE), stream = view_total()),
    ...
  )
}

test_that("an intensity or payment cutoff equals capping the duration argument by hand", {
  limited <- run_illness(
    hazard,
    payment,
    duration_limits = duration_limits(intensity = 1.7, payment = 0.9),
    event = TRUE
  )
  by_hand <- run_illness(
    function(t, d, x) hazard(t, pmin(d, 1.7), x),
    function(t, d, x) payment(t, pmin(d, 0.9), x),
    event = TRUE
  )
  expect_equal(limited$probability, by_hand$probability, tolerance = 1e-13)
  expect_equal(limited$cashflows, by_hand$cashflows, tolerance = 1e-13)
  expect_stored(limited, "edge-limits", "clamp")
})

test_that("cutoffs that no duration reaches leave every output unchanged", {
  plain <- run_illness(hazard, payment)
  wide <- run_illness(
    hazard,
    payment,
    duration_limits = duration_limits(intensity = 1e9, payment = 40, probability = 5)
  )
  expect_equal(wide$probability, plain$probability, tolerance = 1e-14)
  expect_equal(wide$cashflows, plain$cashflows, tolerance = 1e-14)
  expect_stored(plain, "edge-limits", "none")
})

test_that("a density cutoff moves older mass into the tail without losing any", {
  r <- run_illness(
    hazard,
    payment,
    duration_limits = duration_limits(probability = 1.25),
    probability = prob_full()
  )
  p <- r$probability
  total <- apply(p$density, c(1, 2), sum) + apply(p$tail$mass, c(1, 2), sum) + p$point_mass$healthy
  expect_equal(total, matrix(1, 11, 3), tolerance = 1e-13, ignore_attr = TRUE)
  expect_true(all(p$tail$duration == 1.25))
  # 1.25 years of eight steps, and the cell at the cutoff
  expect_equal(dim(p$density)[4], 11L)
  expect_stored(r, "edge-limits", "density")
})

test_that("a density cutoff shorter than one step keeps a single cell", {
  r <- run_illness(
    hazard,
    payment,
    duration_limits = duration_limits(probability = 0.05),
    probability = prob_full()
  )
  expect_equal(dim(r$probability$density)[4], 1L)
  expect_true(all(is.finite(unlist(r$cashflows))))
  occupancy <- solve_model(
    illness_model(hazard)$model,
    "healthy",
    horizon = 5,
    steps_per_unit = 8,
    data = data.frame(x = 1.8),
    duration_limits = duration_limits(probability = 0.05),
    record_interval = 0.5
  )$probability
  expect_equal(rowSums(occupancy[, 1, ]), rep(1, 11), tolerance = 1e-13, ignore_attr = TRUE)
  expect_stored(r, "edge-limits", "one_cell")
  expect_stored(
    list(probability = occupancy),
    "edge-limits",
    "one_cell_occupancy",
    parts = "probability"
  )
})

test_that("holding intensities at the density cutoff makes the compressed solve exact", {
  cutoff <- 0.625
  flat_pay <- function(t, x) 4 + x
  compressed <- run_illness(
    hazard,
    flat_pay,
    duration_limits = duration_limits(intensity = cutoff, probability = cutoff)
  )
  full <- run_illness(
    hazard,
    flat_pay,
    duration_limits = duration_limits(intensity = cutoff)
  )
  expect_equal(compressed$probability, full$probability, tolerance = 1e-12)
  expect_equal(compressed$cashflows, full$cashflows, tolerance = 1e-12)
  expect_stored(compressed, "edge-limits", "exact")
})

test_that("past the density cutoff a duration event pays only the starting mass", {
  ss <- state_space(c("healthy", "disabled"), "healthy -> disabled")
  m <- build_model(ss, transitions = list("healthy -> disabled" = 0.8))
  cf <- cashflows(ss, bonus = cf_duration_event(at = list(disabled = 1.5), disabled = 1))
  start <- initial_distribution(list(
    healthy = list(mass = 0.7, duration = 0),
    disabled = list(mass = 0.3, duration = 0.75)
  ))
  r <- solve_model(
    m,
    start,
    horizon = 3,
    steps_per_unit = 8,
    cashflows = cf,
    duration_limits = duration_limits(probability = 0.75),
    views = list(total = view_total(cumulate = TRUE))
  )
  # the starting mass in "disabled" reaches 1.5; densities above 0.75 are omitted
  expect_equal(unname(r$cashflows$total), 0.3, tolerance = 1e-14)
  expect_stored(r, "edge-limits", "event_past_cutoff")
})
