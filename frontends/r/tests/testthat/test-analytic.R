test_that("one constant exit rate gives exponential survival", {
  ss <- state_space(c("alive", "dead"), "alive -> dead")
  m <- build_model(ss, transitions = list("alive -> dead" = 0.18))
  r <- solve_model(m, "alive", horizon = 8, steps_per_unit = 8, record_interval = 0.5, threads = 1)
  expect_equal(
    r$probability[, 1, "alive"],
    exp(-0.18 * r$times),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
  expect_equal(rowSums(r$probability[, 1, ]), rep(1, 17), tolerance = 1e-14, ignore_attr = TRUE)
  expect_stored(r, "analytic", "constant_exit")
})

test_that("three states with constant rates match their closed form", {
  onset <- 0.9
  death <- 0.35
  death_ill <- 0.12
  ss <- state_space(
    c("healthy", "ill", "dead"),
    c("healthy -> ill", "healthy -> dead", "ill -> dead")
  )
  m <- build_model(
    ss,
    transitions = list(
      "healthy -> ill" = onset,
      "healthy -> dead" = death,
      "ill -> dead" = death_ill
    )
  )
  r <- solve_model(m, "healthy", horizon = 6, steps_per_unit = 48, record_interval = 1, threads = 1)
  tt <- r$times
  healthy <- exp(-(onset + death) * tt)
  ill <- onset * (healthy - exp(-death_ill * tt)) / (death_ill - onset - death)
  expect_equal(r$probability[, 1, "healthy"], healthy, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(r$probability[, 1, "ill"], ill, tolerance = 1e-5, ignore_attr = TRUE)
  expect_equal(r$probability[, 1, "dead"], 1 - healthy - ill, tolerance = 1e-5, ignore_attr = TRUE)
  expect_stored(r, "analytic", "three_states")
})

test_that("halving the step quarters the error when an intensity depends on duration", {
  ss <- state_space(c("healthy", "ill", "dead"), c("healthy -> ill", "ill -> dead"))
  m <- build_model(
    ss,
    transitions = list("healthy -> ill" = 0.7, "ill -> dead" = function(d) 0.15 + 0.6 * d)
  )
  exact <- stats::integrate(
    function(s) 0.7 * exp(-0.7 * s) * exp(-(0.15 * (2 - s) + 0.3 * (2 - s)^2)),
    0,
    2,
    rel.tol = 1e-13
  )$value
  error <- sapply(c(32, 64, 128), function(spu) {
    solve_model(m, "healthy", 2, spu, record_interval = 1, threads = 1)$probability[3, 1, "ill"] -
      exact
  })
  orders <- log2(abs(error[-3] / error[-1]))
  expect_true(all(orders > 1.6))
  expect_lt(abs(error[3]), 1e-6)
  fine <- solve_model(m, "healthy", 2, 32, record_interval = 1, threads = 1)
  expect_stored(fine, "analytic", "duration_hazard")
})

test_that("probabilities stay non-negative and sum to one", {
  r <- solve_model(
    model_id(),
    mix_initial(),
    horizon = 5,
    steps_per_unit = 12,
    record_interval = 0.5,
    data = portfolio,
    threads = 2
  )
  expect_true(all(r$probability >= 0))
  expect_equal(
    apply(r$probability, c(1, 2), sum),
    matrix(1, 11, 4),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
  expect_stored(r, "analytic", "mixed_start")
})

test_that("results do not depend on batch size or threads", {
  pf <- portfolio[rep(1:4, 5), ]
  pf$age <- pf$age + seq_len(nrow(pf)) / 10
  init <- initial_distribution(list(
    healthy = list(mass = rep(c(0.7, 1.0, 0.2, 0.5), 5), duration = rep(c(0, 0.3, 1.1, 0.05), 5)),
    disabled = list(mass = rep(c(0.3, 0.0, 0.8, 0.5), 5), duration = rep(c(0.1, 0, 0.25, 0.5), 5))
  ))
  run <- function(...) {
    solve_model(
      model_id(),
      init,
      horizon = 3,
      steps_per_unit = 6,
      record_interval = 0.5,
      data = pf,
      cashflows = event_cf(),
      views = event_views(),
      ...
    )
  }
  ref <- run(batch_size = 100, threads = 1)
  for (args in list(list(batch_size = 7, threads = 2), list(batch_size = 1, threads = 1))) {
    r <- do.call(run, args)
    expect_equal(r$probability, ref$probability, tolerance = 1e-13)
    expect_equal(r$cashflows, ref$cashflows, tolerance = 1e-13)
  }
  expect_stored(ref, "analytic", "twenty_individuals")
})

test_that("separable combinators equal the equivalent closures", {
  ss <- ss_id()
  closure <- build_model(
    ss,
    transitions = list(
      "healthy -> disabled" = function(t, age) exp(-7 + 0.05 * (age + t)),
      "healthy -> dead" = function(t, d, age) 0.001 * exp(0.05 * (age + t)) * (1 + 0.2 * d) + 0.001,
      "disabled -> healthy" = f_recov,
      "disabled -> dead" = f_mort_d
    )
  )
  combo <- build_model(
    ss,
    transitions = list(
      "healthy -> disabled" = sm_loglinear(-7, function(t, age) 0.05 * (age + t)),
      "healthy -> dead" = sm_sum(
        sm_product(0.001, function(t, age) exp(0.05 * (age + t)), function(d) 1 + 0.2 * d),
        0.001
      ),
      "disabled -> healthy" = f_recov,
      "disabled -> dead" = sm_product(
        function(t, age) 0.002 * exp(0.08 * (age + t - 20)),
        function(d) 1 + 0.5 * exp(-d)
      )
    )
  )
  a <- solve_model(
    closure,
    "healthy",
    4,
    12,
    record_interval = 0.5,
    data = portfolio,
    cashflows = basic_cf(ss),
    views = basic_views(),
    threads = 2
  )
  b <- solve_model(
    combo,
    "healthy",
    4,
    12,
    record_interval = 0.5,
    data = portfolio,
    cashflows = basic_cf(ss),
    views = basic_views(),
    threads = 2
  )
  expect_equal(b$probability, a$probability, tolerance = 1e-12)
  expect_equal(b$cashflows, a$cashflows, tolerance = 1e-12)
  expect_stored(a, "analytic", "separable")
})

test_that("custom probability callbacks see the solver state", {
  cb <- function(state) sapply(state, function(s) rowSums(s$density))
  r <- solve_model(
    model_id(),
    "healthy",
    2,
    6,
    record_interval = 0.5,
    data = portfolio,
    probability = cb,
    threads = 1
  )
  ref <- solve_model(
    model_id(),
    "healthy",
    2,
    6,
    record_interval = 0.5,
    data = portfolio,
    probability = prob_density_marginal(),
    threads = 1
  )
  expect_equal(unname(r$probability), unname(ref$probability), tolerance = 1e-14)
  expect_stored(ref, "analytic", "density_marginal")
})

test_that("custom probability outputs cannot change shape between recordings", {
  ss <- state_space(c("alive", "dead"), "alive -> dead")
  model <- build_model(ss, list("alive -> dead" = 0.2))
  callback <- function(state) {
    mass <- state$alive$point_mass$value
    if (all(mass == 1)) {
      mass
    } else {
      mass[1L]
    }
  }
  expect_error(
    solve_model(model, "alive", 1, 1, data = data.frame(id = 1:2), probability = callback),
    "probability.*same shape.*recording"
  )
})

test_that("custom probability lists keep their names and accept integer leaves across batches", {
  model <- build_model(state_space("alive", NULL))
  run <- function(callback) {
    solve_model(model, initial_at("alive", c(0, 1)), 1, 1, probability = callback, batch_size = 1)
  }
  result <- run(function(state) list(mass = as.integer(state$alive$point_mass$value)))
  expect_identical(result$probability, list(mass = matrix(1, 2, 2)))

  callback <- function(state) {
    pm <- state$alive$point_mass
    if (all(pm$d0 == 0)) {
      list(at_entry = pm$value)
    } else {
      list(already_active = pm$value)
    }
  }
  expect_error(
    run(callback),
    "probability.*same list names.*batch"
  )
})

test_that("every custom probability leaf is checked even when names repeat", {
  model <- build_model(state_space("alive", NULL))
  callback <- function(state) stats::setNames(list(1, Inf), c("value", "value"))
  expect_error(
    solve_model(model, "alive", 1, 1, probability = callback),
    "non-finite values.*probability"
  )
})

test_that("as.data.frame gives a long table", {
  r <- solve_model(
    model_id(),
    "healthy",
    1,
    4,
    record_interval = 1,
    data = portfolio,
    threads = 1,
    id = c("a", "b", "c", "d")
  )
  df <- as.data.frame(r)
  expect_equal(nrow(df), 2 * 4 * 3)
  expect_equal(
    df$probability[df$time == 1 & df$id == "c" & df$state == "dead"],
    unname(r$probability[2, "c", "dead"])
  )
})

test_that("fast exp can be switched off", {
  run <- function() {
    solve_model(
      model_id(),
      "healthy",
      5,
      12,
      record_interval = 0.25,
      data = portfolio,
      cashflows = basic_cf(),
      views = basic_views(),
      threads = 1
    )
  }
  fast <- run()
  withr::local_options(smflow.fast_exp = FALSE)
  slow <- run()
  expect_tree_equal(fast$probability, slow$probability, tol = 1e-13)
  expect_tree_equal(fast$cashflows, slow$cashflows, tol = 1e-13)
})

test_that("results are identical with internal reuse switched off", {
  run <- function() {
    solve_model(
      model_id(),
      mix_events_initial(),
      3,
      12,
      record_interval = 0.5,
      data = portfolio,
      cashflows = event_cf(),
      views = event_views()
    )
  }
  a <- run()
  withr::local_options(smflow.reuse = FALSE)
  b <- run()
  expect_equal(b$probability, a$probability, tolerance = 1e-13)
  expect_equal(b$cashflows, a$cashflows, tolerance = 1e-13)
  expect_stored(a, "analytic", "events")
})

test_that("Markov states tracked as total mass match the full density", {
  ss <- state_space(c("a", "b", "c"), c("a -> b", "b -> c", "a -> c"))
  m <- build_model(
    ss,
    transitions = list(
      "a -> b" = function(t) 0.2 + 0.01 * t,
      "b -> c" = 0.3,
      "a -> c" = function(d) 0.05 + 0.1 * d
    )
  )
  cf <- cashflows(ss, r = cf_state_rate(b = 2, c = 1), l = cf_transition_lump("b -> c" = 5))
  run <- function(p) {
    solve_model(
      m,
      "a",
      5,
      12,
      record_interval = 0.5,
      probability = p,
      cashflows = cf,
      views = list(t = view_raw(cumulate = TRUE))
    )
  }
  fast <- run(prob_state()) # b and c are tracked as total mass
  # a custom callback needs the full densities, so nothing is collapsed
  occupancy <- function(state) {
    sapply(state, function(s) {
      rowSums(s$density) + if (is.null(s$point_mass)) 0 else s$point_mass$value
    })
  }
  full <- run(occupancy)
  expect_equal(as.vector(full$probability), as.vector(fast$probability), tolerance = 1e-13)
  expect_equal(full$cashflows, fast$cashflows, tolerance = 1e-13)
  expect_stored(fast, "analytic", "total_mass")
})
