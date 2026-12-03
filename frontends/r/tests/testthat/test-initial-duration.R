test_that("initial_duration binds into functions, derived fields, prepared and portfolios", {
  # 1. Hierarchical shift identity: starting at initial_duration = d0 with mu(t, d)
  #    matches starting at 0 with mu(t, d + d0) passed via data.
  ss_h <- state_space(c("disabled", "dead"), "disabled -> dead")
  d0_vec <- c(0, 1.5, 5.0)
  m_direct <- build_model(
    ss_h,
    transitions = list("disabled -> dead" = function(t, d) 0.02 + 0.01 * t + 0.05 * exp(-0.4 * d))
  )
  m_shifted <- build_model(
    ss_h,
    transitions = list(
      "disabled -> dead" = function(t, d, d0) 0.02 + 0.01 * t + 0.05 * exp(-0.4 * (d + d0))
    )
  )
  cf_h <- cashflows(ss_h, ben = cf_state_rate(disabled = function(d) 100 / (1 + 0.2 * d)))
  cf_h_shift <- cashflows(
    ss_h,
    ben = cf_state_rate(disabled = function(d, d0) 100 / (1 + 0.2 * (d + d0)))
  )
  r_direct <- solve_model(
    m_direct,
    "disabled",
    3,
    6,
    initial_duration = d0_vec,
    cashflows = cf_h,
    record_interval = 1,
    threads = 1L
  )
  r_shift <- solve_model(
    m_shifted,
    "disabled",
    3,
    6,
    data = data.frame(d0 = d0_vec),
    cashflows = cf_h_shift,
    record_interval = 1,
    threads = 1L
  )
  expect_equal(r_direct$probability, r_shift$probability, tolerance = 1e-12)
  expect_equal(r_direct$cashflows$raw$ben, r_shift$cashflows$raw$ben, tolerance = 1e-12)

  # 2. Cyclic model reading `initial_duration` directly in intensities, derived fields, and payments
  ss_c <- state_space(
    c("active", "disabled", "dead"),
    c("active -> disabled", "disabled -> active", "disabled -> dead", "active -> dead")
  )
  m_c <- build_model(
    ss_c,
    transitions = list(
      "active -> disabled" = function(t, age, start_scale) 0.02 * start_scale * (1 + 0.01 * age),
      "disabled -> active" = function(d, initial_duration) {
        0.25 * exp(-0.5 * d) / (1 + 0.1 * initial_duration)
      },
      "disabled -> dead" = 0.03,
      "active -> dead" = 0.005
    ),
    derived = list(start_scale = function(initial_duration) 1 + 0.05 * initial_duration)
  )
  cf_c <- cashflows(
    ss_c,
    ben = cf_state_rate(disabled = function(initial_duration) 100 + 10 * initial_duration)
  )
  df_c <- data.frame(age = c(35, 45, 55))
  r_c <- solve_model(
    m_c,
    "active",
    2,
    6,
    data = df_c,
    initial_duration = d0_vec,
    cashflows = cf_c,
    views = list(pv = view_total(cumulate = TRUE)),
    threads = 1L
  )
  # Cross-check against explicit column `d0`
  m_ref <- build_model(
    ss_c,
    transitions = list(
      "active -> disabled" = function(t, age, start_scale) 0.02 * start_scale * (1 + 0.01 * age),
      "disabled -> active" = function(d, d0) 0.25 * exp(-0.5 * d) / (1 + 0.1 * d0),
      "disabled -> dead" = 0.03,
      "active -> dead" = 0.005
    ),
    derived = list(start_scale = function(d0) 1 + 0.05 * d0)
  )
  cf_ref <- cashflows(ss_c, ben = cf_state_rate(disabled = function(d0) 100 + 10 * d0))
  r_ref <- solve_model(
    m_ref,
    "active",
    2,
    6,
    data = data.frame(age = c(35, 45, 55), d0 = d0_vec),
    initial_duration = d0_vec,
    cashflows = cf_ref,
    views = list(pv = view_total(cumulate = TRUE)),
    threads = 1L
  )
  expect_equal(r_c$probability, r_ref$probability, tolerance = 1e-12)
  expect_equal(r_c$cashflows$pv, r_ref$cashflows$pv, tolerance = 1e-12)

  # 3. sm_prepare() binds fresh per-individual initial_duration on each call
  prep <- sm_prepare(
    m_c,
    "active",
    2,
    6,
    data = df_c,
    initial_duration = 0,
    cashflows = cf_c,
    views = list(pv = view_total(cumulate = TRUE)),
    threads = 1L
  )
  r_prep <- solve_model(prep, data = df_c, initial_duration = d0_vec)
  expect_equal(r_prep$probability, r_ref$probability, tolerance = 1e-12)
  expect_equal(r_prep$cashflows$pv, r_ref$cashflows$pv, tolerance = 1e-12)

  # 4. Portfolio planner (vector horizon) and aggregate = TRUE
  r_port <- solve_model(
    m_c,
    c("active", "disabled", "active"),
    horizon = c(1, 2, 2),
    steps_per_unit = 6,
    data = df_c,
    initial_duration = d0_vec,
    cashflows = cf_c,
    views = list(pv = view_total(cumulate = TRUE)),
    threads = 1L
  )
  r_port_ref <- solve_model(
    m_ref,
    c("active", "disabled", "active"),
    horizon = c(1, 2, 2),
    steps_per_unit = 6,
    data = data.frame(age = c(35, 45, 55), d0 = d0_vec),
    initial_duration = d0_vec,
    cashflows = cf_ref,
    views = list(pv = view_total(cumulate = TRUE)),
    threads = 1L
  )
  expect_equal(r_port$cashflows$pv, r_port_ref$cashflows$pv, tolerance = 1e-12)

  r_agg <- solve_model(
    m_c,
    "active",
    2,
    6,
    data = df_c[c(1L, 1L, 2L), , drop = FALSE],
    initial_duration = c(1.5, 1.5, 5.0),
    cashflows = cf_c,
    views = list(pv = view_total(cumulate = TRUE)),
    aggregate = TRUE,
    threads = 1L
  )
  r_agg_ref <- solve_model(
    m_c,
    "active",
    2,
    6,
    data = df_c[c(1L, 1L, 2L), , drop = FALSE],
    initial_duration = c(1.5, 1.5, 5.0),
    cashflows = cf_c,
    views = list(pv = view_total(cumulate = TRUE)),
    threads = 1L
  )
  expect_equal(r_agg$cashflows$pv, sum(r_agg_ref$cashflows$pv), tolerance = 1e-12)

  # 5. Multi-state mixture with differing starting durations rejects binding clearly
  mix_diff <- initial_distribution(list(
    active = list(mass = 0.5, duration = 0),
    disabled = list(mass = 0.5, duration = 2)
  ))
  expect_error(
    solve_model(m_c, mix_diff, 2, 6, data = df_c[1L, , drop = FALSE], threads = 1L),
    "multi-state initial_distribution"
  )
  # Equal durations across states in a mixture are unambiguous
  mix_eq <- initial_distribution(list(
    active = list(mass = 0.5, duration = 2),
    disabled = list(mass = 0.5, duration = 2)
  ))
  expect_no_error(solve_model(m_c, mix_eq, 2, 6, data = df_c[1L, , drop = FALSE], threads = 1L))
})
