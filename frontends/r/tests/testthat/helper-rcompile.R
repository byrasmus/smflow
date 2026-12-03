# sm_r(): R functions translated to C++ and compiled for the solve
# (R/rcompile.R). The crosscheck against the same R functions in every
# context they are used in is in test-engine.R.

rc_code <- function(f) smflow:::r_translate(f, emit_code = TRUE)$code

# A model with `intensity` on disabled -> dead and `payment` as a state rate
# and a lump on the same transition.
rc_solve <- function(intensity, payment = function(salary) 2 * salary, params = list(), ...) {
  ss <- ss_id()
  m <- build_model(
    ss,
    transitions = list(
      "healthy -> disabled" = f_onset,
      "healthy -> dead" = f_mort_h,
      "disabled -> healthy" = f_recov,
      "disabled -> dead" = intensity
    )
  )
  cf <- cashflows(
    ss,
    rate = cf_state_rate(disabled = payment),
    lump = cf_transition_lump("disabled -> dead" = payment)
  )
  solve_model(
    m,
    mix_initial(),
    4,
    12,
    data = portfolio,
    params = params,
    record_interval = 0.5,
    cashflows = cf,
    ...
  )
}

expect_same_solve <- function(out, ref, tol = 1e-12) {
  expect_tree_equal(out$probability, ref$probability, tol = tol)
  expect_tree_equal(out$cashflows, ref$cashflows, tol = tol)
}
