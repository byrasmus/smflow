# Shared test models.

ss_id <- function() {
  state_space(
    c("healthy", "disabled", "dead"),
    c("healthy -> disabled", "healthy -> dead", "disabled -> healthy", "disabled -> dead")
  )
}

f_onset <- function(t, age) 0.004 * exp(0.06 * (age + t - 20))
f_mort_h <- function(t, age) 0.0005 * exp(0.09 * (age + t - 20))
f_recov <- function(d) 0.8 * exp(-0.7 * d) + 0.05
f_mort_d <- function(t, d, age) 0.002 * exp(0.08 * (age + t - 20)) * (1 + 0.5 * exp(-d))

model_id <- function(ss = ss_id()) {
  build_model(
    ss,
    transitions = list(
      "healthy -> disabled" = f_onset,
      "healthy -> dead" = f_mort_h,
      "disabled -> healthy" = f_recov,
      "disabled -> dead" = f_mort_d
    )
  )
}

portfolio <- data.frame(age = c(30, 45, 60, 52), salary = c(400000, 500000, 600000, 450000))

basic_cf <- function(ss = ss_id()) {
  death <- function(salary) 2 * salary
  cashflows(
    ss,
    premium = cf_state_rate(healthy = function(salary) -0.05 * salary),
    annuity = cf_state_rate(disabled = function(d, salary) ifelse(d >= 0.25, 0.6 * salary, 0)),
    death = cf_transition_lump("healthy -> dead" = death, "disabled -> dead" = death)
  )
}

discount <- function(t) exp(-0.02 * t)

basic_views <- function() {
  list(
    raw = view_raw(),
    pv = view_total(weight = discount, cumulate = TRUE),
    by_state = view_by_state(),
    by_kind = view_by_kind(cumulate = TRUE),
    benefits = view_group(c("annuity", "death"), weight = discount)
  )
}

mix_initial <- function() {
  initial_distribution(list(
    healthy = list(mass = c(0.7, 1.0, 0.2, 0.5), duration = c(0.0, 0.3, 1.1, 0.05)),
    disabled = list(mass = c(0.3, 0.0, 0.8, 0.5), duration = c(0.4, 0.0, 2.0, 0.25))
  ))
}

mix_events_initial <- function() {
  initial_distribution(list(
    healthy = list(mass = c(0.7, 1.0, 0.2, 0.5), duration = c(0.0, 0.3, 1.1, 0.05)),
    disabled = list(mass = c(0.3, 0.0, 0.8, 0.5), duration = c(0.1, 0.0, 0.25, 0.5))
  ))
}

event_cf <- function(ss = ss_id()) {
  dur_pay <- function(t) 1000 * (1 + t)
  cashflows(
    ss,
    premium = cf_state_rate(healthy = cf_scaled("unit", weight = function(salary) -0.05 * salary)),
    annuity = cf_state_rate(disabled = cf_scaled("elig", weight = function(salary) 0.6 * salary)),
    death = cf_transition_lump(
      "healthy -> dead" = cf_scaled("unit", weight = function(salary) 2 * salary),
      "disabled -> dead" = cf_scaled("unit", weight = 3)
    ),
    bonus = cf_scheduled_event(
      when = function(age) (age - 28) / 10,
      healthy = function(t, d) 5000 + 100 * t + 10 * d,
      disabled = cf_scaled("elig", weight = 777)
    ),
    waiting = cf_duration_event(
      at = list(disabled = 0.25, healthy = function(age) age / 40),
      disabled = dur_pay,
      healthy = dur_pay
    ),
    cores = list(unit = 1, elig = function(d) as.numeric(d >= 0.25))
  )
}

event_views <- function() {
  list(
    raw = view_raw(),
    by_kind = view_by_kind(),
    by_state = view_by_state(cumulate = TRUE),
    pv = view_total(weight = discount, cumulate = TRUE)
  )
}

# Compare nested numeric results with an absolute floor and a relative bound per element.
expect_tree_equal <- function(
  actual,
  expected,
  tol = 1e-9,
  path = "",
  check_labels = FALSE,
  abs_tol = tol
) {
  if (is.list(expected)) {
    actual_names <- names(actual)
    expected_names <- names(expected)
    if (check_labels) {
      same_names <- identical(actual_names, expected_names)
    } else {
      same_names <- setequal(actual_names, expected_names) && anyDuplicated(actual_names) == 0L
    }
    same_tree <- is.list(actual) && length(actual) == length(expected) && same_names
    expect_true(same_tree, info = paste(path, "list structure and names"))
    if (!same_tree) {
      return(invisible())
    }
    for (i in seq_along(expected)) {
      key <- if (is.null(expected_names) || check_labels) i else expected_names[[i]]
      label <- if (is.null(expected_names)) i else expected_names[[i]]
      expect_tree_equal(
        actual[[key]],
        expected[[i]],
        tol,
        paste0(path, "$", label),
        check_labels,
        abs_tol
      )
    }
    return(invisible())
  }
  if (check_labels) {
    expect_identical(names(actual), names(expected), info = path)
    expect_identical(dimnames(actual), dimnames(expected), info = path)
  }
  a <- as.numeric(actual)
  e <- as.numeric(expected)
  same_shape <- length(a) == length(e) &&
    identical(dim(actual) %||% length(a), dim(expected) %||% length(e))
  expect_true(same_shape, info = paste(path, "array shape"))
  if (same_shape) {
    limit <- abs_tol + tol * abs(e)
    bad <- which(!is.finite(a) | !is.finite(e) | abs(a - e) > limit)
    i <- bad[1L]
    expect_true(
      !length(bad),
      info = sprintf(
        "%s element %d: got %.17g, expected %.17g (tolerance %.3g)",
        path,
        i,
        a[i],
        e[i],
        limit[i]
      )
    )
  }
}

expect_comparison_failure <- function(expr, message) {
  failure <- tryCatch(
    {
      force(expr)
      ""
    },
    expectation_failure = conditionMessage
  )
  expect_match(failure, message, fixed = TRUE)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

# Is there a C++ toolchain for sm_cpp() and sm_r() functions?
has_compiler <- function() {
  nzchar(Sys.which("g++")) ||
    nzchar(Sys.which("clang++")) ||
    nzchar(Sys.getenv("RTOOLS44_HOME")) ||
    nzchar(Sys.getenv("RTOOLS45_HOME"))
}

# Active, disabled and dead: disabled lives can recover, death is absorbing.
# The intensities are Makeham-Gompertz laws with a select effect in duration
# that wears off faster at higher ages, so no function separates in d.
# Disabled lives die at a multiple of the active mortality: one hazard, used
# twice.
ss_abs <- function() {
  state_space(
    c("active", "disabled", "dead"),
    c("active -> disabled", "active -> dead", "disabled -> active", "disabled -> dead")
  )
}

abs_mortality <- function(factor) {
  function(t, d, age) {
    select <- exp(-d * (1 + 0.02 * (age + t)))
    factor * (0.0005 + exp(-10.2 + 0.092 * (age + t)) * (1 + 0.6 * select))
  }
}

model_abs <- function(ss = ss_abs()) {
  build_model(
    ss,
    transitions = list(
      "active -> disabled" = function(t, d, age) {
        select <- exp(-d * (0.4 + 0.012 * (age + t)))
        0.0006 + exp(-9.3 + 0.07 * (age + t)) * (1 + 0.3 * select)
      },
      "active -> dead" = abs_mortality(1),
      "disabled -> active" = function(t, d, age) {
        0.7 * exp(-d * (0.5 + 0.01 * (age + t))) + 0.03 / (1 + exp(0.08 * (age + t - 60)))
      },
      "disabled -> dead" = abs_mortality(3)
    )
  )
}

init_abs <- function() {
  initial_distribution(list(
    active = list(mass = 0.85, duration = 0.5),
    disabled = list(mass = 0.15, duration = 0.75)
  ))
}

abs_sum_at_risk <- function(d, age) {
  2 + 0.01 * (70 - age) - 0.7 * exp(-d * (0.2 + 0.004 * age))
}

cf_abs_term <- function(ss = ss_abs()) {
  cashflows(
    ss,
    annuity = cf_state_rate(disabled = abs_sum_at_risk),
    death = cf_transition_lump(
      "active -> dead" = abs_sum_at_risk,
      "disabled -> dead" = abs_sum_at_risk
    )
  )
}

# Adds an annuity to survivors, which depends on the time since death and so
# keeps the duration grid of the absorbing state.
cf_abs_obs <- function(ss = ss_abs()) {
  cashflows(
    ss,
    annuity = cf_state_rate(disabled = abs_sum_at_risk),
    survivor = cf_state_rate(dead = function(d, age) 0.4 * exp(-d * (0.15 + 0.002 * age))),
    death = cf_transition_lump(
      "active -> dead" = abs_sum_at_risk,
      "disabled -> dead" = abs_sum_at_risk
    )
  )
}

views_abs <- function() {
  list(pv = view_total(cumulate = TRUE, weight = function(t) exp(-0.045 * t)))
}

# Hints about sm_r() fall-backs become errors, so a test sees when the
# compiled function was not used; other hints are ignored. Add "N02" to
# `keys` where no part may run in R, not even a part of one input.
no_r_fallback <- function(env = parent.frame(), keys = c("N04", "N05", "N12", "N15", "N16")) {
  withr::local_options(smflow.hints = TRUE, .local_envir = env)
  testthat::local_mocked_bindings(
    sm_hint = function(key, ...) if (key %in% keys) stop("sm_r() fell back: ", ...),
    .package = "smflow",
    .env = env
  )
}
