# Models whose complete output is pinned by test-golden.R.
#
# Each case is a function returning a solve_model() result. Together they
# cover the solver's features:
#   - state rates, transition lumps, scheduled and duration events;
#   - shared cores and every view type;
#   - mixtures, per-individual starts and starting durations;
#   - grouped intensities and derived fields at all three scopes;
#   - every duration limit and the full density output;
#   - a five-state cycle with table mortality and step, log and floor terms;
#   - grouped, select and step rate tables read inside and outside their knots;
#   - event times off the grid and outside the horizon, and starting durations
#     past a duration target.
#
# The stored results (tests/testthat/golden/*.rds) were checked against an
# independent implementation when they were written. Case names match the names
# used for that check.

golden_cases <- function() {
  ss <- ss_id()
  list(
    basic = function() {
      solve_model(
        model_id(),
        "healthy",
        horizon = 5,
        steps_per_unit = 12,
        record_interval = 0.25,
        data = portfolio,
        cashflows = basic_cf(),
        views = basic_views(),
        threads = 2
      )
    },
    initial_mix = function() {
      solve_model(
        model_id(),
        mix_initial(),
        horizon = 4,
        steps_per_unit = 8,
        record_interval = 0.25,
        data = portfolio,
        probability = prob_components(),
        cashflows = basic_cf(),
        views = basic_views(),
        threads = 2
      )
    },
    per_individual = function() {
      init <- initial_per_individual(
        c("healthy", "disabled", "disabled", "healthy"),
        duration = c(0, 0.5, 1, 0.2)
      )
      solve_model(
        model_id(),
        init,
        horizon = 3,
        steps_per_unit = 12,
        record_interval = 1 / 3,
        data = portfolio,
        cashflows = basic_cf(),
        views = basic_views(),
        threads = 2
      )
    },
    events_cores = function() {
      solve_model(
        model_id(),
        mix_events_initial(),
        horizon = 4,
        steps_per_unit = 12,
        record_interval = 0.5,
        data = portfolio,
        probability = prob_full(),
        cashflows = event_cf(),
        views = event_views(),
        threads = 2
      )
    },
    grouped = function() {
      model <- build_model(
        ss,
        exits = list(healthy = function(t, age) cbind(f_onset(t, age), f_mort_h(t, age))),
        groups = list(intensity_group(
          function(t, d, age) cbind(f_recov(d), f_mort_d(t, d, age)),
          c("disabled -> healthy", "disabled -> dead")
        ))
      )
      solve_model(
        model,
        "healthy",
        horizon = 5,
        steps_per_unit = 12,
        record_interval = 0.25,
        data = portfolio,
        cashflows = basic_cf(ss),
        views = basic_views(),
        threads = 2
      )
    },
    derived = function() {
      model <- build_model(
        ss,
        transitions = list(
          "healthy -> disabled" = function(attained_age) 0.0008 + exp(-9 + 0.065 * attained_age),
          "healthy -> dead" = function(mortality) mortality,
          "disabled -> healthy" = function(recovery_speed) recovery_speed,
          "disabled -> dead" = function(d, mortality) mortality * (1.5 + 2 * exp(-d))
        ),
        derived = list(
          attained_age = function(t, age) age + t,
          mortality = function(attained_age) 0.0004 + exp(-10 + 0.09 * attained_age),
          recovery_speed = function(d) 1.6 * exp(-1.2 * d) + 0.08
        )
      )
      cf <- cashflows(
        ss,
        premium = cf_state_rate(healthy = function(coverage) -0.07 * coverage),
        annuity = cf_state_rate(disabled = function(d, coverage) coverage * (d >= 0.25)),
        death = cf_transition_lump("disabled -> dead" = function(coverage) 0.5 * coverage),
        derived = list(coverage = function(attained_age, salary) {
          0.65 * salary * (attained_age < 67)
        })
      )
      solve_model(
        model,
        "healthy",
        horizon = 8,
        steps_per_unit = 12,
        record_interval = 0.5,
        data = portfolio,
        params = list(interest = 0.04, indexation = 0.015),
        cashflows = cf,
        views = list(
          raw = view_raw(),
          pv = view_total(weight = function(deflator) deflator, cumulate = TRUE)
        ),
        derived = list(deflator = function(t, interest, indexation) {
          exp((indexation - interest) * t)
        }),
        threads = 2
      )
    },
    limit_intensity = function() {
      golden_limit_case(list(duration_limits = duration_limits(intensity = 0.5)), prob_state())
    },
    limit_payment = function() {
      golden_limit_case(list(duration_limits = duration_limits(payment = 0.3)), prob_state())
    },
    limit_probability = function() {
      golden_limit_case(list(duration_limits = duration_limits(probability = 1)), prob_full())
    },
    limit_all = function() {
      golden_limit_case(
        list(duration_limits = duration_limits(intensity = 0.5, payment = 0.3, probability = 0.75)),
        prob_tail()
      )
    },
    density = function() {
      solve_model(
        model_id(),
        mix_initial(),
        horizon = 1,
        steps_per_unit = 6,
        record_interval = 1 / 6,
        data = portfolio,
        probability = prob_density(),
        threads = 2
      )
    },
    absorbing_terminal = function() {
      solve_model(
        model_abs(),
        init_abs(),
        horizon = 25,
        steps_per_unit = 12,
        data = portfolio,
        record_interval = 25,
        cashflows = cf_abs_term(),
        views = views_abs(),
        threads = 2
      )
    },
    absorbing_observed = function() {
      solve_model(
        model_abs(),
        init_abs(),
        horizon = 25,
        steps_per_unit = 12,
        data = portfolio,
        probability = prob_state(),
        record_interval = 1,
        cashflows = cf_abs_obs(),
        views = views_abs(),
        threads = 2
      )
    },
    absorbing_probability = function() {
      solve_model(
        model_abs(),
        init_abs(),
        horizon = 25,
        steps_per_unit = 12,
        data = portfolio,
        probability = prob_state(),
        record_interval = 1 / 12,
        threads = 2
      )
    },
    five_state = function() {
      solve_five(
        five_state_spec()$init,
        horizon = 6,
        steps_per_unit = 12,
        record_interval = 1 / 3,
        probability = prob_full(),
        flows = TRUE
      )
    },
    five_state_limits = function() {
      solve_five(
        five_state_spec()$init,
        horizon = 6,
        steps_per_unit = 12,
        record_interval = 1 / 3,
        probability = prob_full(),
        flows = TRUE,
        duration_limits = duration_limits(intensity = 2, payment = 1, probability = 2.5)
      )
    },
    five_state_every_step = function() {
      solve_five(
        "active",
        initial_duration = c(0, 0.4, 1.3, 2.05, 0.3, 0.7),
        horizon = 2,
        steps_per_unit = 24,
        record_interval = 1 / 24,
        flows = TRUE
      )
    },
    five_state_long = function() {
      solve_five(
        five_state_spec()$init,
        horizon = 40,
        steps_per_unit = 4,
        record_interval = 10,
        probability = prob_point_mass()
      )
    },
    rate_tables = function() {
      solve_model(
        rate_table_model(),
        mix_initial(),
        horizon = 8,
        steps_per_unit = 12,
        record_interval = 0.5,
        data = rate_table_people,
        cashflows = basic_cf(),
        views = basic_views(),
        threads = 2
      )
    },
    event_edges = function() {
      init <- initial_per_individual(
        c("disabled", "disabled", "disabled", "healthy"),
        duration = c(0, 0.6, 0.5, 0.45)
      )
      solve_model(
        model_id(),
        init,
        horizon = 4,
        steps_per_unit = 12,
        record_interval = 0.5,
        data = cbind(portfolio, ev = event_edge_times),
        cashflows = event_edge_cf(),
        views = list(raw = view_raw(), pv = view_total(weight = discount, cumulate = TRUE)),
        threads = 2
      )
    },
    absorbing_limit = function() {
      solve_model(
        model_abs(),
        init_abs(),
        horizon = 25,
        steps_per_unit = 12,
        data = portfolio,
        record_interval = 25,
        cashflows = cf_abs_term(),
        views = views_abs(),
        duration_limits = duration_limits(probability = 1.5),
        threads = 2
      )
    }
  )
}

golden_limit_case <- function(limits, prob) {
  do.call(
    solve_model,
    c(
      list(
        model = model_id(),
        initial = mix_events_initial(),
        horizon = 4,
        steps_per_unit = 12,
        record_interval = 0.5,
        data = portfolio,
        probability = prob,
        cashflows = event_cf(),
        views = event_views(),
        threads = 2
      ),
      limits
    )
  )
}

# The part of a result that is pinned: everything numeric plus the labels.
golden_payload <- function(res) {
  list(
    states = res$states,
    times = res$times,
    probability = res$probability,
    cashflows = res$cashflows
  )
}

# Five states with a cycle (disabled -> reactivated -> disabled), an age-indexed
# lookup table, indicator, floor, log, log1p and log2 terms, and payments of
# every kind. Durations restart on re-entry, so a wrong restart changes results.
five_state_spec <- function() {
  ss <- state_space(
    c("active", "disabled", "reactivated", "retired", "dead"),
    c(
      "active -> disabled",
      "active -> retired",
      "active -> dead",
      "disabled -> reactivated",
      "disabled -> dead",
      "reactivated -> disabled",
      "reactivated -> retired",
      "reactivated -> dead",
      "retired -> dead"
    )
  )
  table_mort <- function(t, age, sex, q_tab) sm_lookup(q_tab, age + t) * (1 + 0.2 * sex)
  retire <- function(t, age) 0.25 * (age + t >= 62)
  model <- build_model(
    ss,
    transitions = list(
      "active -> disabled" = function(t, d, age) {
        0.002 * exp(0.05 * (age + t - 30)) * (1 + 0.3 * log1p(d))
      },
      "active -> retired" = retire,
      "active -> dead" = table_mort,
      "disabled -> reactivated" = function(d) {
        (0.9 * exp(-0.8 * d) + 0.02) * ifelse(d < 3, 1, 0.25)
      },
      "disabled -> dead" = function(t, d, age, sex, q_tab) {
        table_mort(t, age, sex, q_tab) * (1 + 2 * exp(-d)) + 0.01 * log(1 + d) / (1 + d)
      },
      "reactivated -> disabled" = function(d) 0.15 * exp(-0.5 * d) * (1 + 0.1 * floor(d)),
      "reactivated -> retired" = retire,
      "reactivated -> dead" = function(t, age, sex, q_tab) 1.1 * table_mort(t, age, sex, q_tab),
      "retired -> dead" = function(t, d, age, sex, q_tab) {
        table_mort(t, age, sex, q_tab) * (1 + 0.05 * log2(1 + d))
      }
    )
  )
  flows <- cashflows(
    ss,
    premium = cf_state_rate(
      active = function(salary) -0.04 * salary,
      reactivated = function(salary) -0.02 * salary
    ),
    benefit = cf_state_rate(disabled = function(t, d, salary) {
      (d >= 0.25) * 0.6 * salary * (1 + 0.02 * t)
    }),
    pension = cf_state_rate(retired = function(d, salary) 0.4 * salary * exp(-0.01 * d)),
    death = cf_transition_lump(
      "active -> dead" = function(salary) 1.5 * salary,
      "disabled -> dead" = function(d, salary) salary * (1 + floor(d)),
      "reactivated -> dead" = function(salary) 1.5 * salary
    ),
    lumpsum = cf_scheduled_event(
      when = function(age) pmax(60 - age, 0.5),
      active = 10000,
      reactivated = 8000
    ),
    anniversary = cf_duration_event(at = list(disabled = 1), disabled = 2500)
  )
  disc <- function(t) exp(-0.03 * t)
  views <- list(
    raw = view_raw(),
    by_state = view_by_state(cumulate = TRUE),
    by_kind = view_by_kind(),
    pv = view_total(weight = disc, cumulate = TRUE),
    living = view_group(c("benefit", "pension"), weight = disc)
  )
  init <- initial_distribution(list(
    active = list(mass = c(1, 0.6, 0.25, 1, 0, 0.5), duration = c(0, 0.4, 1.3, 2.05, 0, 0.7)),
    disabled = list(mass = c(0, 0.4, 0.75, 0, 1, 0.5), duration = c(0, 0.1, 0.4, 0, 2.05, 0.15))
  ))
  people <- data.frame(
    age = c(28, 41.5, 58.3, 63.2, 47, 36.8),
    sex = c(0, 1, 0, 1, 1, 0),
    salary = c(320000, 410000, 505000, 610000, 450000, 380000)
  )
  list(
    model = model,
    flows = flows,
    views = views,
    init = init,
    people = people,
    params = list(q_tab = 0.0002 * exp(0.085 * 0:120))
  )
}

solve_five <- function(initial, ..., flows = FALSE) {
  spec <- five_state_spec()
  extra <- if (flows) list(cashflows = spec$flows, views = spec$views) else list()
  do.call(
    solve_model,
    c(
      list(spec$model, initial, data = spec$people, params = spec$params, threads = 2),
      list(...),
      extra
    )
  )
}

# Rate tables: a grouped attained-age table, a select table in attained age
# and years since onset, and a right-continuous step table in duration. Ages
# 15 and 95 read the tables below and above their knots.
rate_table_people <- data.frame(
  age = c(15, 42, 67, 95),
  sex = c(0, 1, 0, 1),
  salary = c(400000, 500000, 600000, 450000)
)

rate_table_model <- function() {
  ages <- seq(20, 100, by = 5)
  base <- 0.0003 + 0.000025 * exp(0.096 * ages)
  by_sex <- sm_table(
    data.frame(
      attained = rep(ages, 2),
      sex = rep(c(0, 1), each = length(ages)),
      rate = c(base, 1.3 * base)
    ),
    value = "rate",
    t = "attained",
    by = "sex",
    t_offset = "age"
  )
  grid <- expand.grid(attained = ages, years = c(0, 1, 2, 5, 10))
  grid$rate <- (0.0003 + 0.000025 * exp(0.096 * grid$attained)) * (1.8 + 2.2 * exp(-grid$years))
  select <- sm_table(grid, value = "rate", t = "attained", d = "years", t_offset = "age")
  step <- sm_table(
    data.frame(d = c(0, 0.5, 1, 2), rate = c(0.9, 0.6, 0.3, 0.1)),
    value = "rate",
    d = "d",
    method = "constant"
  )
  build_model(
    ss_id(),
    transitions = list(
      "healthy -> disabled" = f_onset,
      "healthy -> dead" = by_sex,
      "disabled -> healthy" = step,
      "disabled -> dead" = select
    )
  )
}

# Scheduled times before the start, on a grid point, half a step after one and
# at the horizon (4); duration targets reached before, at and after the start.
event_edge_times <- c(-0.5, 1, 1 + 1 / 24, 4)

event_edge_cf <- function() {
  cashflows(
    ss_id(),
    premium = cf_state_rate(healthy = function(salary) -0.05 * salary),
    review = cf_scheduled_event(
      when = function(ev) ev,
      healthy = function(t, d) 1000 + 50 * t + 10 * d,
      disabled = 400
    ),
    milestone = cf_duration_event(
      at = list(disabled = 0.5, healthy = 1),
      disabled = function(t) 2000 + 100 * t,
      healthy = 300
    )
  )
}
