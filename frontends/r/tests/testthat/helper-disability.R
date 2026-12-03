# A ten-state disability model written the way an actuary writes it in R:
# active, four illness levels, four reactivated levels and death, with
# intensities and payments that define local variables and depend on sex,
# salary, savings, municipality, occupation, age, time and duration. They
# use exp() of linear predictors, log-transformed covariates, comparisons
# such as (female == 1) as indicators and powers of indicators. Each level's
# function is made by a factory, so the numbers that differ between levels
# come from the function's environment.
#
# Every R function carries a hand-written C++ twin (attribute "cpp"): the
# same function as an expert would write it with sm_cpp(), split into the
# parts that read time, duration and individual data, with the constants of
# a level as numeric factors, so each part is computed once per step,
# duration or individual. `cpp_twin(f)` builds it (compiling on first use).
#
# Thresholds on `d` and `t` (0.3, 1, 1.1, 0.5, ages) avoid the grid points
# (2k + 1) / (2 spu) of steps_per_unit 6 and 12, where a jump would make the
# result depend on the last bit of a duration. Used by
# test-rcompile-model.R.

disability_levels <- 1:4

disability_states <- function() {
  c("active", paste0("ill_", disability_levels), paste0("reactivated_", disability_levels), "dead")
}

disability_data <- data.frame(
  age = c(32, 41, 47, 53, 58, 63),
  female = c(1L, 0L, 1L, 0L, 1L, 0L),
  salary = c(380000, 520000, 445000, 610000, 300000, 720000),
  depot = c(150000, 900000, 420000, 2600000, 80000, 1500000),
  kommune = c(101L, 147L, 461L, 751L, 851L, 101L),
  occupation = c(1L, 2L, 3L, 1L, 3L, 2L)
)

# A portfolio of `n` individuals drawn like disability_data, with whole ages.
disability_portfolio <- function(n, seed = 1) {
  withr::with_seed(
    seed,
    data.frame(
      age = sample(25:64, n, replace = TRUE),
      female = sample(0:1, n, replace = TRUE),
      salary = round(stats::rlnorm(n, log(450000), 0.35)),
      depot = round(stats::rlnorm(n, log(600000), 0.9)) + 1000,
      kommune = sample(c(101L, 147L, 461L, 751L, 851L), n, replace = TRUE),
      occupation = sample(1:3, n, replace = TRUE)
    )
  )
}

disability_params <- list(
  kommune_effect = c(1, 1.08, 0.93, 1.15, 0.97),
  trend = 0.012,
  severity = 1.3
)

# ---- hand-written C++ twins --------------------------------------------------

with_cpp <- function(f, make) {
  attr(f, "cpp") <- make
  f
}

cpp_twin <- function(f) attr(f, "cpp", exact = TRUE)()

# A number as C++ source that reads back as the same double.
cpp_number <- function(x) sprintf("%.17g", x)

cpp_area <- paste(
  "(kommune == 101) * kommune_effect_[0] + (kommune == 147) * kommune_effect_[1] +",
  "(kommune == 461) * kommune_effect_[2] + (kommune == 751) * kommune_effect_[3] +",
  "(kommune == 851) * kommune_effect_[4]"
)

# ---- intensities -------------------------------------------------------------

onset_intensity <- function(level) {
  share <- c(0.45, 0.3, 0.17, 0.08)[level]
  f <- function(t, age, female, salary, kommune, occupation, kommune_effect, trend) {
    x <- age + t
    log_income <- pmax(log(0.6), pmin(log(1.6), -0.35 * log(salary / 450000)))
    area <- (kommune == 101) *
      kommune_effect[1] +
      (kommune == 147) * kommune_effect[2] +
      (kommune == 461) * kommune_effect[3] +
      (kommune == 751) * kommune_effect[4] +
      (kommune == 851) * kommune_effect[5]
    job <- ifelse(occupation >= 3, 1.4, ifelse(occupation == 2, 1.1, 1))
    season <- 1 + 0.2 * sin(2 * pi * t)^2
    share *
      exp(-9.2 + 0.085 * x + trend * t + 0.22 * (female == 1) + log_income) *
      area *
      job *
      season
  }
  with_cpp(f, function() {
    sm_product(
      share,
      sm_cpp(
        paste(
          "const auto s = sin(6.283185307179586 * t);",
          "return exp((0.085 + trend) * t) * (1.0 + 0.2 * s * s);"
        ),
        params = "trend"
      ),
      sm_cpp(
        paste0(
          "exp(-9.2 + 0.085 * age + 0.22 * (female == 1) + ",
          "fmax(log(0.6), fmin(log(1.6), -0.35 * log(salary / 450000.0)))) * (",
          cpp_area,
          ") * (occupation >= 3 ? 1.4 : (occupation == 2 ? 1.1 : 1.0))"
        ),
        data = c("age", "female", "salary", "kommune", "occupation"),
        params = c(kommune_effect = 5)
      )
    )
  })
}

healthy_mortality <- function(loading) {
  f <- function(t, age, female, depot) {
    x <- age + t
    log_wealth <- log1p(depot / 1e6)
    exp(log(loading * 0.00022) + 0.095 * x + log(0.62) * (female == 1) - 0.08 * tanh(log_wealth))
  }
  with_cpp(f, function() {
    sm_product(
      loading * 0.00022,
      sm_cpp("exp(0.095 * t)"),
      sm_cpp(
        "exp(0.095 * age + log(0.62) * (female == 1) - 0.08 * tanh(log1p(depot / 1e6)))",
        data = c("age", "female", "depot")
      )
    )
  })
}

recovery_intensity <- function(level) {
  speed <- c(1.8, 1.2, 0.7, 0.35)[level]
  f <- function(t, d, age, salary, occupation) {
    x <- age + t
    early <- speed * exp(-1.1 * d) + 0.12 / level
    waiting <- 0.4 + 0.6 * (d >= 0.3)
    older <- pmax(0.2, 1 - 0.018 * (x - 40))
    early *
      waiting *
      older *
      exp(0.15 * log(salary / 5e5)) *
      (1.2 * (occupation == 1) + 0.9 * (occupation != 1))
  }
  with_cpp(f, function() {
    sm_product(
      sm_cpp(paste0(
        "(",
        cpp_number(speed),
        " * exp(-1.1 * d) + ",
        cpp_number(0.12 / level),
        ") * select(d >= 0.3, 1.0, 0.4)"
      )),
      sm_cpp("fmax(1.0 - 0.018 * (age + t - 40.0), 0.2)", data = "age"),
      sm_cpp(
        "pow(salary / 5e5, 0.15) * (occupation == 1 ? 1.2 : 0.9)",
        data = c("salary", "occupation")
      )
    )
  })
}

worsening_intensity <- function(level) {
  rate <- c(0.25, 0.18, 0.12)[level]
  f <- function(t, d, age, female, severity) {
    hump <- exp(log(d) + 1 - d / 1.5) / 1.5
    older <- 1 + 0.01 * pmax(0, age + t - 50)
    boost <- if (severity > 1 && rate > 0.15) severity^0.5 else 1
    rate * boost * (0.1 + 0.35 * hump) * older * (0.9 * (female == 1) + 1.05 * (female == 0))
  }
  with_cpp(f, function() {
    parts <- list(
      rate,
      sm_cpp("0.1 + 0.35 * d * exp(1.0 - d / 1.5) / 1.5"),
      sm_cpp("1.0 + 0.01 * fmax(age + t - 50.0, 0.0)", data = "age"),
      sm_cpp("female == 1 ? 0.9 : 1.05", data = "female")
    )
    if (rate > 0.15) {
      parts <- c(parts, list(sm_cpp("severity > 1 ? sqrt(severity) : 1.0", params = "severity")))
    }
    do.call(sm_product, parts)
  })
}

ill_mortality <- function(level) {
  excess <- c(0.5, 1, 2, 4)[level]
  f <- function(t, d, age, female) {
    x <- age + t
    early <- 1 + excess * exp(-0.8 * d) + 0.05 * floor(d)
    0.0004 * exp(0.088 * x) * early * 0.7^(female == 1)
  }
  with_cpp(f, function() {
    sm_product(
      0.0004,
      sm_cpp("exp(0.088 * t)"),
      sm_cpp("exp(0.088 * age) * (female == 1 ? 0.7 : 1.0)", data = c("age", "female")),
      sm_cpp(paste0("1.0 + ", cpp_number(excess), " * exp(-0.8 * d) + 0.05 * floor(d)"))
    )
  })
}

relapse_intensity <- function(level) {
  base <- c(0.3, 0.4, 0.55, 0.7)[level]
  f <- function(t, d, age, depot, kommune, kommune_effect) {
    band <- (age %/% 10) * 10
    fresh <- 0.5 * exp(-2 * d) + 0.08
    area <- ifelse(kommune == 101 | kommune == 147, kommune_effect[1], kommune_effect[3])
    buffer <- exp(-0.5 * log1p(depot / 1e6))
    cycle <- abs(cos(pi * t / 2))
    base * fresh * area * (1 + 0.004 * (band - 40)) * buffer * (0.9 + 0.2 * cycle)
  }
  # exp(-log1p(x) / 2) is 1 / sqrt(1 + x)
  with_cpp(f, function() {
    sm_product(
      base,
      sm_cpp("0.5 * exp(-2.0 * d) + 0.08"),
      sm_cpp("0.9 + 0.2 * fabs(cos(3.141592653589793 * t / 2.0))"),
      sm_cpp(
        paste(
          "(kommune == 101 || kommune == 147 ? kommune_effect_[0] : kommune_effect_[2]) *",
          "(1.0 + 0.004 * (floor(age / 10.0) * 10.0 - 40.0)) / sqrt(1.0 + depot / 1e6)"
        ),
        data = c("age", "depot", "kommune"),
        params = c(kommune_effect = 5)
      )
    )
  })
}

disability_transitions <- function() {
  tr <- function(from, to, f) list(from = from, to = to, f = f)
  ill <- paste0("ill_", disability_levels)
  back <- paste0("reactivated_", disability_levels)
  c(
    lapply(disability_levels, function(l) tr("active", ill[l], onset_intensity(l))),
    list(tr("active", "dead", healthy_mortality(1))),
    lapply(disability_levels, function(l) tr(ill[l], back[l], recovery_intensity(l))),
    lapply(1:3, function(l) tr(ill[l], ill[l + 1L], worsening_intensity(l))),
    lapply(disability_levels, function(l) tr(ill[l], "dead", ill_mortality(l))),
    lapply(disability_levels, function(l) tr(back[l], ill[l], relapse_intensity(l))),
    lapply(disability_levels, function(l) tr(back[l], "dead", healthy_mortality(1 + 0.15 * l)))
  )
}

# ---- payments ----------------------------------------------------------------

premium <- with_cpp(
  function(t, age, salary, kommune) {
    rate <- 0.04 - 0.02 * (age + t >= 60)
    -rate * salary * (1 + 0.01 * (kommune %% 7))
  },
  function() {
    sm_product(
      sm_cpp("select(age + t >= 60.0, 0.02, 0.04)", data = "age"),
      sm_cpp(
        "-salary * (1.0 + 0.01 * (kommune - 7.0 * floor(kommune / 7.0)))",
        data = c("salary", "kommune")
      )
    )
  }
)

disability_annuity <- function(level) {
  cover <- level / 4
  f <- function(t, d, salary, depot) {
    insured <- pmin(salary, 8e5) * 0.65
    waiting <- d >= 0.3
    top_up <- 0.01 * depot * (d >= 1.1 & t > 0.5)
    if (cover >= 0.5) waiting * cover * insured + top_up else waiting * cover * insured
  }
  with_cpp(f, function() {
    benefit <- sm_product(
      cover,
      sm_cpp("select(d >= 0.3, 1.0, 0.0)"),
      sm_cpp("fmin(salary, 8e5) * 0.65", data = "salary")
    )
    if (cover < 0.5) {
      return(benefit)
    }
    sm_sum(
      benefit,
      sm_product(
        sm_cpp("select(d >= 1.1, 1.0, 0.0)"),
        sm_cpp("select(t > 0.5, 0.01, 0.0)"),
        sm_cpp("depot", data = "depot")
      )
    )
  })
}

partial_benefit <- function(level) {
  cover <- level / 4
  f <- function(t, d, salary, female) {
    fade <- exp(-d) * (1 - 0.25 * trunc(t))
    0.3 * cover * salary * fade * ((1 - female) + 1.05 * female)
  }
  with_cpp(f, function() {
    sm_product(
      0.3 * cover,
      sm_cpp("exp(-d)"),
      sm_cpp("1.0 - 0.25 * trunc(t)"),
      sm_cpp("salary * (female == 1 ? 1.05 : 1.0)", data = c("salary", "female"))
    )
  })
}

reactivation_bonus <- with_cpp(function(d, salary) ceiling(d * 4) / 4 * 0.1 * salary, function() {
  sm_product(sm_cpp("ceil(d * 4.0) / 4.0"), sm_cpp("0.1 * salary", data = "salary"))
})

death_sum <- with_cpp(
  function(t, d, depot, salary, age) {
    guarantee <- pmax(depot * (1 + 0.02 * t), 2 * salary)
    young <- ifelse(age + t < 50 & !FALSE, 1.5, 1)
    extra <- log(1 + salary, base = 10) *
      1000 +
      log2(1 + d) * 500 +
      expm1(0.1 * d) * 100 +
      log10(depot) * 10 -
      -1
    guarantee * young + extra
  },
  function() {
    sm_sum(
      sm_cpp(
        "fmax(depot * (1.0 + 0.02 * t), 2.0 * salary) * select(age + t < 50.0, 1.5, 1.0)",
        data = c("depot", "salary", "age")
      ),
      sm_cpp("log2(1.0 + d) * 500.0 + expm1(0.1 * d) * 100.0"),
      sm_cpp(
        "log10(1.0 + salary) * 1000.0 + log10(depot) * 10.0 + 1.0",
        data = c("salary", "depot")
      )
    )
  }
)

disability_cashflows <- function() {
  rate <- function(name, state, f) list(name = name, kind = "rate", state = state, f = f)
  lump <- function(name, from, to, f) list(name = name, kind = "lump", from = from, to = to, f = f)
  ill <- paste0("ill_", disability_levels)
  back <- paste0("reactivated_", disability_levels)
  c(
    list(rate("premium", "active", premium)),
    lapply(disability_levels, function(l) {
      rate(paste0("annuity_", l), ill[l], disability_annuity(l))
    }),
    lapply(disability_levels, function(l) rate(paste0("partial_", l), back[l], partial_benefit(l))),
    lapply(disability_levels, function(l) {
      lump(paste0("bonus_", l), ill[l], back[l], reactivation_bonus)
    }),
    list(lump("death_active", "active", "dead", death_sum)),
    lapply(disability_levels, function(l) lump(paste0("death_ill_", l), ill[l], "dead", death_sum))
  )
}

disability_initial <- function() {
  list(
    active = list(mass = c(1, 1, 0.8, 1, 0.6, 1), duration = c(0, 0, 0.5, 0, 0, 0)),
    ill_2 = list(mass = c(0, 0, 0.2, 0, 0.3, 0), duration = 0.7),
    reactivated_3 = list(mass = c(0, 0, 0, 0, 0.1, 0), duration = 0.3)
  )
}

# One solve of the model; `oracle = TRUE` also runs the oracle. `spec` turns
# each R function into what the package gets: identity, sm_r or cpp_twin.
disability_case <- function(
  spec = identity,
  oracle = FALSE,
  data = disability_data,
  initial = disability_initial(),
  horizon = 3,
  spu = 6,
  record_interval = 1,
  ...
) {
  oracle_case(
    disability_states(),
    disability_transitions(),
    initial,
    data,
    horizon = horizon,
    spu = spu,
    record_interval = record_interval,
    cfs = disability_cashflows(),
    weight = sm_discount(c(0.02, 0.025, 0.03)),
    spec = spec,
    params = disability_params,
    oracle = oracle,
    ...
  )
}

# ---- the portfolio scenario: ten views and a portfolio of n ------------------

# Ten views over states, kinds, groups and single components, streamed and
# terminal, with a spot-rate curve, constant forces of interest and a weight
# that reads an individual's savings.
disability_views <- function() {
  curve <- sm_discount(c(0.02, 0.025, 0.03))
  levels <- disability_levels
  list(
    raw = view_raw(),
    pv = view_total(weight = curve, cumulate = TRUE),
    by_state = view_by_state(),
    by_state_pv = view_by_state(weight = function(t) exp(-0.03 * t), cumulate = TRUE),
    by_kind_pv = view_by_kind(weight = curve, cumulate = TRUE),
    ill_benefits = view_group(paste0("annuity_", levels)),
    reactivation_pv = view_group(
      c(paste0("partial_", levels), paste0("bonus_", levels)),
      weight = curve,
      cumulate = TRUE
    ),
    death_claims_pv = view_group(
      c("death_active", paste0("death_ill_", levels)),
      weight = function(t, depot) exp(-0.025 * t) * (1 + depot / 1e7),
      cumulate = TRUE
    ),
    premium_discounted = view_raw("premium", weight = function(t) exp(-0.02 * t)),
    severe_pv = view_group(
      c("annuity_3", "annuity_4", "death_ill_3", "death_ill_4"),
      weight = curve,
      cumulate = TRUE
    )
  )
}

# The portfolio of the scenario: whole-number patterns of the
# individual's index, with ages moved by
# `shift` * 40e-6 so that repeated solves use new individuals. The salary is
# 37 j mod 5000 (37 and 5000 have no common factor), so the first 5000
# individuals are all different.
disability_index_portfolio <- function(n, shift = 0) {
  if (n > 5000) {
    stop("the index pattern gives at most 5000 different individuals")
  }
  j <- seq_len(n) - 1
  data.frame(
    age = 25 + (7 * j) %% 40 + shift * 40e-6,
    female = (j %/% 3) %% 2,
    salary = 300000 + 100 * ((37 * j) %% 5000),
    depot = 50000 + 10000 * ((53 * j) %% 300),
    kommune = c(101, 147, 461, 751, 851)[(3 * j) %% 5 + 1],
    occupation = 1 + (5 * j) %% 3
  )
}

# The model, cashflows and views of the portfolio scenario, built once and
# solved by `run(data)`. Only R code: each plain R function (without its C++
# twin) as it is (`identity`) or through sm_r(); no sm_cpp().
disability_scenario <- function(spec = sm_r, horizon = 15, spu = 12, threads = NULL) {
  if (!identical(spec, sm_r) && !identical(spec, identity)) {
    stop("disability_scenario() takes R functions as they are or through sm_r()")
  }
  r_only <- function(f) {
    attr(f, "cpp") <- NULL
    spec(f)
  }
  trans <- disability_transitions()
  labels <- vapply(trans, function(tr) paste(tr$from, "->", tr$to), "")
  ss <- state_space(disability_states(), labels)
  fns <- lapply(trans, function(tr) r_only(tr$f))
  model <- build_model(ss, transitions = stats::setNames(fns, labels))
  comps <- list()
  for (c in disability_cashflows()) {
    comps[[c$name]] <- if (c$kind == "rate") {
      do.call(cf_state_rate, stats::setNames(list(r_only(c$f)), c$state))
    } else {
      do.call(cf_transition_lump, stats::setNames(list(r_only(c$f)), paste(c$from, "->", c$to)))
    }
  }
  cf <- do.call(cashflows, c(list(ss), comps))
  views <- disability_views()
  initial <- initial_distribution(list(
    active = list(mass = 0.9, duration = 0),
    ill_2 = list(mass = 0.1, duration = 0.7)
  ))
  list(run = function(data) {
    solve_model(
      model,
      initial,
      horizon,
      spu,
      data = data,
      params = disability_params,
      record_interval = 1,
      cashflows = cf,
      views = views,
      threads = threads
    )
  })
}
