# Fixed public workloads. Construct each request outside the timed region.
benchmark_cases <- function() {
  data.frame(
    id = c("illness-care", "illness-pv", "competing-risks", "cohort-totals"),
    workload = c(
      "Illness, recovery and death",
      "Illness, recovery and death",
      "Duration-free competing risks",
      "Time-homogeneous model, 40 cohorts"
    ),
    population = c(10000L, 100000L, 100000L, 100000L),
    years = c(20L, 20L, 30L, 30L),
    outputs = c(
      "Occupancy, yearly costs and PV",
      "Occupancy and PV",
      "Occupancy",
      "Population occupancy totals"
    ),
    stringsAsFactors = FALSE
  )
}

benchmark_request <- function(scenario, threads) {
  n <- scenario$population
  set.seed(42, kind = "Mersenne-Twister")
  data <- data.frame(age = runif(n, 35, 75))
  outputs <- list(occupancy = smflow::prob_state())
  flows <- NULL
  aggregate <- identical(scenario$id, "cohort-totals")
  onset <- function(t, age) 0.004 * exp(0.055 * (age + t - 40))
  mortality <- function(t, age) 0.001 * exp(0.085 * (age + t - 40))
  transitions <- list("healthy -> ill" = onset, "healthy -> dead" = mortality)
  if (aggregate) {
    data$age <- rep(seq(35, 75, length.out = 40L), length.out = n)
    transitions <- list(
      "healthy -> ill" = function(age) 0.004 * exp(0.055 * (age - 40)),
      "healthy -> dead" = function(age) 0.001 * exp(0.085 * (age - 40)),
      "ill -> healthy" = function(d) 0.45 * exp(-0.6 * d) + 0.04,
      "ill -> dead" = function(d) 0.015 * (1 + 0.8 * exp(-d))
    )
  } else if (scenario$id != "competing-risks") {
    transitions[["ill -> healthy"]] <- function(d) 0.45 * exp(-0.6 * d) + 0.04
    transitions[["ill -> dead"]] <- function(t, d, age) {
      0.015 * exp(0.06 * (age + t - 40)) * (1 + 0.8 * exp(-d))
    }
  }
  states <- smflow::state_space(c("healthy", "ill", "dead"), names(transitions))
  if (scenario$id %in% c("illness-care", "illness-pv")) {
    data$annual_cost <- runif(n, 12000, 24000)
    flows <- smflow::cashflows(
      states,
      care = smflow::cf_state_rate(ill = function(d, annual_cost) {
        annual_cost * (d >= 0.25)
      }),
      onset = smflow::cf_transition_lump("healthy -> ill" = 5000)
    )
    if (scenario$id == "illness-care") {
      outputs$yearly <- smflow::view_raw()
    }
    outputs$pv <- smflow::view_pv(0.03)
  }
  list(
    model = smflow::build_model(states, transitions = transitions),
    initial = "healthy",
    data = data,
    horizon = scenario$years,
    steps_per_unit = 12L,
    record_interval = 1,
    threads = threads,
    device = "cpu",
    cashflows = flows,
    outputs = outputs,
    aggregate = aggregate
  )
}

check_case_output <- function(result, scenario, request) {
  totals <- isTRUE(request$aggregate)
  count <- if (totals) 1L else scenario$population
  mass <- if (totals) scenario$population else 1
  occupancy <- result$outputs$occupancy
  if (
    !identical(names(result$outputs), names(request$outputs)) ||
      !identical(dim(occupancy), c(scenario$years + 1L, count, 3L)) ||
      (totals && attr(result, "aggregated")$groups != 40L) ||
      !all(abs(rowSums(matrix(occupancy, ncol = 3L)) - mass) <= 1e-10 * mass)
  ) {
    stop(
      scenario$id,
      ": unexpected output layout or state occupancy mass.",
      call. = FALSE
    )
  }
}

benchmark_parity <- function(base, candidate, scenario) {
  if (
    !identical(attributes(base), attributes(candidate)) ||
      length(base) != length(candidate) ||
      !length(base)
  ) {
    stop(scenario, ": output attributes or lengths differ.", call. = FALSE)
  }
  if (is.list(base) && is.list(candidate)) {
    return(max(vapply(
      seq_along(base),
      function(i) {
        label <- if (is.null(names(base))) i else names(base)[i]
        benchmark_parity(
          base[[i]],
          candidate[[i]],
          paste(scenario, label, sep = " / ")
        )
      },
      numeric(1)
    )))
  }
  if (
    !is.numeric(base) ||
      !is.numeric(candidate) ||
      any(!is.finite(base)) ||
      any(!is.finite(candidate))
  ) {
    stop(scenario, ": outputs must be finite and numeric.", call. = FALSE)
  }
  error <- abs(candidate - base) / (1e-12 + 1e-12 * abs(base))
  worst <- which.max(error)
  if (error[worst] > 1) {
    stop(scenario, ": parity failed at element ", worst, ".", call. = FALSE)
  }
  error[worst]
}
