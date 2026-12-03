# A neural network fitted with the nnet package as a transition rate, used in
# two ways: calling predict() inside the solve, and tabulated once into a table.
library(smflow)

if (!requireNamespace("nnet", quietly = TRUE)) {
  stop("this example needs the 'nnet' package")
}

# Deaths among disabled lives, grouped by attained age and years disabled.
set.seed(2027)
cells <- expand.grid(attained_age = seq(30, 90, by = 2), duration = seq(0.25, 7.75, by = 0.5))
cells$exposure <- 400
true_rate <- with(cells, exp(-4.2 + 0.04 * (attained_age - 50) + 1.1 * exp(-duration / 1.5)))
cells$deaths <- rpois(nrow(cells), cells$exposure * true_rate)

# The network learns the log of the crude rate. Cells with more deaths count more.
scaled <- function(attained_age, duration) {
  data.frame(age_std = (attained_age - 60) / 20, dur_std = duration / 4 - 1)
}
train <- scaled(cells$attained_age, cells$duration)
train$log_rate <- log((cells$deaths + 0.5) / cells$exposure)
net <- nnet::nnet(
  log_rate ~ age_std + dur_std,
  data = train,
  weights = (cells$deaths + 0.5) / mean(cells$deaths + 0.5),
  size = 3,
  linout = TRUE,
  decay = 1e-4,
  maxit = 1000,
  trace = FALSE
)

# 1. Exact: bind_intensity() calls predict() for the durations the solver needs.
#    The argument names of the feature function tell the solver what it depends on.
#    predict() is R code, so this rate runs in R at every step (a hint says so):
#    exact, and fine for small portfolios.
exact <- bind_intensity(
  function(fit, x) exp(predict(fit, x)),
  net,
  function(t, d, age) scaled(age + t, d)
)

# 2. Tabulated: predict() runs once on a grid, and the solve reads the table in
#    C++ (or on the GPU). verify = TRUE measures the interpolation error.
tabulated <- sm_table_from_model(
  function(newdata) exp(predict(net, scaled(newdata$attained_age, newdata$d))),
  t = seq(25, 100, by = 0.5),
  d = seq(0, 25, by = 0.125),
  t_offset = "age",
  t_col = "attained_age",
  extrapolate = "clamp"
)

states <- state_space(
  c("healthy", "disabled", "dead"),
  c("healthy -> disabled", "healthy -> dead", "disabled -> dead")
)
project <- function(disabled_mortality) {
  model <- build_model(
    states,
    transitions = list(
      "healthy -> disabled" = function(t, age) 0.001 + exp(-9 + 0.07 * (age + t)),
      "healthy -> dead" = function(t, age) 0.0005 + exp(-10 + 0.09 * (age + t)),
      "disabled -> dead" = disabled_mortality
    )
  )
  solve_model(
    model,
    initial = "healthy",
    horizon = 20,
    steps_per_unit = 12,
    data = data.frame(age = c(35, 50, 65)),
    record_interval = 5,
    outputs = list(occupancy = prob_state())
  )
}
res_exact <- project(exact)
res_table <- project(tabulated)

# Largest difference in occupancy between the two ways of using the network.
print(max(abs(res_exact$outputs$occupancy - res_table$outputs$occupancy)))
print(round(res_table$outputs$occupancy[length(res_table$times), , ], 4))
