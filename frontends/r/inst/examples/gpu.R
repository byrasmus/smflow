# Choosing the device: list what is available, force a GPU and check that it
# gives the CPU's numbers. Runs on any machine; without a usable GPU only the
# CPU part runs.
library(smflow)

states <- state_space(
  c("healthy", "disabled", "dead"),
  c("healthy -> disabled", "healthy -> dead", "disabled -> healthy", "disabled -> dead")
)
model <- build_model(
  states,
  transitions = list(
    "healthy -> disabled" = function(t, age) 0.001 + exp(-9 + 0.07 * (age + t)),
    "healthy -> dead" = function(t, age) 0.0005 + exp(-10 + 0.09 * (age + t)),
    "disabled -> healthy" = function(t, d, age) exp(-d * (0.6 + 0.01 * (age + t))),
    "disabled -> dead" = function(t, d, age) {
      0.004 + exp(-8.5 + 0.08 * (age + t)) * (1 + exp(-d))
    }
  )
)
set.seed(2027)
people <- data.frame(age = runif(2000, 30, 60))
project <- function(device) {
  solve_model(
    model,
    initial = "healthy",
    horizon = 20,
    steps_per_unit = 12,
    data = people,
    record_interval = 1,
    cashflows = cashflows(states, annuity = cf_state_rate(disabled = 100000)),
    outputs = list(occupancy = prob_state(), pv = view_pv(0.02)),
    device = device
  )
}

devices <- sm_devices()
print(devices)
on_cpu <- project("cpu")

gpus <- devices[devices$type == "gpu" & devices$usable, ]
on_gpu <- NULL
if (nrow(gpus)) {
  # gpu_device picks one GPU by its index in sm_devices(). With gpu_fallback
  # off, a GPU that cannot run the model is an error. With it on (the default),
  # the solve runs on the CPU and warns once for each reason.
  old <- options(smflow.gpu_device = gpus$index[1], smflow.gpu_fallback = FALSE)
  on_gpu <- tryCatch(project("gpu"), finally = options(old))
  cat("Ran on:", attr(on_gpu, "device"), "\n")
  cat(
    "Largest relative difference in present value:",
    max(abs(on_gpu$outputs$pv / on_cpu$outputs$pv - 1)),
    "\n"
  )
} else {
  message(
    "No usable float64 GPU. With options(smflow.gpu_fallback = FALSE), ",
    "device = \"gpu\" stops with an error here."
  )
}

# To set the choice for a whole session instead of per call:
#   options(smflow.device = "gpu")   # or "cpu"; the default is "auto"
