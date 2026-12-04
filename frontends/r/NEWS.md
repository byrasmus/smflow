# smkov 0.2.0

First public release.

- Fit transition intensities in R with `sm_glm()`, or supply rate tables and
  functions. Project multi-state models with time in state, individual
  covariates, and person-specific horizons.
- Get occupancy, duration distributions, expected cashflows, and present values
  from one projection. Filter output tables by the states, people, and times
  you need. Use prepared models for repeated scenarios and exact aggregation
  for portfolio totals.
- Convert fits from `stats::glm()` and `MASS::glm.nb()` with `as_sm_glm()`.
  Predictions then run in the C++ engine without the model matrix of `newdata`.
- Run projections on multicore CPUs or supported OpenCL GPUs. Automatic device
  selection includes CPU fallback. GLM fitting also supports OpenCL float64.
- Use the shared C++17 engine from R, C++, and the versioned C interface.
  The documentation includes a fitted R projection, matching C and C++
  portfolio examples, and a live notebook for performance and numerical parity.
- Guides cover rates from data, valuation, long horizons, validation, and surrender
  and paid-up policies in `vignette("policyholder-behaviour")`.
