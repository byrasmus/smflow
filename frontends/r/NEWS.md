# smflow (development version)

- Model kernels compile on Linux installations of R whose `Makeconf` has a
  comment after the linker flags. The comment marker was passed to the compiler,
  and the projection used the slower generic kernel.
- `floor()` and `ceiling()` of zero keep the sign that R gives in vectorised
  functions. `1 / ceiling(0)` was `-Inf` there.

# smflow 0.2.0

First public release.

- Fit transition intensities in R with `sm_glm()`, or supply rate tables and
  functions. Project multi-state models with time in state, individual
  covariates, and person-specific horizons.
- Get occupancy, duration distributions, expected cashflows, and present values
  from one projection. Filter output tables by the states, people, and times
  you need. Use prepared models for repeated scenarios and exact aggregation
  for portfolio totals.
- Run projections on multicore CPUs or supported OpenCL GPUs. Automatic device
  selection includes CPU fallback. GLM fitting also supports OpenCL float64.
- Use the shared C++17 engine from R, C++, and the versioned C interface.
  The documentation includes a fitted R projection, matching C and C++
  portfolio examples, and a live notebook for performance and numerical parity.
