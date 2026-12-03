# disabilityhazards

A minimal package that ships compiled intensities and payments for
`smflow`. Copy this folder, rename the package and replace the
functions in `src/hazards.cpp`.

Install the example from the repository root with
`R CMD INSTALL frontends/r/inst/examples/disabilityhazards`. If you change
the package name or an Rcpp export, run `Rcpp::compileAttributes()` from
the example package directory to update the registration and R wrappers.

What is where:

* `DESCRIPTION` declares `LinkingTo: Rcpp, smflow` and
  `Imports: Rcpp, smflow`. That is all the setup there is: the line
  makes `<smflow_plugin.h>` available, and nothing else has to be
  installed.
* `src/hazards.cpp` defines each function as its value at one point
  `(t, d)` with `SM_POINT_SOURCE(name, N_DATA, N_PARAMS, ...)` (so its source
  text travels with the pointer as tier `A-opaque`) and exports a pointer made
  with `smflow::sm_point<name>("col", "par", ...)`.
* `src/Makevars.win` holds the lines that let the header build its AVX2 code
  on Windows x86-64 and leave it out on Windows on ARM (printed by
  `smflow::sm_package_flags()`). Linux and macOS need no flags.
* `R/hazards.R` wraps each pointer with `smflow::sm_native()`. The names
  of the data columns and parameters come from the pointer, so they are
  written in one place only.

The code is compiled once, by `R CMD INSTALL` (or `install.packages()`), and
end users of a binary build need no compiler. The header evaluates each
function for several durations at a time with SIMD instructions and, on
x86-64, picks an AVX2 version at run time when the CPU has it, so the same
binary package is portable and fast.

```r
library(smflow)
library(disabilityhazards)
ss <- state_space(c("healthy", "disabled", "dead"),
                  c("healthy -> disabled", "healthy -> dead",
                    "disabled -> healthy", "disabled -> dead"))
model <- build_model(ss, transitions = list(
  "healthy -> disabled" = function(t, age) 0.0004 * exp(0.06 * (age + t - 20)),
  "healthy -> dead"     = function(t, age) 0.00005 * exp(0.09 * (age + t - 20)),
  "disabled -> healthy" = recovery(),
  "disabled -> dead"    = disabled_mortality()
))
cf <- cashflows(ss, annuity = cf_state_rate(disabled = disability_annuity()))
res <- solve_model(model, "healthy", horizon = 30, steps_per_unit = 12,
                   data = data.frame(age = c(30, 50), salary = c(4e5, 5e5)),
                   params = default_parameters(), record_interval = 1,
                   cashflows = cf)
```

## Writing a function

```cpp
// 1 data column (age), 3 parameters
SM_POINT_SOURCE(disabled_mortality, 1, 3,
  SM_USING_MATH;                       // fast exp, log, tanh, ...
  const double age = in.x<0>();        // data column 0 of this individual
  const double a = in.par<0>(), b = in.par<1>(), c = in.par<2>();
  return a * exp(b * (age + t - 20.0)) * (1.0 + c * exp(-d));
);
```

* `t` and `d` have the type `real`. Declare every value that depends on them
  as `real` (or `auto`); covariates and parameters are `double`.
* Write `select(condition, a, b)` instead of `condition ? a : b` or `if` on
  such values.
* Loops with fixed bounds and local arrays (`real h[32];`) are fine. For
  vector parameters use `in.par_block<FIRST, LENGTH>()`, and `sm_dot()` /
  `sm_affine()` for sums of products and dense layers.
* Helper functions that take or return `real` must be marked `SM_INLINE`.

## What is checked for you

* Reading a data column or parameter outside the declared sizes, or giving
  the wrong number of names, is a compile error: the package refuses to
  install instead of computing with the wrong number.
* The pointer carries the interface version; after upgrading smflow an
  outdated package is rejected with a message asking to reinstall it.
* The number of parameter values supplied in `params` must equal the declared
  count; data and parameters must not contain `NA`.
* Each function is called for every individual before the solve and rejected
  if it returns `NaN` or infinite values. A C++ exception thrown inside a
  function is caught and reported the same way.
* Results containing non-finite values are rejected.
