# smflow in R <img src="man/figures/logo.svg" align="right" height="100" alt="smflow logo" />

Fit transition rates with `sm_glm()` and feed them into a semi-Markov model,
or start with supplied rates. Compute state probabilities, time in state,
and expected cashflows on the multicore CPU or an OpenCL float64 GPU.

## Installation

Install with `remotes::install_github("byrasmus/smflow", subdir = "frontends/r")`.
Building from source requires R ≥ 4.3 and a C++17 toolchain (Rtools on Windows).
The installed package traces supported R expressions and compiles them in
process. A runtime toolchain is needed for `sm_cpp()` and for building custom
native modules. [Compiled code guide](https://byrasmus.github.io/smflow/articles/compiled-code.html)

## Quickstart

Start with the [fit-and-project example](https://github.com/byrasmus/smflow/blob/main/README.md#fit-a-rate-and-project)
to estimate disability rates from event counts and exposure. Project annual
costs, present value, and state probabilities in one solve, then filter the
results as you build the table. The [cashflow guide](https://byrasmus.github.io/smflow/articles/valuation.html)
covers formula views, interval filters, and weighted portfolio totals.

If you already have rates, run the three-person portfolio included with the
package. The same model and outputs are available in [C and C++](https://github.com/byrasmus/smflow/blob/main/examples/README.md).

```r
library(smflow)
source(system.file("examples", "portfolio.R", package = "smflow"), local = TRUE)
summary(res)
head(as.data.frame(res, what = "cashflows", portfolio = TRUE))
```

## Guides

| Task | Guide |
|---|---|
| Fit counts and exposure, map a fitted model, or use a rate table | [From transition data to projections](https://byrasmus.github.io/smflow/articles/from-data.html) |
| Define states, initial conditions, and per-person horizons | [Getting started](https://byrasmus.github.io/smflow/articles/smflow.html) |
| Request multiple cashflow views and export data frames | [Cashflows and views](https://byrasmus.github.io/smflow/articles/valuation.html) |
| Share predictors across transitions and payments | [Shared calculations](https://byrasmus.github.io/smflow/articles/shared-calculations.html) |
| Compare CPU and GPU, aggregate, or reuse a solve plan | [Performance](https://byrasmus.github.io/smflow/articles/performance.html) |
| Model surrender and paid-up policies with rho-modified probabilities | [Policyholder behaviour](https://byrasmus.github.io/smflow/articles/policyholder-behaviour.html) |
| Choose duration cutoffs and check their effect | [Duration limits](https://byrasmus.github.io/smflow/articles/long-horizons.html) |
| Trace models, use XGBoost, or precompile custom rates | [Compiled code](https://byrasmus.github.io/smflow/articles/compiled-code.html) |
| Check accuracy against closed forms | [Validation](https://byrasmus.github.io/smflow/articles/validation.html) |

Use `help(package = "smflow")` for the function reference and
`vignette(package = "smflow")` for installed guides. The
[live notebook](https://github.com/byrasmus/smflow/blob/main/docs/benchmark.qmd) fits and solves on your machine.
The [method](https://github.com/byrasmus/smflow/blob/main/docs/method.md) documents the statistical and numerical
formulas.

## Runnable examples

Examples are available through `system.file("examples", package = "smflow")`.

| Script | Shows |
|---|---|
| [`portfolio.R`](https://github.com/byrasmus/smflow/blob/main/frontends/r/inst/examples/portfolio.R) | The three-person portfolio shared with C and C++ |
| [`glm.R`](https://github.com/byrasmus/smflow/blob/main/frontends/r/inst/examples/glm.R) | Fit rates with `sm_glm()` and `stats::glm()` and project with both |
| [`gpu.R`](https://github.com/byrasmus/smflow/blob/main/frontends/r/inst/examples/gpu.R) | Inspect devices, require a GPU, and check agreement with the CPU |
| [`neural-net.R`](https://github.com/byrasmus/smflow/blob/main/frontends/r/inst/examples/neural-net.R) | Use or tabulate predictions from a fitted network |
| [`xgboost.R`](https://github.com/byrasmus/smflow/blob/main/frontends/r/inst/examples/xgboost.R) | Use a saved XGBoost ensemble |
| [`disabilityhazards/`](https://github.com/byrasmus/smflow/blob/main/frontends/r/inst/examples/disabilityhazards/README.md) | Ship precompiled intensities in an R package |

## Agent skill

The [bundled skill](https://github.com/byrasmus/smflow/blob/main/frontends/r/inst/agents/smflow/SKILL.md) guides agents through
GLM fitting, CPU/GPU projection, and filtered outputs. Install it for the
current project with `sm_setup_skill(".agents")`, or use `".claude"` for
Claude Code. After upgrading smflow, refresh the project copy with
`sm_setup_skill(".agents", overwrite = TRUE)`. Use `sm_agent_skill()` to
find the copy bundled with the installed package.

## Acknowledgements

The declarative modeling workflow and the approach to the semi-Markov
forward equations were inspired by [JACT](https://github.com/stojl/jact).

The native GLM fitting workflow and the C++17 engine are smflow implementations.
[Method and references](https://github.com/byrasmus/smflow/blob/main/docs/method.md#6-references-and-prior-art)

[Changelog](https://byrasmus.github.io/smflow/news/index.html) · [Issues](https://github.com/byrasmus/smflow/issues) · [Security](https://github.com/byrasmus/smflow/blob/main/SECURITY.md)
