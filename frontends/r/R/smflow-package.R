#' smflow: fast semi-Markov multi-state probabilities and cashflows
#'
#' `smflow` projects how individuals move between states and what that costs.
#' Transition rates may depend on projection time `t`, on the time `d` already
#' spent in the current state and on individual covariates. One solve returns
#' the state occupancy and the cashflows you declare, for every individual.
#'
#' The workflow has four layers:
#'
#' * [state_space()] declares states and allowed transitions (topology only).
#' * [build_model()] binds intensity functions to the transitions.
#' * [cashflows()] declares named payment components on the state space.
#' * [solve_model()] runs the midpoint solver for a portfolio and returns
#'   probabilities and cashflow views.
#'
#' @section Writing intensities and payments:
#' Intensities, payments, derived fields and weights are ordinary vectorised
#' R functions. Their argument names declare what they depend on:
#'
#' * `t` -- clock time since the start of the projection,
#' * `d` -- duration in the current state,
#' * any column of the `data` passed to [solve_model()] (one value per
#'   individual),
#' * any element of `params` (constants passed unchanged),
#' * any derived field declared with `derived =`.
#'
#' All arguments arrive as aligned vectors (like columns of a data frame), so
#' a function is written as if it were evaluated row by row, e.g.
#' `function(t, d, age) 0.01 * exp(0.08 * (age + t - 50)) * exp(-d)`. The
#' function must return a numeric vector of the same length (or length one).
#'
#' The argument names also decide how often a function is evaluated. A
#' function without `d` is tabulated once per individual and time step before
#' the solve; a function of `t` and `d` only is tabulated once for the whole
#' portfolio; only functions that need `d` *and* individual covariates are
#' evaluated at every time step. Use [sm_product()], [sm_sum()] and
#' [sm_loglinear()] to split such functions into cheaper separable factors.
#'
#' @section Numerical scheme:
#' The solver uses midpoint quadrature. Duration densities are advanced along
#' characteristics on a grid with `steps_per_unit` cells per time unit; initial
#' point masses are tracked exactly at their own durations. The scheme is
#' second-order for smooth intensities.
#'
#' @author Rasmus Andersen
#' @keywords internal
#' @useDynLib smflow, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom graphics plot
#' @importFrom stats logLik nobs predict vcov
"_PACKAGE"
