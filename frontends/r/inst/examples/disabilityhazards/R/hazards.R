#' Compiled disability model building blocks
#'
#' Each function returns an object for `smflow::build_model()` or
#' `smflow::cashflows()`. The numbers come from compiled code; the
#' parameters are read from `params` in `smflow::solve_model()` and the
#' covariates from its `data`. The names of both are compiled into the
#' functions (see `src/hazards.cpp`).
#'
#' * `disabled_mortality()`: data column `age`; parameters `mort_a`,
#'   `mort_b`, `mort_c`.
#' * `recovery()`: parameters `rec_a`, `rec_b`, `rec_c`.
#' * `disability_annuity()`: data column `salary`; parameters `replacement`,
#'   `waiting`.
#'
#' smflow checks the compiled sizes and names, and probes the functions
#' before solving; mistakes are rejected with an error instead of producing
#' wrong numbers.
#' @export
disabled_mortality <- function() smflow::sm_native(.disabled_mortality_pointer())

#' @rdname disabled_mortality
#' @export
recovery <- function() smflow::sm_native(.recovery_pointer(), depends = "d")

#' @rdname disabled_mortality
#' @export
disability_annuity <- function() smflow::sm_native(.annuity_pointer(), depends = "d")

#' Default parameters for the compiled functions
#' @export
default_parameters <- function() {
  list(
    mort_a = 0.0002,
    mort_b = 0.08,
    mort_c = 0.5,
    rec_a = 0.8,
    rec_b = 0.7,
    rec_c = 0.05,
    replacement = 0.6,
    waiting = 0.25
  )
}
