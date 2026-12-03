# Declarations of cashflow views: what a solve sums, weights and returns.

#' Cashflow views
#'
#' Views aggregate and weight the cashflow components at solve time.
#'
#' * `view_raw()`: every component (or one, with `name`).
#' * `view_group(members)`: the sum of the named components, or of those a
#'   formula adds.
#' * `view_total()`: the sum of all components.
#' * `view_by_state()`: one leaf per reachable state (state rates and events
#'   by occupied state, lump sums by source state).
#' * `view_by_kind()`: one leaf per component kind.
#' * `view_pv()`: the present value at time `0`, short for
#'   `view_total(weight = sm_discount(...), cumulate = TRUE)` (or
#'   `view_group()` with `members`).
#'
#' @section Formulas:
#' In `outputs` (or `views`), a one-sided formula such as `~ annuity + death`
#' or `~ annuity - 0.5 * premium` combines components linearly using `+`, `-`,
#' parentheses, and numeric scalar `*` or `/`, streamed like `view_group()`.
#' Give it to `view_group()` or `view_pv()` to cumulate, weight or discount the
#' linear combination. A formula can name components, formulas that stand on
#' their own earlier in the same list, and formulas held in a variable (which
#' are then not returned on their own). Formulas are read, never evaluated.
#'
#' @param name Optional single component name for `view_raw()`.
#' @param members Component names for `view_group()`, or a formula adding
#'   components; for `view_pv()`, optionally either of these to value instead
#'   of all components.
#' @param weight `NULL`, or what multiplies each step's contribution: a number,
#'   a function of `t` and individual inputs, e.g. a discount factor
#'   `function(t) exp(-0.03 * t)` or [sm_discount()], an object such as
#'   [sm_table()], [sm_product()], [sm_predict()], [sm_r()] or [sm_cpp()], or
#'   an [sm_glm()] fit. It cannot depend on `d`. Evaluated at the step midpoint
#'   for rates and lump sums and at the left end point for events.
#' @param cumulate If `TRUE`, sum over the whole horizon and return one value
#'   per individual; otherwise stream one value per recording interval.
#' @param rate,force,maturity The discount basis of `view_pv()`, passed to
#'   [sm_discount()].
#' @param as_df If `TRUE`, `result$outputs` holds the view as a data frame:
#'   `id`, `from`, `to` and a column per component of the view (named after the
#'   output when the view is one sum), one row per individual and recording
#'   interval; with `cumulate = TRUE`, no `from` and `to` and one row per
#'   individual. With `aggregate = TRUE` there is no `id`. `result$cashflows`
#'   keeps the arrays, and `as_df` does nothing to a view passed in `views`.
#' @param from,to With `as_df = TRUE` and `cumulate = FALSE`, optional lower
#'   and upper bounds of the recording intervals to keep (`from` >= bound and
#'   `to` <= bound, compared in grid steps); `NULL` for no bound.
#' @param id With `as_df = TRUE`, optional individual identifiers (or 1-based
#'   positions when the solve has no `id`) to keep; `NULL` for all.
#' @return An `sm_view`.
#' @examples
#' view_total(weight = function(t) exp(-0.02 * t), cumulate = TRUE)
#' view_group(c("premium", "annuity"))
#' view_pv(0.02)                              # present value of all components
#' view_pv(0.02, members = "annuity")         # of one component
#' view_pv(0.02, members = ~ annuity + death) # of their sum
#' view_raw(cumulate = TRUE, as_df = TRUE)    # a data frame in `outputs`
#' @name cashflow_views
NULL

check_view_bound <- function(x, what, framed, cumulate) {
  if (is.null(x)) {
    return(NULL)
  }
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0) {
    sm_abort(what, " must be NULL or a single finite, non-negative number.")
  }
  if (!framed) {
    sm_abort(what, " selects rows of a data frame; set `as_df = TRUE`.")
  }
  if (cumulate) {
    sm_abort(what, " applies to streamed views (`cumulate = FALSE`).")
  }
  as.double(x)
}

new_view <- function(
  type,
  weight,
  cumulate,
  ...,
  as_df = FALSE,
  from = NULL,
  to = NULL,
  id = NULL
) {
  if (!is.null(weight) && !is_view_weight(weight)) {
    sm_abort(
      "View `weight` must be NULL, a number, a function or an sm_* object ",
      "such as sm_table()."
    )
  }
  if (!is.logical(cumulate) || length(cumulate) != 1L || is.na(cumulate)) {
    sm_abort("`cumulate` must be TRUE or FALSE.")
  }
  check_flag(as_df, "`as_df`")
  framed <- isTRUE(as_df) || identical(type, "table")
  from <- check_view_bound(from, "`from`", framed, cumulate)
  to <- check_view_bound(to, "`to`", framed, cumulate)
  if (!is.null(from) && !is.null(to) && from > to) {
    sm_abort("`from` (", from, ") must be less than or equal to `to` (", to, ").")
  }
  check_id_selection(id, framed)
  structure(
    list(
      type = type,
      weight = weight,
      cumulate = cumulate,
      ...,
      as_df = as_df,
      from = from,
      to = to,
      id = id
    ),
    class = "sm_view"
  )
}

# Everything the solve can tabulate over time and individuals.
is_view_weight <- function(x) {
  is.function(x) || inherits(x, c("sm_spec", "sm_glm")) || is_scalar_number(x)
}

#' @rdname cashflow_views
#' @export
view_raw <- function(
  name = NULL,
  weight = NULL,
  cumulate = FALSE,
  as_df = FALSE,
  from = NULL,
  to = NULL,
  id = NULL
) {
  if (!is.null(name)) {
    check_name(name, "`name`")
  }
  new_view("raw", weight, cumulate, name = name, as_df = as_df, from = from, to = to, id = id)
}

#' @rdname cashflow_views
#' @export
view_group <- function(
  members,
  weight = NULL,
  cumulate = FALSE,
  as_df = FALSE,
  from = NULL,
  to = NULL,
  id = NULL
) {
  if (inherits(members, "formula")) {
    # resolved in the solve, which knows the components and the other outputs
    return(new_view(
      "group",
      weight,
      cumulate,
      members = members,
      as_df = as_df,
      from = from,
      to = to,
      id = id
    ))
  }
  if (!is.character(members) || !length(members) || anyNA(members)) {
    sm_abort("`members` must name components, or be a formula such as ~ a + b.")
  }
  new_view(
    "group",
    weight,
    cumulate,
    members = unique(members),
    as_df = as_df,
    from = from,
    to = to,
    id = id
  )
}

#' @rdname cashflow_views
#' @export
view_total <- function(
  weight = NULL,
  cumulate = FALSE,
  as_df = FALSE,
  from = NULL,
  to = NULL,
  id = NULL
) {
  new_view("total", weight, cumulate, as_df = as_df, from = from, to = to, id = id)
}

#' @rdname cashflow_views
#' @export
view_by_state <- function(
  weight = NULL,
  cumulate = FALSE,
  as_df = FALSE,
  from = NULL,
  to = NULL,
  id = NULL
) {
  new_view("by_state", weight, cumulate, as_df = as_df, from = from, to = to, id = id)
}

#' @rdname cashflow_views
#' @export
view_by_kind <- function(
  weight = NULL,
  cumulate = FALSE,
  as_df = FALSE,
  from = NULL,
  to = NULL,
  id = NULL
) {
  new_view("by_kind", weight, cumulate, as_df = as_df, from = from, to = to, id = id)
}

#' @rdname cashflow_views
#' @export
view_pv <- function(
  rate = NULL,
  force = NULL,
  maturity = NULL,
  members = NULL,
  as_df = FALSE,
  id = NULL
) {
  v <- sm_discount(rate = rate, force = force, maturity = maturity)
  if (is.null(members)) {
    view_total(weight = v, cumulate = TRUE, as_df = as_df, id = id)
  } else {
    view_group(members, weight = v, cumulate = TRUE, as_df = as_df, id = id)
  }
}
