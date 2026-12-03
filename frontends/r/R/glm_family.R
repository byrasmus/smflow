# GLM family objects and C++ FamilySpec translation.
#
# sm_tweedie() and sm_negbin() build self-contained stats-compatible "family"
# objects using only base/stats functions so fitted sm_glm objects remain
# compatible with stats::predict.glm() even when smflow is not loaded.

#' Tweedie GLM family
#'
#' Creates a `stats`-compatible `"family"` object for Tweedie generalized linear
#' models with variance function \eqn{V(\mu) = \mu^p} (`var_power` \eqn{p = 0}
#' or \eqn{p \ge 1}, including compound Poisson-Gamma insurance severity/pure
#' premium models for \eqn{1 < p < 2}).
#'
#' @param var_power Variance power \eqn{p}: either `0` (Gaussian) or `>= 1`
#'   (`1` = Poisson, `1 < p < 2` = compound Poisson-Gamma, `2` = Gamma,
#'   `3` = Inverse Gaussian). Default `1.5`.
#' @param link Link function specification: `"log"`, `"identity"`, `"inverse"`,
#'   `"sqrt"`, `"1/mu^2"`, or a numeric power exponent (or `stats::power()`).
#'   Default `"log"`.
#' @return An object of class `"family"` usable with [sm_glm()] and
#'   [stats::predict.glm()].
#' @examples
#' fam <- sm_tweedie(var_power = 1.5, link = "log")
#' fam$linkinv(c(-1, 0, 1))
#' @export
sm_tweedie <- function(var_power = 1.5, link = "log") {
  if (
    !is_scalar_number(var_power) ||
      var_power < 0 ||
      (var_power > 0 && var_power < 1)
  ) {
    sm_abort("`var_power` must be 0 or >= 1 (got ", format(var_power), ").")
  }
  lk <- glm_resolve_link_obj(link)
  variance_power <- as.numeric(var_power)

  # Retain only the family parameter so serialized callbacks need no package namespace.
  env_p <- new.env(parent = baseenv())
  env_p$variance_power <- variance_power

  variance <- function(mu) mu^variance_power
  environment(variance) <- env_p

  validmu <- function(mu) all(is.finite(mu)) && (variance_power == 0 || all(mu > 0))
  environment(validmu) <- env_p

  dev_resids <- function(y, mu, wt) {
    if (variance_power == 0) {
      return(wt * (y - mu)^2)
    }
    if (variance_power == 1) {
      r <- mu * wt
      pos <- y > 0
      r[pos] <- (wt * (y * log(y / mu) - (y - mu)))[pos]
      return(2 * r)
    }
    if (variance_power == 2) {
      return(-2 * wt * (log(pmax(y, .Machine$double.eps) / mu) - (y - mu) / mu))
    }
    t1 <- ifelse(y > 0, y^(2 - variance_power) / ((1 - variance_power) * (2 - variance_power)), 0)
    t2 <- y * mu^(1 - variance_power) / (1 - variance_power)
    t3 <- mu^(2 - variance_power) / (2 - variance_power)
    pmax(0, 2 * wt * (t1 - t2 + t3))
  }
  environment(dev_resids) <- env_p

  aic <- function(y, n, mu, wt, dev) NA_real_
  environment(aic) <- baseenv()
  initialize <- expression({
    mustart <- ifelse(y > 0, y, 0.1)
  })

  structure(
    list(
      family = sprintf("Tweedie(var_power=%g)", variance_power),
      link = lk$name,
      linkfun = lk$linkfun,
      linkinv = lk$linkinv,
      variance = variance,
      dev.resids = dev_resids,
      aic = aic,
      mu.eta = lk$mu.eta,
      initialize = initialize,
      validmu = validmu,
      valideta = lk$valideta,
      var_power = variance_power
    ),
    class = "family"
  )
}

#' Negative Binomial GLM family
#'
#' Creates a `stats`-compatible `"family"` object for Negative Binomial GLMs
#' with variance function \eqn{V(\mu) = \mu + \mu^2 / \theta}. When `theta` is
#' `NULL`, [sm_glm()] estimates \eqn{\theta} jointly by profile maximum
#' likelihood (alternating IRLS and Newton updates on \eqn{\theta}).
#'
#' @param theta Positive dispersion parameter \eqn{\theta}, or `NULL` (default)
#'   to estimate \eqn{\theta} during [sm_glm()] fitting.
#' @param link Link function specification (`"log"`, `"identity"`, `"sqrt"`, or
#'   power link). Default `"log"`.
#' @return An object of class `"family"` usable with [sm_glm()] and
#'   [stats::predict.glm()].
#' @examples
#' fam <- sm_negbin(theta = 2, link = "log")
#' fam$variance(c(1, 5))
#' @export
sm_negbin <- function(theta = NULL, link = "log") {
  estimate <- is.null(theta)
  if (!estimate && (!is_scalar_number(theta) || theta <= 0)) {
    sm_abort("`theta` must be NULL or a positive finite number.")
  }
  theta_value <- if (estimate) {
    1.0
  } else {
    as.numeric(theta)
  }
  lk <- glm_resolve_link_obj(link)

  env_t <- new.env(parent = baseenv())
  env_t$theta_value <- theta_value

  variance <- function(mu) mu + mu^2 / theta_value
  environment(variance) <- env_t

  validmu <- function(mu) all(is.finite(mu)) && all(mu > 0)
  environment(validmu) <- baseenv()

  dev_resids <- function(y, mu, wt) {
    d <- ifelse(y > 0, y * log(y / mu), 0) -
      (y + theta_value) * log((y + theta_value) / (mu + theta_value))
    pmax(0, 2 * wt * d)
  }
  environment(dev_resids) <- env_t

  aic <- function(y, n, mu, wt, dev) {
    log_density <- lgamma(y + theta_value) -
      lgamma(theta_value) -
      lgamma(y + 1) +
      theta_value * log(theta_value / (theta_value + mu)) +
      y * log(mu / (theta_value + mu))
    -2 * sum(wt * log_density)
  }
  environment(aic) <- env_t
  initialize <- expression({
    mustart <- y + 0.1
  })

  structure(
    list(
      family = if (estimate) {
        "Negative Binomial(estimated)"
      } else {
        sprintf("Negative Binomial(%g)", theta_value)
      },
      link = lk$name,
      linkfun = lk$linkfun,
      linkinv = lk$linkinv,
      variance = variance,
      dev.resids = dev_resids,
      aic = aic,
      mu.eta = lk$mu.eta,
      initialize = initialize,
      validmu = validmu,
      valideta = lk$valideta,
      theta = theta_value,
      estimate_theta = estimate
    ),
    class = "family"
  )
}

# Build a self-contained stats::make.link() / power() link object.
glm_resolve_link_obj <- function(link) {
  if (inherits(link, "link-glm")) {
    return(link)
  }
  if (is.numeric(link) && length(link) == 1L && is.finite(link)) {
    return(stats::power(link))
  }
  if (is.character(link) && length(link) == 1L) {
    return(stats::make.link(link))
  }
  sm_abort("`link` must be a link name, numeric power, or stats::make.link() object.")
}

# The link name of a family with its full exponent. stats::power() rounds the
# exponent in the name to three decimals, so read the one its functions use.
glm_link_name <- function(family) {
  name <- as.character(family$link)[1L]
  exponent <- environment(family$linkfun)$lambda
  if (is_scalar_number(exponent) && identical(name, paste0("mu^", round(exponent, 3)))) {
    return(sprintf("mu^%.17g", exponent))
  }
  name
}

# Translate any stats/smflow family specification into the C++ FamilySpec list.
glm_parse_family <- function(family) {
  if (is.character(family)) {
    family <- get(family, mode = "function", envir = parent.frame())
  }
  if (is.function(family)) {
    family <- family()
  }
  if (!inherits(family, "family") || is.null(family$family)) {
    sm_abort(
      "`family` must be a valid GLM family object (e.g., gaussian(), poisson(), binomial())."
    )
  }

  vp <- family$var_power %||% family$varfun.power
  spec <- .sm_glm_parse_family_cpp(
    as.character(family$family)[1L],
    glm_link_name(family),
    as.character(family$varfun %||% "constant")[1L],
    !is.null(vp),
    if (is.null(vp)) 0.0 else as.numeric(vp),
    !is.null(family$theta),
    if (is.null(family$theta)) 1.0 else as.numeric(family$theta),
    isTRUE(family$estimate_theta)
  )
  list(family_obj = family, spec = spec)
}
