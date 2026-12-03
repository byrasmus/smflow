# Distribution functions lowered into elementary operations.
# Keep stats argument names so calls with named arguments trace correctly.

# Cody (1969) Chebyshev rational approximation to erfc(y) for y >= 0, returning
# (r1, r2, r3, scale2, scale3) in elementary IR ops (< 1e-13 relative across R).
trace_erfc_pos <- function(y) {
  y1 <- trace_masks$pmin(y, 0.46875)
  y1_2 <- y1 * y1
  num1 <- 0.185777706184603153 * y1_2 + 3.1611237438705656
  num1 <- num1 * y1_2 + 113.864154151050156
  num1 <- num1 * y1_2 + 377.485237685302021
  num1 <- num1 * y1_2 + 3209.37758913846947
  den1 <- y1_2 + 23.6012909523441209
  den1 <- den1 * y1_2 + 244.024637934444173
  den1 <- den1 * y1_2 + 1282.61652607737228
  den1 <- den1 * y1_2 + 2844.23683343917062
  r1 <- 1 - y1 * (num1 / den1)

  y2 <- trace_masks$pmin(trace_masks$pmax(y, 0.46875), 4.0)
  num2 <- 2.15311535474403846e-08 * y2 + 0.564188496988670089
  num2 <- num2 * y2 + 8.88314979438837594
  num2 <- num2 * y2 + 66.1191906371416295
  num2 <- num2 * y2 + 298.635138197400131
  num2 <- num2 * y2 + 881.95222124176909
  num2 <- num2 * y2 + 1712.04761263407058
  num2 <- num2 * y2 + 2051.07837782607147
  num2 <- num2 * y2 + 1230.33935479799725
  den2 <- y2 + 15.7449261107098347
  den2 <- den2 * y2 + 117.693950891312499
  den2 <- den2 * y2 + 537.181101862009858
  den2 <- den2 * y2 + 1621.38957456669019
  den2 <- den2 * y2 + 3290.79923573345963
  den2 <- den2 * y2 + 4362.61909014324716
  den2 <- den2 * y2 + 3439.36767414372164
  den2 <- den2 * y2 + 1230.33935480374942
  ratio2 <- num2 / den2

  y3 <- trace_masks$pmax(y, 4.0)
  u <- 1 / (y3 * y3)
  num3 <- 0.0163153871373020978 * u + 0.305326634961232344
  num3 <- num3 * u + 0.360344899949804439
  num3 <- num3 * u + 0.125781726111229246
  num3 <- num3 * u + 0.0160837851487422766
  num3 <- num3 * u + 6.58749161529837803e-04
  den3 <- u + 2.56852019228982242
  den3 <- den3 * u + 1.87295284992346047
  den3 <- den3 * u + 0.527905102951428412
  den3 <- den3 * u + 0.0605183413124413191
  den3 <- den3 * u + 2.33520497626869185e-03
  ratio3 <- (0.56418958354775628695 - u * (num3 / den3)) / y3

  list(r1 = r1, ratio2 = ratio2, ratio3 = ratio3, y2 = y2, y3 = y3)
}

trace_pnorm_std <- function(z, log_p) {
  x <- -z * 0.70710678118654752440
  y <- abs(x)
  cody <- trace_erfc_pos(y)
  r2 <- exp(-cody$y2 * cody$y2) * cody$ratio2
  r3 <- trace_masks$ifelse(y >= 26.543, 0, exp(-cody$y3 * cody$y3) * cody$ratio3)
  pos <- trace_masks$ifelse(y <= 0.46875, cody$r1, trace_masks$ifelse(y <= 4.0, r2, r3))
  if (!log_p) {
    return(0.5 * trace_masks$ifelse(x < 0, 2 - pos, pos))
  }
  # Log tail avoids underflow for very negative z (large positive x).
  log_tail <- trace_masks$ifelse(
    y <= 0.46875,
    log(0.5 * cody$r1),
    trace_masks$ifelse(
      y <= 4.0,
      -cody$y2 * cody$y2 + log(0.5 * cody$ratio2),
      -cody$y3 * cody$y3 + log(0.5 * cody$ratio3)
    )
  )
  trace_masks$ifelse(x < 0, log1p(-0.5 * pos), log_tail)
}

.trace_mask_distributions <- list(
  plogis = function(
    q,
    location = 0,
    scale = 1,
    lower.tail = TRUE, # nolint: object_name_linter.
    log.p = FALSE
  ) {
    if (!any(vapply(list(q, location, scale), is_sym, logical(1)))) {
      return(stats::plogis(
        q,
        location = location,
        scale = scale,
        lower.tail = lower.tail,
        log.p = log.p
      ))
    }
    if (
      !is.logical(lower.tail) ||
        length(lower.tail) != 1L ||
        is.na(lower.tail) ||
        !is.logical(log.p) ||
        length(log.p) != 1L ||
        is.na(log.p)
    ) {
      stop("plogis() flags must be scalar logical", call. = FALSE)
    }
    z <- (q - location) / scale
    if (!lower.tail) {
      z <- -z
    }
    if (log.p) {
      # log(1 / (1 + exp(-z))) = -log1p(exp(-z)) for z >= 0, z - log1p(exp(z)) for z < 0
      neg <- z < 0
      return(trace_masks$ifelse(neg, z - log1p(exp(z)), -log1p(exp(-z))))
    }
    1 / (1 + exp(-z))
  },
  qlogis = function(
    p,
    location = 0,
    scale = 1,
    lower.tail = TRUE, # nolint: object_name_linter.
    log.p = FALSE
  ) {
    if (!any(vapply(list(p, location, scale), is_sym, logical(1)))) {
      return(stats::qlogis(
        p,
        location = location,
        scale = scale,
        lower.tail = lower.tail,
        log.p = log.p
      ))
    }
    if (
      !is.logical(lower.tail) ||
        length(lower.tail) != 1L ||
        is.na(lower.tail) ||
        !is.logical(log.p) ||
        length(log.p) != 1L ||
        is.na(log.p) ||
        log.p
    ) {
      stop("qlogis() log.p = TRUE cannot be compiled", call. = FALSE)
    }
    prob <- if (lower.tail) {
      p
    } else {
      1 - p
    }
    location + scale * log(prob / (1 - prob))
  },
  dlogis = function(x, location = 0, scale = 1, log = FALSE) {
    if (!any(vapply(list(x, location, scale), is_sym, logical(1)))) {
      return(stats::dlogis(x, location = location, scale = scale, log = log))
    }
    if (!is.logical(log) || length(log) != 1L || is.na(log)) {
      stop("dlogis() log must be scalar logical", call. = FALSE)
    }
    z <- abs((x - location) / scale)
    em <- exp(-z)
    out <- if (log) {
      -z - log(scale) - 2 * log1p(em)
    } else {
      em / (scale * (1 + em) * (1 + em))
    }
    trace_masks$ifelse(scale > 0, out, NaN)
  },
  dnorm = function(x, mean = 0, sd = 1, log = FALSE) {
    if (!any(vapply(list(x, mean, sd), is_sym, logical(1)))) {
      return(stats::dnorm(x, mean = mean, sd = sd, log = log))
    }
    if (!is.logical(log) || length(log) != 1L || is.na(log)) {
      stop("dnorm() log must be scalar logical", call. = FALSE)
    }
    z <- (x - mean) / sd
    lp <- -0.91893853320467274178 - log(sd) - 0.5 * z * z
    out <- if (log) {
      lp
    } else {
      exp(lp)
    }
    trace_masks$ifelse(sd > 0, out, NaN)
  },
  dexp = function(x, rate = 1, log = FALSE) {
    if (!any(vapply(list(x, rate), is_sym, logical(1)))) {
      return(stats::dexp(x, rate = rate, log = log))
    }
    if (!is.logical(log) || length(log) != 1L || is.na(log)) {
      stop("dexp() log must be scalar logical", call. = FALSE)
    }
    pos <- if (log) {
      log(rate) - rate * x
    } else {
      rate * exp(-rate * x)
    }
    neg_val <- if (log) {
      -Inf
    } else {
      0
    }
    out <- trace_masks$ifelse(x < 0, neg_val, pos)
    trace_masks$ifelse(rate < 0, NaN, trace_masks$ifelse(rate == 0, neg_val, out))
  },
  pexp = function(
    q,
    rate = 1,
    lower.tail = TRUE, # nolint: object_name_linter.
    log.p = FALSE
  ) {
    if (!any(vapply(list(q, rate), is_sym, logical(1)))) {
      return(stats::pexp(q, rate = rate, lower.tail = lower.tail, log.p = log.p))
    }
    if (
      !is.logical(lower.tail) ||
        length(lower.tail) != 1L ||
        is.na(lower.tail) ||
        !is.logical(log.p) ||
        length(log.p) != 1L ||
        is.na(log.p)
    ) {
      stop("pexp() flags must be scalar logical", call. = FALSE)
    }
    hq <- rate * trace_masks$pmax(q, 0)
    out <- if (lower.tail) {
      if (log.p) {
        trace_masks$ifelse(
          q <= 0,
          -Inf,
          trace_masks$ifelse(hq > 0.6931471805599453, log1p(-exp(-hq)), log(-expm1(-hq)))
        )
      } else {
        trace_masks$ifelse(q <= 0, 0, -expm1(-hq))
      }
    } else {
      if (log.p) {
        trace_masks$ifelse(q <= 0, 0, -hq)
      } else {
        trace_masks$ifelse(q <= 0, 1, exp(-hq))
      }
    }
    trace_masks$ifelse(rate < 0, NaN, out)
  },
  dweibull = function(x, shape, scale = 1, log = FALSE) {
    if (!any(vapply(list(x, shape, scale), is_sym, logical(1)))) {
      return(stats::dweibull(x, shape = shape, scale = scale, log = log))
    }
    if (!is.logical(log) || length(log) != 1L || is.na(log)) {
      stop("dweibull() log must be scalar logical", call. = FALSE)
    }
    u <- trace_masks$pmax(x, 0) / scale
    lp <- log(shape / scale) + (shape - 1) * log(u) - u^shape
    at_zero <- if (log) {
      trace_masks$ifelse(shape == 1, -log(scale), trace_masks$ifelse(shape > 1, -Inf, Inf))
    } else {
      trace_masks$ifelse(shape == 1, 1 / scale, trace_masks$ifelse(shape > 1, 0, Inf))
    }
    pos <- if (log) {
      lp
    } else {
      exp(lp)
    }
    out <- trace_masks$ifelse(
      x < 0,
      if (log) {
        -Inf
      } else {
        0
      },
      trace_masks$ifelse(x == 0, at_zero, pos)
    )
    trace_masks$ifelse(shape > 0 & scale > 0, out, NaN)
  },
  pweibull = function(
    q,
    shape,
    scale = 1,
    lower.tail = TRUE, # nolint: object_name_linter.
    log.p = FALSE
  ) {
    if (!any(vapply(list(q, shape, scale), is_sym, logical(1)))) {
      return(stats::pweibull(
        q,
        shape = shape,
        scale = scale,
        lower.tail = lower.tail,
        log.p = log.p
      ))
    }
    if (
      !is.logical(lower.tail) ||
        length(lower.tail) != 1L ||
        is.na(lower.tail) ||
        !is.logical(log.p) ||
        length(log.p) != 1L ||
        is.na(log.p)
    ) {
      stop("pweibull() flags must be scalar logical", call. = FALSE)
    }
    hq <- (trace_masks$pmax(q, 0) / scale)^shape
    out <- if (lower.tail) {
      if (log.p) {
        trace_masks$ifelse(
          q <= 0,
          -Inf,
          trace_masks$ifelse(hq > 0.6931471805599453, log1p(-exp(-hq)), log(-expm1(-hq)))
        )
      } else {
        trace_masks$ifelse(q <= 0, 0, -expm1(-hq))
      }
    } else {
      if (log.p) {
        trace_masks$ifelse(q <= 0, 0, -hq)
      } else {
        trace_masks$ifelse(q <= 0, 1, exp(-hq))
      }
    }
    trace_masks$ifelse(shape > 0 & scale > 0, out, NaN)
  },
  dlnorm = function(x, meanlog = 0, sdlog = 1, log = FALSE) {
    if (!any(vapply(list(x, meanlog, sdlog), is_sym, logical(1)))) {
      return(stats::dlnorm(x, meanlog = meanlog, sdlog = sdlog, log = log))
    }
    if (!is.logical(log) || length(log) != 1L || is.na(log)) {
      stop("dlnorm() log must be scalar logical", call. = FALSE)
    }
    lx <- log(trace_masks$pmax(x, 1e-300))
    z <- (lx - meanlog) / sdlog
    lp <- -lx - log(sdlog) - 0.91893853320467274178 - 0.5 * z * z
    out <- trace_masks$ifelse(
      x <= 0,
      if (log) {
        -Inf
      } else {
        0
      },
      if (log) {
        lp
      } else {
        exp(lp)
      }
    )
    trace_masks$ifelse(sdlog > 0, out, NaN)
  },
  pnorm = function(
    q,
    mean = 0,
    sd = 1,
    lower.tail = TRUE, # nolint: object_name_linter.
    log.p = FALSE
  ) {
    if (!any(vapply(list(q, mean, sd), is_sym, logical(1)))) {
      return(stats::pnorm(q, mean = mean, sd = sd, lower.tail = lower.tail, log.p = log.p))
    }
    if (
      !is.logical(lower.tail) ||
        length(lower.tail) != 1L ||
        is.na(lower.tail) ||
        !is.logical(log.p) ||
        length(log.p) != 1L ||
        is.na(log.p)
    ) {
      stop("pnorm() flags must be scalar logical", call. = FALSE)
    }
    z <- (q - mean) / sd
    if (!lower.tail) {
      z <- -z
    }
    trace_masks$ifelse(sd > 0, trace_pnorm_std(z, log.p), NaN)
  },
  plnorm = function(
    q,
    meanlog = 0,
    sdlog = 1,
    lower.tail = TRUE, # nolint: object_name_linter.
    log.p = FALSE
  ) {
    if (!any(vapply(list(q, meanlog, sdlog), is_sym, logical(1)))) {
      return(stats::plnorm(
        q,
        meanlog = meanlog,
        sdlog = sdlog,
        lower.tail = lower.tail,
        log.p = log.p
      ))
    }
    if (
      !is.logical(lower.tail) ||
        length(lower.tail) != 1L ||
        is.na(lower.tail) ||
        !is.logical(log.p) ||
        length(log.p) != 1L ||
        is.na(log.p)
    ) {
      stop("plnorm() flags must be scalar logical", call. = FALSE)
    }
    z <- (log(trace_masks$pmax(q, 1e-300)) - meanlog) / sdlog
    if (!lower.tail) {
      z <- -z
    }
    pos <- trace_pnorm_std(z, log.p)
    zero_val <- if (lower.tail) {
      if (log.p) {
        -Inf
      } else {
        0
      }
    } else {
      if (log.p) {
        0
      } else {
        1
      }
    }
    trace_masks$ifelse(sdlog > 0, trace_masks$ifelse(q <= 0, zero_val, pos), NaN)
  },
  qexp = function(
    p,
    rate = 1,
    lower.tail = TRUE, # nolint: object_name_linter.
    log.p = FALSE
  ) {
    if (!any(vapply(list(p, rate), is_sym, logical(1)))) {
      return(stats::qexp(p, rate = rate, lower.tail = lower.tail, log.p = log.p))
    }
    if (
      !is.logical(lower.tail) ||
        length(lower.tail) != 1L ||
        is.na(lower.tail) ||
        !is.logical(log.p) ||
        length(log.p) != 1L ||
        is.na(log.p)
    ) {
      stop("qexp() flags must be scalar logical", call. = FALSE)
    }
    if (log.p) {
      neg_log_surv <- if (lower.tail) {
        -log(-expm1(p))
      } else {
        -p
      }
      valid <- (p <= 0) & (rate > 0)
      return(trace_masks$ifelse(valid, neg_log_surv / rate, NaN))
    }
    neg_log_surv <- if (lower.tail) {
      -log1p(-p)
    } else {
      -log(p)
    }
    valid <- (p >= 0) & (p <= 1) & (rate > 0)
    trace_masks$ifelse(valid, neg_log_surv / rate, NaN)
  },
  qweibull = function(
    p,
    shape,
    scale = 1,
    lower.tail = TRUE, # nolint: object_name_linter.
    log.p = FALSE
  ) {
    if (!any(vapply(list(p, shape, scale), is_sym, logical(1)))) {
      return(stats::qweibull(
        p,
        shape = shape,
        scale = scale,
        lower.tail = lower.tail,
        log.p = log.p
      ))
    }
    if (
      !is.logical(lower.tail) ||
        length(lower.tail) != 1L ||
        is.na(lower.tail) ||
        !is.logical(log.p) ||
        length(log.p) != 1L ||
        is.na(log.p)
    ) {
      stop("qweibull() flags must be scalar logical", call. = FALSE)
    }
    if (log.p) {
      neg_log_surv <- if (lower.tail) {
        -log(-expm1(p))
      } else {
        -p
      }
      valid <- (p <= 0) & (shape > 0) & (scale > 0)
      return(trace_masks$ifelse(valid, scale * (neg_log_surv^(1 / shape)), NaN))
    }
    neg_log_surv <- if (lower.tail) {
      -log1p(-p)
    } else {
      -log(p)
    }
    valid <- (p >= 0) & (p <= 1) & (shape > 0) & (scale > 0)
    trace_masks$ifelse(valid, scale * (neg_log_surv^(1 / shape)), NaN)
  }
)
