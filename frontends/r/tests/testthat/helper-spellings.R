# The same quantity written the ways a user might write it in R. Every
# spelling in a group has the same value at every point the solver evaluates
# (exactly, or up to rounding where exp/log/^ forms are exchanged), so a
# spelling that the translation gets wrong shows as a difference from the
# group's first spelling. Used by test-rcompile-model.R.
#
# Thresholds avoid the duration and time grid points (2k + 1) / 12, where a
# jump would make the value depend on the last bit of a duration.

spelling_groups <- list(
  # a municipality's factor from a parameter vector, by municipality code
  area = list(
    quote(ifelse(
      kommune == 101,
      kommune_effect[1],
      ifelse(
        kommune == 147,
        kommune_effect[2],
        ifelse(
          kommune == 461,
          kommune_effect[3],
          ifelse(kommune == 751, kommune_effect[4], kommune_effect[5])
        )
      )
    )),
    quote(
      (kommune == 101) *
        kommune_effect[1] +
        (kommune == 147) * kommune_effect[2] +
        (kommune == 461) * kommune_effect[3] +
        (kommune == 751) * kommune_effect[4] +
        (kommune == 851) * kommune_effect[5]
    ),
    quote(
      kommune_effect[1]^(kommune == 101) *
        kommune_effect[2]^(kommune == 147) *
        kommune_effect[3]^(kommune == 461) *
        kommune_effect[4]^(kommune == 751) *
        kommune_effect[5]^(kommune == 851)
    ),
    quote(exp(
      (kommune == 101) *
        log(kommune_effect[1]) +
        (kommune == 147) * log(kommune_effect[2]) +
        (kommune == 461) * log(kommune_effect[3]) +
        (kommune == 751) * log(kommune_effect[4]) +
        (kommune == 851) * log(kommune_effect[5])
    )),
    quote(pmax(
      (kommune == 101) * kommune_effect[1],
      (kommune == 147) * kommune_effect[2],
      (kommune == 461) * kommune_effect[3],
      (kommune == 751) * kommune_effect[4],
      (kommune == 851) * kommune_effect[5]
    )),
    quote(ifelse(
      kommune != 101,
      ifelse(
        kommune != 147,
        ifelse(
          kommune != 461,
          ifelse(kommune != 751, kommune_effect[5], kommune_effect[4]),
          kommune_effect[3]
        ),
        kommune_effect[2]
      ),
      kommune_effect[1]
    )),
    quote(
      (kommune == 101) *
        kommune_effect[1] +
        (kommune != 101) *
          ifelse(
            kommune < 300,
            kommune_effect[2],
            ifelse(
              kommune < 500,
              kommune_effect[3],
              ifelse(kommune < 800, kommune_effect[4], kommune_effect[5])
            )
          )
    )
  ),
  # a waiting period: 0.4 before duration 0.3, 1 after
  waiting = list(
    quote(ifelse(d >= 0.3, 1, 0.4)),
    quote(0.4 + 0.6 * (d >= 0.3)),
    quote((d >= 0.3) + 0.4 * (d < 0.3)),
    quote(1 - 0.6 * !(d >= 0.3)),
    quote(0.4^(d < 0.3)),
    quote(ifelse(d < 0.3, 0.4, 1)),
    quote(pmax(0.4, d >= 0.3)),
    quote(pmin(1, 0.4 + 1e9 * pmax(0, d - 0.3))),
    quote(0.4 + 0.6 * (d > 0.3 | d == 0.3)),
    quote(0.4 + 0.6 * !(d < 0.3)),
    quote(ifelse(d >= 0.3 & TRUE, 1, ifelse(FALSE, 0, 0.4)))
  ),
  # a factor for women, with `female` 0 or 1
  sex = list(
    quote(ifelse(female == 1, 0.62, 1)),
    quote(1 - 0.38 * (female == 1)),
    quote(0.62^female),
    quote(exp(log(0.62) * female)),
    quote((female == 1) * 0.62 + (female != 1)),
    quote((1 - female) + 0.62 * female),
    quote(ifelse(!female, 1, 0.62)),
    quote(ifelse(female, 0.62, 1)),
    quote(0.62 * (female > 0.5) + (female < 0.5))
  ),
  # a Gompertz level of attained age, in exp, power and log forms
  gompertz = list(
    quote(exp(-9.2 + 0.085 * (age + t))),
    quote(exp(-9.2) * exp(0.085 * age) * exp(0.085 * t)),
    quote(exp(0.085 * (age + t)) / exp(9.2)),
    quote(1 / exp(9.2 - 0.085 * (age + t))),
    quote(exp(0.085)^(age + t) * exp(-9.2)),
    quote(10^((-9.2 + 0.085 * (age + t)) / log(10))),
    quote(2^((-9.2 + 0.085 * (age + t)) * log2(exp(1)))),
    quote(exp(log(exp(-9.2 + 0.085 * (age + t))))),
    quote(sqrt(exp(2 * (-9.2 + 0.085 * (age + t)))))
  ),
  # a salary relativity capped to [0.6, 1.6], on the log scale or not
  income = list(
    quote(pmax(0.6, pmin(1.6, (salary / 450000)^-1.4))),
    quote(exp(pmax(log(0.6), pmin(log(1.6), -1.4 * log(salary / 450000))))),
    quote(pmin(pmax((salary / 450000)^-1.4, 0.6), 1.6)),
    quote(pmax(0.6, pmin(1.6, exp(-1.4 * (log(salary) - log(450000)))))),
    quote(pmin(1.6, pmax(0.6, 1 / (salary / 450000)^1.4)))
  ),
  # a power of duration, on the log scale or not
  decay = list(
    quote(exp(-0.7 * log(1 + d))),
    quote((1 + d)^-0.7),
    quote(1 / (1 + d)^0.7),
    quote(exp(-0.7 * log1p(d))),
    quote(2^(-0.7 * log2(1 + d))),
    quote(exp(log(1 + d) * -0.7)),
    quote(10^(-0.7 * log10(1 + d)))
  )
)

# Each group's values are scaled to about 0.5 inside the payment, so a wrong
# value moves the payment by a comparable amount in every group.
spelling_scale <- c(area = 0.5, waiting = 0.5, sex = 0.6, gompertz = 25, income = 0.4, decay = 0.7)

# A payment rate made of every spelling of a group: the sum over spellings
# of exp() of the spelling times a weight of `t`, `d` and `age`. Each term
# reads those inputs together with the spelling's own, so the translation
# compiles all of them as one part instead of splitting a spelling off and
# evaluating it in R; one module per group keeps compiling short.
spelling_group_function <- function(group) {
  scale <- spelling_scale[[group]]
  terms <- lapply(spelling_groups[[group]], function(expr) {
    bquote(exp(-.(scale) * weight * .(expr)))
  })
  total <- Reduce(function(a, b) bquote(.(a) + .(b)), terms)
  f <- function(t, d, age, female, salary, kommune, kommune_effect) NULL
  body(f) <- bquote({
    weight <- (1 + d) * (1 + 0.01 * age + 0.1 * t)
    1000 * (.(total))
  })
  environment(f) <- baseenv()
  f
}
