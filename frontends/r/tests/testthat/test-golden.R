# Golden output: the complete results of the models in helper-golden-cases.R
# must stay the same. This is the safety net for performance work:
#   - an optimisation may change how results are computed, but not the results;
#   - a change that moves every internal path the same way slips past the
#     cross-checks in test-engine.R, but not past this file.
#
# Tolerance: 1e-12 absolute plus 1e-12 relative to each expected value. Reordered
# floating-point sums and fused multiply-add (chosen at run time on CPUs with
# AVX2) change the last bits, around 1e-15 relative. A wrong formula, a missed
# term or a shifted index changes results by far more.
#
# If a change is meant to alter results (a numerical improvement), regenerate
# the files, verify the new results against the independent implementation before
# writing them, and give the reason in NEWS.md.

test_that("every golden case reproduces its stored result", {
  cases <- golden_cases()
  files <- list.files(test_path("golden"), pattern = "\\.rds$")
  expect_setequal(sub("\\.rds$", "", files), names(cases))
  for (nm in names(cases)) {
    expected <- readRDS(test_path("golden", paste0(nm, ".rds")))
    actual <- golden_payload(cases[[nm]]())
    expect_identical(actual$states, expected$states, info = nm)
    expect_equal(actual$times, expected$times, tolerance = 1e-14, info = nm)
    if (is.null(expected$probability)) {
      expect_null(actual$probability, info = nm)
    } else {
      expect_tree_equal(
        actual$probability,
        expected$probability,
        tol = 1e-12,
        path = paste0(nm, "$probability"),
        check_labels = TRUE
      )
    }
    if (is.null(expected$cashflows)) {
      expect_null(actual$cashflows, info = nm)
    } else {
      expect_tree_equal(
        actual$cashflows,
        expected$cashflows,
        tol = 1e-12,
        path = paste0(nm, "$cashflows"),
        check_labels = TRUE
      )
    }
  }
})

test_that("golden comparison detects lost labels and small payments", {
  payments <- array(
    c(1e12, 0.25),
    dim = c(1L, 2L),
    dimnames = list(time = "1", individual = c("a", "b"))
  )
  unlabeled <- payments
  dimnames(unlabeled) <- NULL
  expect_comparison_failure(
    expect_tree_equal(unlabeled, payments, tol = 1e-12, path = "payment axes", check_labels = TRUE),
    "payment axes"
  )

  missing_payment <- payments
  missing_payment[1L, 2L] <- 0
  expect_comparison_failure(
    expect_tree_equal(missing_payment, payments, tol = 1e-12),
    "element 2"
  )
})
