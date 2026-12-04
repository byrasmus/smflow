test_that("portfolio allocation rejects lengths beyond R's vector limit", {
  expect_error(
    .sm_assemble_portfolio_prob(
      list(),
      list(),
      list(),
      2L,
      1L,
      2^28L,
      2^27L,
      1L,
      3L,
      "probability"
    ),
    "Portfolio probability output is too large"
  )
  expect_error(
    .sm_assemble_portfolio_cf(list(), list(), 2^28L, 2^27L, TRUE),
    "Portfolio cashflow output is too large"
  )
})

test_that("portfolio assembly verifies R buffer shapes before borrowing them", {
  expect_error(
    .sm_assemble_portfolio_prob(
      list(matrix(1, 2L, 2L)),
      list(1L),
      list(),
      1L,
      1L,
      2L,
      1L,
      1L,
      2L,
      "probability"
    ),
    "bucket probability array dimensions"
  )
  expect_error(
    .sm_assemble_portfolio_cf(list(matrix(1, 2L, 2L)), list(1L), 2L, 1L, TRUE),
    "streamed cashflow dimensions"
  )
  expect_error(
    .sm_assemble_portfolio_cf(list(c(1, 2)), list(1L), 0L, 1L, FALSE),
    "terminal cashflow length"
  )
})
