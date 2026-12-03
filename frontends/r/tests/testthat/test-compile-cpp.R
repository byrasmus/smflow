# Compiling sm_cpp() code: the hints it gives and the key of its cache. Each
# test compiles into an empty folder, since what it tests is the compiling
# itself (kept apart from test-engine.R so each file stays within its time
# budget).

test_that("sm_cpp() falls back to scalar code and says so when SIMD is required", {
  skip_on_cran()
  skip_if_not(has_compiler(), "no C++ toolchain")
  withr::local_options(smflow.cpp_cache = withr::local_tempdir())
  scalar_only <- "double v = d > 1.0 ? 0.02 : 0.01; return v * salary / 1e5;"
  f <- sm_cpp(scalar_only, data = "salary")
  expect_s3_class(f, "sm_spec")
  expect_error(sm_cpp(scalar_only, data = "salary", simd = TRUE), "as SIMD code.*select")
  # the failed SIMD attempt is remembered: asking again gives the same answer
  expect_error(sm_cpp(scalar_only, data = "salary", simd = TRUE), "as SIMD code")
  expect_s3_class(sm_cpp(scalar_only, data = "salary"), "sm_spec")
})


test_that("the sm_cpp() cache key follows the contents of the installed headers", {
  hash <- smflow:::headers_hash()
  expect_match(hash, "^[0-9a-f]{32}$")
  expect_identical(smflow:::headers_hash(), hash)
  inc <- system.file("include", package = "smflow")
  native_deps <- smflow:::header_deps(
    inc,
    c("smflow_plugin.h", "smflow/r_ops.h", "smflow/xgboost.h")
  )
  expect_true(all(
    c("smflow_plugin.h", "smflow/plugin.h", "smflow/fastmath.h", "smflow/simd.h") %in% native_deps
  ))
  expect_false(any(c("smflow/solver.h", "smflow/plan.h", "smflow/fused.h") %in% native_deps))
  fused_deps <- smflow:::header_deps(inc, "smflow/fused.h")
  expect_true(all(
    c("smflow/fused.h", "smflow/kernel.h", "smflow/fastmath.h", "smflow/simd.h") %in% fused_deps
  ))
  expect_false(any(c("smflow/solver.h", "smflow/plan.h") %in% fused_deps))
  skip_on_cran()
  skip_if_not(has_compiler(), "no C++ toolchain")
  dir <- withr::local_tempdir()
  withr::local_options(smflow.cpp_cache = dir, smflow.hints = FALSE)
  modules <- function() length(list.files(dir, pattern = paste0("\\", .Platform$dynlib.ext, "$")))
  sm_cpp("0.1 + 0.0 * d", simd = FALSE)
  expect_identical(modules(), 1L)
  sm_cpp("0.1 + 0.0 * d", simd = FALSE) # same code, same headers: reused
  expect_identical(modules(), 1L)
  # headers with other contents: the cached module must not be reused
  env <- smflow:::.sm_env
  old_hash <- env$headers_hash
  withr::defer(env$headers_hash <- old_hash)
  env$headers_hash <- "0123456789abcdef0123456789abcdef"
  sm_cpp("0.1 + 0.0 * d", simd = FALSE)
  expect_identical(modules(), 2L)
})

test_that("compile flags stored by an earlier version are chosen again", {
  skip_on_cran()
  skip_if_not(has_compiler(), "no C++ toolchain")
  withr::local_options(smflow.cpp_cache = withr::local_tempdir(), smflow.cpp_native_isa = TRUE)
  env <- smflow:::.sm_env
  old <- env$compile_flags_native
  withr::defer(env$compile_flags_native <- old)
  stored <- smflow:::cpp_toolchain_new()
  stored$compile_flags_native <- "-DSM_STORED_FLAGS"
  smflow:::cpp_toolchain_write_disk(stored)
  env$compile_flags_native <- NULL
  expect_identical(smflow:::cpp_compile_flags(), "-DSM_STORED_FLAGS")
  stored$version <- stored$version - 1L
  smflow:::cpp_toolchain_write_disk(stored)
  env$compile_flags_native <- NULL
  # without this flag Clang leaves the kernels' SIMD multiply-adds unfused
  expect_match(smflow:::cpp_compile_flags(), "-ffp-contract=fast", fixed = TRUE)
})

test_that("sm_cpp() says so when it falls back to scalar code", {
  skip_on_cran()
  skip_if_not(has_compiler(), "no C++ toolchain")
  skip_if_not(smflow:::.sm_simd_available(), "no SIMD support in this build")
  withr::local_options(smflow.cpp_cache = withr::local_tempdir(), smflow.hints = TRUE)
  env <- smflow:::.sm_env
  old <- env$hinted
  withr::defer(env$hinted <- old)
  env$hinted <- NULL
  expect_message(
    f <- sm_cpp("double v = d > 1.0 ? 0.02 : 0.01; return v;"),
    "N09:.*compiled as scalar code"
  )
  withr::local_options(smflow.report = TRUE)
  ss <- state_space(c("alive", "dead"), "alive -> dead")
  m <- build_model(ss, transitions = list("alive -> dead" = f))
  scalar <- solve_model(m, "alive", 2, 4)
  expect_identical(sm_report(scalar)$table$code, "N09")
  env$hinted <- NULL
  expect_message(vector <- sm_cpp("select(d > 1.0, 0.02, 0.01)"), NA)
  m_vec <- build_model(ss, transitions = list("alive -> dead" = vector))
  simd <- solve_model(m_vec, "alive", 2, 4)
  expect_identical(sm_report(simd)$table$code, "")
  expect_equal(simd$probability, scalar$probability, tolerance = 1e-12)
  expect_message(sm_cpp("double v = d > 1.0 ? 0.03 : 0.01; return v;", simd = FALSE), NA)
})

test_that("dual-pack SIMD matches scalar across single-point, dual, single-pack and padded rows", {
  skip_on_cran()
  skip_if_not(has_compiler(), "no C++ toolchain")
  skip_if_not(smflow:::.sm_simd_available(), "no SIMD support in this build")
  local_test_cache()
  withr::local_options(smflow.hints = FALSE)
  code <- "
    real h[8], y[8];
    const real z = 0.01 * age + 0.1 * t + 0.2 * d;
    for (int j = 0; j < 8; ++j) h[j] = sin(z * (j + 1) * 0.25);
    sm_affine(y, h, w_, b_, 8, 8);
    real acc = 0.0;
    for (int j = 0; j < 8; ++j) acc += tanh(y[j]);
    const real gate = select(d > 0.5, sm_lookup(tab_, d * 4.0, 6), sm_interp(tab_, d * 4.0, 6));
    return 0.02 + 0.01 * exp(0.1 * acc) + 0.005 * gate;
  "
  p_spec <- c(w = 64, b = 8, tab = 6)
  f_simd <- sm_cpp(code, data = "age", params = p_spec, simd = TRUE)
  f_scal <- sm_cpp(code, data = "age", params = p_spec, simd = FALSE)
  w <- sin(seq_len(64) * 0.31) * 0.25
  b <- cos(seq_len(8) * 0.5) * 0.1
  tab <- c(0.1, 0.3, 0.2, 0.5, 0.4, 0.6)
  pars <- list(w = w, b = b, tab = tab)
  dat <- data.frame(age = c(35, 50, 65))
  ss <- state_space(c("a", "b", "c"), c("a -> b", "b -> c"))
  # Horizon 5 x 4 = 20 steps exercises row lengths 1..20 (n==1, pack, dual_pack, padded tail).
  run <- function(fn) {
    m <- build_model(ss, transitions = list("a -> b" = fn, "b -> c" = fn))
    solve_model(m, "a", 5L, 4L, data = dat, params = pars, threads = 1L)
  }
  r_simd <- run(f_simd)
  r_scal <- run(f_scal)
  expect_equal(r_simd$probability, r_scal$probability, tolerance = 1e-12)
})
