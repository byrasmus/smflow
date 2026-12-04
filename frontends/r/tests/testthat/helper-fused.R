has_toolchain <- function() {
  nzchar(Sys.which("g++")) ||
    nzchar(Sys.which("clang++")) ||
    nzchar(Sys.getenv("RTOOLS44_HOME")) ||
    nzchar(Sys.getenv("RTOOLS45_HOME"))
}

# the package's session state (an environment, so it can be changed in place)
sm_env <- function() smflow:::.sm_env

# Compiled CPU kernels with a fresh record of loaded modules. Pin the backend
# so device calibration cannot bypass the kernel or its diagnostic counters.
# Use the suite's kernel cache so each kernel compiles once per header change.
# `fresh = TRUE` gives an empty cache for tests of the build and its failures.
# In other tests a kernel that does not build is an error: the generic kernel
# gives the same numbers, so the fallback would hide it.
local_fused <- function(env = parent.frame(), fresh = FALSE) {
  cache <- if (fresh) withr::local_tempdir(.local_envir = env) else sm_test_cache()
  withr::local_options(
    smflow.device = "cpu",
    smflow.kernel = "fused",
    smflow.cpp_cache = cache,
    smflow.builtin_kernels = !fresh,
    .local_envir = env
  )
  e <- sm_env()
  old <- e$fused
  e$fused <- NULL
  withr::defer(e$fused <- old, envir = env)
  if (!fresh) {
    testthat::local_mocked_bindings(
      report_kernel_failure = function(what, detail, ...) {
        stop(what, ":\n", detail, call. = FALSE)
      },
      .package = "smflow",
      .env = env
    )
  }
}
n_fused <- function() {
  reg <- sm_env()$fused
  if (is.null(reg)) {
    return(0L)
  }
  sum(vapply(reg$values, function(x) is.list(x) && !is.null(x$solve), TRUE))
}
worst_diff <- function(a, e) {
  if (is.list(e)) {
    return(max(0, vapply(names(e), function(nm) worst_diff(a[[nm]], e[[nm]]), 0)))
  }
  a <- as.numeric(a)
  e <- as.numeric(e)
  if (length(a) != length(e)) {
    return(Inf)
  }
  if (!length(e)) {
    return(0)
  }
  max(abs(a - e)) / max(1e-300, max(abs(e)))
}
with_kernel <- function(kernel, expr) withr::with_options(list(smflow.kernel = kernel), expr)
