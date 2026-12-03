test_that("GPU device discovery and device option validation work without a GPU SDK", {
  devs <- smflow:::.sm_gpu_devices()
  expect_s3_class(devs, "data.frame")
  expect_true(all(
    c(
      "index",
      "name",
      "vendor",
      "compute_units",
      "subgroup_width",
      "fp64_tier",
      "vram_gb",
      "est_fp64_gflops",
      "fp64_ok",
      "reason"
    ) %in%
      names(devs)
  ))

  ss <- state_space(c("alive", "dead"), "alive -> dead")
  m <- build_model(ss, list("alive -> dead" = function(t, age) 0.01 + 0.0005 * (age + t)))
  df <- data.frame(age = c(30, 50, 70))

  old <- options(smflow.device = "invalid_backend")
  on.exit(options(old), add = TRUE)
  expect_error(
    solve_model(m, "alive", horizon = 2, steps_per_unit = 4, data = df, threads = 1),
    "smflow.device"
  )
  expect_error(
    solve_model(
      m,
      "alive",
      horizon = 2,
      steps_per_unit = 4,
      data = df,
      threads = 1,
      device = "bogus"
    ),
    "device"
  )
  expect_error(
    sm_check(m, "alive", horizon = 2, steps_per_unit = 4, data = df, device = "bogus"),
    "device"
  )
  withr::with_options(list(smflow.device = "gpu", smflow.gpu_precision = "fp16"), {
    expect_error(
      solve_model(m, "alive", horizon = 2, steps_per_unit = 4, data = df, threads = 1),
      "smflow.gpu_precision"
    )
  })

  options(smflow.device = "auto")
  res_auto <- solve_model(m, "alive", horizon = 2, steps_per_unit = 4, data = df, threads = 1)
  rep_auto <- smflow:::.sm_gpu_last_report()
  expect_true(rep_auto$mode %in% c("cpu", "gpu-1d", "gpu-2d-coop", "gpu-cohort"))
  expect_identical(attr(res_auto, "device"), rep_auto$mode)
  expect_true(all(is.finite(res_auto$probability)))

  # sm_devices() lists CPU always, and works cleanly with no GPU available
  d_all <- sm_devices()
  expect_s3_class(d_all, "sm_devices")
  expect_true("cpu" %in% d_all$type)
  expect_true(all(
    c(
      "index",
      "type",
      "name",
      "vendor",
      "driver",
      "compute_units",
      "vram_gb",
      "fp64_ok",
      "usable",
      "reason"
    ) %in%
      names(d_all)
  ))
  expect_output(print(d_all), "<sm_devices>")

  withr::with_options(list(smflow.gpu_simulate_unavailable = TRUE), {
    d_cpu <- sm_devices()
    expect_identical(nrow(d_cpu), 1L)
    expect_identical(d_cpu$type, "cpu")
    expect_true(d_cpu$usable)
    expect_false(has_fp64_test_gpu())
    expect_output(print(d_cpu), "No OpenCL GPU detected")
    r_cpu <- solve_model(
      m,
      "alive",
      horizon = 2,
      steps_per_unit = 4,
      data = df,
      threads = 1,
      device = "auto"
    )
    expect_identical(attr(r_cpu, "device"), "cpu")
    expect_equal(r_cpu$probability, res_auto$probability, tolerance = 1e-12)
  })
})

test_that("GPU integer options reject fractional and out-of-range values before fallback", {
  ss <- state_space(c("alive", "dead"), "alive -> dead")
  model <- build_model(ss, list("alive -> dead" = 0.1))
  withr::local_options(smflow.gpu_simulate_unavailable = TRUE)
  invalid <- list(
    smflow.gpu_device = c(-2, 1.25, .Machine$integer.max + 1, Inf),
    smflow.gpu_max_chunk = c(-1, 1.25, .Machine$integer.max + 1, Inf)
  )
  for (setting in names(invalid)) {
    for (value in invalid[[setting]]) {
      withr::with_options(
        stats::setNames(list(value), setting),
        expect_error(
          solve_model(model, "alive", 1, 2, threads = 1L, device = "gpu"),
          paste0(setting, ".*whole number")
        )
      )
    }
  }
})

test_that("a full device cache persists the next GPU workload it measures", {
  devices <- sm_devices()
  skip_if_not(any(devices$type == "gpu" & devices$usable), "no usable float64 OpenCL GPU")
  machine <- smflow:::thread_machine()
  saved <- withr::local_tempfile()
  smflow:::.sm_gpu_cache_save(saved, machine)
  withr::defer({
    smflow:::.sm_gpu_reset_cache()
    smflow:::.sm_gpu_cache_load(saved, machine)
    smflow:::gpu_reset_probe_state()
  })
  smflow:::.sm_gpu_reset_cache()
  smflow:::gpu_reset_probe_state()
  dir <- withr::local_tempdir()
  withr::local_options(smflow.cpp_cache = dir, smflow.gpu_fallback = FALSE)
  path <- file.path(dir, "devices.tsv")
  keys <- paste0("test_workload_", seq_len(256L))
  header <- paste("smflow-cal-v1", "devices", machine, sep = "\t")
  writeLines(c(header, paste(keys, 0, 1, "gpu-1d", 0, 1, sep = "\t")), path)

  states <- state_space(c("alive", "dead"), "alive -> dead")
  model <- build_model(states, list("alive -> dead" = 0.1))
  result <- solve_model(model, "alive", 1, 2, threads = 1L, device = "gpu:1d")
  persisted <- readLines(path)
  expect_identical(attr(result, "device"), "gpu-1d")
  expect_identical(persisted[1L], header)
  expect_length(persisted, 257L)
  expect_length(setdiff(sub("\t.*", "", persisted[-1L]), keys), 1L)
})

test_that("GPU fallback warns once, the probe blocks bad drivers, and the cache stores timings", {
  ss <- state_space(c("alive", "dead"), "alive -> dead")
  m <- build_model(ss, list("alive -> dead" = function(t, age) 0.01 + 0.0005 * (age + t)))
  df <- data.frame(age = c(30, 50, 70))
  ref <- solve_model(
    m,
    "alive",
    horizon = 2,
    steps_per_unit = 4,
    data = df,
    threads = 1,
    device = "cpu"
  )

  # simulated failure kinds fall back to CPU with exact match and one warning per reason
  cache_dir <- withr::local_tempdir()
  withr::local_options(
    smflow.cpp_cache = cache_dir,
    smflow.hints = FALSE,
    smflow.gpu_fallback = TRUE
  )
  on.exit(smflow:::gpu_reset_probe_state(), add = TRUE)
  smflow:::gpu_reset_probe_state()

  for (kind in c("no_fp64", "build", "oom", "lost", "exec")) {
    smflow:::gpu_reset_probe_state()
    withr::with_options(list(smflow.gpu_simulate_failure = kind), {
      if (kind == "no_fp64" || nrow(smflow:::.sm_gpu_devices()) > 0L) {
        expect_warning(
          r1 <- solve_model(
            m,
            "alive",
            horizon = 2,
            steps_per_unit = 4,
            data = df,
            threads = 1,
            device = "gpu"
          ),
          "GPU execution fell back to CPU"
        )
        expect_no_warning(
          r2 <- solve_model(
            m,
            "alive",
            horizon = 2,
            steps_per_unit = 4,
            data = df,
            threads = 1,
            device = "gpu"
          )
        )
        expect_identical(attr(r1, "device"), "cpu")
        expect_equal(r1$probability, ref$probability, tolerance = 0)
        expect_equal(r2$probability, ref$probability, tolerance = 0)
      }
    })
  }

  # isolated driver safety probe blocks a failing driver fingerprint
  devs <- smflow:::.sm_gpu_devices()
  if (nrow(devs) > 0L && any(devs$fp64_ok)) {
    smflow:::gpu_reset_probe_state()
    expect_warning(
      smflow:::gpu_ensure_probed(runner = function(idx) {
        list(ok = FALSE, reason = "simulated driver crash")
      }),
      "GPU driver safety probe failed"
    )
    d_blocked <- sm_devices()
    expect_false(any(d_blocked$usable[d_blocked$type == "gpu"]))
    smflow:::gpu_reset_probe_state()
    unlink(smflow:::gpu_probe_file())
  }

  # devices.tsv stores only machine id, timings and mode names (no numerical results)
  smflow:::.sm_gpu_reset_cache()
  smflow:::device_cache_save()
  if (file.exists(smflow:::device_cache_file())) {
    lines <- readLines(smflow:::device_cache_file(), warn = FALSE)
    expect_true(startsWith(lines[1L], "smflow-cal-v1\tdevices\t"))
    # key, CPU ms, GPU ms, GPU mode, and whether each was measured
    expect_true(all(lengths(strsplit(lines[-1L], "\t", fixed = TRUE)) == 6L))
  }
})

test_that("GPU persists OpenCL binaries on disk and recovers cleanly from corrupted cache files", {
  devs <- smflow:::.sm_gpu_devices()
  skip_if_not(nrow(devs) > 0L && any(devs$fp64_ok), "no IEEE-754 float64 OpenCL GPU available")
  cache_dir <- withr::local_tempdir()
  withr::local_options(
    smflow.cpp_cache = cache_dir,
    smflow.hints = FALSE,
    smflow.gpu_fallback = FALSE
  )
  withr::defer({
    smflow:::.sm_gpu_set_cache_dir("")
    smflow:::.sm_gpu_clear_programs()
  })

  ss <- state_space(c("alive", "dead"), "alive -> dead")
  m <- build_model(ss, list("alive -> dead" = function(t, age) 0.01 + 0.0005 * (age + t)))
  df <- data.frame(age = c(35, 50, 65))
  ref <- solve_model(
    m,
    "alive",
    horizon = 2,
    steps_per_unit = 4,
    data = df,
    threads = 1,
    device = "cpu"
  )

  smflow:::.sm_gpu_clear_programs()
  r1 <- solve_model(
    m,
    "alive",
    horizon = 2,
    steps_per_unit = 4,
    data = df,
    threads = 1,
    device = "gpu:1d"
  )
  expect_equal(r1$probability, ref$probability, tolerance = 1e-12)
  bins <- list.files(file.path(cache_dir, "opencl"), pattern = "\\.clbin$", full.names = TRUE)
  expect_true(length(bins) >= 1L)

  # Reload from disk binary after dropping in-RAM program cache
  smflow:::.sm_gpu_clear_programs()
  r2 <- solve_model(
    m,
    "alive",
    horizon = 2,
    steps_per_unit = 4,
    data = df,
    threads = 1,
    device = "gpu:1d"
  )
  expect_equal(r2$probability, ref$probability, tolerance = 1e-12)

  # Corrupting the cached binary falls back transparently to source compilation
  writeBin(charToRaw("CORRUPT_BINARY"), bins[1L])
  smflow:::.sm_gpu_clear_programs()
  r3 <- solve_model(
    m,
    "alive",
    horizon = 2,
    steps_per_unit = 4,
    data = df,
    threads = 1,
    device = "gpu:1d"
  )
  expect_equal(r3$probability, ref$probability, tolerance = 1e-12)
})
