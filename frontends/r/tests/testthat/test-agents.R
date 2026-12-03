# The skill file for AI coding agents (sm_agent_skill(), sm_setup_skill()), and
# the recipes it and the vignette recommend, checked against closed forms.

test_that("the installed skill file has the frontmatter agents read", {
  path <- sm_agent_skill()
  expect_true(file.exists(path))
  lines <- readLines(path, warn = FALSE)
  expect_identical(lines[1L], "---")
  expect_identical(lines[2L], "name: smflow")
  expect_match(lines[3L], "^description: Use when writing R code with the smflow package")
  expect_identical(lines[4L], "---")
})

test_that("every exported function the skill names exists", {
  text <- paste(readLines(sm_agent_skill(), warn = FALSE), collapse = "\n")
  pattern <- paste0(
    "\\b(?:(?:sm|cf|view|prob|ss|initial|glm|intensity|bind)_[a-z0-9_.]+",
    "|state_space|build_model|cashflows|solve_model)(?=\\()"
  )
  called <- unique(regmatches(
    text,
    gregexpr(pattern, text, perl = TRUE)
  )[[1L]])
  expect_true(all(c("sm_glm", "glm_to_r", "solve_model", "prob_full", "view_table") %in% called))
  exported <- getNamespaceExports("smflow")
  expect_identical(setdiff(called, exported), character(0))
})

test_that("sm_agent_skill() copies the file and protects an existing copy", {
  dir <- file.path(withr::local_tempdir(), "skills", "smflow")
  dest <- sm_agent_skill(dir)
  expect_identical(dest, file.path(dir, "SKILL.md"))
  expect_identical(readLines(dest), readLines(sm_agent_skill()))
  writeLines("local edits", dest)
  expect_error(sm_agent_skill(dir), "exists; use `overwrite = TRUE`")
  expect_identical(readLines(dest), "local edits")
  sm_agent_skill(dir, overwrite = TRUE)
  expect_identical(readLines(dest), readLines(sm_agent_skill()))
  expect_error(sm_agent_skill(c("a", "b")), "single non-empty string")
  expect_error(sm_agent_skill(dir, overwrite = NA), "TRUE or FALSE")
})

test_that("sm_setup_skill() writes the skill only under the folder it is given", {
  withr::local_dir(withr::local_tempdir())
  expect_error(sm_setup_skill(), "Name the agent's folder")
  expect_identical(list.files(all.files = TRUE, no.. = TRUE), character(0))
  expect_message(dest <- sm_setup_skill(".agents"), "SKILL.md")
  expect_identical(dest, file.path(".agents", "skills", "smflow", "SKILL.md"))
  installed <- readLines(sm_agent_skill())
  expect_identical(readLines(dest), installed)
  # an up-to-date copy is no error; a differing one is kept unless asked
  expect_no_error(suppressMessages(sm_setup_skill(".agents")))
  writeLines("local edits", dest)
  expect_error(sm_setup_skill(".agents"), "exists; use `overwrite = TRUE`")
  expect_identical(readLines(dest), "local edits")
  suppressMessages(sm_setup_skill(".agents", overwrite = TRUE))
  expect_identical(readLines(dest), installed)
  other <- suppressMessages(sm_setup_skill(".claude"))
  expect_identical(other, file.path(".claude", "skills", "smflow", "SKILL.md"))
  expect_identical(readLines(other), installed)
  expect_error(sm_setup_skill(c("a", "b")), "single non-empty string")
  expect_error(sm_setup_skill(".agents", overwrite = NA), "TRUE or FALSE")
})

test_that("the recipes give their closed forms", {
  # constant intensity mu over H years from duration 0, so d = t while alive;
  # midpoint quadrature with 12 steps per year is accurate to about 1e-5
  mu <- 0.05
  horizon <- 10
  ss <- state_space(c("alive", "dead"), "alive -> dead")
  res <- solve_model(
    build_model(ss, transitions = list("alive -> dead" = mu)),
    "alive",
    horizon,
    12,
    probability = NULL,
    threads = 1,
    cashflows = cashflows(
      ss,
      time = cf_state_rate(alive = 1),
      deaths = cf_transition_lump("alive -> dead" = 1),
      duration = cf_state_rate(alive = function(d) d),
      waiting = cf_state_rate(alive = function(d) as.numeric(d >= 2)),
      at_7 = cf_scheduled_event(when = 7, alive = 1),
      beyond = cf_scheduled_event(when = horizon, alive = 1)
    ),
    views = list(v = view_raw(cumulate = TRUE))
  )$cashflows$v
  expect_equal(res$time, (1 - exp(-mu * horizon)) / mu, tolerance = 1e-5)
  expect_equal(res$deaths, 1 - exp(-mu * horizon), tolerance = 1e-5)
  expect_equal(res$duration, (1 - exp(-mu * horizon) * (1 + mu * horizon)) / mu^2, tolerance = 1e-5)
  expect_equal(res$waiting, (exp(-mu * 2) - exp(-mu * horizon)) / mu, tolerance = 1e-5)
  # an event sees the state at the start of its step, so exactly exp(-mu * 7)
  expect_equal(res$at_7, exp(-mu * 7), tolerance = 1e-12)
  expect_identical(res$beyond, 0)
  expect_stored(list(cashflows = list(v = res)), "agents", "recipes", parts = "cashflows")
})
