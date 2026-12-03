test_that("state_space validates its input", {
  expect_error(state_space(c("a", "a"), "a -> a"), "Duplicate state")
  expect_error(state_space(c("a", "b"), "a -> c"), "unknown state")
  expect_error(state_space(c("a", "b"), "a -> a"), "Self-transitions")
  expect_error(state_space(c("a", "b"), c("a -> b", "a -> b")), "Duplicate transition")
  expect_error(state_space(c(" a", "b"), " a -> b"), "' a' starts or ends with whitespace")
  ss <- state_space(c("a", "b", "c"), list(c("a", "b"), "b -> c", c("b", "a")))
  expect_equal(ss_exits(ss, "b"), c("b -> a", "b -> c"))
  expect_equal(ss_absorbing(ss), "c")
  expect_equal(ss_sources(ss, "a"), "b")
  expect_equal(ss_reachable_from(ss, "b"), c("b", "a", "c"))
  expect_true(ss_has_transition(ss, "a", "b"))
  expect_equal(ss_state_index(ss, "c"), 3L)
})

test_that("transition tables require exactly two columns even when empty", {
  states <- c("a", "b")
  edges <- data.frame(from = "a", to = "b")
  expect_identical(state_space(states, edges)$keys, "a -> b")
  expect_error(
    state_space(states, transform(edges, ignored = TRUE)),
    "transitions.*exactly two columns"
  )
  expect_error(
    state_space(states, matrix(character(), nrow = 0, ncol = 3)),
    "transitions.*exactly two columns"
  )
})

test_that("state spaces round-trip through JSON", {
  skip_if_not_installed("jsonlite")
  ss <- ss_id()
  f <- withr::local_tempfile(fileext = ".json")
  ss_to_json(ss, f)
  ss2 <- ss_from_json(f)
  expect_equal(ss2$states, ss$states)
  expect_equal(ss2$keys, ss$keys)
})

test_that("a state space file must have the layout ss_to_json() writes", {
  skip_if_not_installed("jsonlite")
  read_text <- function(text) {
    f <- withr::local_tempfile(fileext = ".json")
    writeLines(text, f, useBytes = TRUE)
    ss_from_json(f)
  }
  # Each of these used to load as a different state space without a message:
  # a dropped null state, a misspelt key that removed every transition, and
  # endpoints read by position from an object.
  expect_error(read_text('{"states": ["a", null, "b"], "transitions": []}'), "`states`")
  expect_error(read_text('{"states": ["a", "b"], "transition": [["a", "b"]]}'), "`transitions`")
  expect_error(
    read_text('{"states": ["a", "b"], "transitions": [{"to": "b", "from": "a"}]}'),
    "\\[from, to\\]"
  )
  expect_error(read_text('{"states": [["a", "b"]], "transitions": []}'), "`states`")
  expect_error(read_text("{"), "is not valid JSON")
  expect_error(ss_from_json(file.path(tempdir(), "no-such-state-space.json")), "does not exist")
  expect_error(ss_to_json(ss_id(), c("a.json", "b.json")), "`path` must be a single file path")

  # Names that need escaping and an absorbing-only space round-trip exactly.
  ss <- state_space(c("råd \"x\"", "a\\b", "end"), c("råd \"x\" -> end", "a\\b -> end"))
  f <- withr::local_tempfile(fileext = ".json")
  ss_to_json(ss, f)
  expect_identical(ss_from_json(f)$keys, ss$keys)
  lone <- state_space("only", character(0))
  ss_to_json(lone, f)
  expect_identical(ss_states(ss_from_json(f)), "only")
})

test_that("missing transition endpoints cannot name the literal NA state", {
  states <- c("NA", "end")
  ss <- state_space(states, "NA -> end")
  expect_true(ss_has_transition(ss, "NA", "end"))
  expect_error(ss_has_transition(ss, NA_character_, "end"), "`from`.*NA")
  expect_error(state_space(states, list(c(NA_character_, "end"))), "`transitions`.*NA")
})

test_that("initial state declarations reject logical indices and missing names", {
  expect_error(initial_per_individual(TRUE), "names or.*indices")
  expect_error(
    initial_per_individual("alive", initial_states = NA_character_),
    "`initial_states`.*NA"
  )
  components <- stats::setNames(list(list(mass = 1, duration = 0)), NA_character_)
  expect_error(initial_distribution(components), "`components`.*named list")
})
