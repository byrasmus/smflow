`%||%` <- function(x, y) {
  if (is.null(x)) {
    y
  } else {
    x
  }
}

sm_abort <- function(...) stop(paste0(...), call. = FALSE)

is_scalar_number <- function(x) {
  is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x)
}

check_name <- function(x, what) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    sm_abort(what, " must be a single non-empty string.")
  }
  invisible(x)
}

# Parse transitions given as "a -> b" strings, length-2 character vectors,
# or a two-column matrix / data frame. Returns a 2-column character matrix.
parse_transitions <- function(x) {
  if (is.null(x) || (length(x) == 0L && !is.matrix(x) && !is.data.frame(x))) {
    return(matrix(character(0), ncol = 2L, dimnames = list(NULL, c("from", "to"))))
  }
  if (is.data.frame(x) || is.matrix(x)) {
    if (ncol(x) != 2L) {
      sm_abort("For `transitions`, provide exactly two columns (from, to).")
    }
    if (is.data.frame(x)) {
      x <- as.matrix(x)
    }
    out <- matrix(as.character(x), ncol = 2L)
  } else if (is.list(x)) {
    parts <- lapply(x, function(el) {
      if (is.character(el) && length(el) == 2L) {
        return(el)
      }
      if (is.character(el) && length(el) == 1L) {
        return(split_arrow(el))
      }
      sm_abort("Each transition must be \"from -> to\" or c(from, to).")
    })
    out <- do.call(rbind, parts)
  } else if (is.character(x)) {
    out <- do.call(rbind, lapply(x, split_arrow))
  } else {
    sm_abort("Transitions must be strings like \"a -> b\", a list of pairs or a matrix.")
  }
  dimnames(out) <- list(NULL, c("from", "to"))
  out
}

split_arrow <- function(x) {
  check_name(x, "A transition")
  arrow <- regexpr("->", x, fixed = TRUE)[1L]
  if (arrow > 0L) {
    to <- substring(x, arrow + 2L)
    ends <- trimws(c(substr(x, 1L, arrow - 1L), to), whitespace = "[ \\t\\r\\n]")
    if (all(nzchar(ends)) && !grepl("->", to, fixed = TRUE)) {
      return(ends)
    }
  }
  sm_abort('Cannot parse transition "', x, '"; use "from -> to".')
}

transition_key <- function(from, to) {
  if (!length(from) || !length(to)) {
    return(character(0))
  }
  paste0(from, " -> ", to)
}

# Default number of OpenMP threads: always every processor OpenMP sees,
# unless the 'smflow.threads' option says otherwise. A chosen count is
# rejected rather than clamped, since 0 or NA would otherwise run silently on
# one thread or fail inside the solver.
default_threads <- function() {
  opt <- getOption("smflow.threads")
  if (!is.null(opt)) {
    return(as_int_param(opt, "`options(smflow.threads = )`"))
  }
  max(1L, as.integer(.sm_openmp_procs()))
}

# Threads for one call: the argument, else the session default.
resolve_threads <- function(threads) {
  if (is.null(threads)) {
    return(default_threads())
  }
  as_int_param(threads, "`threads`")
}

# Share the CPU calibration for a compiled kernel, portfolio-size bucket, and
# thread budget. The native session stores measurements and choices only.
thread_key <- function(ptr, individuals, threads) {
  .sm_thread_calibration_key(.sm_structure(ptr), as.numeric(individuals), as.integer(threads))
}

thread_session <- function() {
  if (is.null(.sm_env$threads)) {
    .sm_env$threads <- .sm_thread_session()
  }
  .sm_env$threads
}

thread_choice <- function(key, threads) {
  session <- thread_session()
  choice <- .sm_thread_choice(session, key)
  if (choice == 0L) {
    return(thread_entry(session, key, threads))
  }
  choice
}

thread_entry <- function(session, key, threads) {
  saved <- thread_saved()[[thread_hash(key)]]
  best <- if (is.list(saved) && is_scalar_number(saved$best)) {
    saved$best
  } else {
    0
  }
  .sm_thread_start(session, key, threads, best)
}

# The native engine returns timings once, when the choice is ready to save.
thread_record <- function(key, threads, used, seconds) {
  session <- thread_session()
  choice <- .sm_thread_record(session, key, used, seconds)
  if (identical(choice, FALSE)) {
    thread_entry(session, key, threads)
    choice <- .sm_thread_record(session, key, used, seconds)
  }
  if (!is.null(choice)) {
    thread_save(choice, thread_hash(key))
  }
  invisible()
}

# ---- the choice kept across sessions ------------------------------------------
# When a key's fastest count is found, it is written to `threads.tsv` in the
# compile cache via the shared C++ calibration store. The file holds only
# thread counts and times, never a number from a solve. It is tied to the
# machine (`thread_machine()`) and each entry to the installed headers, so a
# new CPU, another core count or another version of smflow measures again. A
# file that cannot be read or written is ignored: the count is then measured in
# the session, as before, and a solve never fails because of it.
thread_file <- function() file.path(cpp_cache_dir(), "threads.tsv")

thread_machine <- function() {
  if (!is.null(.sm_env$thread_machine)) {
    return(.sm_env$thread_machine)
  }
  .sm_env$thread_machine <- .sm_machine_fingerprint(as.integer(.sm_openmp_procs()))
  .sm_env$thread_machine
}

# The saved entries by hash, or an empty list when the file is missing,
# unreadable or written on another machine.
thread_saved <- function() {
  tryCatch(
    .sm_load_thread_calibrations(thread_file(), thread_machine()),
    error = function(e) list()
  )
}

# The file's name for `key`: the structure in a key can be long, and the
# headers say which kernel code was measured.
thread_hash <- function(key) {
  tryCatch(source_hash(paste(key, headers_hash("solver"), sep = "|")), error = function(e) {
    NA_character_
  })
}

thread_save <- function(choice, hash) {
  if (is.na(hash)) {
    return(invisible())
  }
  try(
    .sm_save_thread_calibration(
      thread_file(),
      thread_machine(),
      as.character(hash)[1L],
      as.integer(choice$best)[1L],
      as.integer(choice$cand),
      as.numeric(choice$times),
      as.numeric(Sys.time())
    ),
    silent = TRUE
  )
  invisible()
}

# Reuse of identical computations within one solve_model() call (tables shared
# across batches, identical functions evaluated once, compiled rows shared by
# several intensities). Never across calls. options(smflow.reuse = FALSE)
# switches it off to verify that speed does not depend on it.
reuse_enabled <- function() !isFALSE(getOption("smflow.reuse", TRUE))

# A hint about a slow evaluation path. Each kind of hint (`key`) is shown once
# per R session; options(smflow.hints = FALSE) switches hints off.
sm_hint <- function(key, ...) {
  if (isFALSE(getOption("smflow.hints", TRUE))) {
    return(invisible())
  }
  if (is.null(.sm_env$hinted)) {
    .sm_env$hinted <- new.env(parent = emptyenv())
  }
  if (isTRUE(.sm_env$hinted[[key]])) {
    return(invisible())
  }
  .sm_env$hinted[[key]] <- TRUE
  message(
    ...,
    "\nThis hint is shown once per session; ",
    "options(smflow.hints = FALSE) turns hints off."
  )
  invisible()
}

#' Number of CPU threads available to the solver
#'
#' Uses OpenMP when the package was built with OpenMP support and falls back to
#' C++17 `std::thread` workers otherwise (respecting `OMP_NUM_THREADS` and
#' `OMP_THREAD_LIMIT`).
#'
#' @return The maximum number of CPU threads available to the solver.
#' @examples
#' sm_threads_available()
#' @export
sm_threads_available <- function() .sm_openmp_threads()

# Rows of the user's `data` that a portfolio bucket or an aggregate group's
# representatives come from, kept on the subset so input errors can name the
# user's row (data_origin_rows()). Nothing else reads the attribute.
with_data_rows <- function(data, origin, rows) {
  attr(data, "sm_rows") <- if (is.null(origin)) {
    rows
  } else {
    origin[rows]
  }
  data
}

# The user's rows for `rows` of `data`; NULL when they are the same (`full`).
data_origin_rows <- function(data, rows, full = FALSE) {
  origin <- attr(data, "sm_rows", exact = TRUE)
  if (!is.null(origin)) {
    origin[rows]
  } else if (!full) {
    rows
  }
}

# Results and as.data.frame() look individuals up by `id`, so each must be
# present and distinct. The length is checked against the plan later.
check_id <- function(id) {
  if (is.null(id)) {
    return(invisible())
  }
  keys <- if (is.factor(id)) {
    as.character(id)
  } else {
    id
  }
  if (
    !is.atomic(keys) ||
      !length(keys) ||
      anyNA(keys) ||
      anyDuplicated(keys) > 0L ||
      (is.character(keys) && any(!nzchar(trimws(keys))))
  ) {
    sm_abort(
      "`id` must be a vector of unique, non-missing, non-empty identifiers, ",
      "one per individual."
    )
  }
  invisible()
}

# Add an entry to a session cache, which keeps the `limit` newest.
cache_append <- function(name, entry, limit = 64L) {
  assign(name, c(utils::tail(.sm_env[[name]], limit - 1L), list(entry)), envir = .sm_env)
  invisible()
}
