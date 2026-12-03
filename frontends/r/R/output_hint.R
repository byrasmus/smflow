# Recording every step is the default. With many individuals it fills memory,
# so say so once when it was not asked for and the arrays pass one gibibyte.
hint_large_output <- function(plan, limit = 2^30) {
  views <- plan$ir$cf$views
  if (!length(views)) {
    states <- if (is.null(plan$probability)) 0L else plan$S
    bytes <- 8 * states * as.double(plan$n) * plan$grid$N
  } else {
    streamed <- sum(vapply(
      views,
      function(view) if (isTRUE(view$terminal)) 0L else length(view$leaves),
      0L
    ))
    states <- if (is.null(plan$probability)) 0L else plan$S
    bytes <- 8 * (states + streamed) * as.double(plan$n) * plan$grid$N
  }
  if (bytes > limit) {
    sm_hint(
      "record_interval",
      "This solve records every step: about ",
      format_bytes(bytes),
      " of output. Set `record_interval` (1 records once per time unit), or ask for ",
      "cumulated views; sm_check() shows the size of every output."
    )
  }
  invisible()
}
