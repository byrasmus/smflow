# Run from the repository root with Quarto, Pandoc and the R documentation dependencies.

render_document <- function(path) {
  setwd(dirname(path))
  input <- basename(path)
  output <- "render-check.html"
  if (endsWith(tolower(input), ".qmd")) {
    quarto <- Sys.getenv("SMFLOW_QUARTO", Sys.which("quarto"))
    if (!nzchar(quarto)) {
      stop(
        "Install Quarto or set SMFLOW_QUARTO to its executable.",
        call. = FALSE
      )
    }
    processx::run(
      quarto,
      c("render", input, "--to", "html", "--output", output),
      echo = TRUE
    )
  } else {
    options(smflow.device = "cpu")
    cache <- Sys.getenv("SMFLOW_RENDER_CACHE")
    if (nzchar(cache)) {
      options(smflow.cpp_cache = cache)
    }
    rmarkdown::render(input, output_file = output, quiet = TRUE)
  }

  if (!file.exists(output)) {
    stop("The renderer did not create an HTML document.", call. = FALSE)
  }
  html <- readLines(output, warn = FALSE, encoding = "UTF-8")
  if (
    !any(grepl("<h[1-6][ >]", html)) ||
      !any(grepl("</body>", html, fixed = TRUE))
  ) {
    stop(
      "The rendered document has no heading or is incomplete.",
      call. = FALSE
    )
  }
  has_table <- grepl("<table[ >]", html)
  has_plot <- grepl("<img[ >].*(data:image/|figure-html/)", html)
  has_output <- grepl(
    "#&gt;[[:space:]]+.*[[:digit:]]|<pre><code>\\[[0-9]+\\][[:space:]]+[-+]?[[:digit:]]",
    html
  )
  if (!any(has_table | has_plot | has_output)) {
    stop(
      "No rendered table, plot, or numerical output in ",
      path,
      ".",
      call. = FALSE
    )
  }
  if (
    identical(input, "benchmark.qmd") &&
      (sum(has_table) < 2L ||
        !all(vapply(
          c("GLM fit timings", "Projection timings"),
          function(caption) {
            any(grepl(caption, html[grepl("<caption[ >]", html)], fixed = TRUE))
          },
          logical(1)
        )))
  ) {
    stop(
      "The benchmark must render both measured timing tables.",
      call. = FALSE
    )
  }
}

stage_sources <- function(files, directory) {
  for (group in split(files, dirname(files))) {
    target <- file.path(directory, dirname(group[[1L]]))
    dir.create(target, recursive = TRUE, showWarnings = FALSE)
    if (!all(file.copy(group, target, copy.mode = FALSE))) {
      stop("Cannot copy documentation inputs to ", target, ".", call. = FALSE)
    }
  }
}

check_documents <- function(paths, sources, workers, compile) {
  scratch <- tempfile("smflow-docs-")
  stopifnot(dir.create(scratch))
  running <- list()
  on.exit({
    for (job in running) {
      job$process$kill_tree()
    }
    unlink(scratch, recursive = TRUE)
  })
  source_tree <- file.path(scratch, "source")
  stage_sources(sources, source_tree)
  entries <- list.files(
    source_tree,
    all.files = TRUE,
    full.names = TRUE,
    no.. = TRUE
  )

  failed <- character()
  next_doc <- 1L
  # Measure from process start so staging time does not consume a document's timeout.
  timeout <- if (compile) 180 else 90
  while (next_doc <= length(paths) || length(running)) {
    while (length(running) < workers && next_doc <= length(paths)) {
      path <- paths[[next_doc]]
      directory <- file.path(scratch, as.character(next_doc))
      log <- paste0(directory, ".log")
      dir.create(directory)
      if (
        !all(file.copy(entries, directory, recursive = TRUE, copy.mode = FALSE))
      ) {
        stop("Cannot stage inputs for ", path, ".", call. = FALSE)
      }
      process <- processx::process$new(
        file.path(R.home("bin"), "Rscript"),
        c("--vanilla", "tests/docs/render.R", "--render", path),
        wd = directory,
        env = c(
          "current",
          SMFLOW_VIGNETTE_COMPILE = if (compile) "true" else "false",
          SMFLOW_RENDER_CACHE = if (compile) {
            file.path(scratch, "modules")
          } else {
            ""
          },
          OMP_NUM_THREADS = "2"
        ),
        stdout = log,
        stderr = "2>&1",
        cleanup_tree = TRUE
      )
      running[[path]] <- list(
        process = process,
        log = log,
        started = proc.time()[["elapsed"]]
      )
      next_doc <- next_doc + 1L
    }

    for (path in names(running)) {
      job <- running[[path]]
      elapsed <- proc.time()[["elapsed"]] - job$started
      timed_out <- elapsed > timeout && job$process$is_alive()
      if (timed_out) {
        job$process$kill_tree()
        job$process$wait()
      }
      if (job$process$is_alive()) {
        next
      }
      passed <- !timed_out && identical(job$process$get_exit_status(), 0L)
      cat(sprintf(
        "%s %s (%.1f s)\n",
        if (passed) "OK" else "FAIL",
        path,
        elapsed
      ))
      if (!passed) {
        failed <- c(failed, path)
        if (timed_out) {
          cat("Render exceeded", timeout, "seconds.\n")
        }
        cat(utils::tail(readLines(job$log, warn = FALSE), 25L), sep = "\n")
      }
      running[[path]] <- NULL
    }
    if (length(running)) {
      Sys.sleep(0.1)
    }
  }
  !length(failed)
}

args <- commandArgs(TRUE)
if (length(args) == 2L && args[[1L]] == "--render") {
  render_document(args[[2L]])
} else {
  worker_arg <- grep("^--workers=[1-9][0-9]*$", args, value = TRUE)
  kind_arg <- grep("^--kind=(quarto|rmarkdown)$", args, value = TRUE)
  workers <- if (length(worker_arg) == 1L) {
    suppressWarnings(as.integer(sub("^--workers=", "", worker_arg)))
  } else {
    2L
  }
  if (
    length(worker_arg) > 1L ||
      length(kind_arg) > 1L ||
      is.na(workers) ||
      anyDuplicated(args) ||
      length(setdiff(args, c(worker_arg, kind_arg, "--compile")))
  ) {
    stop(
      "Usage: Rscript tests/docs/render.R [--workers=N] [--kind=quarto|rmarkdown] [--compile]"
    )
  }
  if (!file.exists("tests/docs/render.R")) {
    stop("Run the documentation check from the repository root.", call. = FALSE)
  }
  sources <- processx::run(
    "git",
    c("-c", "core.quotepath=false", "ls-files", "-co", "--exclude-standard")
  )$stdout
  sources <- unique(strsplit(sources, "\n", fixed = TRUE)[[1L]])
  sources <- sources[file.exists(sources)]
  pattern <- if ("--kind=quarto" %in% args) {
    "[.]qmd$"
  } else if ("--kind=rmarkdown" %in% args) {
    "[.]Rmd$"
  } else {
    "[.](qmd|Rmd)$"
  }
  paths <- grep(pattern, sources, value = TRUE, ignore.case = TRUE)
  if (!length(paths)) {
    stop("No documentation sources matched.", call. = FALSE)
  }
  if (!length(kind_arg)) {
    processx::run(
      file.path(R.home("bin"), "Rscript"),
      c("--vanilla", "tests/docs/readmes.R"),
      echo = TRUE
    )
  }
  ok <- check_documents(paths, sources, workers, "--compile" %in% args)
  quit(status = if (ok) 0L else 1L)
}
