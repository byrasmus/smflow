# Run the quickstarts and bundled agent skill against the installed package.

run_r_blocks <- function(path) {
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  fences <- grep("^`{3}([[:alpha:]]+)?[[:space:]]*$", lines)
  stopifnot("Markdown code fences are paired" = length(fences) %% 2L == 0L)
  env <- new.env()
  runs <- 0L
  for (i in seq_along(fences)[seq_along(fences) %% 2L == 1L]) {
    first <- fences[[i]]
    last <- fences[[i + 1L]]
    if (identical(trimws(lines[[first]]), "```r")) {
      code <- paste(lines[seq.int(first + 1L, last - 1L)], collapse = "\n")
      for (expr in parse(text = code)) {
        value <- withVisible(eval(expr, env))
        if (value$visible) {
          print(value$value)
        }
      }
      runs <- runs + 1L
    }
  }
  stopifnot("The document has an executable R block" = runs > 0L)
  env
}

check_agent_skill <- function() {
  path <- "frontends/r/inst/agents/smflow/SKILL.md"
  installed <- smflow::sm_agent_skill()
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  if (
    !identical(readLines(installed, encoding = "UTF-8", warn = FALSE), lines)
  ) {
    stop(
      "Reinstall smflow before checking the bundled agent skill.",
      call. = FALSE
    )
  }
  text <- paste(lines, collapse = "\n")
  pattern <- "(?<=`)[A-Za-z0-9_./-]+\\.(md|Rmd|qmd)(?=`)"
  routes <- unique(regmatches(text, gregexpr(pattern, text, perl = TRUE))[[1L]])
  guides <- c(
    list.files("frontends/r/vignettes", "[.]Rmd$", full.names = TRUE),
    list.files("docs", "[.]qmd$", full.names = TRUE, recursive = TRUE)
  )
  missing <- c(routes[!file.exists(routes)], setdiff(guides, routes))
  if (length(missing)) {
    stop(
      "Update the documentation routes in SKILL.md for: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  example <- run_r_blocks(installed)
  with(example, {
    mass <- apply(res$outputs$occupancy, c(1L, 2L), sum)
    stopifnot(
      "The skill example fits both models and conserves probability" = onset_fit$converged &&
        mortality_fit$converged &&
        all(abs(mass - 1) < 1e-12),
      "The filtered occupancy and present values cover the projected people" = identical(
        disabled_at_end$id,
        seq_len(nrow(people))
      ) &&
        all(disabled_at_end$probability > 0) &&
        identical(present_values$id, disabled_at_end$id) &&
        all(is.finite(present_values$value) & present_values$value > 0)
    )
  })
  cat(
    "The installed agent skill matches its source, covers the guides, and runs.\n"
  )
}

check_fitted_readme <- function(example) {
  with(example, {
    fitted_rate <- onset(t = 5, d = 2, age = people$age)
    held_out <- data.frame(
      attained_age = people$age + 5,
      duration = 2,
      exposure = 1
    )
    reference <- stats::glm(
      stats::formula(fit),
      family = poisson(),
      data = training
    )
    rate <- stats::predict(reference, newdata = held_out, type = "response")
    annual_window <- as.data.frame(
      res,
      what = "cashflows",
      view = "annual",
      id = 2,
      from = 1,
      to = 3
    )
    portfolio_pv <- as.data.frame(
      res,
      what = "cashflows",
      view = "pv",
      weights = people$policies
    )
    stopifnot(
      "The fit converges and predicts annual rates with unit exposure" = fit$converged &&
        length(fitted_rate) == nrow(people) &&
        max(abs(fitted_rate - rate)) < 1e-8,
      "Occupancy conserves probability and the state filter returns every member" = all(
        abs(apply(res$outputs$occupancy, c(1L, 2L), sum) - 1) < 1e-12
      ) &&
        nrow(year_five) == nrow(people) &&
        all(year_five$probability > 0),
      "The year-five result quoted in the README is reproducible" = identical(
        round(100 * year_five$probability[year_five$id == 2], 1),
        7.1
      ),
      "The annual filter selects two consecutive intervals" = identical(
        unique(as.numeric(annual_window$from)),
        c(1, 2)
      ) &&
        identical(unique(as.numeric(annual_window$to)), c(2, 3)) &&
        identical(unique(annual_window$id), 2L) &&
        all(
          annual_window$value[annual_window$component == "total"] >
            annual_window$value[annual_window$component == "care_cost"]
        ),
      "Weighted present value reconciles to the individual view" = nrow(
        portfolio_pv
      ) ==
        1L &&
        portfolio_pv$value > 0 &&
        isTRUE(all.equal(
          portfolio_pv$value,
          sum(res$outputs$pv$pv * people$policies)
        ))
    )
  })
}

write_quickstart_figure <- function(example, path) {
  age <- seq(35, 75, by = 1)
  short <- example$onset(t = 0, d = 0, age = age)
  long <- example$onset(t = 0, d = 5, age = age)
  annual <- example$res$outputs$annual
  member <- annual[annual$id == 2, ]
  colors <- c("#126EAD", "#008171", "#8B5CB6")
  grDevices::png(path, width = 1560, height = 485, res = 170, bg = "#FFFFFF")
  on.exit(grDevices::dev.off())
  graphics::par(
    mfrow = c(1, 3),
    mar = c(4, 4.4, 2, 0.8),
    mgp = c(2.4, 0.65, 0),
    col.axis = "#30485F",
    col.lab = "#243D53",
    col.main = "#10243A",
    fg = "#A4B5C4",
    las = 1,
    lwd = 2,
    bty = "l"
  )
  graphics::matplot(
    age,
    100 * cbind(short, long),
    type = "l",
    col = colors[1:2],
    lty = 1:2,
    lwd = 3,
    main = "Fitted disability onset",
    xlab = "Attained age",
    ylab = "Annual rate (%)"
  )
  graphics::legend(
    "topleft",
    c("Entering state", "After 5 years"),
    col = colors[1:2],
    lty = 1:2,
    lwd = 3,
    bty = "n",
    cex = 0.8,
    text.col = "#243D53"
  )
  graphics::matplot(
    example$res$times,
    100 * example$res$outputs$occupancy[, 2, ],
    type = "l",
    col = colors,
    lty = 1:3,
    lwd = 3,
    ylim = c(0, 100),
    main = "Projected occupancy",
    xlab = "Projection year",
    ylab = "Probability (%)"
  )
  graphics::legend(
    "right",
    c("Healthy", "Disabled", "Dead"),
    col = colors,
    lty = 1:3,
    lwd = 3,
    bty = "n",
    cex = 0.8,
    text.col = "#243D53"
  )
  graphics::barplot(
    rbind(member$care_cost, member$total - member$care_cost) / 1000,
    names.arg = member$to,
    col = colors[1:2],
    border = NA,
    las = 1,
    ylim = c(0, max(member$total) * 1.35 / 1000),
    main = "Expected annual costs",
    xlab = "Projection year",
    ylab = "Thousands per member"
  )
  graphics::legend(
    "topleft",
    c("Care", "Onset"),
    fill = colors[1:2],
    border = NA,
    bty = "n",
    cex = 0.8,
    text.col = "#243D53"
  )
}

check_compiled_example <- function() {
  example <- "frontends/r/inst/examples/disabilityhazards"
  scratch <- tempfile("smflow-compiled-example-")
  stopifnot(dir.create(scratch), file.copy(example, scratch, recursive = TRUE))
  on.exit(unlink(scratch, recursive = TRUE))
  lib <- file.path(scratch, "library")
  stopifnot(dir.create(lib))
  processx::run(
    file.path(R.home("bin"), "R"),
    c(
      "CMD",
      "INSTALL",
      paste0("--library=", lib),
      file.path(scratch, basename(example))
    ),
    env = c(
      "current",
      R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep)
    ),
    echo = TRUE
  )
  paths <- .libPaths()
  on.exit(
    {
      if ("disabilityhazards" %in% loadedNamespaces()) {
        detach(
          "package:disabilityhazards",
          unload = TRUE,
          character.only = TRUE
        )
      }
      .libPaths(paths)
    },
    add = TRUE,
    after = FALSE
  )
  .libPaths(c(lib, paths))
  result <- run_r_blocks(file.path(example, "README.md"))$res
  stopifnot(
    "The compiled example conserves probability for both individuals" = dim(
      result$probability
    )[2L] ==
      2L &&
      all(abs(apply(result$probability, c(1L, 2L), sum) - 1) < 1e-12)
  )
}

main <- function(args) {
  if (length(args) && !(length(args) == 2L && args[[1L]] == "--figure")) {
    stop("Usage: Rscript tests/docs/readmes.R [--figure PATH]", call. = FALSE)
  }
  options(
    smflow.device = "cpu",
    smflow.threads = 2L,
    smflow.kernel = "generic",
    smflow.hints = FALSE
  )
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  fitted <- run_r_blocks("README.md")
  check_fitted_readme(fitted)
  supplied <- run_r_blocks("frontends/r/README.md")
  stopifnot(
    "The installed portfolio example returns probabilities for three people" = ncol(
      supplied$res$probability
    ) ==
      3L &&
      all(abs(apply(supplied$res$probability, c(1L, 2L), sum) - 1) < 1e-12)
  )
  if (length(args)) {
    write_quickstart_figure(fitted, args[[2L]])
  } else {
    check_agent_skill()
    check_compiled_example()
  }
  cat(
    "README examples returned valid fitted rates, probabilities and cashflows.\n"
  )
}

main(commandArgs(TRUE))
