# Install only the dependencies needed by the R package and the selected job.

fields <- c("Imports", "LinkingTo", "Suggests")
entries <- read.dcf("frontends/r/DESCRIPTION", fields = fields)[1L, ]
entries <- gsub("\\([^)]*\\)", "", entries[!is.na(entries)])
packages <- unique(c(
  trimws(unlist(strsplit(entries, ",", fixed = TRUE))),
  commandArgs(TRUE)
))
available <- function() {
  vapply(packages, requireNamespace, logical(1), quietly = TRUE)
}
missing <- packages[!available()]
if (length(missing)) {
  repos <- getOption("repos")
  # R on the Windows runner starts without the mirror that setup-r configures.
  if (identical(unname(repos["CRAN"]), "@CRAN@")) {
    repos["CRAN"] <- Sys.getenv("RSPM", "https://cloud.r-project.org")
  }
  utils::install.packages(missing, repos = repos, Ncpus = 2L)
}
missing <- packages[!available()]
if (length(missing)) {
  stop("Could not install: ", paste(missing, collapse = ", "), call. = FALSE)
}
