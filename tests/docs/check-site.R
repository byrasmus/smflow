# Verify local links and assets in the built pkgdown site.

args <- commandArgs(TRUE)
if (length(args) != 1L || !dir.exists(args[[1L]])) {
  stop("Usage: Rscript tests/docs/check-site.R SITE_DIRECTORY", call. = FALSE)
}
root <- normalizePath(args[[1L]], winslash = "/", mustWork = TRUE)
required <- c(
  "index.html",
  "reference/index.html",
  "articles/smflow.html",
  "news/index.html"
)
if (!all(file.exists(file.path(root, required)))) {
  stop(
    "The pkgdown site is missing its home, reference, article, or NEWS page.",
    call. = FALSE
  )
}
site_url <- read.dcf("frontends/r/DESCRIPTION", fields = "URL")[1L, 1L]
site_url <- tail(trimws(strsplit(site_url, ",", fixed = TRUE)[[1L]]), 1L)
pages <- list.files(root, "[.]html$", recursive = TRUE, full.names = TRUE)
missing <- lapply(pages, function(page) {
  doc <- xml2::read_html(page)
  links <- unique(xml2::xml_text(xml2::xml_find_all(doc, "//@href | //@src")))
  links <- utils::URLdecode(sub("[?#].*$", "", links))
  same_site <- startsWith(links, site_url)
  relative <- nzchar(links) & !grepl("^([a-zA-Z][a-zA-Z0-9+.-]*:|//)", links)
  targets <- c(
    file.path(root, substring(links[same_site], nchar(site_url) + 1L)),
    file.path(dirname(page), links[relative])
  )
  paths <- normalizePath(targets, winslash = "/", mustWork = FALSE)
  broken <- targets[
    !file.exists(paths) |
      !(paths == root | startsWith(paths, paste0(root, "/")))
  ]
  if (length(broken)) {
    paste(substring(page, nchar(root) + 2L), broken, sep = " -> ")
  }
})
missing <- unlist(missing, use.names = FALSE)
if (length(missing)) {
  stop(
    "Broken pkgdown links or assets:\n",
    paste(head(missing, 20L), collapse = "\n"),
    call. = FALSE
  )
}
message(
  "Internal links and assets resolve across ",
  length(pages),
  " pkgdown pages."
)
