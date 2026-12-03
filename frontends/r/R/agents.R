#' Modelling guidance for AI coding agents
#'
#' The package ships a skill file, `SKILL.md`: guidance for AI coding agents
#' that write modelling code with smflow or answer questions about it. It
#' covers the workflow, how to write intensities and payments that are
#' compiled, the choice of probability outputs, cashflow components and views,
#' recipes such as the expected time in a state, how to get tables out, and
#' what to avoid. For other questions, such as the mathematical method or the
#' engine, it points the agent to the documents in the package's GitHub
#' repository, which the agent needs network access (and any access the
#' repository requires) to read. The file starts with the `name` and
#' `description` that agents which discover skills automatically read.
#'
#' `sm_setup_skill()` puts the file where agents look for skills, as
#' `skills/smflow/SKILL.md` under the agent's folder you name; it has no default
#' folder, so it writes only where you say. Several agents, such as Codex and
#' Cursor, read `.agents`: `sm_setup_skill(".agents")`. Claude Code reads
#' `.claude`: `sm_setup_skill(".claude")`. A folder in your home directory
#' serves all projects. The copy does not follow package updates; run the call
#' again with `overwrite = TRUE` after one. A copy that is already up to date is
#' left as it is.
#'
#' `sm_agent_skill()` returns the path of the installed file. With `target`,
#' it copies the file into exactly that folder.
#'
#' @param target `NULL`, or a folder to copy `SKILL.md` into. The folder is
#'   created if needed.
#' @param dir The agent's folder, such as `".agents"`. It is created if
#'   needed.
#' @param overwrite Replace an existing `SKILL.md` that differs.
#' @return `sm_setup_skill()`: the path of the copy (invisibly).
#'   `sm_agent_skill()`: the path of the installed `SKILL.md`, or, with
#'   `target`, the path of the copy (invisibly).
#' @examples
#' path <- sm_agent_skill()
#' head(readLines(path), 4)
#' folder <- file.path(tempdir(), ".agents")
#' suppressMessages(sm_setup_skill(folder))
#' file.exists(file.path(folder, "skills", "smflow", "SKILL.md"))
#' unlink(folder, recursive = TRUE)
#' @export
sm_agent_skill <- function(target = NULL, overwrite = FALSE) {
  check_flag(overwrite, "`overwrite`")
  src <- system.file("agents", "smflow", "SKILL.md", package = "smflow")
  if (!nzchar(src)) {
    sm_abort("internal: the installed package has no agents/smflow/SKILL.md.")
  }
  if (is.null(target)) {
    return(src)
  }
  check_name(target, "`target`")
  dest <- file.path(target, "SKILL.md")
  if (file.exists(dest) && !overwrite) {
    sm_abort("'", dest, "' exists; use `overwrite = TRUE` to replace it.")
  }
  if (!dir.exists(target) && !dir.create(target, recursive = TRUE, showWarnings = FALSE)) {
    sm_abort("Cannot create the folder '", target, "'.")
  }
  if (!file.copy(src, dest, overwrite = TRUE)) {
    sm_abort("Cannot write '", dest, "'.")
  }
  invisible(dest)
}

#' @rdname sm_agent_skill
#' @export
sm_setup_skill <- function(dir, overwrite = FALSE) {
  if (missing(dir)) {
    sm_abort(
      "Name the agent's folder, such as sm_setup_skill(\".agents\"), ",
      "or sm_setup_skill(\".claude\") for Claude Code."
    )
  }
  check_name(dir, "`dir`")
  check_flag(overwrite, "`overwrite`")
  target <- file.path(dir, "skills", "smflow")
  dest <- file.path(target, "SKILL.md")
  if (!file.exists(dest) || !same_content(dest, sm_agent_skill())) {
    sm_agent_skill(target, overwrite)
  }
  message("The smflow skill is in '", dest, "'.")
  invisible(dest)
}

# Whether two files hold the same bytes.
same_content <- function(a, b) {
  size <- file.size(a)
  identical(size, file.size(b)) && identical(readBin(a, "raw", size), readBin(b, "raw", size))
}
