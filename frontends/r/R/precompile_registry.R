# ---- the registry (when a model is solved) -------------------------------------
#
# .sm_env$precompiled holds the modules of every loaded package that has a
# table (`.smflow_precompiled()` in its namespace): list(seen, native,
# kernel), `seen` the namespaces looked at (list(names, envs)), `native` and
# `kernel` list(keys, values). A namespace is looked at once, the first time a
# module is looked up after it was loaded. A table compiled against other
# headers or another interface is not used, with a message, since its code is
# not the code this smflow would compile.
#
# Every module taken from a package carries `pkg` (its namespace and the
# namespace's environment), also in the session's caches and in specs. A
# package that was unloaded or loaded again (devtools::load_all() unloads and
# reloads its DLL) has another environment: its modules are then looked up
# again instead of calling into code that may be gone (precompiled_alive()).

precompiled_registry <- function() {
  reg <- .sm_env$precompiled
  if (is.null(reg)) {
    reg <- list(
      seen = list(names = character(), envs = list()),
      native = list(keys = character(), values = list()),
      kernel = list(keys = character(), values = list())
    )
  }
  loaded <- loadedNamespaces()
  i <- match(loaded, reg$seen$names)
  same <- !is.na(i) &
    vapply(
      seq_along(loaded),
      function(j) {
        !is.na(i[j]) && identical(reg$seen$envs[[i[j]]], asNamespace(loaded[j]))
      },
      logical(1)
    )
  gone <- setdiff(reg$seen$names, loaded[same])
  if (all(same) && !length(gone)) {
    return(reg)
  }
  # forget packages that were unloaded or loaded again, then read the new ones
  for (part in c("native", "kernel")) {
    keep <- !vapply(reg[[part]]$values, function(v) v$pkg$ns %in% gone, logical(1))
    reg[[part]] <- list(keys = reg[[part]]$keys[keep], values = reg[[part]]$values[keep])
  }
  reg$seen <- list(names = loaded[same], envs = lapply(loaded[same], asNamespace))
  for (ns in loaded[!same]) {
    env <- asNamespace(ns)
    reg$seen$names <- c(reg$seen$names, ns)
    reg$seen$envs <- c(reg$seen$envs, list(env))
    fn <- get0(".smflow_precompiled", envir = env, inherits = FALSE, mode = "function")
    if (!is.null(fn)) {
      reg <- precompiled_add(reg, ns, env, fn)
    }
  }
  .sm_env$precompiled <- reg
  reg
}

# Is the package a module came from (`pkg`, NULL for a module that did not
# come from one) still loaded as it was?
precompiled_alive <- function(pkg) {
  is.null(pkg) || (pkg$ns %in% loadedNamespaces() && identical(asNamespace(pkg$ns), pkg$env))
}

precompiled_add <- function(reg, ns, env, fn) {
  pkg <- list(ns = ns, env = env)
  tab <- tryCatch(fn(), error = function(e) NULL)
  ok <- is.list(tab) &&
    identical(tab$format, 1L) &&
    is.character(tab$headers) &&
    is.list(tab$native) &&
    is.list(tab$kernel) &&
    length(tab$native$key) == length(tab$native$row) &&
    length(tab$kernel$key) == length(tab$kernel$solve)
  if (!ok) {
    sm_hint(
      paste0("precompiled_bad_", ns),
      "The package '",
      ns,
      "' has a table of precompiled code ",
      "that this version of smflow cannot read, so its models are compiled at run time. ",
      "Run smflow::sm_precompile() for it again and reinstall it."
    )
    return(reg)
  }
  if (
    !identical(tab$headers, headers_hash("compiled")) ||
      !identical(tab$plugin_abi, .sm_plugin_abi()) ||
      !identical(tab$kernel_abi, .sm_kernel_abi())
  ) {
    sm_hint(
      paste0("precompiled_stale_", ns),
      "The package '",
      ns,
      "' holds code precompiled for ",
      "another version of smflow, so its models are compiled at run time. Run ",
      "smflow::sm_precompile() for it again and reinstall it."
    )
    return(reg)
  }
  if (!isTRUE(tab$dispatch) && grepl("avx2|avx512", .sm_cpu_flags())) {
    sm_hint(
      paste0("precompiled_sse_", ns),
      "The package '",
      ns,
      "' holds precompiled code without ",
      "AVX2 copies, so it runs more slowly than it could on this CPU. On Windows, add the line ",
      "smflow::sm_package_flags() prints to its src/Makevars.win and reinstall it."
    )
  }
  for (i in seq_along(tab$native$key)) {
    reg$native$keys <- c(reg$native$keys, tab$native$key[i])
    reg$native$values <- c(
      reg$native$values,
      list(list(
        pkg = pkg,
        ptr = tab$native$row[[i]],
        points = tab$native$points[[i]],
        simd = tab$native$simd[i]
      ))
    )
  }
  for (i in seq_along(tab$kernel$key)) {
    reg$kernel$keys <- c(reg$kernel$keys, tab$kernel$key[i])
    reg$kernel$values <- c(
      reg$kernel$values,
      list(list(
        pkg = pkg,
        solve = tab$kernel$solve[[i]],
        work = tab$kernel$work[[i]],
        check = tab$kernel$check[[i]],
        lanes = tab$kernel$lanes[[i]]
      ))
    )
  }
  reg
}

# The entry of `key` in `part` ("native" or "kernel") of the registry, or
# NULL. Nothing is hashed when no loaded package has precompiled code.
precompiled_find <- function(part, text) {
  reg <- precompiled_registry()
  if (!length(reg[[part]]$keys)) {
    return(NULL)
  }
  i <- match(source_hash(text), reg[[part]]$keys)
  if (is.na(i)) {
    return(NULL)
  }
  # (the registry was brought up to date with the loaded packages just now)
  reg[[part]]$values[[i]]
}

# (A compiled function is looked up in native_module(), by its source.)

# The entry points of a kernel for `structure` from a package, as
# fused_build() returns them (with `pkg`), or NULL.
precompiled_kernel <- function(structure) {
  hit <- precompiled_find("kernel", structure)
  if (is.null(hit)) {
    return(NULL)
  }
  list(solve = hit$solve, work = hit$work, check = hit$check, lanes = hit$lanes, pkg = hit$pkg)
}
