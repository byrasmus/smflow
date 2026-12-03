# ---- splitting by axes (when sm_r() is called) --------------------------------
#
# The function is one expression once its local variables are substituted
# (r_inline()). Its top-level sum and the products in it are split into parts
# by the inputs they read: `t`, `d`, and the other arguments (data columns or
# parameters, which only the solve tells apart). Each part becomes a leaf of
# its own, so the solver evaluates it on its own grid (a part of `t` and `age`
# once per individual and step, a part of `d` once per duration) instead of
# evaluating the whole function at every (individual, step, duration) point,
# as it must for an sm_cpp() function. exp() of a sum is split the same way,
# into a product of exp() of its parts. Parts with the same inputs stay
# together, so nothing is split that the solver would not evaluate on a
# smaller grid. The parts' values are the function's up to rounding in the
# last bits; each part is checked against its own R form before a solve.

r_check_formals <- function(fn) {
  fm <- formals(fn)
  args <- names(fm) %||% character()
  if ("..." %in% args) {
    r_fail("`...` is not allowed; name every input as an argument.")
  }
  given <- !vapply(fm, function(x) identical(x, quote(expr = )), logical(1))
  if (any(given)) {
    r_fail(
      "argument '",
      args[given][1L],
      "' has a default value; inputs come from `t`, `d`, ",
      "`data` and `params`, so remove the default."
    )
  }
}

# The body as one expression: each local variable is replaced by its value
# where it is used, as R would compute it (the expressions have no side
# effects). Repeated parts are computed once again in C++ (r_node()).
r_inline <- function(fn) {
  st <- new.env(parent = emptyenv())
  st$env <- environment(fn)
  st$dead <- list()
  b <- body(fn)
  stmts <- if (r_is_call(b, "{")) {
    r_check_base("{", st)
    as.list(b)[-1L]
  } else {
    list(b)
  }
  if (!length(stmts)) {
    r_fail("the function body is empty.")
  }
  res <- r_inline_block(stmts, list(), st, top = TRUE)
  # Any local variable assigned but never read must still be valid arithmetic.
  for (nm in setdiff(names(res$bind), res$used)) {
    st$dead <- c(st$dead, list(res$bind[[nm]]))
  }
  out <- res$value
  if (length(st$dead)) {
    attr(out, "dead_exprs") <- st$dead
  }
  out
}

r_inline_assign <- function(s, bind, used, st) {
  r_check_base(as.character(s[[1L]]), st)
  if (length(s) != 3L || !is.symbol(s[[2L]])) {
    r_fail("only assignments to a plain name can be compiled; found ", r_show(s), ".")
  }
  nm <- as.character(s[[2L]])
  rhs <- s[[3L]]
  if (r_is_call(rhs, "<-") || r_is_call(rhs, "=")) {
    sub <- r_inline_assign(rhs, bind, used, st)
    bind <- sub$bind
    used <- sub$used
    value <- sub$value
  } else {
    sub <- r_subst(rhs, bind, st)
    value <- sub$expr
    used <- union(used, sub$used)
  }
  if (!.sm_r_ast_fits(value)) {
    stop(errorCondition("the inlined expression is too large to expand.", class = "sm_r_dag_limit"))
  }
  if (!is.null(bind[[nm]]) && !nm %in% used) {
    st$dead <- c(st$dead, list(bind[[nm]]))
  }
  bind[[nm]] <- value
  used <- setdiff(used, nm)
  list(bind = bind, used = used, value = value)
}

r_inline_block <- function(stmts, bind, st, top = FALSE) {
  if (!length(stmts)) {
    r_fail("the function body is empty.")
  }
  used <- character()
  result <- NULL
  for (i in seq_along(stmts)) {
    s <- stmts[[i]]
    last <- i == length(stmts)
    if (r_is_call(s, "return")) {
      if (!last || !top) {
        r_fail("return() can only be the last expression.")
      }
      if (length(s) != 2L) {
        r_fail("return() needs exactly one value.")
      }
      r_check_base("return", st)
      s <- s[[2L]]
    }
    if (r_is_call(s, "<-") || r_is_call(s, "=")) {
      a <- r_inline_assign(s, bind, used, st)
      bind <- a$bind
      used <- a$used
      if (last) {
        result <- a$value
      }
    } else if (r_is_call(s, "{") && !last) {
      r_check_base("{", st)
      sub <- r_inline_block(as.list(s)[-1L], bind, st, top = FALSE)
      bind <- sub$bind
      used <- union(used, sub$used)
    } else if (r_is_call(s, "if") && !last && length(s) == 4L) {
      r_check_base("if", st)
      csub <- r_subst(s[[2L]], bind, st)
      used <- union(used, csub$used)
      to_stmts <- function(x) {
        if (r_is_call(x, "{")) {
          r_check_base("{", st)
          as.list(x)[-1L]
        } else {
          list(x)
        }
      }
      bt <- r_inline_block(to_stmts(s[[3L]]), bind, st, top = FALSE)
      be <- r_inline_block(to_stmts(s[[4L]]), bind, st, top = FALSE)
      used <- union(used, union(bt$used, be$used))
      common <- intersect(names(bt$bind), names(be$bind))
      changed <- character()
      for (nm in common) {
        if (
          !nm %in% names(bind) ||
            !identical(bt$bind[[nm]], bind[[nm]]) ||
            !identical(be$bind[[nm]], bind[[nm]])
        ) {
          changed <- c(changed, nm)
        }
      }
      for (nm in setdiff(setdiff(names(bt$bind), names(bind)), common)) {
        if (!nm %in% bt$used) {
          st$dead <- c(st$dead, list(bt$bind[[nm]]))
        }
      }
      for (nm in setdiff(setdiff(names(be$bind), names(bind)), common)) {
        if (!nm %in% be$used) {
          st$dead <- c(st$dead, list(be$bind[[nm]]))
        }
      }
      if (!length(changed)) {
        r_fail(
          "only assignments (x <- ...) can come before the last expression; found ",
          r_show(s),
          "."
        )
      }
      for (nm in changed) {
        bind[[nm]] <- call("if", csub$expr, bt$bind[[nm]], be$bind[[nm]])
        if (!.sm_r_ast_fits(bind[[nm]])) {
          stop(errorCondition(
            "the inlined expression is too large to expand.",
            class = "sm_r_dag_limit"
          ))
        }
      }
    } else if (!last) {
      r_fail(
        "only assignments (x <- ...) can come before the last expression; found ",
        r_show(s),
        "."
      )
    } else {
      sub <- r_subst(s, bind, st)
      result <- sub$expr
      used <- union(used, sub$used)
      if (!.sm_r_ast_fits(result)) {
        stop(errorCondition(
          "the inlined expression is too large to expand.",
          class = "sm_r_dag_limit"
        ))
      }
    }
  }
  list(value = result, bind = bind, used = used)
}

# Replace the names in `bind` by their expressions (not in the function
# position of a call: R looks up only functions there), and inline nested `{`
# blocks with local assignments.
r_subst <- function(e, bind, st = NULL) {
  if (is.symbol(e)) {
    nm <- as.character(e)
    if (nzchar(nm) && !is.null(bind[[nm]])) {
      return(list(expr = bind[[nm]], used = nm))
    }
    return(list(expr = e, used = character()))
  }
  if (!is.null(st) && r_is_call(e, "{")) {
    r_check_base("{", st)
    stmts <- as.list(e)[-1L]
    if (length(stmts) >= 1L) {
      sub <- r_inline_block(stmts, bind, st, top = FALSE)
      for (nm in setdiff(setdiff(names(sub$bind), names(bind)), sub$used)) {
        st$dead <- c(st$dead, list(sub$bind[[nm]]))
      }
      return(list(expr = sub$value, used = intersect(sub$used, names(bind))))
    }
  }
  used <- character()
  if (is.call(e) && length(e) > 1L) {
    for (i in 2:length(e)) {
      # an empty argument (x[]) cannot be held in a variable
      if (is.null(e[[i]]) || (is.symbol(e[[i]]) && !nzchar(as.character(e[[i]])))) {
        next
      }
      sub <- r_subst(e[[i]], bind, st)
      used <- union(used, sub$used)
      if (!identical(sub$expr, e[[i]])) {
        e[[i]] <- sub$expr
      }
    }
  }
  list(expr = e, used = used)
}

# Verify that operators consumed by r_split() resolve to base R's functions
# before splitting removes them from the parts.
r_check_split_ops <- function(e, env, split_exp = TRUE) {
  st <- list(env = env)
  check_sum <- function(x) {
    while (r_is_call(x, "(") && length(x) == 2L) {
      r_check_base("(", st)
      x <- x[[2L]]
    }
    if (r_is_call(x, "+") && length(x) %in% 2:3) {
      r_check_base("+", st)
      check_sum(x[[2L]])
      if (length(x) == 3L) {
        check_sum(x[[3L]])
      }
      return(invisible())
    }
    if (r_is_call(x, "-") && length(x) %in% 2:3) {
      r_check_base("-", st)
      check_sum(x[[2L]])
      if (length(x) == 3L) {
        check_sum(x[[3L]])
      }
      return(invisible())
    }
    check_prod(x)
  }
  check_prod <- function(x) {
    while (r_is_call(x, "(") && length(x) == 2L) {
      r_check_base("(", st)
      x <- x[[2L]]
    }
    if (r_is_call(x, "*") && length(x) == 3L) {
      r_check_base("*", st)
      check_prod(x[[2L]])
      check_prod(x[[3L]])
      return(invisible())
    }
    if (r_is_call(x, "/") && length(x) == 3L) {
      r_check_base("/", st)
      check_prod(x[[2L]])
      check_prod(x[[3L]])
      return(invisible())
    }
    if (r_is_call(x, "-") && length(x) == 2L) {
      r_check_base("-", st)
      check_prod(x[[2L]])
      return(invisible())
    }
    if (r_is_call(x, "+") && length(x) == 2L) {
      r_check_base("+", st)
      check_prod(x[[2L]])
      return(invisible())
    }
    if (split_exp && r_is_call(x, "exp") && length(x) == 2L && is.null(names(x))) {
      r_check_base("exp", st)
      check_sum(x[[2L]])
    }
  }
  check_sum(e)
}

r_strip <- function(e) {
  while (r_is_call(e, "(") && length(e) == 2L) {
    e <- e[[2L]]
  }
  e
}

# Which inputs an expression reads: "t", "d" and "x" (any other argument).
# `field_keys` gives the key of each derived field among the arguments
# (r_field_keys()), so that a field of `t` and `age` reads "tx" and a field
# of `d` alone reads "d".
r_key <- function(e, args, field_keys = NULL) {
  r_names_key(intersect(all.vars(e), args), field_keys)
}

r_names_key <- function(nm, field_keys = NULL) {
  fields <- nm[nm %in% names(field_keys)]
  own <- setdiff(nm, fields)
  read <- c(
    own[own %in% c("t", "d")],
    if (any(!own %in% c("t", "d"))) {
      "x"
    },
    if (length(fields)) {
      unlist(strsplit(field_keys[fields], "", fixed = TRUE), use.names = FALSE)
    }
  )
  paste(c("t", "d", "x")[c("t", "d", "x") %in% read], collapse = "")
}

# The key of every derived field from the inputs it reads, through the fields
# it reads in turn (the field graph is acyclic, build_field_graph()); NULL if
# a field is not a plain function, whose inputs are then unknown.
r_field_keys <- function(fields) {
  if (!all(vapply(fields, is.function, TRUE))) {
    return(NULL)
  }
  keys <- character()
  key_of <- function(nm) {
    if (is.na(keys[nm])) {
      args <- names(formals(fields[[nm]])) %||% character()
      for (a in intersect(args, names(fields))) {
        key_of(a)
      }
      keys[nm] <<- r_names_key(args, keys)
    }
    keys[[nm]]
  }
  for (nm in names(fields)) {
    key_of(nm)
  }
  keys
}

r_sum_parts <- function(e) {
  e <- r_strip(e)
  if (r_is_call(e, "+") && length(e) == 3L) {
    return(c(r_sum_parts(e[[2L]]), r_sum_parts(e[[3L]])))
  }
  if (r_is_call(e, "+") && length(e) == 2L) {
    return(r_sum_parts(e[[2L]]))
  }
  if (r_is_call(e, "-") && length(e) == 3L) {
    return(c(r_sum_parts(e[[2L]]), lapply(r_sum_parts(e[[3L]]), function(x) call("-", x))))
  }
  if (r_is_call(e, "-") && length(e) == 2L) {
    return(lapply(r_sum_parts(e[[2L]]), function(x) call("-", x)))
  }
  list(e)
}

r_prod_parts <- function(e, args, split_exp = TRUE, field_keys = NULL) {
  e <- r_strip(e)
  parts <- function(x) r_prod_parts(x, args, split_exp, field_keys)
  if (r_is_call(e, "*") && length(e) == 3L) {
    return(c(parts(e[[2L]]), parts(e[[3L]])))
  }
  if (r_is_call(e, "/") && length(e) == 3L) {
    return(c(parts(e[[2L]]), lapply(parts(e[[3L]]), function(x) call("/", 1, x))))
  }
  if (r_is_call(e, "-") && length(e) == 2L) {
    return(c(list(-1), parts(e[[2L]])))
  }
  if (r_is_call(e, "+") && length(e) == 2L) {
    return(parts(e[[2L]]))
  }
  if (split_exp && r_is_call(e, "exp") && length(e) == 2L && is.null(names(e))) {
    groups <- r_group(r_sum_parts(e[[2L]]), args, field_keys)
    if (length(groups) > 1L) {
      return(lapply(groups, function(g) call("exp", Reduce(function(a, b) call("+", a, b), g))))
    }
  }
  list(e)
}

# Parts grouped by the inputs they read, in order of first appearance.
r_group <- function(parts, args, field_keys = NULL) {
  keys <- vapply(parts, r_key, "", args = args, field_keys = field_keys)
  lapply(unique(keys), function(k) parts[keys == k])
}

# The terms of a sum of products: list(term = list(part expression, ...)).
r_split <- function(e, args, split_exp = TRUE, field_keys = NULL) {
  prod_of <- function(g) Reduce(function(a, b) call("*", a, b), g)
  lapply(r_group(r_sum_parts(e), args, field_keys), function(g) {
    if (length(g) > 1L) {
      return(list(Reduce(function(a, b) call("+", a, b), g)))
    }
    lapply(r_group(r_prod_parts(g[[1L]], args, split_exp, field_keys), args, field_keys), prod_of)
  })
}

# Try lowering a multi-axis part directly through the shared core IR graph
# (trace_function() + ir_lower_cached()), skipping R-side C++ string building.
# Only parts made of supported base R calls take this path so expressions with
# user helpers still flow whole into r_auto_traced() for cross-term staging.
r_leaf_ir <- function(part, e, part_args) {
  if (length(part_args) < 2L || nchar(r_key(e, part_args)) < 2L) {
    return(NULL)
  }
  calls <- r_calls(e)
  # A table parameter needs its length, which only a solve knows.
  untraced <- c("if", "[", "[[", "sm_lookup", "sm_interp")
  env <- environment(part)
  if (
    any(untraced %in% calls) ||
      !all(calls %in% .r_supported) ||
      !all(vapply(calls, calls_expected_function, TRUE, env = env))
  ) {
    return(NULL)
  }
  kinds <- trace_arg_kinds(part_args)
  out <- r_try_trace(part, kinds, lower = ir_lower_cached)
  out$rc
}

# A part as a leaf: a number, or an R function of the arguments it reads
# (in the function's environment) with its core IR lowering (preferred for
# multi-axis plain functions) or C++ translation.
r_leaf <- function(e, fn, direct_ir = FALSE) {
  if (is.numeric(e) && length(e) == 1L && !is.na(e)) {
    return(new_leaf(value = as.numeric(e), label = "sm_r() function"))
  }
  args <- names(formals(fn)) %||% character()
  part_args <- args[args %in% all.vars(e)]
  part <- function() NULL
  formals(part) <- formals(fn)[part_args]
  body(part) <- e
  environment(part) <- environment(fn)
  traced <- FALSE
  rc <- NULL
  if (direct_ir && !isTRUE(getOption("smflow.kernel_counters", FALSE))) {
    rc <- r_leaf_ir(part, e, part_args)
    traced <- !is.null(rc)
  }
  if (is.null(rc)) {
    rc <- r_translate(part)
  }
  # arithmetic on numbers alone (such as 1 / 2 from t / 2) is one number
  if (!length(all.vars(e))) {
    v <- eval(e, environment(fn))
    if (is.numeric(v) && length(v) == 1L && is.finite(v)) {
      return(new_leaf(value = as.numeric(v), label = "sm_r() function"))
    }
  }
  leaf <- new_leaf(fn = part, label = "sm_r() function", rc = rc)
  # the part is code accepted by the IR/translator: it reads its arguments,
  # numbers and base R functions, and nothing else (the model IR binder)
  leaf$pure <- TRUE
  if (traced) {
    leaf$traced <- TRUE
  }
  leaf
}
