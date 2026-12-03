# The probabilities of all buckets in one tree. `layout` describes the combined
# result: `states` and `point_states`, the `times` and `cells` of its arrays,
# each individual's `n_steps`, `record_every`, the duration `limit`, the names
# `tnames` of the times and `id`.
assemble_portfolio_probability <- function(type, bucket_results, buckets, layout) {
  indices <- lapply(buckets, `[[`, "indices")
  state_maps <- lapply(bucket_results, function(x) match(x$states, layout$states))
  id_names <- if (!is.null(layout$id)) {
    as.character(layout$id)
  }
  values <- lapply(bucket_results, `[[`, "probability")
  # the part of each bucket's probabilities an output holds next to others
  part <- function(name) {
    if (type %in% c("components", "full")) {
      lapply(values, `[[`, name)
    } else {
      values
    }
  }
  # time x individual [x state [x duration cell]]
  combine <- function(arrays, rank, what = "probability") {
    out <- .sm_assemble_portfolio_prob(
      arrays,
      indices,
      if (rank > 2L) {
        state_maps
      } else {
        vector("list", length(buckets))
      },
      as.integer(layout$n_steps),
      as.integer(layout$record_every),
      as.integer(layout$times),
      if (rank > 2L) {
        length(layout$states)
      } else {
        1L
      },
      if (rank > 3L) {
        as.integer(layout$cells)
      } else {
        1L
      },
      rank,
      what
    )
    dimnames(out) <- list(layout$tnames, id_names, layout$states, NULL)[seq_len(rank)]
    out
  }
  build_probability_tree(
    type,
    layout$limit,
    state = combine(values, 3L),
    marginal = combine(part("density"), 3L),
    density = combine(part("density"), 4L),
    point = {
      points <- part("point_mass")
      out <- lapply(layout$point_states, function(state) {
        combine(lapply(points, `[[`, state), 2L, paste0("probability$", state))
      })
      names(out) <- layout$point_states
      out
    },
    tail = {
      mass <- combine(lapply(part("tail"), `[[`, "mass"), 3L)
      list(mass = mass, duration = array(layout$limit %||% 0, dim(mass), dimnames(mass)))
    }
  )
}

# Assemble combined cashflows across all buckets (0 after horizon for streamed, exact for terminal).
assemble_portfolio_cashflows <- function(bucket_res, buckets, r_max, n, times, id) {
  first_cf <- bucket_res[[1L]]$cashflows
  if (is.null(first_cf)) {
    return(NULL)
  }
  b_indices <- lapply(buckets, `[[`, "indices")
  row_names <- as.character(times[-1L])
  col_names <- if (!is.null(id)) {
    as.character(id)
  }
  assemble_leaf <- function(leaf_list, is_mat) {
    out <- .sm_assemble_portfolio_cf(
      leaf_list,
      b_indices,
      as.integer(r_max),
      as.integer(n),
      is_mat
    )
    if (is_mat) {
      dimnames(out) <- list(row_names, col_names)
    } else if (!is.null(col_names)) {
      names(out) <- col_names
    }
    out
  }
  cf_out <- list()
  for (vn in names(first_cf)) {
    sample_v <- first_cf[[vn]]
    if (is.list(sample_v)) {
      # Union of component names across buckets (a pruned bucket may omit unreachable state leaves).
      comp_names <- unique(unlist(lapply(bucket_res, function(br) names(br$cashflows[[vn]]))))
      is_mat <- is.matrix(sample_v[[1L]])
      leaves <- lapply(comp_names, function(cn) {
        leaf_list <- lapply(bucket_res, function(br) {
          bv <- br$cashflows[[vn]]
          if (cn %in% names(bv)) {
            bv[[cn]]
          } else {
            NULL
          }
        })
        assemble_leaf(leaf_list, is_mat)
      })
      names(leaves) <- comp_names
      cf_out[[vn]] <- leaves
    } else {
      cf_out[[vn]] <- assemble_leaf(
        lapply(bucket_res, function(br) br$cashflows[[vn]]),
        is.matrix(sample_v)
      )
    }
  }
  cf_out
}
