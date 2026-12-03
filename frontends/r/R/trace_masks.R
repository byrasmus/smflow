# Construct the registry once, after the package sources have been loaded.
delayedAssign(
  "trace_masks",
  c(.trace_mask_generic, .trace_mask_distributions, .trace_mask_arrays, .trace_mask_stats)
)
