# Input: study data frame containing reference-based cognitive z-scores.
# Higher composite scores indicate better cognitive performance.

# Memory composite: ADAS-Cog immediate and delayed recall.
study$memory_composite <- rowMeans(
  study[, c("adas_immediate_z", "adas_delayed_z")],
  na.rm = FALSE
)

# Attention/executive function composite: animal fluency, TMT-A and TMT-B.
study$executive_composite <- rowMeans(
  study[, c("animal_fluency_z", "tmt_a_z", "tmt_b_z")],
  na.rm = FALSE
)
