#!/usr/bin/env Rscript
# Idealised (not measured) telomere-to-centromere profiles used in Fig. 1b,c.
#   data/supporting/canonical_chromosome_simulated_profiles.tsv   one generic monocentric chromosome (Fig. 1b)
#   data/supporting/canonical_quadrant_tel_to_cen_profiles.tsv    one profile per quadrant of the two axes,
#                                                        wall (naked/walled) x core (satellite/TE) (Fig. 1c)
# Curves are smooth sigmoid/Gaussian shapes chosen to illustrate relative trends; x = 0 telomere, 1 centromere.
suppressMessages(library(data.table))
dir.create("data/supporting", showWarnings = FALSE, recursive = TRUE)
x <- seq(0, 1, length.out = 250)
sigmoid <- function(z, midpoint, steepness) 1 / (1 + exp(-steepness * (z - midpoint)))
profiles <- data.table(
  x = rep(x, 6),
  feature = rep(c("Gene density", "Transposon/repeat content", "Heterochromatin marks", "Meiotic recombination", "Satellite content", "CENH3"), each = length(x))
)
profiles[feature == "Gene density", value := 0.88 - 0.60 * sigmoid(x, 0.68, 10)]
profiles[feature == "Transposon/repeat content", value := 0.18 + 0.62 * sigmoid(x, 0.60, 8)]
profiles[feature == "Heterochromatin marks", value := 0.10 + 0.72 * sigmoid(x, 0.72, 13)]
profiles[feature == "Meiotic recombination", value := 0.82 * (1 - sigmoid(x, 0.50, 11))]
profiles[feature == "Satellite content", value := pmin(1, 0.08 + 0.86 * exp(-((x - 0.985) / 0.055)^2))]
profiles[feature == "CENH3", value := pmin(1, 0.04 + 0.96 * exp(-((x - 0.985) / 0.030)^2))]
profiles[, value := pmin(pmax(value, 0), 1)]
fwrite(profiles, "data/supporting/canonical_chromosome_simulated_profiles.tsv", sep = "\t")


quadrants <- data.table(
  quadrant = c(
    "Upper right",
    "Upper left",
    "Lower right",
    "Lower left"
  ),
  archetype = c(
    "Satellite-rich wall",
    "Compact satellite core",
    "TE-rich wall",
    "TE-rich naked core"
  ),
  wall = c("high", "low", "high", "low"),
  satellite = c("high", "high", "low", "low"),
  example = c(
    "Arabidopsis / Aristolochia",
    "satellite core without broad wall",
    "tomato / potato",
    "satellite-free repeat-rich core"
  )
)
# ggplot's table facet layout places later levels above earlier levels.
# Order the lower row first so the rendered SVG is visually upper-left/upper-right on top.
panel_order <- c(
  "Upper left\nCompact satellite core",
  "Upper right\nSatellite-rich wall",
  "Lower left\nTE-rich naked core",
  "Lower right\nTE-rich wall"
)
quadrants[, panel := factor(paste0(quadrant, "\n", archetype), levels = panel_order)]

make_quadrant_profile <- function(qrow) {
  x <- seq(0, 1, length.out = 250)
  wall_high <- qrow$wall == "high"
  sat_high <- qrow$satellite == "high"
  archetype <- qrow$archetype

  gene <- if (wall_high) {
    0.88 - 0.58 * sigmoid(x, 0.63, 9)
  } else if (archetype == "TE-rich naked core") {
    0.78 - 0.10 * exp(-((x - 0.98) / 0.070)^2)
  } else {
    # naked satellite core: same local, core-adjacent change as the naked TE core (no gradient)
    0.82 - 0.10 * exp(-((x - 0.98) / 0.070)^2)
  }

  te <- if (wall_high) {
    0.16 + 0.60 * sigmoid(x, 0.58, 8)
  } else if (archetype == "TE-rich naked core") {
    0.42 + 0.40 * exp(-((x - 0.98) / 0.090)^2)
  } else {
    0.20 + 0.10 * exp(-((x - 0.98) / 0.090)^2)
  }

  hetero <- if (wall_high) {
    0.10 + 0.72 * sigmoid(x, 0.70, 13)
  } else if (archetype == "TE-rich naked core") {
    0.10 + 0.18 * exp(-((x - 0.98) / 0.090)^2)
  } else {
    0.10 + 0.18 * exp(-((x - 0.98) / 0.090)^2)
  }

  satellite <- if (sat_high) {
    pmin(1, 0.05 + 0.90 * exp(-((x - 0.985) / 0.060)^2))
  } else {
    rep(0.02, length(x))
  }

  cenh3_width <- if (archetype == "Satellite-rich wall") 0.030 else if (archetype == "TE-rich wall") 0.045 else 0.035
  cenh3 <- pmin(1, 0.03 + 0.95 * exp(-((x - 0.985) / cenh3_width)^2))

  if (archetype == "TE-rich wall") {
    cenh3 <- pmin(1, cenh3 + 0.18 * exp(-((x - 0.93) / 0.080)^2))
  }
  if (archetype == "TE-rich naked core") {
    cenh3 <- pmin(1, cenh3 + 0.10 * exp(-((x - 0.96) / 0.065)^2))
  }

  recomb <- if (wall_high) {
    0.82 * (1 - sigmoid(x, 0.50, 11))
  } else {
    0.70 - 0.20 * sigmoid(x, 0.86, 12)
  }

  data.table(
    panel = qrow$panel,
    quadrant = qrow$quadrant,
    archetype = qrow$archetype,
    wall = qrow$wall,
    satellite_state = qrow$satellite,
    example = qrow$example,
    x = rep(x, 6),
    feature = rep(c("Gene density", "Transposon/repeat content", "Heterochromatin marks",
                    "Meiotic recombination", "Satellite content", "CENH3"), each = length(x)),
    value = pmin(pmax(c(gene, te, hetero, recomb, satellite, cenh3), 0), 1)
  )
}

quadrant_profiles <- rbindlist(lapply(seq_len(nrow(quadrants)), function(i) make_quadrant_profile(quadrants[i])))
quadrant_profiles[, panel := factor(as.character(panel), levels = levels(quadrants$panel))]
fwrite(quadrant_profiles, "data/supporting/canonical_quadrant_tel_to_cen_profiles.tsv", sep = "\t")
