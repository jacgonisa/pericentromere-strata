#!/usr/bin/env Rscript
# Fig 3b (New Phytologist layout): the measured compass. Breadth vs core satellite share per species,
# point size = wall contrast, at the final size (169 x 74 mm, legend right), 7 pt text, species names 6 pt italic, lines >= 0.5 pt.
# Output: figures/figure3/panels/Fig3b.{svg,pdf,png}
suppressMessages({ library(data.table); library(ggplot2); library(ggrepel) })
source("code/figures/theme.R")
nature_fonts()

m <- fread("data/pericentromere_species_metrics.tsv")
key <- data.table(
  species = c("chlorella_sorokiniana", "creinhardtii", "anthoceros_agrestis", "mpolymorpha", "ppatens",
              "afimbriata", "slycopersicum", "stuberosum_t2t", "brapa", "alyrata", "athaliana",
              "rcanina", "zjujuba", "osativa", "oaustraliensis", "taestivum", "bdistachyon", "zmays_t2t"),
  label = c("Chlorella sorokiniana", "Chlamydomonas reinhardtii", "Anthoceros agrestis",
            "Marchantia polymorpha", "Physcomitrium patens", "Aristolochia fimbriata",
            "Solanum lycopersicum", "Solanum tuberosum", "Brassica rapa", "Arabidopsis lyrata",
            "Arabidopsis thaliana", "Rosa canina", "Ziziphus jujuba", "Oryza sativa",
            "Oryza australiensis", "Triticum aestivum", "Brachypodium distachyon", "Zea mays"),
  clade = c("Chlorophytes", "Chlorophytes", "Bryophytes", "Bryophytes", "Bryophytes", "Magnoliid",
            rep("Eudicots", 7), rep("Monocots", 5)))
clade_cols <- c(Chlorophytes = "#00897B", Bryophytes = "#6B8E23", Magnoliid = "#B7791F",
                Eudicots = "#C2410C", Monocots = "#2563EB")
d <- key[m, on = "species"][!is.na(peri_frac_median) & !is.na(core_sat_share)]
# abbreviated binomials (full names in Fig 3a) so labels fit the crowded naked corner
d[, label := sub("^(\\w)\\w+ ", "\\1. ", label)]
d[, clade := factor(clade, levels = names(clade_cols))]
# How the centromere interval was defined (Table S1). Epigenetic: CENH3 ChIP-seq peaks, plus Brachypodium
# (satellite peak checked against CENH3 ChIP-seq) and wheat (published CS-IAAS coordinates, from CENH3 ChIP-seq).
# Genetic: centromeric-satellite peak, published repeat coordinates (Aristolochia) or CentroMiner arrays (Marchantia).
# Approximate: TE-rich, gene-poor peak (jujube, Physcomitrium) or chromosome midpoint (Anthoceros): open symbols.
epigenetic  <- c("stuberosum_t2t", "slycopersicum", "oaustraliensis", "creinhardtii", "chlorella_sorokiniana",
                 "bdistachyon", "taestivum")
approximate <- c("zjujuba", "ppatens", "anthoceros_agrestis")
d[, cen_coords := factor(fcase(species %in% epigenetic, "epigenetic", species %in% approximate, "approximate",
                               default = "genetic"),
                         levels = c("epigenetic", "genetic", "approximate"))]

# quadrant split at 0.25 / 0.25 is a visual guide, not a threshold
quad <- data.table(xmin = c(-0.02, 0.25, -0.02, 0.25), xmax = c(0.25, 0.8, 0.25, 0.8),
                   ymin = c(0.25, 0.25, -0.12, -0.12), ymax = c(1.02, 1.02, 0.25, 0.25),
                   fill = c("#f8ead5", "#e7f2e2", "#efe8f2", "#ddf0ee"),
                   lab = c("Naked, satellite core", "Walled, satellite core", "Naked, TE core", "Walled, TE core"),
                   lx = c(0.005, 0.795, 0.245, 0.795), ly = c(1.0, 0.265, -0.115, -0.115),
                   hj = c(0, 1, 1, 1), vj = c(1, 0, 0, 0))

rep_common <- list(size = sz(6), family = FAMILY, fontface = "italic", min.segment.length = 0, segment.size = lw(0.5),
                   segment.colour = "grey45",
                   max.overlaps = Inf, show.legend = FALSE)
lab_lo <- data.table(
  species = c("chlorella_sorokiniana", "creinhardtii", "anthoceros_agrestis", "mpolymorpha", "zjujuba", "ppatens",
              "rcanina", "oaustraliensis", "stuberosum_t2t", "slycopersicum", "taestivum"),
  lx = c(0.005, 0.10, 0.005, 0.16, 0.20, 0.245, 0.53, 0.645, 0.58, 0.62, 0.75),
  ly = c(-0.045, 0.20, 0.155, 0.07, 0.15, -0.04, 0.03, 0.165, 0.10, -0.06, 0.09),
  hj = c(0, 0, 0, 0.5, 0.5, 1, 0.5, 0.5, 0.5, 0.5, 0.5),
  # segment start (NA = no leader: the label sits next to its point). Re-placed 2026-12-03 for the TRASH-based calls.
  sx = c(0.05, 0.10, 0.04, 0.125, 0.225, NA, 0.57, NA, 0.6, 0.65, 0.745),
  sy = c(-0.027, 0.183, 0.14, 0.052, 0.132, NA, 0.03, NA, 0.087, -0.047, 0.077))
lab_lo <- d[lab_lo, on = "species"]
p <- ggplot(d, aes(peri_frac_median, core_sat_share)) +
  geom_rect(data = quad, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = quad$fill, inherit.aes = FALSE) +
  geom_text(data = quad, aes(lx, ly, label = lab, hjust = hj, vjust = vj),
            size = sz(7), colour = "#475569", inherit.aes = FALSE) +
  geom_point(aes(size = contrast_median, colour = clade, shape = cen_coords), stroke = lw(0.8), alpha = 0.9) +
  do.call(geom_text_repel, c(list(data = copy(d)[, lab := fifelse(core_sat_share >= 0.25, label, "")][], aes(label = lab, colour = clade),
          box.padding = 0.3, point.padding = 0.2, force = 3, max.iter = 20000, seed = 3,
          ylim = c(0.3, 0.93)), rep_common)) +
  # crowded lower quadrants: labels placed by hand (repel could not keep them off points and leaders)
  geom_segment(data = lab_lo[!is.na(sx)], aes(x = sx, y = sy, xend = peri_frac_median, yend = core_sat_share),
               colour = "grey45", linewidth = lw(0.5), inherit.aes = FALSE) +
  geom_text(data = lab_lo, aes(lx, ly, label = label, colour = clade, hjust = hj), size = sz(6),
            family = FAMILY, fontface = "italic", show.legend = FALSE, inherit.aes = FALSE) +
  scale_shape_manual(values = c(epigenetic = 16, genetic = 17, approximate = 1), name = "Centromere",
                     labels = c(epigenetic = "epigenetically defined\n(CENH3 data available)",
                                genetic = "genetically defined\n(satellite / repeat)", approximate = "approximate"),
                     drop = FALSE) +
  scale_colour_manual(values = clade_cols, name = "Clade") +
  scale_size_continuous(range = c(0.8, 3.2), name = "Wall contrast (Cohen's d)", breaks = c(2, 3, 4)) +
  scale_x_continuous("Pericentromere breadth (median fraction of chromosome)",
                     limits = c(-0.02, 0.8), expand = c(0, 0), breaks = seq(0, 0.75, 0.25)) +
  scale_y_continuous("Satellite share of centromere core",
                     limits = c(-0.12, 1.02), expand = c(0, 0), breaks = seq(0, 1, 0.25)) +
  guides(colour = guide_legend(order = 1, override.aes = list(size = 2)),
         size = guide_legend(order = 2),
         shape = guide_legend(order = 3, override.aes = list(size = 2), theme = theme(legend.key.height = unit(6.5, "mm")))) +
  theme_nature(legend.position = "right") +
  theme(legend.key.size = unit(3, "mm"), legend.spacing.y = unit(1, "mm"),
        legend.box.just = "left", legend.margin = margin(0, 0, 0, 0))

save_panel(p, "Fig3b", 169, 74)
cat("Fig3b:", nrow(d), "species\n")
