# Fig. S2: crossovers against the pericentromere calls (Table S3, code/recombination/).
#   (a) TEL->CEN profiles of crossover density, gene and TE cover (each scaled to its maximum within the genome),
#       grey = folded v2 call (species median boundary), hatched = crossover-cold region (smoothed density below
#       0.25 x the chromosome mean; genomes with dense data only)
#   (b) per chromosome: the call's share of the chromosome vs its share of crossovers (diagonal = no depletion)
#   (c) species: wall contrast (Cohen's d) vs crossover density inside / outside the call (pooled), log scale
# Inputs: data/recombination/summary.tsv and <sp>/{co_profile,compare_chrom}.tsv (code/recombination/recomb_profile.py,
#         code/recombination/recomb_summary.py), data/profiles/<sp>.tsv. Output: figures/figureS2/panels/FigS2{a,b,c}.{svg,pdf,png},
#         assembled by code/figures/assemble_figure.py code/figures/layout/FigS2.json figures/figureS2/FigS2
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
source("code/figures/theme.R"); nature_fonts()

S <- fread("data/recombination/summary.tsv")
TRACK <- c(zmays_t2t = "zmays", stuberosum_t2t = "stuberosum")
trk <- function(g) if (g %in% names(TRACK)) TRACK[[g]] else g
S[, species := factor(species, levels = species)]          # summary is ordered by inside/outside density
COL <- c(crossover = "#7B3294", gene = "#1B9E77", TE = "#377EB8")

# ---- (a) profiles ----
prof <- rbindlist(lapply(S$genome, function(g) {
  co <- fread(sprintf("data/recombination/%s/co_profile.tsv", g))[, .(x, feature = "crossover", value)]
  tr <- fread(sprintf("data/profiles/%s.tsv", trk(g)))[feature %in% c("gene", "TE"), .(x, feature, value)]
  d <- rbind(co, tr); setorder(d, feature, x)
  d[, v := frollmean(value, 7, align = "center", na.rm = TRUE), by = feature][is.na(v), v := value]
  d[, v := v / max(v, na.rm = TRUE), by = feature]
  d[, genome := g]
}))
prof <- S[, .(genome, species)][prof, on = "genome"]
sh <- S[, .(species, x_peri_median, x_co_median)]
lab <- S[, .(species, lab = sprintf("%s  (d = %.1f)", species, contrast_d))]
pa <- ggplot() +
  geom_rect(data = sh[!is.na(x_peri_median)], aes(xmin = x_peri_median, xmax = 1, ymin = -Inf, ymax = Inf),
            fill = "#94A3B8", alpha = 0.3) +
  geom_segment(data = hatch_segments(as.data.frame(sh[!is.na(x_co_median), .(species, xmin = x_co_median, xmax = 1,
                                                                             ymin = 0, ymax = 1.4)]),
                                     step = 1.3, sx = 80, sy = 11 / 1.4),
               aes(x, y, xend = xend, yend = yend), colour = "#334155", linewidth = pt, alpha = 0.45) +
  geom_line(data = prof, aes(x, v, colour = feature, linewidth = feature)) +
  geom_text(data = lab, aes(0.01, 1.36, label = lab), hjust = 0, vjust = 1, size = sz(6), fontface = "italic") +
  scale_colour_manual(values = COL, labels = c(crossover = "Crossovers", gene = "Gene", TE = "Transposon"),
                      name = NULL) +
  scale_linewidth_manual(values = c(crossover = lw(1), gene = pt, TE = pt), guide = "none") +
  scale_x_continuous(breaks = c(0, 1), labels = c("TEL", "CEN"), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.4), breaks = NULL, expand = c(0, 0)) +
  facet_wrap(~species, ncol = 2, dir = "v") +
  labs(x = NULL, y = NULL) +
  theme_nature(legend.position = "top") +
  theme(strip.text = element_blank(), panel.spacing.y = unit(1.2, "mm"), panel.spacing.x = unit(5, "mm"),
        panel.border = element_rect(fill = NA, colour = "#222222", linewidth = pt),
        legend.key.width = unit(4, "mm"), legend.margin = margin(0, 0, 0, 0))
HA <- 6 * 13 + 10
save_panel(pa, "FigS2a", 169, HA, dir = "figures/figureS2/panels")

# ---- (b) per chromosome ----
cc <- rbindlist(lapply(S$genome, function(g)
  fread(sprintf("data/recombination/%s/compare_chrom.tsv", g))[, .(chrom = as.character(chrom), call_share_len,
                                                                       call_share_co, genome = g)]))
cc <- S[, .(genome, species)][cc, on = "genome"]
PAL <- c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#0072B2", "#D55E00", "#999999", "#000000", "#F0E442",
         "#8C510A", "#882255")   # not the crossover purple of (a)
names(PAL) <- levels(S$species)
pb <- ggplot(cc[!is.na(call_share_co)], aes(call_share_len, call_share_co, colour = species)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linewidth = pt, linetype = "dashed") +
  geom_point(size = 0.9, alpha = 0.85, stroke = 0) +
  scale_colour_manual(values = PAL, name = NULL) +
  scale_x_continuous(limits = c(0, 1), labels = function(x) paste0(x * 100)) +
  scale_y_continuous(limits = c(0, 1), labels = function(x) paste0(x * 100)) +
  coord_equal() +
  labs(x = "Call, % of chromosome", y = "Crossovers in the call, %") +
  theme_nature(legend.position = "right") +
  theme(legend.text = element_text(face = "italic"), legend.key.size = unit(2.5, "mm"))
save_panel(pb, "FigS2b", 96, 62, dir = "figures/figureS2/panels")

# ---- (c) contrast vs depletion ----
rho <- cor(S$contrast_d, S$in_out_pooled, method = "spearman")
# open symbols: data too sparse or indirect for the per-chromosome comparison (Physcomitrium: 194-marker map with gaps
# inside the calls; Marchantia: LD-based rate)
S[, weak := genome %in% c("ppatens", "mpolymorpha")]
pc <- ggplot(S, aes(contrast_d, in_out_pooled)) +
  geom_hline(yintercept = 1, colour = "grey60", linewidth = pt, linetype = "dashed") +
  geom_point(aes(colour = species, shape = weak), size = 1.4, stroke = lw(0.8), show.legend = FALSE) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1)) +
  scale_colour_manual(values = PAL) +
  scale_y_log10(breaks = c(0.03, 0.1, 0.3, 1), labels = c("0.03", "0.1", "0.3", "1")) +
  annotate("text", x = 1.2, y = 0.035, hjust = 0, size = sz(7),
           label = sprintf("Spearman rho = %.2f, n = %d", rho, nrow(S))) +
  labs(x = "Wall contrast (Cohen's d)", y = "Crossover density, call / rest") +
  theme_nature(legend.position = "none")
save_panel(pc, "FigS2c", 68, 62, dir = "figures/figureS2/panels")
cat(sprintf("FigS_recomb: %d genomes; a 169 x %.0f mm; b 96 x 62; c 68 x 62; rho %.2f\n", nrow(S), HA, rho))
