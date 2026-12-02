#!/usr/bin/env Rscript
# Fig 1 panels at New Phytologist size (code/figures/theme.R):
#   a  chromosome archetypes (cartoon)                                                    169 x 27 mm
#   b  idealised TEL->CEN profile (data/supporting/canonical_chromosome_simulated_profiles.tsv)        82 x 63 mm
#   c  the two axes, one idealised profile per quadrant (data/supporting/canonical_quadrant_tel_to_cen_profiles.tsv)  82 x 63 mm
#   d  how a window is scored (schematic) over Arabidopsis Chr1 (v2 window scores + call)  169 x 74 mm
# Panels -> figures/figure1/panels/Fig1{a,b,c,d}.*; assembled by code/figures/assemble_figure.py with
# code/figures/layout/Fig1.json. Arial 7 pt throughout, lines >= 0.5 pt, no titles/letters in panels.
suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("code/figures/theme.R")
nature_fonts()

# shared feature palette for b and c (same as the review's canonical profiles)
fc <- c("Gene density" = "#1b9e77", "Transposon/repeat content" = "#377eb8",
        "Satellite content" = "#e41a1c", "CENH3" = "#000000",
        "Heterochromatin marks" = "#d95f02", "Meiotic recombination" = "#CC79A7")
flab <- c("Gene density" = "Genes", "Transposon/repeat content" = "Transposons/repeats",
          "Satellite content" = "Satellite", "CENH3" = "CENH3",
          "Heterochromatin marks" = "Heterochromatin", "Meiotic recombination" = "Crossovers")
# TEL/CEN tick labels pushed inward so they never clip or meet the neighbouring facet
x_telcen <- scale_x_continuous(NULL, breaks = c(0, 1), labels = c("TEL", "CEN"),
                               expand = expansion(mult = c(0.01, 0.01)))
telcen_hjust <- theme(axis.text.x = suppressWarnings(element_text(hjust = c(0, 1))))

# ── (a) archetypes ────────────────────────────────────────────────────────────────
cols <- c(telomere = "#f59e0b", arm = "#e8f5e9", pericentromere = "#b3e5fc",
          centromere = "#ef4444", TE = "#377eb8")
arch <- data.table(
  model = c("Broad pericentromeric wall", "Compact satellite core",
            "Retrotransposon-rich core", "Holocentric"),
  peri_lo = c(38, 46, 42, NA), peri_hi = c(62, 54, 58, NA),
  cen_lo = c(48, 49, 47, NA), cen_hi = c(52, 51, 53, NA),
  cen_fill = c("centromere", "centromere", "TE", "centromere"))
make_model <- function(r) {
  m <- r$model
  if (is.na(r$peri_lo)) return(rbindlist(list(
    data.table(model = m, region = "arm", ymin = 3, ymax = 97, xmin = -0.22, xmax = 0.22),
    data.table(model = m, region = "telomere", ymin = 0, ymax = 3, xmin = -0.18, xmax = 0.18),
    data.table(model = m, region = "telomere", ymin = 97, ymax = 100, xmin = -0.18, xmax = 0.18))))
  rbindlist(list(
    data.table(model = m, region = "telomere", ymin = 0, ymax = 3, xmin = -0.20, xmax = 0.20),
    data.table(model = m, region = "arm", ymin = 3, ymax = r$peri_lo, xmin = -0.28, xmax = 0.28),
    data.table(model = m, region = "pericentromere", ymin = r$peri_lo, ymax = r$cen_lo, xmin = -0.24, xmax = 0.24),
    data.table(model = m, region = r$cen_fill, ymin = r$cen_lo, ymax = r$cen_hi, xmin = -0.14, xmax = 0.14),
    data.table(model = m, region = "pericentromere", ymin = r$cen_hi, ymax = r$peri_hi, xmin = -0.24, xmax = 0.24),
    data.table(model = m, region = "arm", ymin = r$peri_hi, ymax = 97, xmin = -0.28, xmax = 0.28),
    data.table(model = m, region = "telomere", ymin = 97, ymax = 100, xmin = -0.20, xmax = 0.20)))
}
karyo <- rbindlist(lapply(seq_len(nrow(arch)), function(i) make_model(arch[i])))
karyo[, model := factor(model, levels = arch$model)]
# horizontal chromosomes (TEL left -> TEL right) so four models fit one short strip
holo <- data.table(model = factor("Holocentric", levels = arch$model), y = seq(15, 85, by = 14))
pa <- ggplot(karyo) +
  geom_rect(aes(xmin = ymin, xmax = ymax, ymin = xmin, ymax = xmax, fill = region),
            colour = "white", linewidth = pt) +
  geom_point(data = holo, aes(x = y, y = 0), colour = cols[["centromere"]], size = 1.6, stroke = 0) +
  facet_wrap(~model, nrow = 1) +
  scale_fill_manual(values = cols, name = NULL,
                    breaks = c("telomere", "arm", "pericentromere", "centromere", "TE"),
                    labels = c("Telomere", "Arm", "Pericentromere", "CENH3 core (satellite)", "CENH3 core (TE-rich)")) +
  coord_cartesian(ylim = c(-0.4, 0.4), clip = "off") +
  theme_void(base_size = BODY_PT, base_family = FAMILY) +
  theme(strip.text = element_text(size = BODY_PT, margin = margin(0, 0, 1, 0, "mm")),
        legend.position = "bottom", legend.text = element_text(size = BODY_PT),
        legend.key.size = unit(2.6, "mm"), legend.box.spacing = unit(1, "mm"),
        panel.spacing = unit(4, "mm"), plot.margin = margin(1, 2, 1, 2, "mm"))
save_panel(pa, "Fig1a", 169, 27)


# ── half-chromosome ideograms (TEL -> CEN, drawn as in a) under b and inside each square of c ──
# The pericentromere starts where heterochromatin reaches half its rise in that profile, and the
# core where CENH3 reaches half its maximum, so each cartoon matches the curves above it.
half_bounds <- function(dt) {
  het <- dt[feature == "Heterochromatin marks"][order(x)]
  thr <- min(het$value) + 0.5 * diff(range(het$value))
  cen <- dt[feature == "CENH3"][order(x)]
  core0 <- min(cen[value >= 0.5 * max(value), min(x)], 0.96)   # core at least 4% of the half-chromosome
  data.table(peri0 = min(het[value >= thr, min(x)], core0 - 0.02), core0 = core0)
}
half_chrom <- function(peri0, core0, core_fill, yc, h) {
  data.table(region = c("telomere", "arm", "pericentromere", core_fill),
             xmin = c(0, 0.012, peri0, core0), xmax = c(0.012, peri0, core0, 1),
             ymin = yc - h * c(0.7, 1, 0.85, 0.5), ymax = yc + h * c(0.7, 1, 0.85, 0.5))
}

# ── (b) idealised TEL->CEN profile ───────────────────────────────────────────────────
canon <- fread("data/supporting/canonical_chromosome_simulated_profiles.tsv")[feature %in% names(fc)]
canon[, feature := factor(feature, levels = names(fc))]
bb <- half_bounds(canon)
ideo_b <- half_chrom(bb$peri0, bb$core0, "centromere", yc = -0.07, h = 0.04)
pb <- ggplot(canon, aes(x, value, colour = feature)) +
  geom_line(linewidth = lw(1)) +
  geom_rect(data = ideo_b, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = region),
            colour = "grey55", linewidth = pt, inherit.aes = FALSE) +
  scale_fill_manual(values = cols, guide = "none") +
  scale_colour_manual(values = fc, labels = flab, name = NULL) +
  x_telcen +
  scale_y_continuous("Relative level", breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 1.02), clip = "off") +
  guides(colour = guide_legend(ncol = 3, byrow = TRUE)) +
  theme_nature(legend.position = "bottom") + telcen_hjust +
  theme(axis.ticks.x = element_blank(),
        axis.text.x = suppressWarnings(element_text(hjust = c(0, 1), margin = margin(5.2, 0, 0, 0, "mm"))),
        legend.key.width = unit(4, "mm"), legend.key.height = unit(2.4, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        legend.spacing.x = unit(0.5, "mm"), plot.margin = margin(2, 3, 1, 1, "mm"))
save_panel(pb, "Fig1b", 82, 63)

# ── (c) the two axes: wall (naked -> walled) x core (satellite vs TE) ────────────────
d <- fread("data/supporting/canonical_quadrant_tel_to_cen_profiles.tsv")[feature %in% names(fc)]
d[, wall := factor(wall, levels = c("low", "high"), labels = c("Naked", "Walled"))]
d[, core := factor(satellite_state, levels = c("high", "low"), labels = c("Satellite core", "TE core"))]
d[, feature := factor(feature, levels = names(fc))]
d[feature == "CENH3", value := exp(-((x - 1.0)^2) / (2 * 0.03^2))]
tint <- c("Upper left" = "#f8ead5", "Upper right" = "#e7f2e2", "Lower left" = "#efe8f2", "Lower right" = "#ddf0ee")
bg <- unique(d[, .(wall, core, quadrant)])
cb <- d[, half_bounds(.SD), by = .(wall, core)]
ideo_c <- cb[, half_chrom(peri0, core0, if (core == "TE core") "TE" else "centromere",
                          yc = -0.13, h = 0.085), by = .(wall, core)]
print(cb)
pc <- ggplot() +
  geom_rect(data = bg, aes(fill = quadrant), xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
  geom_line(data = d, aes(x, value, colour = feature), linewidth = lw(0.8)) +
  scale_fill_manual(values = c(tint, cols), guide = "none") +
  geom_rect(data = ideo_c, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = region),
            colour = "grey55", linewidth = pt) +
  scale_colour_manual(values = fc, guide = "none") +
  facet_grid(core ~ wall, switch = "y") +
  x_telcen +
  scale_y_continuous(NULL, breaks = NULL, limits = c(-0.235, 1.05), expand = c(0, 0)) +
  theme_nature() + telcen_hjust +
  theme(strip.placement = "outside", axis.line = element_blank(),
        panel.spacing.x = unit(3, "mm"), panel.spacing.y = unit(2, "mm"),
        plot.margin = margin(2, 2, 1, 0, "mm"))
# the two axes as arrows: wall (naked -> walled) along the bottom, core (TE -> satellite) up the left,
# worded as the axes of Fig. 3b. Built as small plots that patchwork aligns to the facet area of c.
ax <- arrow(length = unit(1.4, "mm"), type = "closed")
arr_x <- ggplot() + theme_void() + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
  annotate("segment", x = 0, xend = 1, y = 0.85, yend = 0.85, linewidth = lw(0.75), arrow = ax) +
  annotate("text", x = 0.5, y = 0.1, label = "Pericentromeric wall (breadth and contrast)", size = sz(BODY_PT))
arr_y <- ggplot() + theme_void() + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
  annotate("segment", x = 0.85, xend = 0.85, y = 0, yend = 1, linewidth = lw(0.75), arrow = ax) +
  annotate("text", x = 0.12, y = 0.5, label = "Satellite share of the core", angle = 90, size = sz(BODY_PT))
W <- 82; H <- 63
pc <- arr_y + pc + plot_spacer() + arr_x +
  plot_layout(ncol = 2, widths = c(0.07, 1), heights = c(1, 0.09))
save_panel(pc, "Fig1c", W, H)

# ── (d) measuring the wall: Arabidopsis Chr1 ───────────────────────────────────────
CHR <- "Chr1"
w <- fread("data/supporting/athaliana_window_scores.csv")[chromosome == CHR]
call <- fread("data/pericentromere_calls.tsv")[species == "athaliana" & version == "v2" & chromosome == CHR]
w[, mid := (start + end) / 2 / 1e6]
arr <- data.table(s = as.numeric(strsplit(call$cen_arrays_starts, ";")[[1]]),
                  e = as.numeric(strsplit(call$cen_arrays_ends, ";")[[1]]))
# cen_frac = CEN178 coverage of the window; LTR/repeats/genes are measured on the window sequence OUTSIDE
# CEN178 (mapper v2), so they are NA in windows that are entirely CEN178 arrays
feat <- melt(w[, .(mid, cen_frac, LTR, repeats, genes)], id.vars = "mid", variable.name = "feature")
feat[, feature := factor(feature, c("cen_frac", "LTR", "repeats", "genes"),
                         c("CEN178 satellite", "LTR retrotransposons", "Other tandem repeats", "Genes"))]
feat[, value := frollmean(value, 9, align = "center", na.rm = TRUE)]
shade <- annotate("rect", xmin = call$peri_start / 1e6, xmax = call$peri_end / 1e6,
                  ymin = -Inf, ymax = Inf, fill = "#94A3B8", alpha = 0.3)
xs <- scale_x_continuous(expand = c(0, 0))
p1 <- ggplot(feat, aes(mid, value, colour = feature)) + shade +
  geom_line(linewidth = lw(0.75), na.rm = TRUE) +
  scale_colour_manual(values = c("#e41a1c", "#377eb8", "#6a3d9a", "#1b9e77"), name = NULL) +
  scale_y_continuous("Window\nfraction", breaks = c(0, 0.5, 1), limits = c(0, 1)) +
  xs + theme_nature(legend.position = "top") +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
        legend.key.width = unit(4, "mm"), legend.key.height = unit(2.6, "mm"))
cen_mid <- mean(c(min(arr$s), max(arr$e))) / 1e6
p2 <- ggplot(w, aes(mid, score)) + shade +
  geom_rect(data = arr, aes(xmin = s / 1e6, xmax = e / 1e6, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "#e41a1c", alpha = 0.6) +
  geom_line(linewidth = lw(0.75), na.rm = TRUE) +
  annotate("text", x = 0.4, y = Inf, vjust = 1.3, hjust = 0, size = sz(7),
           label = sprintf("pericentromere: %.0f%% of chromosome, d = %.1f",
                           100 * call$peri_frac, call$contrast)) +
  annotate("text", x = cen_mid, y = -Inf, vjust = -0.35, size = sz(7), lineheight = 0.9,
           colour = "white", fontface = "bold", label = "CEN178\ncore") +
  scale_y_continuous("Window\nscore") +
  xs + labs(x = expression(paste(italic("Arabidopsis thaliana"), "\u00a0chromosome 1 (Mb)"))) +
  theme_nature()
pd <- p1 / p2 + plot_layout(heights = c(1, 1.25), guides = "collect") &
  theme(legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(0.5, "mm"), plot.margin = margin(1, 2, 1, 1, "mm"))

# how the mapper scores a window (Piotr's v2, 55_map_centromeric_regions_v2.R): a left-to-right strip in mm,
# 1 equal windows -> 2 fractions of the non-CEN178 bp -> 3 weighted genome-wide percentile ranks -> 4 Otsu interval
SW <- 169; SH <- 24
n_win <- nrow(w); kb <- round(mean(w$end - w$start + 1) / 1e3)
c_ltr <- "#377eb8"; c_tr <- "#6a3d9a"; c_gene <- "#1b9e77"; c_cen <- "#e41a1c"
ttl <- function(x, n, s) list(annotate("text", x = x, y = SH - 0.3, label = n, hjust = 0, vjust = 1,
                                       fontface = "bold", size = sz(7)),
                              annotate("text", x = x + 2.6, y = SH - 0.3, label = s, hjust = 0, vjust = 1, size = sz(7)))
cap <- function(x, s) annotate("text", x = x, y = 6.6, label = s, hjust = 0, vjust = 1, size = sz(6), lineheight = 0.95)
# step 1: chromosome cut into windows; the window at the core edge is enlarged in step 2
ticks <- seq(1, 31, by = 1.5)
s1 <- list(annotate("rect", xmin = 1, xmax = 31, ymin = 11, ymax = 14, fill = "grey95", colour = "grey55", linewidth = pt),
           annotate("segment", x = ticks, xend = ticks, y = 11, yend = 14, colour = "grey65", linewidth = pt),
           annotate("rect", xmin = 14.6, xmax = 16.6, ymin = 11, ymax = 14, fill = c_cen),
           annotate("rect", xmin = 16, xmax = 17.5, ymin = 10.4, ymax = 14.6, fill = NA, colour = "black", linewidth = lw(0.75)),
           annotate("segment", x = 17.5, xend = 36.5, y = c(14.6, 10.4), yend = c(16.5, 11),
                    colour = "grey55", linewidth = pt, linetype = "22"))
# step 2: the enlarged window; feature bp are counted outside the CEN178 part
seg <- data.table(x0 = c(36.5, 44.4, 54, 56, 61, 63, 67, 71), x1 = c(44.4, 54, 56, 61, 63, 67, 71, 74.5),
                  f = c(c_cen, c_ltr, "white", c_gene, "white", c_tr, c_ltr, "white"), a = c(0.35, 1, 1, 1, 1, 1, 1, 1))
lab2 <- data.table(x = c(40.45, 49.2, 58.5, 65), l = c("CEN178", "LTR", "gene", "TR"), c = c(c_cen, c_ltr, c_gene, c_tr))
s2 <- list(geom_rect(data = seg, aes(xmin = x0, xmax = x1, ymin = 11, ymax = 16.5), fill = seg$f, alpha = seg$a,
                     inherit.aes = FALSE),
           annotate("rect", xmin = 36.5, xmax = 74.5, ymin = 11, ymax = 16.5, fill = NA, colour = "black", linewidth = lw(0.75)),
           annotate("text", x = lab2$x, y = 10.4, label = lab2$l, colour = lab2$c, vjust = 1, size = sz(6)))
# step 3: the score
s3 <- list(annotate("text", x = 82.5, y = 15.6, label = "score =", hjust = 0, size = sz(7)),
           annotate("text", x = 93, y = c(15.6, 12.9, 10.2), label = c("", "+", "−"), hjust = 0, size = sz(7)),
           annotate("text", x = 95.5, y = c(15.6, 12.9, 10.2), hjust = 0, size = sz(7), colour = c(c_ltr, c_tr, c_gene),
                    label = c("2.5 × r(LTR)", "1.0 × r(TR)", "0.5 × r(gene)")))
# step 4: a stylised score track with the called interval, the core, and the two numbers
xs4 <- seq(0, 1, length.out = 400)
sc <- 0.18 + 0.62 / (1 + exp(-(xs4 - 0.36) / 0.012)) - 0.62 / (1 + exp(-(xs4 - 0.62) / 0.012)) +
  0.05 * sin(47 * xs4) + 0.03 * sin(131 * xs4)
mx <- function(u) 129 + 38 * u; my <- function(v) 9.6 + 7.4 * v
tr4 <- data.table(x = mx(xs4), y = my(sc))[!(xs4 > 0.475 & xs4 < 0.525)]
tr4[, grp := cumsum(c(1, diff(x) > 0.2))]
s4 <- list(annotate("rect", xmin = mx(0.36), xmax = mx(0.62), ymin = 9.2, ymax = 17.4, fill = "#94A3B8", alpha = 0.3),
           annotate("rect", xmin = mx(0.475), xmax = mx(0.525), ymin = 9.2, ymax = 17.4, fill = c_cen, alpha = 0.6),
           geom_line(data = tr4, aes(x, y, group = grp), inherit.aes = FALSE, linewidth = lw(0.75)),
           annotate("segment", x = mx(0), xend = mx(1), y = my(0.18), yend = my(0.18), linetype = "22",
                    colour = "grey40", linewidth = pt),
           annotate("segment", x = mx(0.36), xend = mx(0.86), y = my(0.80), yend = my(0.80), linetype = "22",
                    colour = "grey40", linewidth = pt),
           annotate("segment", x = mx(0.80), xend = mx(0.80), y = my(0.22), yend = my(0.76), linewidth = pt,
                    arrow = arrow(length = unit(0.9, "mm"), ends = "both", type = "closed")),
           annotate("text", x = mx(0.83), y = my(0.49), label = "d", fontface = "italic", hjust = 0, size = sz(7)),
           annotate("segment", x = mx(0.36), xend = mx(0.62), y = 18.4, yend = 18.4, linewidth = pt,
                    arrow = arrow(length = unit(0.9, "mm"), ends = "both", type = "closed")),
           annotate("text", x = mx(0.67), y = 18.4, label = "breadth", hjust = 0, size = sz(6)))
arw <- arrow(length = unit(1.2, "mm"), type = "closed")
sch <- ggplot() + theme_void() +
  coord_cartesian(xlim = c(0, SW), ylim = c(0, SH), expand = FALSE, clip = "off") +
  s1 + s2 + s3 + s4 +
  annotate("segment", x = c(76, 122.6), xend = c(80, 126.6), y = 13.5, yend = 13.5, linewidth = lw(0.75), arrow = arw) +
  ttl(1, "1", "Equal windows") + ttl(36.5, "2", "Fractions outside CEN178") +
  ttl(82.5, "3", "Weighted rank score") + ttl(128.5, "4", "Pericentromere call") +
  cap(1, sprintf("Chr1: %s windows of %d kb\n(100–10,000 per chromosome,\nscaled with its length)",
                 format(n_win, big.mark = ","), kb)) +
  cap(36.5, "share of the non-CEN178 bp covered\nby each feature; windows ≥ 50% CEN178\nare not scored") +
  cap(82.5, "r, percentile rank among all scored\nwindows of the genome; the score is then\nsmoothed over 1% of the chromosome") +
  cap(128.5, "interval around the core that best\nseparates high from low scores (Otsu)") +
  theme(plot.margin = margin(0, 0, 0, 0))
pd <- wrap_elements(full = sch) / wrap_elements(full = pd) + plot_layout(heights = c(SH, 50))
save_panel(pd, "Fig1d", 169, SH + 50)
cat(sprintf("Fig1d: %s peri %.2f-%.2f Mb, %.0f%%, d = %.2f\n", CHR, call$peri_start / 1e6,
            call$peri_end / 1e6, 100 * call$peri_frac, call$contrast))
