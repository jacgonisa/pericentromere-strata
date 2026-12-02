#!/usr/bin/env Rscript
# Fig 2 (New Phytologist version): six TEL->CEN genomes as standalone panels at final size,
# plus a shared legend strip. Data logic (scaling, smoothing, v2 shading, Luzula array
# meta-profile) follows the review's original Fig 2 panel script; only typography/size differ.
# Panels -> figures/figure2/panels/Fig2{a..f}.*, Fig2_legend.*; assemble with
#   python3 code/figures/assemble_figure.py code/figures/layout/Fig2.json figures/figure2/Fig2
suppressMessages({ library(data.table); library(ggplot2); library(ggnewscale); library(cowplot) })
source("code/figures/theme.R"); nature_fonts()

PW <- 82; PH <- 42                                   # panel size (mm): 2 x 82 + 5 gap = 169

gcol <- c(Gene="#1b9e77", Transposon="#377eb8", Satellite="#e41a1c")
ecol <- c(CENH3="#000000", H3K9me2="#d95f02", mCG="#8c510a")
col  <- c(gcol, ecol)
gfeat <- names(gcol); efeat <- names(ecol)
flab <- c(gene="Gene", TE="Transposon", satellite="Satellite",
          CENH3="CENH3", H3K9me2="H3K9me2", mCG="mCG")
LW <- lw(0.75)                                       # data lines 0.75 pt

th <- theme_nature(legend.position = "none") +
  theme(axis.title = element_blank(),
        plot.title = element_text(size = BODY_PT, face = "plain", hjust = 0,
                                  margin = margin(0, 0, 1, 0, "mm")),
        plot.margin = margin(1, 3, 1, 1, "mm"),
        # axis lines 0.5 pt (lw() in theme.R already converts R lwd to true points)
        axis.line = element_line(linewidth = lw(0.5)), axis.ticks = element_line(linewidth = lw(0.5)))

two_scale <- function(dg, de, lwd) list(
  geom_line(data = dg, aes(x, rel, colour = feature), linewidth = lwd),
  scale_colour_manual("Genomic annotation", values = gcol, drop = FALSE,
                      guide = guide_legend(order = 1)),
  new_scale_colour(),
  geom_line(data = de, aes(x, rel, colour = feature), linewidth = lwd),
  scale_colour_manual("Epigenomic annotation", values = ecol, drop = FALSE,
                      guide = guide_legend(order = 2)))

pmet <- fread("data/pericentromere_species_metrics.tsv")
peri_shade <- function(sp) {
  xp <- pmet[species == sp, x_peri_median]
  if (!length(xp) || is.na(xp)) return(NULL)
  annotate("rect", xmin = max(xp, 0.025), xmax = 1, ymin = -Inf, ymax = Inf,
           fill = "#94A3B8", alpha = 0.2)
}
# italic species + plain suffix (core) + wall d
ttl <- function(sp_name, suffix, sp = NULL) {
  dd <- if (!is.null(sp)) pmet[species == sp, contrast_median] else numeric(0)
  tail <- if (length(dd) && !is.na(dd)) sprintf("%s  (wall d = %.1f)", suffix, dd) else suffix
  bquote(italic(.(sp_name)) * .(paste0("\u00a0\u00a0", tail)))   # text-font spaces, not plotmath ~ (symbol font differs between systems)
}

panel_tc <- function(sp, sp_name, suffix) {
  d <- fread(sprintf("data/profiles/%s.tsv", sp))
  d <- d[feature %in% names(flab) & x >= 0.025]
  d[, sc := quantile(value, 0.99, na.rm = TRUE), by = feature][sc <= 0, sc := 1]
  d[feature == "satellite", sc := pmax(sc, 0.08)]
  d[, rel0 := pmin(pmax(value / sc, 0), 1)]
  setorder(d, feature, x)
  d[, rel := frollmean(rel0, 7, align = "center", na.rm = TRUE), by = feature]
  d[is.na(rel), rel := rel0]
  d[, feature := flab[feature]]
  dg <- d[feature %in% gfeat][, feature := factor(feature, levels = gfeat)]
  de <- d[feature %in% efeat][, feature := factor(feature, levels = efeat)]
  ggplot() + peri_shade(sp) + two_scale(dg, de, LW) +
    scale_x_continuous(breaks = c(0, 1), labels = c("TEL", "CEN"), limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(breaks = c(0, 1), limits = c(0, 1), expand = c(0.03, 0.03)) +
    labs(title = ttl(sp_name, suffix, sp)) + th
}

panel_luz <- function() {
  rd <- function(f, n) { x <- fread(file.path("data/supporting/luzula", f)); setnames(x, c("chrom","start","end",n)); x }
  d <- rd("satcov.bed", "Satellite")
  for (sp in list(c("genecov.bed","Gene"), c("tecov.bed","Transposon"),
                  c("CENH3.bed","CENH3"), c("H3K9me2.bed","H3K9me2")))
    if (file.exists(file.path("data/supporting/luzula", sp[1])))
      d <- merge(d, rd(sp[1], sp[2]), by = c("chrom","start","end"), all.x = TRUE)
  setorder(d, chrom, start)
  thr <- 0.5; FL <- 1.0e6; BIN <- 1e5
  feats <- intersect(c("Satellite","Gene","Transposon","CENH3","H3K9me2"), names(d))
  d[, isarr := Satellite >= thr]
  d[, run := rleid(chrom, isarr)]
  arr <- d[isarr == TRUE, .(chrom = chrom[1], ctr = (min(start) + max(end)) / 2,
                            half = (max(end) - min(start)) / 2), by = run]
  H <- mean(arr$half)
  prof <- rbindlist(lapply(seq_len(nrow(arr)), function(i) {
    a <- arr[i]; s <- d[chrom == a$chrom & end > a$ctr - FL & start < a$ctr + FL]
    s[, off := abs(round(((start + end) / 2 - a$ctr) / BIN) * BIN)]
    s[, c("off", feats), with = FALSE]
  }))
  m <- prof[, lapply(.SD, mean, na.rm = TRUE), by = off, .SDcols = feats]
  setorder(m, off)
  for (c in feats) {
    q <- quantile(m[[c]], 0.99, na.rm = TRUE); if (is.na(q) || q <= 0) q <- 1
    set(m, j = c, value = pmin(pmax(m[[c]] / q, 0), 1)) }
  m[, x := fifelse(off <= H, 1 - 0.5 * (off / H), 0.5 - 0.5 * (off - H) / (FL - H))]
  m[x < 0, x := 0]
  L <- melt(m, id.vars = "x", measure.vars = feats, variable.name = "feature", value.name = "rel")
  L[, feature := as.character(feature)]
  dg <- L[feature %in% gfeat][, feature := factor(feature, levels = gfeat)]
  de <- L[feature %in% efeat][, feature := factor(feature, levels = efeat)]
  ggplot() + two_scale(dg, de, LW) +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("arm (1 Mb)", "array end", "array core"),
                       expand = c(0, 0)) +
    scale_y_continuous(breaks = c(0, 1), limits = c(0, 1), expand = c(0.03, 0.03)) +
    labs(title = bquote(italic("Luzula sylvatica") * "\u00a0\u00a0— holocentric, array meta-profile")) + th +
    theme(axis.text.x = element_text(hjust = c(0, 0.5, 1)))  # keep end labels inside the panel
}

save_panel(panel_tc("athaliana", "Arabidopsis thaliana", "— CEN178"), "Fig2a", PW, PH)
save_panel(panel_tc("osativa", "Oryza sativa", "— CentO"), "Fig2b", PW, PH)
save_panel(panel_tc("creinhardtii", "Chlamydomonas reinhardtii", "— ZeppL"), "Fig2c", PW, PH)
save_panel(panel_tc("slycopersicum", "Solanum lycopersicum", "— LTR-RT"), "Fig2d", PW, PH)
save_panel(panel_luz(), "Fig2e", PW, PH)
save_panel(panel_tc("ppatens", "Physcomitrium patens", "— bryophyte"), "Fig2f", PW, PH)

# shared legend strip (full width)
dl <- data.table(x = 0, rel = 0, feature = names(col))
dg <- dl[feature %in% gfeat][, feature := factor(feature, levels = gfeat)]
de <- dl[feature %in% efeat][, feature := factor(feature, levels = efeat)]
pl <- ggplot() +
  geom_rect(data = data.table(x = 0), aes(xmin = 0, xmax = 1, ymin = 0, ymax = 1,
                                          fill = "pericentromere (v2 call)")) +
  scale_fill_manual(values = c(`pericentromere (v2 call)` = "#94A3B8"), name = NULL,
                    guide = guide_legend(order = 3, override.aes = list(alpha = 0.35))) +
  two_scale(dg, de, LW) + theme_nature(legend.position = "bottom") +
  theme(legend.box = "horizontal", legend.title = element_text(size = BODY_PT, face = "bold"),
        legend.title.position = "top",
        legend.key.width = unit(4, "mm"), legend.key.height = unit(2.5, "mm"),
        legend.spacing.x = unit(1, "mm"), legend.text = element_text(size = BODY_PT, margin = margin(r = 2.5, l = 0.8, unit = "mm")), legend.box.spacing = unit(0, "mm"),
        legend.margin = margin(0, 2, 0, 2, "mm"))
save_panel(ggdraw(get_legend(pl)), "Fig2_legend", 169, 11)
