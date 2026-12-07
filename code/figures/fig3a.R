#!/usr/bin/env Rscript
# Fig 3a (New Phytologist layout): time tree + TEL->CEN strata profiles with the v2 pericentromere
# shaded + per-chromosome pericentromere breadth + wall contrast (Cohen's d).
# Drawn in MILLIMETRE coordinates (1 unit = 1 mm) at the final size, 169 x H mm, so every text
# element is placed by arithmetic and renders at 7 pt (species names 6 pt italic).
# Output: figures/figure3/panels/Fig3a.{svg,pdf,png}
suppressPackageStartupMessages({
  library(ape); library(data.table); library(ggplot2); library(ggtree)
})
source("code/figures/theme.R")
nature_fonts()

# ---- tree (same graft / drop as the original composite) -------------------------------------
tr0 <- read.tree("data/supporting/timetree_review_species_tree.nwk")
add_multifurcating_tip <- function(tr, tip_label, where_node) {
  if (tip_label %in% tr$tip.label) return(tr)
  n <- Ntip(tr); depth <- node.depth.edgelength(tr)
  edge_len <- max(depth[seq_len(n)]) - depth[where_node]
  edge <- tr$edge; edge[edge > n] <- edge[edge > n] + 1L
  tr$edge <- rbind(edge, c(where_node + 1L, n + 1L))
  tr$edge.length <- c(tr$edge.length, edge_len)
  tr$tip.label <- c(tr$tip.label, tip_label)
  reorder.phylo(tr)
}
tr <- add_multifurcating_tip(tr0, "Aristolochia_fimbriata",
                             getMRCA(tr0, c("Arabidopsis_thaliana", "Oryza_sativa")))
if ("Beta_vulgaris" %in% tr$tip.label) tr <- drop.tip(tr, "Beta_vulgaris")
manifest <- fread("data/supporting/timetree_review_species_manifest.with_aristolochia.tsv")
root_age <- max(node.depth.edgelength(tr))

species_key <- data.table(
  tree_tip = c("Chlorella_sorokiniana", "Chlamydomonas_reinhardtii", "Anthoceros_agrestis",
               "Marchantia_polymorpha", "Physcomitrium_patens", "Aristolochia_fimbriata",
               "Solanum_lycopersicum", "Solanum_tuberosum", "Brassica_rapa", "Arabidopsis_lyrata",
               "Arabidopsis_thaliana", "Rosa_canina", "Ziziphus_jujuba", "Oryza_sativa",
               "Oryza_australiensis", "Triticum_aestivum", "Brachypodium_distachyon", "Zea_mays"),
  species = c("chlorella_sorokiniana", "creinhardtii", "anthoceros_agrestis", "mpolymorpha", "ppatens",
              "afimbriata", "slycopersicum", "stuberosum", "brapa", "alyrata", "athaliana", "rcanina",
              "zjujuba", "osativa", "oaustraliensis", "taestivum", "bdistachyon", "zmays"))
species_key[, label := gsub("_", " ", tree_tip)]
clades <- list(
  Chlorophytes = c("Chlorella_sorokiniana", "Chlamydomonas_reinhardtii"),
  Bryophytes = c("Anthoceros_agrestis", "Marchantia_polymorpha", "Physcomitrium_patens"),
  Magnoliid = "Aristolochia_fimbriata",
  Eudicots = c("Arabidopsis_lyrata", "Arabidopsis_thaliana", "Brassica_rapa", "Solanum_lycopersicum",
               "Solanum_tuberosum", "Rosa_canina", "Ziziphus_jujuba"),
  Monocots = c("Oryza_sativa", "Oryza_australiensis", "Brachypodium_distachyon", "Zea_mays",
               "Triticum_aestivum"))
clade_cols <- c(Chlorophytes = "#00897B", Bryophytes = "#6B8E23", Magnoliid = "#B7791F",
                Eudicots = "#C2410C", Monocots = "#2563EB")
clade_bg <- c(Chlorophytes = "#DFF4F1", Bryophytes = "#EEF5DD", Magnoliid = "#FFF2CC",
              Eudicots = "#FBE7DD", Monocots = "#E5EEFF")
tip_clade <- setNames(rep(NA_character_, Ntip(tr)), tr$tip.label)
for (nm in names(clades)) tip_clade[clades[[nm]]] <- nm

# ---- page geometry (mm) -------------------------------------------------------------------
W <- 169
ROW <- 5.6; BOX <- 4.6                       # row pitch and profile box height
Y0 <- 19                                     # centre of the lowest row
NT <- Ntip(tr)
H <- Y0 + (NT - 1) * ROW + BOX / 2 + 12      # room for headers on top
TREE_W <- 28
LAB_X <- TREE_W + 1.2
PX0 <- 64; PX1 <- 112                        # strata profile box
AX0 <- 116; AX1 <- 139                       # breadth column (0-100 %)
BX0 <- 143; BX1 <- 166                       # contrast column (d 0-5)
D_MAX <- 5
ym <- function(y) Y0 + (y - 1) * ROW         # ggtree tip y (1..NT) -> mm

# ---- tree segments ----------------------------------------------------------------------------
td <- as.data.table(ggtree(tr)$data)
td[, `:=`(xm = x / root_age * TREE_W, yy = ym(y))]
desc_tips <- function(node) {
  if (node <= Ntip(tr)) return(tr$tip.label[node])
  unlist(lapply(tr$edge[tr$edge[, 1] == node, 2], desc_tips), use.names = FALSE)
}
edge_col <- function(node) {
  dt <- desc_tips(node)
  for (nm in names(clades)) if (all(dt %in% clades[[nm]])) return(clade_cols[[nm]])
  "#475569"
}
nodes <- td[, .(node, parent, xm, yy)]
hseg <- merge(nodes[, .(node, parent, cx = xm, cy = yy)],
              nodes[, .(parent = node, px = xm)], by = "parent")[node != parent]
hseg[, colour := vapply(node, edge_col, character(1))]
vseg <- hseg[, .(y0 = min(cy), y1 = max(cy)), by = .(parent, px)]
vseg[, colour := vapply(parent, edge_col, character(1))]
tips <- td[isTip == TRUE, .(tree_tip = label, y = yy)]
species_key <- tips[species_key, on = "tree_tip"]
bg <- rbindlist(lapply(names(clades), function(nm) {
  yy <- species_key[tree_tip %in% clades[[nm]], y]
  data.table(clade = nm, ymin = min(yy) - ROW / 2, ymax = max(yy) + ROW / 2)
}))

# ---- strata profiles (same normalisation as the original composite) ----------------------------
files <- list.files("data/profiles", pattern = "\\.tsv$", full.names = TRUE)
files <- files[!grepl("_perchrom\\.tsv$", basename(files))]
d <- rbindlist(lapply(files, fread), use.names = TRUE, fill = TRUE)
d <- d[species %in% species_key$species &
       feature %in% c("gene", "TE", "satellite", "H3K9me1", "H3K9me2", "mCG", "mCHG", "CENH3") & x >= 0.025]
d[, sc := quantile(value, 0.99, na.rm = TRUE), by = feature][sc <= 0 | is.na(sc), sc := 1]
d[, rel0 := pmin(pmax(value / sc, 0), 1)]
# CENH3 units differ between genomes (input-normalised log2 ratio or ChIP coverage), so each genome's CENH3 line is
# drawn min-max scaled within that genome (the "relative" column of data/profiles/<sp>.tsv), as on the website
d[feature == "CENH3", rel0 := pmin(pmax(relative, 0), 1)]
setorder(d, species, feature, x)
d[, rel := frollmean(rel0, 7, align = "center", na.rm = TRUE), by = .(species, feature)]
d[is.na(rel), rel := rel0]
w <- dcast(d, species + x ~ feature, value.var = "rel", fun.aggregate = mean)
for (col in c("gene", "TE", "satellite", "H3K9me1", "H3K9me2", "mCG", "mCHG", "CENH3")) {
  if (is.null(w[[col]])) w[[col]] <- 0
  set(w, which(is.na(w[[col]])), col, 0)
}
w[, methylation := pmax(mCG, mCHG)]; w[, h3k9 := pmax(H3K9me1, H3K9me2)]
long <- melt(w, id.vars = c("species", "x"),
             measure.vars = c("gene", "TE", "satellite", "methylation", "h3k9", "CENH3"),
             variable.name = "feature", value.name = "rel")
long <- long[!(feature %in% c("satellite", "methylation", "h3k9") & rel <= 0)]
long <- long[!(feature == "TE" & !species %in% d[feature == "TE", unique(species)])]   # no TE annotation (Chlorella): no transposon line
long <- long[!(feature == "CENH3" & !species %in% d[feature == "CENH3", unique(species)])]   # CENH3 line only where there are CENH3 reads
long <- species_key[long, on = "species", nomatch = 0]
long[, `:=`(px = PX0 + x * (PX1 - PX0), py = y + (rel - 0.5) * (BOX - 0.6))]
feat_cols <- c(gene = "#1B9E77", TE = "#377EB8", satellite = "#E41A1C",
               methylation = "#8C510A", h3k9 = "#D95F02", CENH3 = "#000000")
feat_labs <- c(gene = "Gene", TE = "Transposon", satellite = "Satellite",
               methylation = "DNA methylation", h3k9 = "H3K9me", CENH3 = "CENH3")

# ---- pericentromere calls (v2) --------------------------------------------------------------
fix_sp <- function(x) ifelse(x == "stuberosum_t2t", "stuberosum", ifelse(x == "zmays_t2t", "zmays", x))
pmet <- fread("data/pericentromere_species_metrics.tsv")[, species := fix_sp(species)]
pcalls <- fread("data/pericentromere_calls.tsv")[version == "v2" & !is.na(peri_frac)][, species := fix_sp(species)]
pmet <- species_key[pmet, on = "species", nomatch = 0]
pcalls <- species_key[pcalls, on = "species", nomatch = 0]
shade <- pmet[!is.na(x_peri_median), .(xmin = PX0 + x_peri_median * (PX1 - PX0), xmax = PX1,
                                       ymin = y - BOX / 2, ymax = y + BOX / 2)]
set.seed(1)
pcalls[, jit := runif(.N, -0.3, 0.3) * BOX]
dotA <- pcalls[, .(x = AX0 + peri_frac * (AX1 - AX0), y = y + jit)]
dotB <- pcalls[!is.na(contrast), .(x = BX0 + pmin(contrast, D_MAX) / D_MAX * (BX1 - BX0), y = y + jit)]
medA <- pcalls[, .(x = AX0 + median(peri_frac) * (AX1 - AX0)), by = y]
medB <- pcalls[!is.na(contrast), .(x = BX0 + pmin(median(contrast), D_MAX) / D_MAX * (BX1 - BX0)), by = y]
nd_y <- species_key[!tree_tip %in% pcalls$tree_tip, y]
nd <- data.table(x = c(rep((AX0 + AX1) / 2, length(nd_y)), rep((BX0 + BX1) / 2, length(nd_y))),
                 y = rep(nd_y, 2))
boxes <- rbindlist(lapply(list(c(PX0, PX1), c(AX0, AX1), c(BX0, BX1)), function(b)
  species_key[, .(xmin = b[1], xmax = b[2], ymin = y - BOX / 2, ymax = y + BOX / 2)]))

lab <- species_key[, .(y, colour = clade_cols[tip_clade[tree_tip]],
  txt = fifelse(tree_tip %in% manifest[status %in% c("grafted", "manual_graft"), final_tree_tip],
                paste0(label, " *"),
                fifelse(tree_tip %in% manifest[status == "proxy_in_timetree", final_tree_tip],
                        paste0(label, " +"), label)))]

# ---- headers, axes, legend (all mm) --------------------------------------------------------
TOP <- max(species_key$y) + BOX / 2               # top edge of the top row
yt <- TOP + 1.6                                     # tick labels above the columns
yh <- TOP + 6.2                                     # column headers (two lines)
# end labels are justified inwards so neighbouring columns never touch
ticks <- rbind(data.table(x = AX0 + c(0, 0.5, 1) * (AX1 - AX0), lab = c("0", "50", "100"), hj = c(0, 0.5, 1)),
               data.table(x = BX0 + c(0, 2, 4) / D_MAX * (BX1 - BX0), lab = c("0", "2", "4"), hj = c(0, 0.5, 0.5)),
               data.table(x = c(PX0, PX1), lab = c("TEL", "CEN"), hj = c(0, 1)))
heads <- data.table(x = c((PX0 + PX1) / 2, (AX0 + AX1) / 2, (BX0 + BX1) / 2),
                    lab = c("Strata profile", "Pericentromere\n(% of chromosome)", "Wall contrast\n(Cohen's d)"))
mya <- seq(0, floor(root_age / 500) * 500, by = 500)
taxis <- data.table(x = (root_age - mya) / root_age * TREE_W, lab = mya)
y_ax <- Y0 - BOX / 2 - 1.2                          # time axis line

L1 <- 6.6; L2 <- 2.4                                # legend rows (mm from bottom)
leg_x <- c(gene = 0, TE = 17, satellite = 41, methylation = 63, h3k9 = 95, CENH3 = 116)
leg1 <- data.table(feature = names(leg_x), x = leg_x)

p <- ggplot() +
  geom_rect(data = bg, aes(xmin = 0, xmax = W, ymin = ymin, ymax = ymax),
            fill = clade_bg[bg$clade], alpha = 0.55) +
  geom_segment(data = hseg, aes(x = px, xend = cx, y = cy, yend = cy, colour = I(colour)),
               linewidth = lw(0.75), lineend = "round") +
  geom_segment(data = vseg[y1 > y0], aes(x = px, xend = px, y = y0, yend = y1, colour = I(colour)),
               linewidth = lw(0.75), lineend = "round") +
  geom_text(data = lab, aes(x = LAB_X, y = y, label = txt, colour = I(colour)),
            hjust = 0, size = sz(6), fontface = "italic") +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = "white", colour = "#222222", linewidth = pt) +
  geom_rect(data = shade, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = "#94A3B8", alpha = 0.3) +
  geom_line(data = long, aes(px, py, group = interaction(tree_tip, feature), colour = I(feat_cols[feature])),
            linewidth = pt) +
  geom_point(data = dotA, aes(x, y), size = 0.45, alpha = 0.6, colour = "#334155", stroke = 0) +
  geom_point(data = dotB, aes(x, y), size = 0.45, alpha = 0.6, colour = "#334155", stroke = 0) +
  geom_segment(data = medA, aes(x = x, xend = x, y = y - BOX * 0.42, yend = y + BOX * 0.42),
               colour = "#B91C1C", linewidth = lw(1)) +
  geom_segment(data = medB, aes(x = x, xend = x, y = y - BOX * 0.42, yend = y + BOX * 0.42),
               colour = "#B91C1C", linewidth = lw(1)) +
  geom_text(data = nd, aes(x, y), label = "n.d.", size = sz(6), colour = "#64748B") +
  geom_text(data = ticks, aes(x, yt, label = lab, hjust = hj), size = sz(7), colour = "#334155", vjust = 0) +
  geom_text(data = heads, aes(x, yh, label = lab), size = sz(7), lineheight = 0.9, vjust = 0) +
  # time axis under the tree
  annotate("segment", x = 0, xend = TREE_W, y = y_ax, yend = y_ax, linewidth = pt) +
  geom_segment(data = taxis, aes(x = x, xend = x, y = y_ax, yend = y_ax - 0.8), linewidth = pt) +
  geom_text(data = taxis, aes(x, y_ax - 1.2, label = lab), size = sz(7), vjust = 1) +
  annotate("text", x = TREE_W + 1.5, y = y_ax - 1.2, label = "Mya", size = sz(7), hjust = 0, vjust = 1) +
  # legend row 1: profile features
  geom_segment(data = leg1, aes(x = x, xend = x + 3.5, y = L1, yend = L1, colour = I(feat_cols[feature])),
               linewidth = lw(1)) +
  geom_text(data = leg1, aes(x + 4.5, L1, label = feat_labs[feature]), size = sz(7), hjust = 0) +
  # legend row 2: shading, dots, medians, tree marks
  annotate("rect", xmin = 0, xmax = 3.5, ymin = L2 - 1.1, ymax = L2 + 1.1, fill = "#94A3B8", alpha = 0.3,
           colour = "#222222", linewidth = pt) +
  annotate("text", x = 4.5, y = L2, label = "Pericentromere (v2 call)", size = sz(7), hjust = 0) +
  annotate("point", x = 41.5, y = L2, size = 0.8, colour = "#334155") +
  annotate("text", x = 43.5, y = L2, label = "Chromosome", size = sz(7), hjust = 0) +
  annotate("segment", x = 63, xend = 63, y = L2 - 1.1, yend = L2 + 1.1, colour = "#B91C1C", linewidth = lw(1)) +
  annotate("text", x = 64.5, y = L2, label = "Species median", size = sz(7), hjust = 0) +
  annotate("text", x = 95, y = L2, label = "* grafted, + TimeTree proxy",
           size = sz(7), hjust = 0, colour = "#475569") +
  coord_cartesian(xlim = c(0, W), ylim = c(0, H), expand = FALSE, clip = "off") +
  theme_void(base_family = FAMILY) + theme(plot.margin = margin(0, 0, 0, 0))

save_panel(p, "Fig3a", W, H)
cat(sprintf("Fig3a: %d tips, root %.0f Mya, %.1f x %.1f mm\n", NT, root_age, W, H))
