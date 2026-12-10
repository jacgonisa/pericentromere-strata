# theme.R — ggplot2 theme, palette helpers and panel export at New Phytologist specifications.
# Sourced by code/figures/fig*.R.
#
# Specs enforced/encouraged here (New Phytologist):
#   NPH (working values, Wiley guideline page not machine-readable): width 80 mm (single)
#   or 169 mm (double); height <= 220 mm with the legend below; text 6-8 pt, we use 7 pt;
#   panel labels "(a)" 8 pt bold, added at assembly (code/figures/assemble_figure.py).
#   line width >= 0.5 pt (0.176 mm); cairo_pdf (fonts embedded)
#   colour-blind-safe palettes.

suppressPackageStartupMessages(library(ggplot2))

# ── unit conversions ────────────────────────────────────────────────────────────
.PT_PER_MM <- 2.845276                      # ggplot's points-per-mm (72.27/25.4)
MM_PER_IN  <- 25.4

#' line width (mm) for a target point size; default 0.5 pt (the Nature minimum)
# R draws lwd in 1/96 in (= 0.75 pt), so divide by 0.75 to get true points in SVG/PDF
lw <- function(pt = 0.5) pt / .PT_PER_MM / 0.75
pt <- lw(0.5)                                # 0.5 pt in mm == 0.176 mm (thin default)

#' text size (mm) for geom_text/annotate to render at `pt` points (5-7 pt allowed)
sz <- function(pt = 6) pt / .PT_PER_MM

#' mm -> inches (for ggsave)
mm_in <- function(mm) mm / MM_PER_IN

# ── typography (Nature) ──────────────────────────────────────────────────────────
# Font: ALWAYS a single sans-serif (Arial). Body text: ONE size, 7 pt. Panel
# letters: 8 pt bold lowercase. On Linux, "Arial" resolves via fontconfig to the
# metric-identical Liberation Sans and embeds correctly through cairo_pdf.
FAMILY   <- "Arial"
BODY_PT  <- 7                                # the single body-text size (5-7 allowed)
PANEL_PT <- 8                                # panel-letter size (bold, lowercase)
TXT      <- sz(BODY_PT)                       # annotate/geom_text size for body text (== 2.46)

#' Set Arial + the single body size as the default for geom_text/annotate/label,
#' so every unsized text layer is consistent. Call once at the top of a script.
nature_fonts <- function() {
  update_geom_defaults("text",  list(family = FAMILY, size = TXT))
  update_geom_defaults("label", list(family = FAMILY, size = TXT))
  invisible(TRUE)
}

# ── palettes ─────────────────────────────────────────────────────────────────────
pal_accession <- c(Col = "#4269D0", Ler = "#FF725C")
OKABE_ITO <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
               "#0072B2", "#D55E00", "#CC79A7", "#000000")
names(OKABE_ITO) <- c("orange","sky_blue","green","yellow","blue","vermilion","pink","black")

# ── theme ────────────────────────────────────────────────────────────────────────
#' Nature theme: Arial everywhere, ONE body size (7 pt), 8 pt bold panel letter,
#' 0.5 pt lines. All body text is the same size on purpose.
#' @param base body font size in pt (single size for everything but the panel letter)
theme_nature <- function(base = BODY_PT, legend.position = "top") {
  stopifnot(base >= 5, base <= 7)
  theme_classic(base_size = base, base_family = FAMILY) +
    theme(
      text             = element_text(size = base, colour = "black", family = FAMILY),
      axis.line        = element_line(linewidth = pt),
      axis.ticks       = element_line(linewidth = pt),
      axis.text        = element_text(size = base, colour = "black"),
      axis.title       = element_text(size = base),
      plot.title       = element_text(size = PANEL_PT, face = "bold", hjust = 0),  # panel letter
      plot.subtitle    = element_text(size = base, colour = "grey40", hjust = 0),
      legend.text      = element_text(size = base),
      legend.title     = element_text(size = base),
      legend.key.size  = unit(3, "mm"),
      legend.position  = legend.position,
      strip.text       = element_text(size = base),
      strip.background = element_rect(fill = NA, colour = NA),
      panel.spacing    = unit(1, "mm"),
      plot.margin      = margin(2, 3, 2, 3, "mm")
    )
}

# ── validated exporter ───────────────────────────────────────────────────────────
#' Save a figure at Nature dimensions, erroring on any spec violation.
#' @param plot  a ggplot/patchwork object
#' @param file  output path WITHOUT extension (writes .pdf and .png)
#' @param width "single" (89 mm), "double" (183 mm), or a number in mm (<=183)
#' @param height_mm figure height in mm (<=170)
#' @param dpi   raster dpi for the .png (>=300)
save_nature <- function(plot, file, width = "double", height_mm, dpi = 300) {
  width_mm <- switch(as.character(width),
                     single = 80, double = 169,
                     { w <- suppressWarnings(as.numeric(width))
                       if (is.na(w)) stop("width must be 'single', 'double', or mm"); w })
  if (width_mm > 169) stop(sprintf("width %.1f mm exceeds NPH max 169 mm", width_mm))
  if (missing(height_mm)) stop("height_mm is required (<= 220)")
  if (height_mm > 220)   stop(sprintf("height %.1f mm exceeds NPH max 220 mm", height_mm))
  if (dpi < 300)         stop("dpi must be >= 300")
  file <- sub("\\.(pdf|png)$", "", file)
  ggsave(paste0(file, ".pdf"), plot, width = mm_in(width_mm), height = mm_in(height_mm),
         units = "in", device = cairo_pdf, limitsize = FALSE)
  ggsave(paste0(file, ".png"), plot, width = mm_in(width_mm), height = mm_in(height_mm),
         units = "in", dpi = dpi, limitsize = FALSE)
  message(sprintf("saved %s.{pdf,png}  (%.0f x %.1f mm)", file, width_mm, height_mm))
  invisible(paste0(file, ".pdf"))
}

# ── panel export for assembly ─────────────────────────────────────────────────────
#' Save one panel at its FINAL size (mm) as SVG (editable text) + PDF + PNG under figures/figureN/panels/
#' (N from the panel name: "Fig2a" -> figures/figure2/panels/).
#' No titles or panel letters inside panels: letters are added by code/figures/assemble_figure.py.
save_panel <- function(plot, name, w_mm, h_mm,
                       dir = file.path("figures", sub("^Fig(\\d+).*", "figure\\1", name), "panels")) {
  if (w_mm > 169) stop(sprintf("%s: width %.1f mm > 169", name, w_mm))
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(dir, name)
  ggsave(paste0(f, ".svg"), plot, width = mm_in(w_mm), height = mm_in(h_mm), units = "in")
  ggsave(paste0(f, ".pdf"), plot, width = mm_in(w_mm), height = mm_in(h_mm), units = "in", device = cairo_pdf)
  ggsave(paste0(f, ".png"), plot, width = mm_in(w_mm), height = mm_in(h_mm), units = "in", dpi = 300)
  message(sprintf("panel %s  %.0f x %.0f mm", name, w_mm, h_mm))
}

#' Diagonal hatching (45 degrees on paper) inside rectangles, as segments for geom_segment, so a region can be marked by
#' texture rather than colour. rects: data.frame with xmin, xmax, ymin, ymax (+ any columns to carry, e.g. facets);
#' sx, sy: mm per data unit along x and y (1 for plots drawn in mm); step: line spacing in mm along x.
hatch_segments <- function(rects, step = 1, sx = 1, sy = 1) {
  out <- lapply(seq_len(nrow(rects)), function(i) {
    r <- rects[i, , drop = FALSE]
    X0 <- r$xmin * sx; X1 <- r$xmax * sx; Y0 <- r$ymin * sy; Y1 <- r$ymax * sy
    cs <- seq(X0 - Y1, X1 - Y0, by = step)              # lines X = Y + c
    lo <- pmax(Y0, X0 - cs); hi <- pmin(Y1, X1 - cs); k <- hi > lo
    if (!any(k)) return(NULL)
    seg <- data.frame(x = (lo[k] + cs[k]) / sx, y = lo[k] / sy, xend = (hi[k] + cs[k]) / sx, yend = hi[k] / sy)
    extra <- setdiff(names(r), c("xmin", "xmax", "ymin", "ymax"))
    for (e in extra) seg[[e]] <- r[[e]]
    seg
  })
  do.call(rbind, out)
}
