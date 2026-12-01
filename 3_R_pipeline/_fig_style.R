###############################################################################
# _fig_style.R - publication figure system (Q1 journal print specifications)
#  * widths: single column 88 mm, 1.5 column 120 mm, double column 180 mm; height <= 230 mm
#  * Helvetica; 7 pt base, 6.5 pt axis text, 9 pt bold panel tags (A, B, C...)
#  * no titles inside figures: titles and full legends live in 4_Results/figures/figure_legends.md
#  * outputs: vector PDF, TIFF 600 dpi (LZW) for submission, PNG 300 dpi for the Word manuscript
# Colour (dataviz method; validator run in light mode):
#  categorical slots in fixed order - blue, orange, aqua, yellow (lines/bars: adjacent pairs pass;
#  scatter: max 3 slots, all pairs pass); sequential = one blue ramp; diverging = blue | grey | red.
#  Orange/aqua/yellow are < 3:1 on white, so every figure carries direct labels or a legend + table.
###############################################################################
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggrepel); library(scales) })
C1 <- "#257de0"; C2 <- "#f47230"; C3 <- "#00b894"; C4 <- "#f2a600"
INK <- "#191919"; INK2 <- "#666666"; GRID <- "#e7e7e7"; AXIS <- "#c2c2c2"; NEUTRAL <- "#9c9c9c"
SEQ  <- c("#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e")   # blue 100 -> 700
SEQ_ORD <- c("#84b9f3", "#0e3d7e")                                                       # ordinal: step 250 -> 700
DIV <- c(low = "#1b64be", mid = "#efefef", high = "#ec4647")
MM <- 1 / 25.4; W1 <- 88 * MM; W15 <- 120 * MM; W2 <- 180 * MM
FONT <- "Helvetica"

theme_q1 <- function(base = 7, grid_x = TRUE, grid_y = FALSE) {
  theme_minimal(base_size = base, base_family = FONT) %+replace% theme(
    text = element_text(colour = INK), axis.text = element_text(colour = INK2, size = base - 0.5),
    axis.title = element_text(colour = INK2, size = base),
    panel.grid.major.x = if (grid_x) element_line(colour = GRID, linewidth = 0.25) else element_blank(),
    panel.grid.major.y = if (grid_y) element_line(colour = GRID, linewidth = 0.25) else element_blank(),
    panel.grid.minor = element_blank(), axis.line = element_line(colour = AXIS, linewidth = 0.3),
    axis.ticks = element_line(colour = AXIS, linewidth = 0.3), axis.ticks.length = unit(1.2, "pt"),
    strip.text = element_text(face = "bold", colour = INK, size = base, margin = margin(b = 3)),
    legend.position = "top", legend.title = element_blank(), legend.text = element_text(colour = INK2, size = base - 0.5),
    legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
    plot.tag = element_text(face = "bold", size = base + 2, colour = INK), plot.tag.position = c(0, 1),
    plot.margin = margin(4, 4, 4, 4), panel.spacing = unit(3, "mm"))
}
add_tags <- function(p) p + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 9, family = FONT, colour = INK))

save_q1 <- function(p, name, w, h, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  stopifnot(w <= W2 + 1e-6, h <= 230 * MM + 1e-6)
  ggsave(file.path(dir, paste0(name, ".pdf")), p, width = w, height = h, device = "pdf", bg = "white")
  ggsave(file.path(dir, paste0(name, ".tiff")), p, width = w, height = h, dpi = 600, device = "tiff", compression = "lzw", bg = "white")
  ggsave(file.path(dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  log_msg(sprintf("figure %s: %.0f x %.0f mm (PDF, TIFF 600 dpi, PNG 300 dpi)", name, w / MM, h / MM))
}
short_unit <- function(u) sub("^[A-Z]{3} \\((.*)\\)$", "\\1", u)
fmt_k <- function(x) format(round(x), big.mark = ",", trim = TRUE)
