###############################################################################
# Project : Vitamin D deficiency x Obesity comorbidity (Direction 3)
# Script  : nhanes_dir3_ajcn_theme.R
# Purpose : AJCN-compliant figure specification
#           - no background gridlines
#           - pure black axes, ticks, axis titles and all text
#           - Arial lettering, colorblind-safe Okabe-Ito palette
#           - figure titles/legends belong in the manuscript, not on the artwork
#           - double-column width <= 190 mm (7.2 in), vector + 600 dpi TIFF
# Note    : English labels only (R C locale cannot render Chinese in PNG)
###############################################################################

suppressPackageStartupMessages({
  library(ggplot2)
})

# ---- Colorblind-safe palette (Okabe-Ito), AJCN-accessible ---------------------
COL_BLUE   <- "#0072B2"   # D0O0 / complete case / all-cause
COL_VERM   <- "#D55E00"   # D1O0 / multiple imputation / heart disease
COL_ORANGE <- "#E69F00"   # D0O1
COL_GREEN  <- "#009E73"   # D1O1
COL_PURPLE <- "#CC79A7"   # extra series (MNAR offset)
COL_BLACK  <- "#000000"

COL_PHENO <- c(D0O0 = COL_BLUE, D0O1 = COL_ORANGE,
               D1O0 = COL_VERM,  D1O1 = COL_GREEN)

COL_METHOD <- c("Complete case"                      = COL_BLUE,
                "Multiple imputation (m = 20)"       = COL_VERM,
                "Complete case (n = 25,050)"         = COL_BLUE,
                "Multiple imputation (m = 20, n = 30,059)" = COL_VERM)

# ---- AJCN theme ---------------------------------------------------------------
theme_ajcn <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      # no gridlines of any kind
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border     = element_blank(),

      # pure black axes, ticks and lettering
      axis.line   = element_line(color = COL_BLACK, linewidth = 0.6),
      axis.ticks  = element_line(color = COL_BLACK, linewidth = 0.5),
      axis.title  = element_text(color = COL_BLACK, size = base_size),
      axis.text   = element_text(color = COL_BLACK, size = base_size - 0.5),
      axis.ticks.length = unit(0.12, "cm"),

      # in-plot keys (within graph bounds, per AJCN)
      legend.position       = "inside",
      legend.position.inside = c(0.02, 0.98),
      legend.justification  = c(0, 1),
      legend.direction      = "vertical",
      legend.title          = element_text(color = COL_BLACK, size = base_size, face = "bold"),
      legend.text           = element_text(color = COL_BLACK, size = base_size - 0.5),
      legend.background     = element_rect(fill = "white", color = NA),
      legend.box.background = element_blank(),
      legend.key            = element_blank(),
      legend.spacing.y      = unit(0.1, "cm"),
      legend.margin         = margin(2, 3, 2, 3),

      strip.background = element_blank(),
      strip.text       = element_text(color = COL_BLACK, size = base_size, face = "bold"),
      plot.tag         = element_text(color = COL_BLACK, size = base_size + 2,
                                      face = "bold", family = "Arial"),
      plot.margin      = margin(6, 6, 6, 6)
    )
}

# ---- Export defaults ----------------------------------------------------------
AJCN_WIDTH <- 7.2          # inches = 182.9 mm (within AJCN 190 mm double column)
AJCN_DPI   <- 600          # combination line/halftone >= 500 dpi; exceeds 300 dpi minimum

save_ajcn <- function(p, stem, height) {
  dir.create(file.path(getwd(), "output", "ajcn"), recursive = TRUE, showWarnings = FALSE)
  base <- file.path(getwd(), "output", "ajcn", stem)
  ggsave(paste0(base, ".png"), p, width = AJCN_WIDTH, height = height,
         dpi = AJCN_DPI, device = ragg::agg_png)
  ggsave(paste0(base, ".tiff"), p, width = AJCN_WIDTH, height = height,
         dpi = AJCN_DPI, device = ragg::agg_tiff, compression = "lzw")
  ggsave(paste0(base, ".pdf"), p, width = AJCN_WIDTH, height = height,
         device = cairo_pdf)
  ggsave(paste0(base, ".eps"), p, width = AJCN_WIDTH, height = height,
         device = cairo_ps)
  # PNG with the original filename for Word preview / manuscript embedding
  ggsave(file.path(getwd(), "output", paste0(stem, ".png")), p,
         width = AJCN_WIDTH, height = height, dpi = AJCN_DPI, device = ragg::agg_png)
  cat("saved:", stem, "\n")
}

# ---- Formatting helpers -------------------------------------------------------
fmt_ci <- function(est, lo, hi, dig = 2) {
  ifelse(is.na(est) | !is.finite(est), "",
         sprintf(paste0("%.", dig, "f (%.", dig, "f-%.", dig, "f)"), est, lo, hi))
}

fmt_p <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.0001, "<0.0001", sprintf("%.4f", p)))
}

fmt_delta <- function(x) {
  ifelse(is.na(x), "", sprintf("%+.2f%%", x))
}
