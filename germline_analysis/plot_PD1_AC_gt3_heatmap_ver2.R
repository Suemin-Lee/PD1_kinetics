#!/usr/bin/env Rscript
# =============================================================================
# plot_PD1_AC_gt3_heatmap.R
# -----------------------------------------------------------------------------
#   This code creates a heatmap for the 49 PD-1 (PDCD1) coding variants that pass the
#   frequency-only selection: consequence is missense / frameshift / in-frame
#   insertion or deletion, AND total allele count AC > 3 in TOPMed Freeze 10.
#   Two faceted panels: TOPMed (22 population groups) and gnomAD v4 (10
#   genetic-ancestry groups).
#
#   TRADE-OFF: this drops 2 of the 3 frameshift variants (AC 2 and 3), which a
#   loss-of-function-focused analysis may want to keep.
#
#   I selected a LOG colour scale because some variants can saturates the palette and everything
#   else renders identically pale.
#
#   IMPORTANT
#   Grey = variant NOT observed in that population (AF = 0), deliberately
#   distinct from "observed but very rare" (palest yellow).
#
# INPUT  : results/fig_data_PD1_AC_gt3_heatmap.tsv
#          (long: variant, dataset, population, AF_pct, order_af, consequence)
# OUTPUT : figures/fig6_PD1_AC_gt3_heatmap_R.png
# RUN    : Rscript scripts/plot_PD1_AC_gt3_heatmap.R
# =============================================================================
# TWO OUTPUTS (this script renders both):
#   fig6 = all 49 variants with AC > 3
#   fig7 = the 18 of those NOT called benign by both SIFT and PolyPhen
#          (indels are retained: predictors do not score them, so "no call" is
#           not evidence of benignity)
# =============================================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(forcats); library(scales)
})

dir.create("figures", showWarnings = FALSE)

# ---- reusable renderer ------------------------------------------------------
make_heatmap <- function(infile, outfile, height) {
  df <- read_tsv(infile, show_col_types = FALSE)

  # Rows grouped by CONSEQUENCE CLASS -- missense, then frameshift, then
  # in-frame insertion, then in-frame deletion -- and within each class ordered
  # by descending max-population AF. The class is parsed out of the variant
  # label, which is formatted "AAchange  (class)  AC=n".
  cls_rank <- c("missense" = 1, "frameshift" = 2, "if-insertion" = 3, "if-deletion" = 4)
  ord <- df %>%
    distinct(variant, order_af) %>%
    mutate(cls  = sub("^.*\\((.*)\\).*$", "\\1", variant),
           rank = cls_rank[cls]) %>%
    arrange(desc(rank), order_af)   # reversed: ggplot puts level 1 at the bottom
  stopifnot(!any(is.na(ord$rank)))
  row_order <- as.character(ord$variant)

  # Class-block boundaries in PLOT coordinates. row_order is bottom-to-top (the
  # order ggplot assigns factor levels), so position i corresponds to row i from
  # the bottom; a rule goes at i+0.5 wherever the class changes between i and i+1.
  ranks_plot <- ord$rank
  brk <- which(diff(ranks_plot) != 0) + 0.5

  df <- df %>%
    mutate(
      variant    = factor(as.character(variant), levels = row_order),
      # Columns ordered by mean frequency, so high-frequency ancestries cluster.
      population = fct_reorder(population, AF_pct, .fun = mean, .desc = TRUE),
      AF_plot    = ifelse(AF_pct > 0, AF_pct, NA_real_),   # 0 -> NA -> grey
      lab        = ifelse(!is.na(AF_plot) & AF_plot >= 0.05, sprintf("%.2f", AF_plot), ""),
      # flip text colour on dark cells so the value stays readable
      lab_col    = ifelse(!is.na(AF_plot) & AF_plot >= 5, "white", "grey15"),
      # class -> pretty block header; ordered so missense sits at the top
      cls        = sub("^.*\\((.*)\\).*$", "\\1", as.character(variant)),
      cls_label  = factor(c(missense = "Missense", frameshift = "Frameshift",
                            `if-insertion` = "In-frame insertion",
                            `if-deletion`  = "In-frame deletion")[cls],
                          levels = c("Missense", "Frameshift",
                                     "In-frame insertion", "In-frame deletion")),
      # class is in the block header now, so drop it from the row label
      variant    = factor(sub("\\s*\\(.*?\\)", "", as.character(variant)),
                          levels = sub("\\s*\\(.*?\\)", "", row_order))
    )

  p <- ggplot(df, aes(x = population, y = variant, fill = AF_plot)) +
    geom_tile(colour = "white", linewidth = 0.25) +
    geom_text(aes(label = lab, colour = lab_col), size = 1.5, show.legend = FALSE) +
    scale_colour_identity() +
    # free_x + space free: the two databases have different population counts,
    # and this keeps tile widths consistent across panels.
    # limits are FIXED across both figures so a colour means the same frequency
    # in fig6 and fig7; without this, ggplot rescales to each subset's own range
    # and the two panels become non-comparable.
    scale_fill_viridis_c(
      trans = "log10", option = "inferno", direction = -1,
      na.value = "grey88", limits = c(0.001, 60), oob = scales::squish,
      breaks = c(0.001, 0.01, 0.1, 1, 10, 50),
      labels = c("0.001", "0.01", "0.1", "1", "10", "50"),
      name = "Allele frequency (%)\nlog scale; grey = not observed"
    ) +
    # horizontal rules between consequence-class blocks. No block text is added:
    # each row label already names its class, so a separate annotation would be
    # redundant and (with 1-row blocks) collides with neighbouring labels.
    # Class blocks are separated by FACETING rather than by drawn rules: the
    # panel gap is the separator, which reads more cleanly than a heavy black
    # line (especially for 1-row blocks, where a rule sits almost on the label).
    # space="free_y" makes each block's height proportional to its row count.
    facet_grid(cls_label ~ dataset, scales = "free", space = "free_y",
               switch = "y") +
    labs(x = NULL, y = NULL) +          # no title
    theme_minimal(base_size = 8) +
    theme(
      axis.text.x       = element_text(angle = 45, hjust = 1, size = 6),
      axis.text.y       = element_text(size = 5.5),
      panel.grid        = element_blank(),
      strip.text.x      = element_text(face = "bold", size = 8),
      strip.text.y.left = element_text(angle = 0, hjust = 1, size = 7, colour = "grey20"),
      strip.background.x = element_rect(fill = "grey93", colour = NA),
      strip.background.y = element_blank(),
      strip.placement   = "outside",
      panel.spacing.y   = unit(0.10, "cm"),
      panel.background  = element_rect(fill = "grey94", colour = "grey75", linewidth = 0.3),
      legend.position   = "right",
      legend.key.height = unit(1.1, "cm"),
      legend.title      = element_text(size = 7),
      legend.text       = element_text(size = 6.5)
    )

  ## Getting outputs
  ggsave(outfile, plot = p, width = 14.5, height = height, dpi = 300, bg = "white")
  pdf_out <- sub("\\.png$", ".pdf", outfile)
  ggsave(pdf_out, plot = p, width = 14.5, height = height, bg = "white",
         device = cairo_pdf)
  cat("wrote", outfile, "and", pdf_out, "\n")
}

# fig6: all 49 variants with AC > 3
make_heatmap("results/fig_data_PD1_AC_gt3_heatmap.tsv",
             "figures/fig6_PD1_AC_gt3_heatmap_R.png", height = 10)

# fig7: the 18 not called benign by both predictors
make_heatmap("results/fig_data_PD1_AC_gt3_nonbenign.tsv",
             "figures/fig7_PD1_AC_gt3_nonbenign_heatmap_R.png", height = 5.2)
