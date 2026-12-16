# PD-1 variant engagement with ligands including source populations

library(tidyverse)
library(patchwork)
library(here)
source(here("scripts", "utils.R"))
source(here("scripts", "kinetics_equations.R"))

# Load scores
scores <- readr::read_csv(here("results", "lri_scores.csv"), show_col_types = FALSE) |>
        dplyr::inner_join(pd1_variants, by = "pd1_type") |>
        dplyr::mutate(
            occupancy = (bound_pdl1 + bound_pdl2) / conc_pd1,
            pdl1_share = bound_pdl1 / (bound_pdl1 + bound_pdl2),
            lambda1 = conc_pdl1 / k_d1,
            lambda2 = conc_pdl2 / k_d2,
            rho = conc_pd1 / (conc_pdl1 + conc_pdl2)
        ) |>
        dplyr::filter(conc_pd1 > 0, conc_pdl1 + conc_pdl2 > 0)
wt_scores <- filter(scores, pd1_type == "wt")
order_samples <- wt_scores %>% arrange(occupancy) %>% pull(sample)
n_samples <- nrow(wt_scores)

source_scores <- readr::read_csv(here("results", "source_lri_concentration.csv"), show_col_types = FALSE) |>
    filter(sample %in% wt_scores$sample) |>
    inner_join(pd1_variants, by = "pd1_type") |>
    mutate(
        pdl1_from = if_else(is.na(share_pdl1), 0, pdl1_from),
        pdl2_from = if_else(is.na(share_pdl2), 0, pdl2_from)
    )

fig4_occupancy <- scores %>%
    mutate(sample = factor(sample, levels = order_samples))

fig4_sources <- source_scores %>%
    pivot_longer(c(pdl1_from, pdl2_from), names_to = "ligand", values_to = "bound") %>%
    mutate(
        ligand = if_else(ligand == "pdl1_from", "PD-L1", "PD-L2"),
        source = factor(paste(ligand, pop_labs[custom_broad], sep = "·"), levels = names(source_cols)),
        sample = factor(sample, levels = order_samples)
    ) %>%
    group_by(sample, variant) %>%
    mutate(fraction = bound / sum(bound)) %>%
    ungroup() %>%
    filter(source != "PD-L2·T") # No PD-L2 on T cells, so no source population

expr_df <- wt_scores %>%
    mutate(
        sample = factor(sample, levels = order_samples),
        x = as.integer(sample),
        expr_pdl2 = conc_pdl2 / (conc_pdl1 + conc_pdl2),
        bind_pdl2 = bound_pdl2 / (bound_pdl1 + bound_pdl2)
    )

# Concentrations do not depend on the variant, so the same expression-only reference is drawn in every facet
fig4_expr <- tidyr::crossing(select(expr_df, sample, x, expr_pdl2), select(pd1_variants, variant))

p_fig4_top <- ggplot(fig4_occupancy, aes(x = sample, y = occupancy)) +
    geom_point(aes(colour = variant, fill = variant, shape = variant), size = 0.8) +
    scale_colour_manual(values = variant_cols) +
    scale_shape_manual(values = variant_shapes) +
    scale_fill_manual(values = variant_cols) +
    scale_y_log10(labels = scales::label_percent(accuracy = 0.001, drop0trailing = TRUE),
        expand = expansion(mult = 0.08)) +
    labs(x = NULL, y = "% PD-1 bound", colour = "PD-1 variant", shape = "PD-1 variant", fill = "PD-1 variant",
        title = "Ligand source populations for bound PD-1 across PD-1 variants",
        subtitle = "Competitive model attributing complexes to population supplying ligand") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major.x = element_line(color = "grey95"), panel.grid.minor.y = element_line(color = "grey95"))

p_fig4_bottom <- ggplot(fig4_sources, aes(x = sample, y = fraction, fill = source)) +
    geom_col(width = 1, colour = "white", linewidth = 0.1) +
    geom_segment(
        data = fig4_expr,
        aes(x = x - 0.45, xend = x + 0.45, y = expr_pdl2, yend = expr_pdl2,
            linetype = "Expression\nbased share"),
        colour = "black", linewidth = 0.75, inherit.aes = FALSE
    ) +
    facet_grid(variant ~ .) +
    scale_fill_manual(values = source_cols, drop = TRUE) +
    scale_linetype_manual(values = c("Expression\nbased share" = "solid")) +
    scale_y_continuous(expand = expansion(0), labels = scales::label_percent(), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
    labs(x = paste0("Sample"),
        y = "Share of bound PD-1", fill = "Ligand·Source", linetype = NULL) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank(),
        strip.text.y = element_text(angle = 0, size = rel(0.75)), panel.spacing.y = unit(0.75, "lines"),
        axis.text.y = element_text(size = rel(0.75)), strip.background = element_rect(fill = "gray80"),
        strip.text = element_text(size = rel(0.85), color = "gray10"))

p_fig4_top / p_fig4_bottom +
    plot_layout(heights = c(1, 5), guides = "collect") &
    theme(axis.title = element_text(size = rel(0.75)), legend.title = element_text(size = rel(0.75)),
        legend.text = element_text(size = rel(0.65)), axis.text.y = element_text(size = rel(0.7)), plot.title = element_text(size = rel(0.85)), plot.subtitle = element_text(size = rel(0.75)))

ggsave(here("figures", "ratio_heatmaps_mutations.pdf"), width = 6.4, height = 5.25)

