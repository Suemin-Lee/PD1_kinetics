# PDL1 vs PDL2 binding to PD1 in competitive model across scRNAseq data

library(tidyverse)
library(here)
library(patchwork)
source(here("scripts", "utils.R"))
source(here("scripts", "kinetics_equations.R"))

# Load scores
scored <- readr::read_csv(here("results", "lri_scores.csv"), show_col_types = FALSE) |>
        dplyr::inner_join(pd1_variants, by = "pd1_type") |>
        dplyr::mutate(
            occupancy = (bound_pdl1 + bound_pdl2) / conc_pd1,
            pdl1_share = bound_pdl1 / (bound_pdl1 + bound_pdl2),
            lambda1 = conc_pdl1 / k_d1,
            lambda2 = conc_pdl2 / k_d2,
            rho = conc_pd1 / (conc_pdl1 + conc_pdl2)
        ) |>
        dplyr::filter(conc_pd1 > 0, conc_pdl1 + conc_pdl2 > 0)

wt_scored <- filter(scored, pd1_type == "wt")
order_samples <- wt_scored %>% arrange(occupancy) %>% pull(sample)
n_samples <- nrow(wt_scored)

kd1_wt <- pd1_variants$k_d1[pd1_variants$pd1_type == "wt"]
kd2_wt <- pd1_variants$k_d2[pd1_variants$pd1_type == "wt"]

fig3_df <- wt_scored %>%
    mutate(
        sample = factor(sample, levels = order_samples),
        x = as.integer(sample),
        expr_pdl2 = conc_pdl2 / (conc_pdl1 + conc_pdl2),
        bind_pdl2 = bound_pdl2 / (bound_pdl1 + bound_pdl2)
    )

fig3_bars <- fig3_df %>%
    select(sample, `PD-L1` = bound_pdl1, `PD-L2` = bound_pdl2) %>%
    pivot_longer(c(`PD-L1`, `PD-L2`), names_to = "ligand", values_to = "bound") %>%
    group_by(sample) %>%
    mutate(fraction = bound / sum(bound)) %>%
    ungroup() %>%
    mutate(ligand = factor(ligand, levels = c("PD-L1", "PD-L2")))

p_fig3_top <- ggplot(fig3_df, aes(x = sample, y = occupancy)) +
    geom_point(colour = "black", size = 1) +
    scale_y_log10(labels = scales::label_percent(accuracy = 0.0001, drop0trailing = TRUE),
        expand = expansion(mult = 0.08)) +
    labs(x = NULL, y = "% PD-1 bound", title = "Fraction of bound PD-1 held by each ligand",
        subtitle = paste0("Competitive model with WT PD-1 affinities (K_D1/K_D2 = ",
            round(kd1_wt / kd2_wt, 1), ") in scRNAseq")) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major.x = element_line(color = "grey95"), panel.grid.minor.y = element_line(color = "grey95"))

p_fig3_bottom <- ggplot(fig3_bars, aes(x = sample, y = fraction, fill = ligand)) +
    geom_col(width = 1, colour = "white", linewidth = 0.1) +
    geom_segment(
        data = fig3_df,
        aes(x = x - 0.45, xend = x + 0.45, y = expr_pdl2, yend = expr_pdl2,
            linetype = "Expression\nbased share"),
        colour = "black", linewidth = 0.75, inherit.aes = FALSE
    ) +
    scale_fill_manual(values = lig_cols) +
    scale_linetype_manual(values = c("Expression\nbased share" = "solid")) +
    scale_y_continuous(expand = expansion(0), labels = scales::label_percent(), breaks = seq(0, 1, 0.25)) +
    labs(x = paste0("Sample"),
        y = "Share of bound PD-1", fill = "Ligand", linetype = NULL) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank())

p_fig3_top / p_fig3_bottom +
    plot_layout(heights = c(1, 2.2), guides = "collect") &
    theme(axis.title = element_text(size = rel(0.75)), legend.title = element_text(size = rel(0.75)),
        legend.text = element_text(size = rel(0.65)), axis.text = element_text(size = rel(0.6)), plot.title = element_text(size = rel(0.85)), plot.subtitle = element_text(size = rel(0.75)))
ggsave(here("figures", "ligand_ratio_wt.pdf"), width = 5.9, height = 3.3)
