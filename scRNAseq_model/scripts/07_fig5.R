# PD1 variant engagement in excess receptor regime

library(tidyverse)
library(here)
source(here("scripts", "utils.R"))
source(here("scripts", "kinetics_equations.R"))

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

fig_points <- scores |>
    mutate(`PD-L1` = bound_pdl1 / conc_pdl1, `PD-L2` = bound_pdl2 / conc_pdl2) |>
    select(variant, conc_pd1, `PD-L1`, `PD-L2`) |>
    pivot_longer(c(`PD-L1`, `PD-L2`), names_to = "ligand", values_to = "bound_fraction") |>
    filter(!is.na(bound_fraction))

# Receptor-excess reference curve (with excess receptor, fraction of ligand bound approaches [PD1]/(K_D + [PD1]))
fig5_curves <- tidyr::crossing(
    select(pd1_variants, variant, k_d1, k_d2),
    conc_pd1 = seq(0, max(scores$conc_pd1), length.out = 400)
) %>%
    mutate(`PD-L1` = conc_pd1 / (k_d1 + conc_pd1), `PD-L2` = conc_pd1 / (k_d2 + conc_pd1)) %>%
    pivot_longer(c(`PD-L1`, `PD-L2`), names_to = "ligand", values_to = "bound_fraction")

pd1_band <- annotate("rect", xmin = quantile(scores$conc_pd1, 0.25), xmax = quantile(scores$conc_pd1, 0.75), ymin = -Inf, ymax = Inf,
    fill = pd1_col, alpha = 0.12)

ggplot() +
    pd1_band +
    geom_vline(xintercept = quantile(scores$conc_pd1, 0.5), linetype = "dashed", colour = pd1_col, linewidth = 0.5) +
    geom_line(data = fig5_curves, aes(x = conc_pd1, y = bound_fraction, colour = variant), linewidth = 0.5,
        alpha = 0.65, linetype = "31") +
    geom_point(
        data = fig_points,
        aes(x = conc_pd1, y = bound_fraction, colour = variant, shape = variant, fill = variant),
        size = 1.5, alpha = 0.6, stroke = 0.25
    ) +
    geom_text(data = tibble(ligand = "PD-L1"), aes(x = quantile(scores$conc_pd1, 0.75), y = 1.02), hjust = -0.025, vjust = 0,
        size = 3, colour = "grey20",
        label = paste0("Median [PD-1] = ", nm(quantile(scores$conc_pd1, 0.5)), "nM (IQR shaded)")) +
    facet_wrap(~ligand) +
    scale_colour_manual(values = variant_cols) +
    scale_shape_manual(values = variant_shapes) +
    scale_fill_manual(values = variant_cols) +
    scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1.08), breaks = seq(0, 1, 0.25),
        expand = expansion(0)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(
        x = "[PD-1] (nM)", y = "Fraction of ligand bound",
        colour = "PD-1 variant", shape = "PD-1 variant", fill = "PD-1 variant",
        title = "Ligand saturation curves for PD-1 variants in excess receptor regime",
        subtitle = "Points: samples under each PD-1 variant. Curves: receptor-excess reference [PD-1] / (K_D + [PD-1])"
    ) +
    theme(axis.title = element_text(size = rel(0.75)), legend.title = element_text(size = rel(0.75)),
        legend.text = element_text(size = rel(0.65)), axis.text.y = element_text(size = rel(0.7)), plot.title = element_text(size = rel(0.85)), plot.subtitle = element_text(size = rel(0.75)), strip.background = element_rect(fill = "gray80"),
        strip.text = element_text(size = rel(0.85), color = "gray10"))
ggsave(here("figures", "binding_regime_curves.pdf"), width = 7.75, height = 3.25)
