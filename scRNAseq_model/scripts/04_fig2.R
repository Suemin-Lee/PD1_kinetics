# Ligand balance in competitive model across dimensionless ratios of receptor to ligand and affinity ratios

library(tidyverse)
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

# Select PD1 variants (smalles ratio, WT, largest ratio)
fig2_variants <- pd1_variants %>%
    filter(pd1_type %in% c("a132v", "wt", "t76p")) %>%
    mutate(kd_ratio = k_d1 / k_d2) %>%
    arrange(kd_ratio)

# Select ligand/receptor ratios (min, median, max)
rho_levels <- unname(quantile(wt_scores$rho, c(0, 0.5, 1)))
lambda_seq <- 10^seq(-6, 1, length.out = 61)

fig2_grid <- tidyr::crossing(
    select(fig2_variants, pd1_type, variant, k_d1, k_d2, kd_ratio),
    tibble(rho = rho_levels, rho_rank = c("lowest", "median", "highest")),
    lambda1 = lambda_seq, lambda2 = lambda_seq
) %>%
    mutate(l1_nm = lambda1 * k_d1, l2_nm = lambda2 * k_d2, r_nm = rho * (l1_nm + l2_nm))

fig2_scores <- competitive_nm(fig2_grid$l1_nm, fig2_grid$l2_nm, fig2_grid$r_nm,
    fig2_grid$k_d1, fig2_grid$k_d2)

fig2_grid <- mutate(fig2_grid,
    theta1 = fig2_scores$bound_ligand1 / r_nm,
    theta2 = fig2_scores$bound_ligand2 / r_nm,
    share1 = theta1 / (theta1 + theta2),
    bound_frac = theta1 + theta2
)

# Facet labels for legibility
kdr <- scales::label_number(accuracy = 0.01, big.mark = ",")
fig2_variants <- fig2_grid %>%
    distinct(pd1_type, variant, k_d1, k_d2, kd_ratio) %>%
    arrange(kd_ratio) %>%
    mutate(col_label = factor(
        paste0(variant, "\nK_D1/K_D2 = ", kdr(kd_ratio)),
        levels = paste0(variant, "\nK_D1/K_D2 = ", kdr(kd_ratio))
    ))

fig2_rows <- fig2_grid %>%
    distinct(rho, rho_rank) %>%
    arrange(rho) %>%
    mutate(row_label = factor(
        paste0("[R]/([L1]+[L2])\n", signif(rho, 2), " (", rho_rank, ")"),
        levels = paste0("[R]/([L1]+[L2])\n", signif(rho, 2), " (", rho_rank, ")")
    ))
rho_levels <- fig2_rows$rho
rho_labels <- fig2_rows$row_label

fig2_grid <- fig2_grid %>%
    inner_join(select(fig2_variants, pd1_type, col_label), by = "pd1_type") %>%
    inner_join(select(fig2_rows, rho, row_label), by = "rho")

ggplot(fig2_grid, aes(x = log10(lambda1), y = log10(lambda2))) +
    geom_raster(aes(fill = share1)) +
    geom_contour(aes(z = log10(bound_frac)), colour = "grey85", linewidth = 0.5, binwidth = 0.5, na.rm = TRUE) +
    facet_grid(row_label ~ col_label) +
    colorspace::scale_fill_continuous_diverging(palette = "pdl1l2_div", mid = 0.5, limits = c(0, 1), rev = TRUE,
        labels = scales::label_percent()) +
    coord_equal(expand = FALSE) +
    labs(
        x = expression(log[10]("[PD-L1]" / K[D1])),
        y = expression(log[10]("[PD-L2]" / K[D2])),
        fill = "% PD-1\nBound by\nPD-L1",
        title = "Ligand balance in competitive model across dimensionless ratios",
        subtitle = "Contours show log10 of bound PD-1 fraction in steps of 0.5."
    ) +
    theme(strip.text = element_text(size = rel(0.8), color = "gray10"),,
        panel.grid = element_blank(), legend.title = element_text(size = rel(0.8)), 
        strip.background = element_rect(fill = "gray80"))
ggsave(here("figures", "sensitivity_heatmaps.pdf"), width = 6.25, height = 5.5)
