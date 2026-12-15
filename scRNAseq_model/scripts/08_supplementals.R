# Possible supplemental plots for scRNAseq model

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

#--------- Sensitivity for dimensionless ratios ----------#
# Select PD1 variants (smallest ratio, WT, largest ratio)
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

#---------- Single-ligand vs competitive model in relevant ranges ----------#

kd1_triple <- pd1_variants$k_d1[pd1_variants$pd1_type == "triple"]
kd2_triple <- pd1_variants$k_d2[pd1_variants$pd1_type == "triple"]

# Use median receptor concentration for PD1, set range for ligands
r_fig1 <- min(wt_scores$conc_pd1)
conc_fig1 <- 10^seq(-1, 5, length.out = 601)

# Single-ligand model
alone <- tibble(
    conc = conc_fig1,
    `PD-L1` = exact_nm(conc_fig1, r_fig1, kd1_triple) / r_fig1,
    `PD-L2` = exact_nm(conc_fig1, r_fig1, kd2_triple) / r_fig1
)
# Competitive
comp <- competitive_nm(conc_fig1, conc_fig1, r_fig1, kd1_triple, kd2_triple)
competing <- tibble(
    conc = conc_fig1,
    `PD-L1` = comp$bound_ligand1 / r_fig1,
    `PD-L2` = comp$bound_ligand2 / r_fig1
)
# Curves for plotting
model_compare <- bind_rows(
    Alone = pivot_longer(alone, -conc, names_to = "ligand", values_to = "theta"),
    Competing = pivot_longer(competing, -conc, names_to = "ligand", values_to = "theta"),
    .id = "model"
) %>%
    mutate(r_nm = r_fig1)
model_compare <- select(model_compare, model, conc, ligand, theta)
# Difference between models
gap_ribbons <- pivot_wider(model_compare, names_from = model, values_from = theta)
# Sum of individual models
naive_sum <- model_compare %>% filter(model == "Alone") %>% summarise(theta = sum(theta), .by = conc)

kd_marks <- function(y1, y2) {
    list(
        geom_vline(xintercept = kd1_triple, linetype = "dotted", colour = lig_cols[["PD-L1"]]),
        geom_vline(xintercept = kd2_triple, linetype = "dotted", colour = lig_cols[["PD-L2"]]),
        annotate("label", x = kd1_triple, y = y1, label = paste("PD-L1 K_D\n(3mut)\n", nm(kd1_triple), "nM"),
            colour = lig_cols[["PD-L1"]], size = 2.5, border.colour = NA),
        annotate("label", x = kd2_triple, y = y2, label = paste("PD-L2 K_D\n(3mut)\n", nm(kd2_triple), "nM"),
            colour = lig_cols[["PD-L2"]], size = 2.5, border.colour = NA)
    )
}

ggplot(model_compare, aes(x = conc)) +
    geom_ribbon(data = gap_ribbons, aes(ymin = Competing, ymax = Alone, fill = ligand), alpha = 0.25) +
    geom_hline(yintercept = 1, colour = "grey50", linetype = "dashed") +
    geom_line(data = naive_sum, aes(y = theta), linetype = "dotted", linewidth = 0.75) +
    geom_line(aes(y = theta, colour = ligand, linetype = model), linewidth = 1) +
    kd_marks(1.75, 1.75) +
    annotate("text", x = 0.05, y = 1.05, hjust = 0, vjust = 0, size = 3.4, colour = "grey30",
        label = "100% of receptor bound") +
    annotate("text", x = 0.15, y = 0.45, hjust = 0, vjust = 0.5, color = lig_cols[["PD-L1"]], size = 2.5, label = "[PD-L1] in scRNAseq") +
    annotate("text", x = 0.05, y = 0.2, hjust = 0, vjust = 0.5, color = lig_cols[["PD-L2"]], size = 2.5, label = "[PD-L2] in scRNAseq") +
    annotate("text", x = 1e5, y = 1.85, hjust = 1, vjust = 0.5, size = 2.75, color = "grey30", label = "Sum of single\nligand models") +
    geom_boxplot(data = wt_scores, aes(x = conc_pdl1, y = 0.35), fill = alpha(lig_cols[["PD-L1"]], 0.5),
        color = lig_cols[["PD-L1"]], width = 0.05) +
    geom_boxplot(data = wt_scores, aes(x = conc_pdl2, y = 0.25), fill = alpha(lig_cols[["PD-L2"]], 0.5),
        color = lig_cols[["PD-L2"]], width = 0.05) +
    scale_colour_manual(values = lig_cols, breaks = names(lig_cols)) +
    scale_fill_manual(values = lig_cols, labels = paste(names(lig_cols), "overestimation")) +
    scale_linetype_manual(values = c(Alone = "21", Competing = "solid"),
        labels = c(Alone = "Single-ligand model (each alone)", Competing = "Competitive model")) +
    scale_x_log10(breaks = 10^(-1:5), labels = label_number(drop0trailing = TRUE, big.mark = ","),
        expand = expansion(mult = 0.015)) +
    scale_y_continuous(labels = label_percent(), breaks = seq(0, 2, 0.25), expand = expansion(c(0, 0.03))) +
    labs(
        x = "Concentration of each ligand (nM)", y = "Fraction of PD-1 bound",
        colour = NULL, linetype = NULL, fill = NULL,
        title = "Comparison of single-ligand and competitive models for PD-1 binding",
        subtitle = "[PD-1] = 0.51nM, minimum of scRNAseq data"
    ) +
    guides(colour = guide_legend(order = 1, nrow = 2), linetype = guide_legend(order = 2, nrow = 2),
        fill = guide_legend(order = 3, nrow = 2)) +
    theme(legend.position = "bottom", legend.text = element_text(size = rel(0.7)), margins = margin_auto(10))
ggsave(here("figures", "3mut_pd1min_model_curves.pdf"), width = 9, height = 6)
