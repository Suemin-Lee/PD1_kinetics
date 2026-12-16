# Single-ligand models applied separately vs competitive model

library(tidyverse)
library(here)
library(scales)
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

kd1_wt <- pd1_variants$k_d1[pd1_variants$pd1_type == "wt"]
kd2_wt <- pd1_variants$k_d2[pd1_variants$pd1_type == "wt"]

# Use median receptor concentration for PD1, set range for ligands
r_fig1 <- median(wt_scores$conc_pd1)
conc_fig1 <- 10^seq(-1, 5, length.out = 601)

# Single-ligand model
alone <- tibble(
    conc = conc_fig1,
    `PD-L1` = exact_nm(conc_fig1, r_fig1, kd1_wt) / r_fig1,
    `PD-L2` = exact_nm(conc_fig1, r_fig1, kd2_wt) / r_fig1
)
# Competitive
comp <- competitive_nm(conc_fig1, conc_fig1, r_fig1, kd1_wt, kd2_wt)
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
        geom_vline(xintercept = kd1_wt, linetype = "dotted", colour = lig_cols[["PD-L1"]]),
        geom_vline(xintercept = kd2_wt, linetype = "dotted", colour = lig_cols[["PD-L2"]]),
        annotate("label", x = kd1_wt, y = y1, label = paste("PD-L1 K_D\n", nm(kd1_wt), "nM"),
            colour = lig_cols[["PD-L1"]], size = 2.5, border.colour = NA),
        annotate("label", x = kd2_wt, y = y2, label = paste("PD-L2 K_D\n", nm(kd2_wt), "nM"),
            colour = lig_cols[["PD-L2"]], size = 2.5, border.colour = NA)
    )
}

ggplot(model_compare, aes(x = conc)) +
    geom_ribbon(data = gap_ribbons, aes(ymin = Competing, ymax = Alone, fill = ligand), alpha = 0.25) +
    geom_hline(yintercept = 1, colour = "grey50", linetype = "dashed") +
    geom_line(data = naive_sum, aes(y = theta), linetype = "dotted", linewidth = 0.75) +
    geom_line(aes(y = theta, colour = ligand, linetype = model), linewidth = 1) +
    kd_marks(1.75, 1.75) +
    geom_boxplot(data = wt_scores, aes(x = conc_pdl1, y = 0.35), fill = alpha(lig_cols[["PD-L1"]], 0.5),
        color = lig_cols[["PD-L1"]], width = 0.05) +
    geom_boxplot(data = wt_scores, aes(x = conc_pdl2, y = 0.25), fill = alpha(lig_cols[["PD-L2"]], 0.5),
        color = lig_cols[["PD-L2"]], width = 0.05) +
    annotate("text", x = 0.12, y = 1.05, hjust = 0, vjust = 0, size = 3.4, colour = "grey30",
        label = "100% of receptor bound") +
    annotate("text", x = 10, y = 0.35, hjust = 0, vjust = 0.5, color = lig_cols[["PD-L1"]], size = 2.5, label = "[PD-L1] in scRNAseq") +
    annotate("text", x = 10, y = 0.25, hjust = 0, vjust = 0.5, color = lig_cols[["PD-L2"]], size = 2.5, label = "[PD-L2] in scRNAseq") +
    annotate("text", x = 1e5, y = 1.7, hjust = 1, vjust = 0.5, size = 2.75, color = "grey30", label = "Sum of single\nligand models") +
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
        subtitle = "[PD-1] = 24.1nM, median of scRNAseq data."
    ) +
    guides(colour = guide_legend(order = 1, nrow = 2), linetype = guide_legend(order = 2, nrow = 2),
        fill = guide_legend(order = 3, nrow = 2)) +
    theme(legend.position = "bottom", legend.text = element_text(size = rel(0.7)), margins = margin_auto(10))
ggsave(here("figures", "model_curves.pdf"), width = 8, height = 4.4)
