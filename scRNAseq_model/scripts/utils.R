# Values and helpers shared across scripts

# ---------------- Conversion defaults ---------------- #
scale_factor <- 1e4 # normalization scale factor used by Seurat's LogNormalize
nt <- 80000 # mRNA molecules per cell; spike-in calibrated estimates span 50,000-300,000 (Marinov, 2014)
protein_rate <- 9800 # protein copies per mRNA molecule; median of a genome-scale reanalysis (Li, 2014; Schwanhausser, 2011)
cell_volume <- 2e-12 # litres; within the typical 1-5 pL range for mammalian cells (Hatton, 2023)

# ---------------- Kinetics constants ---------------- #
# Wild-type PD-1 and the four engineered variants of Tang & Kim 2019. Ligand 1 is PD-L1 and ligand 2 is
# PD-L2 throughout the repository. 
pd1_variants <- tibble::tibble(
    pd1_type = c("wt", "n74g", "t76p", "a132v", "triple"),
    variant = factor(c("Wild type", "N74G", "T76P", "A132V", "Triple"),
        levels = c("Wild type", "N74G", "T76P", "A132V", "Triple")),
    k_on1 = c(0.36e5, 0.097e5, 0.42e5, 5.3e5, 5.2e5),
    k_off1 = c(15e-2, 17e-2, 11e-2, 4.7e-2, 3.6e-2),
    k_on2 = c(1.8e5, 2.9e5, 5.0e5, 4.8e5, 5.8e5),
    k_off2 = c(8.4e-2, 4.7e-2, 0.56e-2, 3.3e-2, 0.14e-2)
) |>
    dplyr::mutate(k_d1 = k_off1 / k_on1 * 1e9, k_d2 = k_off2 / k_on2 * 1e9) # nM for legibility

# ---------------- Conversion functions (to nM) ---------------- #
#' Single-ligand exact mass balance in nM
#'
#' Wrapper for [full_kinetics()] to get results in nM.
#'
#' @param l_nm,r_nm Ligand and receptor concentrations in nM.
#' @param k_d_nm Dissociation constant in nM.
#' @return Complex concentration in nM.
#' @seealso [full_kinetics()]
exact_nm <- function(l_nm, r_nm, k_d_nm) {
    full_kinetics(moles_to_counts(l_nm * 1e-9), moles_to_counts(r_nm * 1e-9),
        k_on = 1, k_off = k_d_nm * 1e-9) * 1e9
}

#' Two-ligand competitive binding in nM
#'
#' Wrapper around [competitive_kinetics()] to get results in nM.
#'
#' @param l1_nm,l2_nm,r_nm Ligand and receptor concentrations in nM.
#' @param k_d1_nm,k_d2_nm Dissociation constants in nM.
#' @return A list of three numeric vectors in nM: free receptor, ligand 1 complex, ligand 2 complex.
#' @seealso [competitive_kinetics()]
competitive_nm <- function(l1_nm, l2_nm, r_nm, k_d1_nm, k_d2_nm) {
    out <- competitive_kinetics(moles_to_counts(l1_nm * 1e-9), moles_to_counts(l2_nm * 1e-9),
        moles_to_counts(r_nm * 1e-9), k_on1 = 1, k_off1 = k_d1_nm * 1e-9, k_on2 = 1, k_off2 = k_d2_nm * 1e-9)
    lapply(out, function(x) x * 1e9)
}

# ---------------- Number formatting ---------------- #
nm <- scales::label_number(accuracy = 0.1, big.mark = ",")
nm2 <- scales::label_number(accuracy = 0.01)
pp <- scales::label_number(accuracy = 0.1, scale = 100, suffix = " percentage points")

#' Markdown-superscript scientific notation, for values too small to read as decimals
#' @param x A positive number.
#' @param digits Significant digits in the mantissa.
#' @return A string such as "9.2 × 10^-6^".
sci <- function(x, digits = 2) {
    e <- floor(log10(x))
    paste0(signif(x / 10^e, digits), " × 10^", e, "^")
}

# ---------------- For visualizations ---------------- #
# Species colors
lig_cols <- c("PD-L1" = "#a61f69", "PD-L2" = "#3f9900")
pd1_col <- "#00bbff"

# Diverging magenta-green scale
colorspace::diverging_hcl(n = 11, h = c(352, 128), c = c(57, 120), l = c(38, 80), power = c(1, 1.5),
    register = "pdl1l2_div")

# Ligand colours split by the population that supplies the ligand
source_cols <- c("PD-L1·Tumor" = "#a61f69", "PD-L1·T" = "#402132", "PD-L1·M0" = "#fb7ac1",
    "PD-L2·Tumor" = "#a0e774", "PD-L2·T" = "#3d532d", "PD-L2·M0" = "#3f9900")

# PD1 variants
variant_cols <- stats::setNames(
    c("black", colorspace::qualitative_hcl(4, palette = "Harmonic")),
    levels(pd1_variants$variant)
)
variant_shapes <- c("Wild type" = 21, "N74G" = 22, "T76P" = 23, "A132V" = 24, "Triple" = 25)

# Labels
pop_labs <- c(Tumor = "Tumor", T_cell = "T", Macrophage = "M0")

# ggplot theme for consistency
ggplot2::theme_set(
    ggplot2::theme_light() +
        ggplot2::theme(
            plot.subtitle = ggplot2::element_text(colour = "grey25", size = ggplot2::rel(0.8)),
            plot.caption = ggplot2::element_text(hjust = 0, colour = "grey40", size = ggplot2::rel(0.65)),
            panel.grid.minor = ggplot2::element_blank()
        )
)
