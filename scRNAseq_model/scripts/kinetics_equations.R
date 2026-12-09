#' Expression to concentration conversion
#'
#' Converts log-normalized counts of gene expression to a molar concentration,
#' suitable for use with kinetics binding models.
#'
#' @description Based on assumptions regarding the total number of mRNA molecules per cell, the number of
#'   protein copies produced per mRNA molecule (which also assumes that each gene has an analogous protein),
#'   and the volume of a cell, this function converts normalized counts for a gene across the provided cells
#'   to a total molar concentration across all cells.
#'
#' @param norm_counts The normalized counts for a given gene across cells of interest
#' @param scale_factor The scale factor used in normalization (often 1 million or 10,000)
#' @param nt The total number of mRNA molecules per cell (default 80,000)
#' @param protein_rate The number of protein copies produced per mRNA molecule (default 9,800)
#' @param cell_volume The volume of a cell in liters (default 2e-12 L)
#'
#' @details The conversion is based on the following formula:
#' \deqn{[P_{g,c}] = \frac{\sum_{i = 1}^{c}(e^{x_{g,i}} - 1) \cdot N_T \cdot R}{S \cdot N_A \cdot V \cdot c}}
#' where:
#' - P_{g,c} is the molar concentration of the protein in the cell type of interest
#' - x_{g,i} is the normalized count for gene g in cell i
#' - N_T is the total number of mRNA molecules per cell
#' - R is the number of protein copies produced per mRNA molecule
#' - S is the scale factor used in normalization
#' - N_A is Avogadro's number
#' - V is the volume of a cell in liters
#' - c is the number of cells
#'
#' @return Molar concentration of the protein across the supplied cells as a numeric value.
#' @seealso [moles_to_counts()]
counts_to_moles <- function(norm_counts, scale_factor = 10000, nt = 80000, protein_rate = 9800,
    cell_volume = 2e-12) {
    na <- 6.022e23
    cell_num <- length(norm_counts)
    y <- sum(expm1(norm_counts))
    conc <- (y * nt * protein_rate) / (scale_factor * na * cell_volume * cell_num)
    return(conc)
}

#' Molar concentration to normalized counts conversion
#'
#' Inverse of [counts_to_moles()].
#'
#' @inheritParams counts_to_moles
#' @param molar_conc The molar concentration of the protein in the cell type of interest.
#' @return The log-normalized counts per scale factor corresponding to the protein concentration as a numeric value.
#' @seealso [counts_to_moles()]
moles_to_counts <- function(molar_conc, scale_factor = 10000, nt = 80000, protein_rate = 9800,
    cell_volume = 2e-12) {
    na <- 6.022e23
    coeff <- (nt * protein_rate) / (scale_factor * na * cell_volume)
    counts <- log1p(molar_conc / coeff)
    return(counts)
}

#' Ligand receptor binding with exact mass balance
#'
#' Solves the exact equilibrium for one ligand binding one receptor to calculate
#' the concentration of the ligand-receptor complex, given the ligand and
#'   receptor concentrations and the association/dissociation rate constants.
#'
#' @description
#' The kinetics equation used for this function is L + R <-> LR, where L is the
#'   ligand, R is the receptor, and LR is the ligand-receptor complex.
#'  The corresponding rate equation is given by:
#'  r_{bind} = k_{on}[L][R] - k_{off}[LR]
#'  This assumes an elementary 2nd order reaction with one to one stoichiometry,
#'  in a quasi-steady state environment that is well-mixed and homogeneous.
#'  It is also assumed that the rate limiting step is the binding event, and the
#'  rate constant for the process is truly constant. Conservation of species is
#'  assumed such that there is a finite amount of ligand and receptor with
#'  ligand depletion coupled to receptor occupancy.
#'
#' @param l_total,r_total Vectors of log-normalized expression values for the ligand and receptor.
#' @param k_on,k_off Association and dissociation rate constants.
#' @inheritParams counts_to_moles
#'
#' @return A numeric vector of complex concentrations (molar), one per input element.
#' @seealso [competitive_kinetics()], [counts_to_moles()]
full_kinetics <- function(l_total, r_total, k_on, k_off, scale_factor = 10000, nt = 80000,
    protein_rate = 9800, cell_volume = 2e-12) {
    stopifnot(c(k_on, k_off) > 0, c(l_total, r_total) >= 0)
    k_d <- k_off / k_on
    l_molar <- vapply(l_total, counts_to_moles, numeric(1), scale_factor = scale_factor, nt = nt,
        protein_rate = protein_rate, cell_volume = cell_volume)
    r_molar <- vapply(r_total, counts_to_moles, numeric(1), scale_factor = scale_factor, nt = nt,
        protein_rate = protein_rate, cell_volume = cell_volume)
    a_val <- 1
    b_val <- -(l_molar + r_molar + k_d)
    c_val <- l_molar * r_molar
    # The textbook root (-b - sqrt(b^2 - 4c)) / 2 subtracts two nearly equal numbers when the complex is
    #   small relative to [L]_T + [R]_T + K_D, which is exactly the regime the scRNA-seq samples sit in.
    #   This algebraically equivalent form avoids that cancellation.
    score <- 2 * c_val / (-b_val + sqrt(b_val^2 - 4 * a_val * c_val))
    return(score)
}

#' Two-ligand competitive binding
#'
#' Solves the exact equilibrium for two ligands competing for a single binding site on one receptor, element0wise
#' 
#' @description This calculation is an extension of the exact mass balance binding equation with the
#'   inclusion of a second ligand competing for the same binding site on a receptor. A mass balance is
#'   applied to both ligands and the receptor, and the resulting cubic equation is solved to determine
#'   the amount of each bound ligand-receptor complex. The same assumptions included in the exact mass
#'   balance binding equation apply here, with the additional assumption that a ternery complex cannot
#'   form between the two ligands and the receptor. For details on the derivation of this equation, refer
#'   to the manuscript Wang (1995) with PMID 7875313.
#'
#' @param l1_total,l2_total,r_total Vectors of log-normalized expression values across the cells of a sample.
#' @param k_on1,k_off1 Rate constants for the first ligand-receptor interaction.
#' @param k_on2,k_off2 Rate constants for the second ligand-receptor interaction.
#' @inheritParams counts_to_moles
#'
#' @return A named numeric vector of three molar concentrations: free receptor, ligand 1 complex and
#'   ligand 2 complex.
#' @seealso [full_kinetics()], [counts_to_moles()], [competitive_nv()]
competitive_kinetics <- function(l1_total, l2_total, r_total, k_on1, k_off1, k_on2, k_off2,
    scale_factor = 10000, nt = 80000, protein_rate = 9800, cell_volume = 2e-12) {
    stopifnot(c(k_on1, k_off1, k_on2, k_off2) > 0, c(l1_total, l2_total, r_total) >= 0)
    a_molar <- vapply(l1_total, counts_to_moles, numeric(1), scale_factor = scale_factor, nt = nt,
        protein_rate = protein_rate, cell_volume = cell_volume)
    b_molar <- vapply(l2_total, counts_to_moles, numeric(1), scale_factor = scale_factor, nt = nt,
        protein_rate = protein_rate, cell_volume = cell_volume)
    r_molar <- vapply(r_total, counts_to_moles, numeric(1), scale_factor = scale_factor, nt = nt,
        protein_rate = protein_rate, cell_volume = cell_volume)
    k_a <- k_off1 / k_on1
    k_b <- k_off2 / k_on2
    coeff_a <- k_a + k_b + a_molar + b_molar - r_molar
    coeff_b <- k_b * (a_molar - r_molar) + k_a * (b_molar - r_molar) + k_a * k_b
    coeff_c <- -k_a * k_b * r_molar
    coeff_q <- coeff_a^2 / 3 - coeff_b
    coeff_r <- (-2 / 27) * coeff_a^3 + (coeff_a * coeff_b) / 3 - coeff_c
    disc <- (coeff_r^2) / 4 - (coeff_q^3) / 27
    bad_roots <- disc >= 1e-9
    if (any(bad_roots)) {
        warning(sum(bad_roots), " scenario(s) do not have 3 real roots. Returning NA for those.")
    }
    theta_num <- -2 * coeff_a^3 + 9 * coeff_a * coeff_b - 27 * coeff_c
    theta_denom <- 2 * sqrt((coeff_a^2 - 3 * coeff_b)^3)
    theta <- acos(pmax(-1, pmin(1, theta_num / theta_denom)))
    rep_term <- 2 * sqrt(coeff_a^2 - 3 * coeff_b) * cos(theta / 3) - coeff_a
    r_free <- rep_term / 3
    l1_bound <- a_molar * rep_term / (3 * k_a + rep_term)
    l2_bound <- b_molar * rep_term / (3 * k_b + rep_term)
    r_free[bad_roots] <- NA
    l1_bound[bad_roots] <- NA
    l2_bound[bad_roots] <- NA
    return(list("free_receptor" = r_free, "bound_ligand1" = l1_bound, "bound_ligand2" = l2_bound))
}

#' Two-ligand competitive binding (not vectorized)
#' 
#' @description This function is an alternative to [competitive_kinetics()] that is not vectorized,
#'  as required for applying the pooled model to each sample and PD1 variant
#' @inhereitParams competitive_kinetics
#' @return A named numeric vector of three molar concentrations: free receptor, ligand 1 complex and ligand 2 complex.
#' @seealso [competitive_kinetics()]
competitive_nv <- function(l1_total, l2_total, r_total, k_on1, k_off1, k_on2, k_off2,
    scale_factor = 10000, nt = 80000, protein_rate = 9800, cell_volume = 2e-12) {
    stopifnot(c(k_on1, k_off1, k_on2, k_off2) > 0, c(l1_total, l2_total, r_total) >= 0)
    a_molar <- counts_to_moles(l1_total, scale_factor = scale_factor, nt = nt,
        protein_rate = protein_rate, cell_volume = cell_volume)
    b_molar <- counts_to_moles(l2_total, scale_factor = scale_factor, nt = nt,
        protein_rate = protein_rate, cell_volume = cell_volume)
    r_molar <- counts_to_moles(r_total, scale_factor = scale_factor, nt = nt,
        protein_rate = protein_rate, cell_volume = cell_volume)
    k_a <- k_off1 / k_on1
    k_b <- k_off2 / k_on2
    coeff_a <- k_a + k_b + a_molar + b_molar - r_molar
    coeff_b <- k_b * (a_molar - r_molar) + k_a * (b_molar - r_molar) + k_a * k_b
    coeff_c <- -k_a * k_b * r_molar
    # The physical root exists only when the cubic has three real roots, i.e. a negative discriminant.
    coeff_q <- coeff_a^2 / 3 - coeff_b
    coeff_r <- (-2 / 27) * coeff_a^3 + (coeff_a * coeff_b) / 3 - coeff_c
    disc <- (coeff_r^2) / 4 - (coeff_q^3) / 27
    if (disc >= 1e-9) { # tiny threshold because these concentrations are small in absolute terms
        stop("Discriminant is not less than 0, so there aren't three real roots. Check inputs.")
    }
    theta_num <- -2 * coeff_a^3 + 9 * coeff_a * coeff_b - 27 * coeff_c
    theta_denom <- 2 * sqrt((coeff_a^2 - 3 * coeff_b)^3)
    # Clamp the arccosine argument, which can overshoot [-1, 1] by a rounding error and return NaN
    theta <- acos(pmax(-1, pmin(1, theta_num / theta_denom)))
    rep_term <- 2 * sqrt(coeff_a^2 - 3 * coeff_b) * cos(theta / 3) - coeff_a
    r_free <- rep_term / 3
    l1_bound <- a_molar * rep_term / (3 * k_a + rep_term)
    l2_bound <- b_molar * rep_term / (3 * k_b + rep_term)
    return(c("free_receptor" = r_free, "bound_ligand1" = l1_bound, "bound_ligand2" = l2_bound))
}