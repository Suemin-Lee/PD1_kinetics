# Solve the competitive binding model for each sample and PD1 variant
# (as all cells in sample are treated as a single well mixed volume)

library(tidyverse)
library(here)
source(here("scripts", "utils.R"))
source(here("scripts", "kinetics_equations.R"))

expression <- readr::read_csv(here("results", "expression_metas.csv.gz"),
    show_col_types = FALSE)

# Limited evidence for PDL2 on T cells outside of peripheral populations, so PDL2 set to zero for T cells
rl_filt <- mutate(expression, PDCD1LG2 = if_else(custom_broad == "T_cell", 0, PDCD1LG2))

# Every molecule in a sample reaches the same pool, so concentrations are summed over all included cells
# and the cubic is solved once. Concentrations are reported in nM.
pooled <- rl_filt %>%
    group_by(sample) %>%
    reframe(purrr::list_rbind(purrr::pmap(
        select(pd1_variants, pd1_type, k_on1, k_off1, k_on2, k_off2),
        function(pd1_type, k_on1, k_off1, k_on2, k_off2) {
            kinetics <- competitive_nv(CD274, PDCD1LG2, PDCD1, k_on1, k_off1, k_on2, k_off2)
            tibble(
                pd1_type = pd1_type,
                ncells = length(CD274),
                conc_pdl1 = counts_to_moles(CD274) * 1e9,
                conc_pdl2 = counts_to_moles(PDCD1LG2) * 1e9,
                conc_pd1 = counts_to_moles(PDCD1) * 1e9,
                bound_pdl1 = unname(kinetics[["bound_ligand1"]]) * 1e9,
                bound_pdl2 = unname(kinetics[["bound_ligand2"]]) * 1e9,
                free_pd1 = unname(kinetics[["free_receptor"]]) * 1e9
            )
        }
    )))

readr::write_csv(pooled, here("results", "lri_scores.csv"))


# Attribute species to source populations based on share of molecules
species_props <- rl_filt %>%
    group_by(sample, custom_broad) %>%
    summarise(
        pdl1 = sum(expm1(CD274)), pdl2 = sum(expm1(PDCD1LG2)), pd1 = sum(expm1(PDCD1)),
        .groups = "drop_last"
    ) %>%
    mutate(share_pdl1 = pdl1 / sum(pdl1), share_pdl2 = pdl2 / sum(pdl2), share_pd1 = pd1 / sum(pd1)) %>%
    ungroup()

attributed_scores <- species_props %>%
    inner_join(pooled, by = "sample", relationship = "many-to-many") %>%
    mutate(
        pdl1_from = share_pdl1 * bound_pdl1,
        pdl2_from = share_pdl2 * bound_pdl2,
        pd1_engaged = share_pd1 * (bound_pdl1 + bound_pdl2)
    )

readr::write_csv(attributed_scores, here("results", "source_lri_concentration.csv"))
