
# Sanity check for conversion from log-normalized expression to molar protein concentration.

library(here)
source(here("scripts", "utils.R"))
source(here("scripts", "kinetics_equations.R"))

# CD4 surface abundance on T cells has been measured (Wang, 2014), so CD4 populations are selected and compared to reported values
expression <- readr::read_csv(here::here("results", "expression_metas.csv.gz"),
    show_col_types = FALSE)
cd4_cells <- filter(expression, custom_types %in% c("CD4", "Treg"))
reported_copies <- 1.5e5 # copies per CD4+ T cell
avogadro <- 6.022e23
cell_volume <- 2e-12 # liters (2 pL)

cd4_check <- tibble(
    n_cells = nrow(cd4_cells),
    mean_lognorm = mean(cd4_cells$CD4),
    modeled_nm = counts_to_moles(cd4_cells$CD4) * 1e9, # to nM
    reported_copies = reported_copies,
    reported_nm = reported_copies / (avogadro * cell_volume) * 1e9 # to nM
)

print(cd4_check)
