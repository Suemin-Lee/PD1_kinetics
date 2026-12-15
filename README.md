# Residence time inference and competitive binding for PD-1, PD-L1, and PD-L2

Analysis code accompanying the manuscript [title of our very cool manuscript here](our.manuscript_url.org/wherever_this_is_posted).

PD-1 is engaged by two ligands, PD-L1 and PD-L2 that compete for the same region of the receptor. In this work, we [insert summary once we sort that out].

This work consists of two major parts: residence time inference and competitive kinetics modeling with single cell RNA sequencing (scRNAseq). Reproducible analyis in this repository is therefore split into these two major portions.

## [Suemin your stuff goes here]


## Competitive binding kinetics

Using scRNAseq data from Bassez, et al. (2021)[^1] and the closed solution for a competitive binding model of kinetics involving two ligands and a shared receptor from Wang (1995),[^2] this analysis converts log-normalized counts from scRNAseq data to molar protein concentrations and uses them in the competitive binding model to calculate the concentration of each ligand-receptor complex.

### Data

The scRNAseq data is publicly available and not included here. See [`dscRNAseq_model/data/readme.md`](scRNAseq_model/data/readme.md) for information on required data and how to access it.

### Running the analysis

Scripts resolve paths using the `here` package, anchored within the `scRNAseq_model` directory by the `.here` file at the root. **Scripts must be run inside the `scRNAse_model` directory for the paths to resolve correctly.**

Scripts are named with a numbered prefix to indicate run order. The project environment is managed with `renv`; once the environment is set up, scripts can be sourced in the appropriate order.

```r
# Initialize renv
renv::init()
# Restore packages to environment
renv::restore()
# Prepare scRNAseq data
source(here::here("scripts", "01_process_scRNAseq.R")) 
# Run competitive model and write scores to csv
source(here::here("scripts", "02_score_samples.R"))
# Compare of single ligand and competitive models
source(here::here("scripts", "03_fig1.R"))
# Sensitivity of competitive model across dimensionless ratios (not used in manuscript)
source(here::here("scripts", "04_fig2.R"))
# Share of PD-1 bound by PD-L1 vs PD-L2 in competitive model
source(here::here("scripts", "05_fig3.R"))
# Share of PD-1 variants bound by ligands attributed to source populations
source(here::here("scripts", "06_fig4.R")) 
# Ligand use in excess receptor regime across PD-1 variants
source(here::here("scripts", "07_fig5.R")) 
# Render HTML file with summary values
rmarkdown::render(here::here("scripts", "08_text_numbers.rmd"),
    output_format = "html_document",
    output_file = here::here("results", "summary_values.html"))
```

Figures (and numeric summaries) depend on calculations in `01_process_scRNAseq.R` and `02_score_samples.R`; any scripts after those two may be run in any order.

## Citation

If you use or reference our analysis, please cite our work:

> [A citation will theoretically go here at some point probably]

[^1]: Bassez A, Vos H, Van Dyck L, Floris G, Arijs I, Desmedt C, Boeckx B, Vanden Bempt M, Nevelsteen I, Lambein K, Punie K, Neven P, Garg AD, Wildiers H, Qian J, Smeets A, Lambrechts D. A single-cell map of intratumoral changes during anti-PD1 treatment of patients with breast cancer. Nat Med. 2021 May;27(5):820-832. doi: 10.1038/s41591-021-01323-8. Epub 2021 May 6. PMID: 33958794.

[^2]: Wang, Z.-X. An exact mathematical expression for describing competitive binding of two different ligands to a protein molecule. FEBS Letters 360, 111–114 (1995).
