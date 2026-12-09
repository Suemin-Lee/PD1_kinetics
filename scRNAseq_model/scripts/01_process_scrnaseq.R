# Assemble the Bassez breast tumour scRNAseq data and extract relevant information

library(Seurat)
library(tidyverse)
library(here)
source(here("scripts", "utils.R"))
source(here("scripts", "kinetics_equations.R"))

# Read data
cohort1 <- readRDS(here("data", "bassez", "1863-counts_cells_cohort1.rds"))
cohort2 <- readRDS(here("data", "bassez", "1867-counts_cells_cohort2.rds"))
# Files may download as .xls for some reason; change extension to txt if needed
# (files are tab-delimited text, not excel files)
cohort1_metas <- read.table(here("data", "bassez", "1872-BIOKEY_metaData_cohort1_web.txt"),
    header = TRUE, sep = ",")
cohort2_metas <- read.table(here("data", "bassez", "1871-BIOKEY_metaData_cohort2_web.txt"),
    header = TRUE, sep = ",")

ser <- merge(
    CreateSeuratObject(counts = cohort1, meta.data = cohort1_metas),
    CreateSeuratObject(counts = cohort2, meta.data = cohort2_metas)
)
ser[["RNA"]] <- JoinLayers(ser[["RNA"]])

# Log normalize data (default scale factor is 10,000)
ser <- NormalizeData(ser)

# Add metadata for subclusters (T cells and macrophages) to extract relevant populations
myeloid_metas <- read.table(here("data", "bassez", "1869-BIOKEY_metaData_myeloid_cohort1_web.txt"),
    header = TRUE, sep = ",")
tcell_metas <- read.table(here("data", "bassez", "1870-BIOKEY_metaData_tcells_cohort1_web.txt"),
    header = TRUE, sep = ",")
ser$subType <- ser$cellType
ser$subType[myeloid_metas$Cell] <- myeloid_metas$cellSubType
ser$subType[tcell_metas$Cell] <- tcell_metas$cellSubType

# Custom annotations to group subclusters and select desired populations
ser$custom_types <- forcats::fct_collapse(ser$subType,
    "CD4" = grep("^CD4_[^R]", unique(ser$subType), value = TRUE),
    "CD8" = unique(ser$subType)[startsWith(unique(ser$subType), "CD8")],
    "Treg" = grep("^CD4_REG", unique(ser$subType), value = TRUE),
    "Other_T" = c("gdT", "T_cell", "Vg9Vd2_gdT"),
    "DC" = grep("DC", unique(ser$subType), value = TRUE, fixed = TRUE),
    "Macrophage" = grep("^C([3-9]|10)_", unique(ser$subType), value = TRUE),
    "Tumor" = "Cancer_cell",
    "Monocytes" = grep("^C[12]_", unique(ser$subType), value = TRUE),
    "Other_Immune" = c("B_cell", "Mast_cell", "Myeloid_cell"),
    "Fibroblast" = "Fibroblast",
    "Endothelial" = "Endothelial_cell",
    other_level = "Other"
)
ser$custom_broad <- forcats::fct_collapse(ser$custom_types,
    "T_cell" = c("CD4", "CD8", "Treg", "Other_T"),
    "Macrophage" = "Macrophage",
    "Tumor" = "Tumor",
    other_level = "Other"
)
mtc_ser <- subset(ser, custom_broad != "Other")

# Get expression data and relevant metadata for PD1, PDL1, PDL2 (and CD4 for conversion check)
expression <- FetchData(mtc_ser, vars = c(
    "patient_id", "timepoint", "cohort", "custom_types", "custom_broad",
    "PDCD1", "CD274", "PDCD1LG2", "CD4"
)) %>%
    tibble::rownames_to_column("cell_id") %>%
    mutate(
        sample = paste(patient_id, timepoint, sep = "_"),
        custom_types = as.character(custom_types),
        custom_broad = as.character(custom_broad)
    ) %>%
    select(cell_id, sample, patient_id, timepoint, cohort, custom_types, custom_broad,
        PDCD1, CD274, PDCD1LG2, CD4)

# Write expression data to results
readr::write_csv(expression, here::here("results", "expression_metas.csv.gz"))
