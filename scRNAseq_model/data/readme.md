# bassez scRNAseq data

## Data source

The scRNAseq data found in this directory is from the Bassez et al. manuscript published in Nature Medicine in 2021.[^1] This data includes only the scRNAseq counts per cell and associated metadata across both batches. Data can be found for download at [Lambrechts lab website](https://lambrechtslab.sites.vib.be/en/single-cell) (though an account is required for file access).

## Data contents

Read count data is included in the `*.rds` files, separated into Cohort A and Cohort B. Metadata files (the *.csv files) associated with each cohort include:

- Patient ID (to enable pairing pre and on treatment samples at a patient level)
- Type of sample (pre vs on treatment)
- Treatment (aPD1 vs prior chemotherapy with aPD1)
- Expansion status
- Hormone receptor status
- Cell type

Additional data includes subclustering metadata (see metaData files with "DC", "myeloid" and "tcells" in title) and scTCRseq (see .txt files with "vdj" or "clonotypes" in the title).

## Data use

The files used in this analysis are the read counts data, metadata files, and subclustering metadata for the "myeloid" and "tcells" populations. DC subclustering and scTCRseq data were not used in this analysis.

## A note on file types

The metadata and scTCRseq files may download as .xls files, but they are plain text files. Attempting to open the .xls files in excel will result in a warning about file type mismatches (though the file can still be opened), and reading the files into R will prove challenging. Manually changing the file extension to .txt (though it raises a warning) seems to fix the issue. Remember to set the separating character to a comma if using `read.table` to read in the resulting files.

[^1]: Bassez A, Vos H, Van Dyck L, Floris G, Arijs I, Desmedt C, Boeckx B, Vanden Bempt M, Nevelsteen I, Lambein K, Punie K, Neven P, Garg AD, Wildiers H, Qian J, Smeets A, Lambrechts D. A single-cell map of intratumoral changes during anti-PD1 treatment of patients with breast cancer. Nat Med. 2021 May;27(5):820-832. doi: 10.1038/s41591-021-01323-8. Epub 2021 May 6. PMID: 33958794.
