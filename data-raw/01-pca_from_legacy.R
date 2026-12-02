# Build the week 1 PCA data from the 2023 legacy files (legacy/repos/creigs_ta_2023/kennewick-pca/data).
# The 3 PCs were precomputed in 2023 from 1000 Genomes phase 3 genotypes (pipeline not preserved).
# The "UNKNOWN" stand-in is HG01073 (AMR / PUR); its true labels are deliberately NOT written here.
#
# Usage (from repo root):
#   Rscript data-raw/01-pca_from_legacy.R ../legacy/repos/creigs_ta_2023/kennewick-pca/data
suppressPackageStartupMessages(library(tidyverse))
args <- commandArgs(trailingOnly = TRUE)
legacy <- if (length(args)) args[[1]] else "../legacy/repos/creigs_ta_2023/kennewick-pca/data"
out <- "weeks/01-pca/data"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

pcs <- read_csv(file.path(legacy, "1K_genomes_PCA.csv"), show_col_types = FALSE) |>
  rename_with(~ sub("_[0-9.]+$", "", .x), starts_with("PC"))          # PC1_0.03008 -> PC1
stopifnot(sum(pcs$Super_Population == "UNKNOWN") == 1)
pcs <- mutate(pcs, Sample_ID = if_else(Super_Population == "UNKNOWN", "UNKNOWN", Sample_ID))  # hide the lookup-able ID
write_csv(pcs, file.path(out, "pca_1kg.csv"))

# legacy "loading" file is actually the fraction of variance explained per PC
read_csv(file.path(legacy, "1kGenomesPCloading.csv"), show_col_types = FALSE) |>
  transmute(PC = paste0("PC", PC), variance_explained = loading) |>
  write_csv(file.path(out, "variance_explained.csv"))

read_tsv(file.path(legacy, "20131219.superpopulations_noanon.tsv"), show_col_types = FALSE) |>
  rename(Super_Population = `Population Code`, Super_Population_Description = Description) |>
  mutate(Super_Population_Description = recode(Super_Population_Description, American = "Admixed American")) |>
  write_csv(file.path(out, "superpopulations.csv"))
