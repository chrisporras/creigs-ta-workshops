# Week 5 data: count donors, not cells. GPNMB-high microglia vs. AD pathology in the week 2 SEA-AD files.
#
# Usage (from the repo root; no download needed, it reads weeks/02-umap/data/):
#   Rscript data-raw/05-basic-stats.R
#
# Writes small CSVs for the explore page to weeks/05-basic-stats/data/:
#   donors.csv        one row per donor (80): metadata, microglia nuclei, GPNMB-high nuclei (from all ~41k nuclei)
#   fake_splits.csv   made-up donor groups: % of genes with p < 0.05 (and BH < 0.05), by cell and by donor,
#                     for 20 random splits and for 2, 5, 10, 20 or all nuclei per donor
#   pvalues.csv       per-gene p-values for one made-up split (seed 4, close to the average), by cell and by donor: the worksheet's split
# and slide figures to slides/05-basic-stats/img/ (gitignored; local only), via data-raw/05-slide_figures.R.
#
# "GPNMB-high" = SEA-AD supertype Micro-PVM_3-SEAAD (weeks 2-3). "AD" = ADNC Intermediate or High.
# The made-up groups test uses the 1,973 microglia nuclei in expr_microglia.rds and the genes detected in more
# than 10% of them. A split is sample(donors, 40) right after set.seed(seed), with donors = sort(unique(donor_id)),
# exactly as in the worksheet and solutions.

suppressPackageStartupMessages({ library(Matrix); library(dplyr); library(readr); library(tidyr) })
src <- here::here("weeks/02-umap/data")
out <- here::here("weeks/05-basic-stats/data")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# Donor table ----------------------------------------------------------------------------------
counts <- read_csv(file.path(src, "microglia_supertype_counts.csv"), show_col_types = FALSE)
meta <- read_csv(file.path(src, "meta_microglia.csv"), show_col_types = FALSE)
donor_meta <- meta |> distinct(donor_id, ADNC, braak, cognitive_status, age_group, sex, APOE4)
stopifnot(!anyDuplicated(donor_meta$donor_id))
donors <- counts |>
  group_by(donor_id) |>
  summarise(n_microglia = sum(n_cells), n_gpnmb = sum(n_cells[supertype == "Micro-PVM_3-SEAAD"]), .groups = "drop") |>
  inner_join(donor_meta, by = "donor_id") |>
  select(donor_id, ADNC, braak, cognitive_status, age_group, sex, APOE4, n_microglia, n_gpnmb) |>
  arrange(factor(ADNC, c("Not AD", "Low", "Intermediate", "High")), donor_id)
stopifnot(nrow(donors) == 80, setequal(donors$donor_id, unique(counts$donor_id)))
write_csv(donors, file.path(out, "donors.csv"))

# Made-up groups -------------------------------------------------------------------------------
expr <- readRDS(file.path(src, "expr_microglia.rds"))
stopifnot(identical(rownames(expr), meta$cell_id))
expr <- as.matrix(expr[, colMeans(expr > 0) > 0.1])
message(ncol(expr), " genes detected in > 10% of ", nrow(expr), " nuclei")
donor_ids <- sort(unique(meta$donor_id))

p_by_cell <- function(x, donor, fake) {
  g <- donor %in% fake
  apply(x, 2, function(v) wilcox.test(v[g], v[!g], exact = FALSE)$p.value)
}
p_by_donor <- function(x, donor, fake) {
  means <- rowsum(x, donor) / as.vector(table(donor))     # one mean per donor (rows sorted by donor)
  g <- rownames(means) %in% fake
  apply(means, 2, function(v) wilcox.test(v[g], v[!g], exact = FALSE)$p.value)
}
fake_split <- function(seed) { set.seed(seed); sample(donor_ids, 40) }

# Keep at most n nuclei per donor (seeded), to show how the problem grows with cells per donor.
subsample <- function(n, seed) {
  if (is.infinite(n)) return(seq_len(nrow(expr)))
  set.seed(1000 + seed)
  sort(unlist(lapply(split(seq_len(nrow(expr)), meta$donor_id), function(i) if (length(i) > n) sample(i, n) else i)))
}

grid <- expand_grid(per_donor = c(2, 5, 10, 20, Inf), seed = 1:20)
fake <- bind_rows(parallel::mclapply(split(grid, seq_len(nrow(grid))), function(s) {
  keep <- subsample(s$per_donor, s$seed)
  f <- fake_split(s$seed)
  pc <- p_by_cell(expr[keep, ], meta$donor_id[keep], f)
  pd <- p_by_donor(expr[keep, ], meta$donor_id[keep], f)
  tibble(per_donor = ifelse(is.infinite(s$per_donor), "all", as.character(s$per_donor)), seed = s$seed,
         median_nuclei_per_donor = median(table(meta$donor_id[keep])), n_genes = ncol(expr),
         pct_cell = round(100 * mean(pc < 0.05), 1), pct_donor = round(100 * mean(pd < 0.05), 1),
         bh_cell = sum(p.adjust(pc, "BH") < 0.05), bh_donor = sum(p.adjust(pd, "BH") < 0.05))
}, mc.cores = 4))
write_csv(fake, file.path(out, "fake_splits.csv"))
print(fake |> group_by(per_donor) |> summarise(across(c(median_nuclei_per_donor, pct_cell, pct_donor, bh_cell, bh_donor), mean)))

f1 <- fake_split(4)   # a typical split: close to the average of the 20 above
pv <- tibble(gene = colnames(expr), p_cell = signif(p_by_cell(expr, meta$donor_id, f1), 4),
             p_donor = signif(p_by_donor(expr, meta$donor_id, f1), 4))
write_csv(pv, file.path(out, "pvalues.csv"))
message("seed 4: ", sum(pv$p_cell < 0.05), " genes p < 0.05 by cell, ", sum(pv$p_donor < 0.05), " by donor")

message("data done")
source(here::here("data-raw/05-slide_figures.R"))
