# Week 4 data: Louvain and Leiden clusters of the week 2 SEA-AD whole-brain nuclei.
#
# Usage (from the repo root; no download needed, it reads weeks/02-umap/data/):
#   Rscript data-raw/04-clustering.R
#
# Writes small CSVs for the explore page to weeks/04-louvain-leiden/data/:
#   clusters.csv         one row per nucleus: named cluster in each view (method/resolution, with/without sex genes)
#   summary.csv          per view: number of clusters, modularity, ARI with the 10 subclasses
#   split_drivers.csv    per split cell type: Cramer's V of its sub-clusters with sex, supertype and AD pathology
#   markers.csv          mean expression and % expressing for a few genes in six of the resolution 1 clusters (Step 4)
#   sex_genes.csv        the sex-linked genes removed in Step 5
#   control.csv          real vs shuffled data: clusters, modularity, agreement between seeds (Step 6)
#   shuffled_umap.csv    UMAP and clusters of the shuffled data (Step 6)
#   robustness.csv       which cell types split by sex, by k, method and seed
# and slide figures to slides/04-louvain-leiden/img/ (gitignored; local only).
#
# PCA is the week 2 call (prcomp, centered, not scaled, 20 PCs). The graph is FNN::get.knn, k = 15, undirected
# and unweighted. Every clustering call comes right after set.seed(42), as in the worksheet and solutions.

suppressPackageStartupMessages({
  library(Matrix); library(FNN); library(igraph); library(uwot)
  library(dplyr); library(tidyr); library(readr)
})
src <- here::here("weeks/02-umap/data")
out <- here::here("weeks/04-louvain-leiden/data")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

expr <- as.matrix(readRDS(file.path(src, "expr_brain.rds")))
meta <- read_csv(file.path(src, "meta_brain.csv"), show_col_types = FALSE)
umap_xy <- read_csv(file.path(src, "umap_brain.csv"), show_col_types = FALSE) |> select(cell_id, UMAP1, UMAP2)
stopifnot(identical(rownames(expr), meta$cell_id), identical(meta$cell_id, umap_xy$cell_id))

SEX_GENES <- c("XIST", "UTY", "TTTY14", "USP9Y", "NLGN4Y", "PRKY", "PCDH11Y", "LINC00278")
stopifnot(all(SEX_GENES %in% colnames(expr)))
write_csv(tibble(gene = SEX_GENES, chromosome = c("X", rep("Y", 7))), file.path(out, "sex_genes.csv"))

# Helpers (the worksheet uses the same calls) ---------------------------------------------------
pcs20 <- function(m) prcomp(m, center = TRUE, scale. = FALSE, rank. = 20)$x
make_graph <- function(pcs, k = 15) {
  nn <- get.knn(pcs, k = k)$nn.index
  simplify(graph_from_edgelist(cbind(rep(1:nrow(pcs), times = k), as.vector(nn)), directed = FALSE))
}
leiden <- function(g, res, seed = 42) {
  set.seed(seed)
  as.integer(membership(cluster_leiden(g, objective_function = "modularity", resolution = res)))
}
louvain <- function(g, res, seed = 42) { set.seed(seed); as.integer(membership(cluster_louvain(g, resolution = res))) }
ari <- function(a, b) compare(as.integer(factor(a)), as.integer(factor(b)), method = "adjusted.rand")
cramers_v <- function(x, y) {
  t <- table(x, y)
  if (min(dim(t)) < 2) return(NA_real_)
  sqrt(unname(suppressWarnings(chisq.test(t, correct = FALSE))$statistic) / (sum(t) * (min(dim(t)) - 1)))
}
# Name clusters after their most common cell type; a, b, c... (largest first) if a type has several.
name_clusters <- function(p) {
  top <- sapply(split(meta$subclass, p), function(s) names(which.max(table(s))))
  size <- sapply(split(p, p), length)[names(top)]
  nm <- top
  for (t in unique(top)) {
    i <- names(top)[top == t]
    i <- i[order(-size[i])]
    if (length(i) > 1) nm[i] <- paste(t, letters[seq_along(i)])
  }
  unname(nm[as.character(p)])
}

# Three versions of the data, with PCA in parallel -------------------------------------------------
set.seed(1)
shuffled <- apply(expr, 2, sample)   # shuffle each gene across nuclei: no cell types left
versions <- list(real = expr, nosex = expr[, !colnames(expr) %in% SEX_GENES], shuffled = shuffled)
t0 <- Sys.time()
P <- parallel::mclapply(versions, pcs20, mc.cores = 3)
stopifnot(all(vapply(P, is.matrix, TRUE)))
message("PCA: ", round(difftime(Sys.time(), t0, units = "secs")), " s")
G <- lapply(P, make_graph)

# Clusters shown on the explore page ----------------------------------------------------------------
views <- list(louvain_0.1 = louvain(G$real, 0.1), leiden_0.1 = leiden(G$real, 0.1), leiden_0.5 = leiden(G$real, 0.5),
              leiden_1 = leiden(G$real, 1), leiden_2 = leiden(G$real, 2),
              nosex_0.1 = leiden(G$nosex, 0.1), nosex_1 = leiden(G$nosex, 1))
named <- as_tibble(lapply(views, name_clusters))
write_csv(bind_cols(cell_id = meta$cell_id, named), file.path(out, "clusters.csv"))
summary_tab <- tibble(view = names(views), n_clusters = sapply(views, max),
                      modularity = round(mapply(function(p, v) modularity(G[[if (startsWith(v, "nosex")) "nosex" else "real"]], p),
                                                views, names(views)), 3),
                      ari_subclass = round(sapply(views, ari, meta$subclass), 3),
                      ari_supertype = round(sapply(views, ari, meta$supertype), 3))
write_csv(summary_tab, file.path(out, "summary.csv"))
print(summary_tab)
cat("Louvain vs Leiden at 0.1, ARI:", ari(views$louvain_0.1, views$leiden_0.1), "\n")

# What explains each split? Sub-clusters with at least 15 nuclei of that type.
drivers <- function(p) bind_rows(lapply(unique(meta$subclass), function(t) {
  i <- which(meta$subclass == t)
  big <- names(which(table(p[i]) >= 15))
  i <- i[p[i] %in% big]
  if (length(big) < 2) return(NULL)
  tibble(subclass = t, n_parts = length(big), sex = cramers_v(p[i], meta$sex[i]),
         supertype = cramers_v(p[i], meta$supertype[i]), ADNC = cramers_v(p[i], meta$ADNC[i]),
         donors = n_distinct(meta$donor_id[i]))
}))
drv <- bind_rows(lapply(names(views), function(v) { d <- drivers(named[[v]]); if (nrow(d)) mutate(d, view = v, .before = 1) })) |>
  mutate(across(c(sex, supertype, ADNC), \(x) round(x, 2)))
write_csv(drv, file.path(out, "split_drivers.csv"))
print(as.data.frame(drv))
cat("\nVLMC at 0.1 and at 1, by supertype\n")
i <- meta$subclass == "VLMC"; print(table(meta$supertype[i], named$leiden_0.1[i]))
for (t in c("Chandelier", "OPC", "L6b")) { i <- meta$subclass == t; print(table(named$leiden_1[i], meta$sex[i])) }
i <- meta$subclass == "L6b"; print(table(named$nosex_1[i], meta$supertype[i]))

# Marker genes: top differences within split types, then a small table for the dot plot
top_diff <- function(a, b, n = 8) {
  d <- colMeans(expr[named$leiden_1 == a, ]) - colMeans(expr[named$leiden_1 == b, ])
  cat(a, "up:", paste(names(sort(d, decreasing = TRUE))[1:n], round(sort(d, decreasing = TRUE)[1:n], 2)), "\n")
}
for (t in c("Chandelier", "OPC", "VLMC")) { top_diff(paste(t, "a"), paste(t, "b")); top_diff(paste(t, "b"), paste(t, "a")) }
DOT_CLUSTERS <- c("Chandelier a", "Chandelier b", "OPC a", "OPC b", "VLMC a", "VLMC b")
# Sex-linked genes, then genes that separate the two VLMC groups (picked from the printout above)
DOT_GENES <- c("XIST", "TTTY14", "UTY", "USP9Y", "RGS5", "PDE8B", "GRM8", "CEMIP", "BICC1", "FBLN1")
markers <- expand_grid(cluster = DOT_CLUSTERS, gene = DOT_GENES) |> rowwise() |>
  mutate(mean = round(mean(expr[named$leiden_1 == cluster, gene]), 2),
         pct = round(100 * mean(expr[named$leiden_1 == cluster, gene] > 0))) |> ungroup()
write_csv(markers, file.path(out, "markers.csv"))
print(as.data.frame(pivot_wider(select(markers, -mean), names_from = gene, values_from = pct)))

# Step 6: shuffled control ------------------------------------------------------------------------------
seeds <- c(42, 1:4)
pair_ari <- function(ps) mean(combn(length(ps), 2, function(i) ari(ps[[i[1]]], ps[[i[2]]])))
control <- bind_rows(lapply(c("real", "shuffled"), function(d) bind_rows(lapply(c(0.1, 1), function(r) {
  ps <- lapply(seeds, function(s) leiden(G[[d]], r, s))
  n <- sapply(ps, max)
  tibble(data = d, resolution = r, n_clusters = n[1], min_clusters = min(n), max_clusters = max(n),
         modularity = round(modularity(G[[d]], ps[[1]]), 2),
         seed_agreement = if (all(n == 1)) NA else round(pair_ari(ps), 2))
}))))
write_csv(control, file.path(out, "control.csv"))
print(control)
set.seed(42)
um <- umap(P$shuffled, n_neighbors = 15, min_dist = 0.2, n_epochs = 500, init = "pca", n_threads = 1, n_sgd_threads = 1)
shuf <- tibble(UMAP1 = round(um[, 1], 2), UMAP2 = round(um[, 2], 2), cluster = leiden(G$shuffled, 1))
write_csv(shuf, file.path(out, "shuffled_umap.csv"))

# Robustness: does a cell type split by sex (V > 0.8)? -----------------------------------------------------
robust <- bind_rows(parallel::mclapply(
  split(expand_grid(data = c("real", "nosex"), k = c(15, 30), method = c("Louvain", "Leiden"), seed = 1:3), 1:24),
  function(s) {
    g <- make_graph(P[[s$data]], s$k)
    p <- (if (s$method == "Leiden") leiden else louvain)(g, 1, s$seed)
    d <- drivers(p)
    mutate(s, n_clusters = max(p), sex_splits = paste(sort(d$subclass[!is.na(d$sex) & d$sex > 0.8]), collapse = "; "))
  }, mc.cores = 4))
write_csv(robust, file.path(out, "robustness.csv"))
print(as.data.frame(robust))

message("data done")
source(here::here("data-raw/04-slide_figures.R"))
