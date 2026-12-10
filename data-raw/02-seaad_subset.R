# Week 2 data, step 2 of 2: normalize the SEA-AD samples, pick genes, run PCA + UMAP.
#
# Usage (from the repo root, after data-raw/02-seaad_subset.py):
#   Rscript data-raw/02-seaad_subset.R <dir written by 02-seaad_subset.py>
#
# Writes to weeks/02-umap/data/:
#   expr_brain.rds, expr_microglia.rds   log-normalized expression, sparse dgCMatrix (cells x genes)
#   meta_brain.csv, meta_microglia.csv   one row per cell, same order as the matrices
#   umap_brain.csv, umap_microglia.csv   metadata + PC1-2 + UMAP1-2 + marker genes (explore page)
#   microglia_supertype_counts.csv       nuclei per donor x supertype, from ALL ~41k microglia/PVM
#   variance_brain.csv, variance_microglia.csv  % variance per PC (first 50)
# and slide figures to slides/02-umap/img/ (gitignored; local only).
#
# The PCA/UMAP calls are exactly the ones in the worksheet and solutions, so students reproduce
# the explore-page maps (up to sign flips / small numerical differences).

suppressPackageStartupMessages({
  library(Matrix)
  library(uwot)
  library(dplyr)
  library(readr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
src  <- if (length(args)) args[1] else stop("give the directory written by 02-seaad_subset.py")
out  <- here::here("weeks/02-umap/data")
img  <- here::here("slides/02-umap/img")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dir.create(img, showWarnings = FALSE, recursive = TRUE)

N_HVG <- 2000
# Markers from Lee, ..., Porras, ..., Roussos (medRxiv 2023.10.25.23297558) + broad brain-class markers.
MARKERS_PAPER <- c("P2RY12", "CX3CR1", "CECR2", "PICALM", "GPNMB", "MITF", "CD163", "F13A1",
                   "CCL3", "IFI44L", "HSPA1A", "MKI67", "TMEM163", "PTPRG")
MARKERS_CLASS <- c("GFAP", "AQP4", "MBP", "MOG", "PDGFRA", "CLDN5", "COL1A2", "SLC17A7", "GAD1", "P2RY12")
# Non-microglia immune markers, exported on the microglia map only (explore page Step 4, audit claim 1):
# monocytes (VCAN, FCN1) and T cells (CD247, THEMIS, BCL11B). They are already HVGs in that subset, so
# exporting them doesn't change the gene set, PCA or UMAP. (KYNU is also up in monocytes but not specific.)
MARKERS_NONMG <- c("VCAN", "FCN1", "CD247", "THEMIS", "BCL11B")

read_set <- function(name) {
  counts <- as(readMM(file.path(src, paste0(name, "_counts.mtx"))), "CsparseMatrix")
  meta   <- read_csv(file.path(src, paste0(name, "_meta.csv")), show_col_types = FALSE)
  genes  <- read_csv(file.path(src, paste0(name, "_genes.csv")), show_col_types = FALSE)$gene
  dimnames(counts) <- list(meta$cell_id, make.unique(genes))
  list(counts = counts, meta = meta)
}

# CP10k + log1p, the usual scRNA-seq normalization (Seurat LogNormalize / scanpy normalize_total+log1p).
log_normalise <- function(counts) {
  lib <- rowSums(counts)
  x <- Diagonal(x = 1e4 / lib) %*% counts
  x@x <- log1p(x@x)
  dimnames(x) <- dimnames(counts)
  x
}

# Highly variable genes: z-scored log dispersion within 20 mean-expression bins (Seurat "mean.var.plot").
pick_hvg <- function(x, n) {
  m  <- colMeans(x)
  v  <- colMeans(x^2) - m^2
  ok <- m > 0.01 & colMeans(x > 0) > 0.01
  d  <- log(v[ok] / m[ok])
  bins <- cut(m[ok], 20)
  z  <- ave(d, bins, FUN = function(y) if (length(y) > 1 && sd(y) > 0) (y - mean(y)) / sd(y) else 0)
  names(sort(z, decreasing = TRUE))[seq_len(n)]
}

# The worksheet pipeline: prcomp on all kept genes -> 20 PCs -> uwot with the lecture's settings.
embed <- function(expr) {
  pca <- prcomp(as.matrix(expr), center = TRUE, scale. = FALSE, rank. = 50)
  set.seed(42)
  um <- umap(pca$x[, 1:20], n_neighbors = 15, min_dist = 0.2, n_epochs = 500,
             init = "pca", n_threads = 1, n_sgd_threads = 1)
  list(pca = pca, umap = um)
}

process <- function(name, markers, extra_cols = character()) {
  s <- read_set(name)
  x <- log_normalise(s$counts)
  keep <- union(pick_hvg(x, N_HVG), intersect(markers, colnames(x)))
  missing <- setdiff(markers, colnames(x))
  if (length(missing)) message(name, ": markers not found: ", paste(missing, collapse = ", "))
  expr <- x[, keep]
  expr@x <- round(expr@x, 2)
  expr <- drop0(expr)
  saveRDS(expr, file.path(out, paste0("expr_", name, ".rds")), compress = "gzip")  # gzip: readRDS(url()) cannot read xz
  write_csv(s$meta, file.path(out, paste0("meta_", name, ".csv")))

  e <- embed(expr)
  var_pct <- 100 * e$pca$sdev^2 / sum(e$pca$sdev^2)
  write_csv(tibble(PC = paste0("PC", 1:50), variance_pct = round(var_pct[1:50], 3)),
            file.path(out, paste0("variance_", name, ".csv")))
  mk <- as.matrix(expr[, intersect(c(union(MARKERS_PAPER, MARKERS_CLASS), extra_cols), colnames(expr))])
  d <- bind_cols(s$meta, PC1 = e$pca$x[, 1], PC2 = e$pca$x[, 2],
                 UMAP1 = e$umap[, 1], UMAP2 = e$umap[, 2], as_tibble(mk)) |>
    mutate(across(c(PC1, PC2, UMAP1, UMAP2), \(v) round(v, 3)))
  write_csv(d, file.path(out, paste0("umap_", name, ".csv")))
  message(sprintf("%s: %d cells x %d genes, rds %.1f MB, PC1-20 = %.1f%% variance",
                  name, nrow(expr), ncol(expr),
                  file.size(file.path(out, paste0("expr_", name, ".rds"))) / 1e6, sum(var_pct[1:20])))
  d
}

brain <- process("brain", union(MARKERS_CLASS, MARKERS_PAPER))
mg    <- process("microglia", union(MARKERS_PAPER, MARKERS_CLASS), extra_cols = MARKERS_NONMG)
file.copy(file.path(src, "microglia_supertype_counts.csv"), out, overwrite = TRUE)

# Sanity check: mean marker expression per supertype (used to describe supertypes on the pages).
mg |>
  group_by(supertype) |>
  summarise(n = n(), across(any_of(MARKERS_PAPER), \(g) round(mean(g), 2))) |>
  as.data.frame() |> print()
brain |>
  group_by(subclass) |>
  summarise(across(any_of(MARKERS_CLASS), \(g) round(mean(g), 2))) |>
  as.data.frame() |> print()

# Slide figures --------------------------------------------------------------------------------
theme_slide <- theme_void(base_size = 16) +
  theme(legend.position = "right", plot.title = element_text(face = "bold", hjust = 0.5),
        plot.background = element_rect(fill = "white", colour = NA))
save_fig <- function(p, file, w = 7, h = 5) ggsave(file.path(img, file), p, width = w, height = h, dpi = 200)

save_fig(ggplot(brain, aes(UMAP1, UMAP2, colour = subclass)) +
           geom_point(size = 0.6, alpha = 0.7) + coord_equal() +
           guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
           labs(title = "Brain: 10 subclasses", colour = NULL) + theme_slide,
         "umap_brain_subclass.png")
save_fig(ggplot(brain, aes(PC1, PC2, colour = subclass)) +
           geom_point(size = 0.6, alpha = 0.7) +
           guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
           labs(title = "Same cells, PC1 × PC2", colour = NULL) + theme_slide,
         "pca_brain_subclass.png")
save_fig(ggplot(arrange(brain, P2RY12), aes(UMAP1, UMAP2, colour = P2RY12)) +
           geom_point(size = 0.6) + coord_equal() + scale_colour_viridis_c() +
           labs(title = "P2RY12 (microglia)") + theme_slide,
         "umap_brain_P2RY12.png")
save_fig(ggplot(mg, aes(UMAP1, UMAP2, colour = supertype)) +
           geom_point(size = 0.8, alpha = 0.8) + coord_equal() +
           guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
           labs(title = "Microglia/PVM re-embedded", colour = NULL) + theme_slide,
         "umap_microglia_supertype.png", w = 8.5)
save_fig(ggplot(mg, aes(UMAP1, UMAP2, colour = ADNC)) +
           geom_point(size = 0.8, alpha = 0.8) + coord_equal() +
           scale_colour_manual(values = c("Not AD" = "#999999", Low = "#F0E442",
                                          Intermediate = "#E69F00", High = "#D55E00")) +
           guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
           labs(title = "Microglia/PVM by AD neuropathology", colour = "ADNC") + theme_slide,
         "umap_microglia_ADNC.png")
