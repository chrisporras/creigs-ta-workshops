# Week 3 data: kNN graphs and label transfer on the week 2 SEA-AD nuclei.
#
# Usage (from the repo root; no download needed, it reads weeks/02-umap/data/):
#   Rscript data-raw/03-knn.R
#
# Writes small CSVs for the explore page to weeks/03-knn/data/:
#   heldout_donors.csv      the 20 donors held out as "new data" (also read by the worksheet)
#   distance_hist.csv       pairwise-distance histograms, brain nuclei, all genes vs 20 PCs (Step 1)
#   distance_summary.csv    median farthest/nearest ratio per space (Step 1)
#   knn_edges.csv           microglia kNN edges for k = 5 and 15, with a mutual flag (Step 2)
#   mutual_isolated.csv     nuclei with no mutual neighbor, per k (Step 2)
#   unknown_nuclei.csv      four held-out nuclei and their 15 neighbors' votes (Step 3)
#   accuracy_by_k.csv       label-transfer accuracy on held-out donors, by k (Step 4)
#   weighted_vote.csv       unweighted vs Gaussian-weighted vote accuracy (Step 2 callout, bonus A)
#   predictions_k15.csv     held-out nuclei: true, predicted, vote confidence (Steps 4-5)
#   donor_mixing.csv        same-donor neighbors vs chance, by k (Step 6)
# and slide figures to slides/03-knn/img/ (gitignored; local only).
#
# PCA is exactly the week 2 call (prcomp, centered, not scaled, 20 PCs) and kNN uses FNN (installed with
# uwot), as in the worksheet, so students reproduce these numbers.

suppressPackageStartupMessages({
  library(Matrix)
  library(FNN)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

src <- here::here("weeks/02-umap/data")
out <- here::here("weeks/03-knn/data")
img <- here::here("slides/03-knn/img")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dir.create(img, showWarnings = FALSE, recursive = TRUE)

pcs20 <- function(expr) prcomp(as.matrix(expr), center = TRUE, scale. = FALSE, rank. = 20)$x
K_EDGES <- c(5, 15)
K_GRID  <- c(1, 3, 5, 10, 15, 20, 30, 50, 75, 100)

# Step 1: distances in all genes vs 20 PCs (brain nuclei) ------------------------------------
brain_expr <- readRDS(file.path(src, "expr_brain.rds"))
set.seed(1)
s <- sample(nrow(brain_expr), 300)
spaces <- list("All ~2,000 genes" = as.matrix(brain_expr)[s, ], "20 PCs" = pcs20(brain_expr)[s, ])
dist_long <- bind_rows(lapply(names(spaces), function(nm) {
  d <- as.vector(dist(spaces[[nm]]))
  tibble(space = nm, scaled = d / mean(d))
}))
breaks <- seq(0, 2.5, by = 0.025)
dist_hist <- dist_long |>
  filter(scaled <= max(breaks)) |>
  mutate(bin = cut(scaled, breaks, include.lowest = TRUE, labels = FALSE)) |>
  count(space, bin) |>
  group_by(space) |> mutate(density = n / sum(n) / 0.025) |> ungroup() |>
  mutate(mid = breaks[bin] + 0.0125) |> select(space, mid, density)
write_csv(dist_hist, file.path(out, "distance_hist.csv"))
ratio <- function(M) { D <- as.matrix(dist(M)); diag(D) <- NA
  median(apply(D, 1, max, na.rm = TRUE) / apply(D, 1, min, na.rm = TRUE)) }
dist_summary <- tibble(space = names(spaces), farthest_over_nearest = round(sapply(spaces, ratio), 1))
write_csv(dist_summary, file.path(out, "distance_summary.csv"))
print(dist_summary)

# Microglia: PCs, graph ------------------------------------------------------------------------
expr <- readRDS(file.path(src, "expr_microglia.rds"))
meta <- read_csv(file.path(src, "meta_microglia.csv"), show_col_types = FALSE)
umap <- read_csv(file.path(src, "umap_microglia.csv"), show_col_types = FALSE) |> select(cell_id, UMAP1, UMAP2)
stopifnot(identical(rownames(expr), as.character(meta$cell_id)), identical(meta$cell_id, umap$cell_id))
X <- pcs20(expr)
lab <- meta$supertype
nn_all <- get.knn(X, k = 50)

edges <- bind_rows(lapply(K_EDGES, function(k) {
  idx <- nn_all$nn.index[, 1:k, drop = FALSE]
  e <- tibble(k = k, from = rep(seq_len(nrow(idx)), k), to = as.vector(idx))
  key <- paste(e$from, e$to); rev <- paste(e$to, e$from)
  e |> mutate(mutual = rev %in% key) |>
    filter(!(mutual & from > to))          # draw each mutual pair once
}))
write_csv(edges, file.path(out, "knn_edges.csv"))

isolated <- bind_rows(lapply(c(5, 15, 50), function(k) {
  idx <- nn_all$nn.index[, 1:k, drop = FALSE]
  has_mutual <- sapply(seq_len(nrow(idx)), function(i) any(idx[idx[i, ], , drop = FALSE] == i))
  tibble(k = k, cell = which(!has_mutual))
}))
write_csv(isolated, file.path(out, "mutual_isolated.csv"))
isolated |> mutate(supertype = lab[cell]) |> count(k, supertype) |> print()
cat("mutual edge share:", sapply(K_EDGES, function(k) {
  e <- filter(edges, k == !!k); round(100 * 2 * sum(e$mutual) / (nrow(X) * k))
}), "\n")

# Label transfer to held-out donors -----------------------------------------------------------
set.seed(3)
heldout <- sort(sample(unique(meta$donor_id), 20))
write_csv(tibble(donor_id = heldout), file.path(out, "heldout_donors.csv"))
test <- meta$donor_id %in% heldout
cl <- factor(lab[!test])
# knn() breaks tied votes at random: set the seed right before every call (the worksheet does the same).
acc <- tibble(k = K_GRID, accuracy = sapply(K_GRID, function(k) {
  set.seed(42)
  round(100 * mean(knn(X[!test, ], X[test, ], cl, k = k) == lab[test]), 1)
}))
write_csv(acc, file.path(out, "accuracy_by_k.csv"))
print(acc)

set.seed(42)
p15 <- knn(X[!test, ], X[test, ], cl, k = 15, prob = TRUE)
pred <- tibble(cell_id = meta$cell_id[test], donor_id = meta$donor_id[test], true = lab[test],
               predicted = as.character(p15), confidence = round(attr(p15, "prob"), 3)) |>
  left_join(umap, by = "cell_id")
write_csv(pred, file.path(out, "predictions_k15.csv"))
print(table(true = pred$true, predicted = pred$predicted))
cat(sprintf("k=15: %d held-out nuclei, accuracy %.1f%%; confidence < 0.6: %d nuclei (%d GPNMB-high), %.0f%% correct; >= 0.9: %.0f%% correct\n",
            nrow(pred), 100 * mean(pred$true == pred$predicted), sum(pred$confidence < 0.6),
            sum(pred$confidence < 0.6 & pred$true == "Micro-PVM_3-SEAAD"),
            100 * mean((pred$true == pred$predicted)[pred$confidence < 0.6]),
            100 * mean((pred$true == pred$predicted)[pred$confidence >= 0.9])))

# Weighted vote (Gaussian weights on the 15 neighbor distances), Step 2 callout + worksheet bonus A
nn_test <- get.knnx(X[!test, ], X[test, ], k = 15)
train_lab <- lab[!test]
weighted_acc <- function(sigma) {
  w <- exp(-nn_test$nn.dist^2 / (2 * sigma^2))
  vote <- sapply(seq_len(nrow(w)), function(i) names(which.max(tapply(w[i, ], train_lab[nn_test$nn.index[i, ]], sum))))
  round(100 * mean(vote == lab[test]), 1)
}
med_d <- median(nn_test$nn.dist)
weighted <- tibble(vote = c("Unweighted (every neighbor counts 1)",
                            sprintf("Gaussian, small sigma = %.1f", med_d / 4),
                            sprintf("Gaussian, medium sigma = %.1f", med_d),
                            sprintf("Gaussian, large sigma = %.1f", med_d * 4)),
                   accuracy = c(round(100 * mean(as.character(p15) == lab[test]), 1),
                                weighted_acc(med_d / 4), weighted_acc(med_d), weighted_acc(med_d * 4)))
write_csv(weighted, file.path(out, "weighted_vote.csv"))
print(weighted); cat("median neighbor distance:", round(med_d, 2), "\n")

# Step 3: four "unknown" nuclei (held-out), with their 15 neighbors' votes ---------------------
# C and D must be split votes between their own supertype and homeostatic microglia (Micro-PVM_2):
# the state-vs-type boundary the page is about.
pick <- function(true, conf_lo, conf_hi, split_with = NULL) {
  ok <- pred$true == true & pred$confidence >= conf_lo & pred$confidence <= conf_hi
  if (!is.null(split_with)) {
    labs_i <- lapply(seq_len(nrow(pred)), function(i) train_lab[nn_test$nn.index[i, ]])
    ok <- ok & sapply(labs_i, function(l) all(l %in% c(true, split_with)) && any(l == true) && any(l == split_with))
  }
  which(ok)[1]
}
chosen <- c(A = pick("Micro-PVM_1", 1, 1),
            B = pick("Micro-PVM_2_2-SEAAD", 1, 1),
            C = pick("Micro-PVM_3-SEAAD", 0.4, 0.67, split_with = "Micro-PVM_2"),
            D = pick("Micro-PVM_2_1-SEAAD", 0.4, 0.8, split_with = "Micro-PVM_2"))
stopifnot(!anyNA(chosen))
unknown <- bind_rows(lapply(names(chosen), function(nm) {
  i <- chosen[[nm]]
  tibble(nucleus = paste("Nucleus", nm), true = pred$true[i], predicted = pred$predicted[i],
         neighbor_label = train_lab[nn_test$nn.index[i, ]])
})) |> count(nucleus, true, predicted, neighbor_label, name = "votes")
write_csv(unknown, file.path(out, "unknown_nuclei.csv"))
print(unknown)

# Step 6: same-donor neighbors vs chance -------------------------------------------------------
exp_same <- mean(sapply(seq_along(lab), function(i) { same <- lab == lab[i]; same[i] <- FALSE
  mean(meta$donor_id[same] == meta$donor_id[i]) }))
mixing <- bind_rows(lapply(c(5, 15, 50), function(k) {
  idx <- nn_all$nn.index[, 1:k, drop = FALSE]
  obs <- mean(sapply(seq_along(lab), function(i) { j <- idx[i, lab[idx[i, ]] == lab[i]]
    if (length(j)) mean(meta$donor_id[j] == meta$donor_id[i]) else NA }), na.rm = TRUE)
  tibble(k = k, same_donor_pct = round(100 * obs, 1), chance_pct = round(100 * exp_same, 1))
}))
write_csv(mixing, file.path(out, "donor_mixing.csv"))
print(mixing)

# Slide figures --------------------------------------------------------------------------------
SUPERTYPE_COLORS <- c("Micro-PVM_2" = "#009E73", "Micro-PVM_3-SEAAD" = "#D55E00",
                      "Micro-PVM_2_1-SEAAD" = "#F0E442", "Micro-PVM_1" = "#E69F00",
                      "Micro-PVM_1_1-SEAAD" = "#56B4E9", "Micro-PVM_2_2-SEAAD" = "#CC79A7")
theme_slide <- theme_minimal(base_size = 16) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.background = element_rect(fill = "white", colour = NA))
theme_map <- theme_void(base_size = 16) +
  theme(legend.position = "right", plot.title = element_text(face = "bold", hjust = 0.5),
        plot.background = element_rect(fill = "white", colour = NA))
save_fig <- function(p, file, w = 7, h = 5) ggsave(file.path(img, file), p, width = w, height = h, dpi = 200)

mg <- bind_cols(meta, umap[, c("UMAP1", "UMAP2")])
save_fig(ggplot(dist_hist, aes(mid, density, fill = space)) +
           geom_col(position = "identity", alpha = 0.6, width = 0.025) +
           scale_fill_manual(values = c("All ~2,000 genes" = "#999999", "20 PCs" = "#0072B2")) +
           labs(x = "Distance between two nuclei ÷ average distance", y = NULL, fill = NULL,
                title = "300 brain nuclei: all pairwise distances") +
           theme_slide + theme(legend.position = "top", axis.text.y = element_blank()),
         "distances_genes_vs_pcs.png")
seg <- function(k, mutual_only) {
  e <- filter(edges, k == !!k, !mutual_only | mutual)
  tibble(x = mg$UMAP1[e$from], y = mg$UMAP2[e$from], xend = mg$UMAP1[e$to], yend = mg$UMAP2[e$to])
}
graph_fig <- function(k, mutual_only, title) {
  iso <- filter(isolated, k == !!k)$cell
  p <- ggplot() +
    geom_segment(data = seg(k, mutual_only), aes(x, y, xend = xend, yend = yend),
                 colour = "grey40", linewidth = 0.15, alpha = 0.35) +
    geom_point(data = mg, aes(UMAP1, UMAP2, colour = supertype), size = 0.7) +
    scale_colour_manual(values = SUPERTYPE_COLORS) + coord_equal() +
    guides(colour = guide_legend(override.aes = list(size = 3))) +
    labs(title = title, colour = NULL) + theme_map
  if (mutual_only) p <- p + geom_point(data = mg[iso, ], aes(UMAP1, UMAP2), shape = 21, size = 2.5,
                                        colour = "black", stroke = 0.8)
  p
}
save_fig(graph_fig(15, FALSE, "k = 15 nearest neighbors (from 20 PCs)"), "graph_k15.png", w = 8.5)
save_fig(graph_fig(5, TRUE, "k = 5, mutual edges only (circled: no mutual neighbor)"), "graph_k5_mutual.png", w = 8.5)
save_fig(ggplot(acc, aes(k, accuracy)) + geom_line(colour = "#0072B2", linewidth = 1) +
           geom_point(size = 3, colour = "#0072B2") + scale_x_log10(breaks = K_GRID) +
           coord_cartesian(ylim = c(85, 100)) +
           labs(x = "k (log scale)", y = "% of held-out nuclei labeled correctly",
                title = "20 unseen donors: accuracy vs. k") + theme_slide,
         "accuracy_by_k.png")
short <- function(x) sub("-SEAAD", "", sub("Micro-PVM_", "", x))
conf_mat <- pred |> count(true, predicted) |> complete(true, predicted, fill = list(n = 0)) |>
  group_by(true) |> mutate(pct = 100 * n / sum(n)) |> ungroup()
save_fig(ggplot(conf_mat, aes(short(predicted), short(true), fill = pct)) + geom_tile(colour = "white") +
           geom_text(aes(label = ifelse(n > 0, n, "")), size = 5) +
           scale_fill_gradient(low = "white", high = "#0072B2", limits = c(0, 100)) +
           labs(x = "Predicted (Micro-PVM_…)", y = "True (Micro-PVM_…)", fill = "% of row",
                title = "Who gets mistaken for whom (k = 15)") + theme_slide,
         "confusion_k15.png", w = 7.5)
save_fig(ggplot() + geom_point(data = mg, aes(UMAP1, UMAP2), colour = "grey88", size = 0.7) +
           geom_point(data = arrange(pred, desc(confidence)), aes(UMAP1, UMAP2, colour = confidence), size = 1.4) +
           scale_colour_viridis_c(option = "magma", direction = -1, limits = c(0.3, 1)) + coord_equal() +
           labs(title = "Held-out nuclei: how much do the neighbors agree?", colour = "Vote\nshare") + theme_map,
         "confidence_umap.png", w = 8.5)
save_fig(ggplot(pivot_longer(mixing, -k), aes(factor(k), value, fill = name)) +
           geom_col(position = "dodge") +
           scale_fill_manual(values = c(same_donor_pct = "#D55E00", chance_pct = "#999999"),
                             labels = c(same_donor_pct = "Observed", chance_pct = "Expected by chance")) +
           labs(x = "k", y = "% of same-supertype neighbors\nfrom the same donor", fill = NULL,
                title = "The graph remembers the donor") + theme_slide + theme(legend.position = "top"),
         "donor_mixing.png")
message("done: ", out, " and ", img)
