# Week 4 slide figures, written to slides/04-louvain-leiden/img/ (gitignored; local only).
# Reads weeks/04-louvain-leiden/data/ and the week 2 map. data-raw/04-clustering.R sources this file at the end;
# it can also be run on its own from the repo root: Rscript data-raw/04-slide_figures.R
suppressPackageStartupMessages(library(ggplot2))
source(here::here("R/cluster_plots.R"))
img <- here::here("slides/04-louvain-leiden/img")
dir.create(img, showWarnings = FALSE, recursive = TRUE)

br <- load_umap_data("brain")
cd <- load_cluster_data()
cl <- cd$clusters
stopifnot(identical(cl$cell_id, br$cell_id))
save_fig <- function(p, file, w = 7, h = 5) ggsave(file.path(img, file), p, width = w, height = h, dpi = 200)
theme_slide <- theme_minimal(base_size = 16) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5), plot.background = element_rect(fill = "white", colour = NA))
theme_map <- theme_void(base_size = 16) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "none",
        plot.background = element_rect(fill = "white", colour = NA))

cluster_fig <- function(v, title, label_size = 4) {
  pal <- sapply(unique(v), cluster_color)
  lab <- br |> group_by(name = v) |> summarise(x = median(UMAP1), y = quantile(UMAP2, 0.97) + 0.4, .groups = "drop")
  ggplot(br, aes(UMAP1, UMAP2)) + geom_point(aes(colour = v), size = 0.7) +
    geom_text(data = lab, aes(x, y, label = name), vjust = 0, size = label_size, fontface = "bold", colour = "#111111") +
    scale_colour_manual(values = pal) + scale_x_continuous(expand = expansion(0.1)) +
    scale_y_continuous(expand = expansion(0.07)) + labs(title = title) + theme_map
}
save_fig(cluster_fig(cl$leiden_0.1, sprintf("Leiden, resolution 0.1: %d clusters", n_distinct(cl$leiden_0.1))), "map_res0.1.png")
save_fig(cluster_fig(cl$leiden_1, sprintf("Leiden, resolution 1: %d clusters", n_distinct(cl$leiden_1)), 3.2), "map_res1.png")

bar_fig <- function(type, prop, colors, title) {
  i <- grepl(paste0("^", type, " "), cl$leiden_1)
  ggplot(br[i, ], aes(y = factor(cl$leiden_1[i], rev(sort(unique(cl$leiden_1[i])))), fill = .data[[prop]])) +
    geom_bar(position = position_fill(reverse = TRUE), width = 0.7) + scale_fill_manual(values = colors) +
    scale_x_continuous(labels = scales::percent) + labs(x = "Share of the cluster's nuclei", y = NULL, fill = NULL, title = title) +
    theme_slide + theme(legend.position = "top")
}
save_fig(bar_fig("Chandelier", "sex", SEX_COLORS, "Chandelier clusters by donor sex"), "chandelier_sex.png", h = 4)

ge <- unique(cd$markers$gene)
save_fig(ggplot(cd$markers, aes(factor(gene, ge), factor(cluster, rev(unique(cluster))), size = pct, colour = mean)) +
           geom_point() + scale_colour_gradient(low = "#E8E8E8", high = "#0072B2") + scale_size(range = c(0.5, 9), limits = c(0, 100)) +
           labs(x = NULL, y = NULL, size = "% detected", colour = "Mean\nexpression", title = "What separates each pair?") +
           theme_slide + theme(axis.text.x = element_text(angle = 45, hjust = 1)), "dotplot.png", w = 8)

fem <- bind_rows("With sex genes" = female_by_cluster(br, cl$leiden_1), "Without sex genes" = female_by_cluster(br, cl$nosex_1), .id = "v")
all_names <- unique(fem$cluster)   # same order in both panels: by cell type, then a, b, c
all_names <- all_names[order(-match(cluster_type(all_names), names(SUBCLASS_COLORS)), -rank(all_names))]
fem$cluster <- factor(fem$cluster, all_names)
save_fig(ggplot(fem, aes(female, cluster, fill = cluster_type(as.character(cluster)))) +
           geom_vline(xintercept = 100 * mean(br$sex == "female"), linetype = 2, colour = "grey40") +
           geom_point(shape = 21, size = 3.5) + facet_wrap(~v, scales = "free_y") + scale_fill_manual(values = SUBCLASS_COLORS) +
           coord_cartesian(xlim = c(0, 100)) + labs(x = "% of the cluster's nuclei from female donors (dashed: all nuclei)", y = NULL) +
           theme_slide + theme(legend.position = "none", axis.text.y = element_text(size = 11), panel.spacing = unit(1.5, "lines")),
         "female_before_after.png", w = 11, h = 5.2)

pal <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#999999", "#333333")
save_fig(ggplot(cd$shuffled, aes(UMAP1, UMAP2, colour = factor(cluster))) + geom_point(size = 0.8) + scale_colour_manual(values = pal) +
           labs(title = sprintf("Every gene shuffled: still %d clusters", n_distinct(cd$shuffled$cluster))) + theme_map, "shuffled.png")
message("slide figures: ", img)
