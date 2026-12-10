# Shared helpers for the week 3 kNN / label-transfer pages.
# Sourced by weeks/03-knn/*.qmd via source(here::here("R/knn_plots.R")).
# Data: weeks/03-knn/data/ (written by data-raw/03-knn.R) plus the week 2 microglia map.

source(here::here("R/umap_plots.R"))   # SUPERTYPE_COLORS, plotly_defaults(), load_umap_data()

# Plain-language names for the six SEA-AD supertypes (from the week 2 marker-gene reveal).
SUPERTYPE_NAMES <- c("Micro-PVM_2" = "homeostatic microglia", "Micro-PVM_3-SEAAD" = "GPNMB-high microglia",
                     "Micro-PVM_2_1-SEAAD" = "proliferating microglia", "Micro-PVM_1" = "PVM",
                     "Micro-PVM_1_1-SEAAD" = "monocytes", "Micro-PVM_2_2-SEAAD" = "T cells")
st_label <- function(x) paste0(x, " (", SUPERTYPE_NAMES[x], ")")

load_knn_data <- function(dir = here::here("weeks/03-knn/data")) {
  rd <- function(f) read_csv(file.path(dir, f), show_col_types = FALSE)
  list(dist_hist = rd("distance_hist.csv"), dist_summary = rd("distance_summary.csv"),
       edges = rd("knn_edges.csv"), isolated = rd("mutual_isolated.csv"),
       unknown = rd("unknown_nuclei.csv"), acc = rd("accuracy_by_k.csv"),
       weighted = rd("weighted_vote.csv"), pred = rd("predictions_k15.csv"),
       mixing = rd("donor_mixing.csv"), heldout = rd("heldout_donors.csv"))
}

# Step 1: overlaid distance histograms.
plot_distance_hist <- function(h) {
  cols <- c("All ~2,000 genes" = "#999999", "20 PCs" = "#0072B2")
  p <- plot_ly()
  for (s in names(cols)) {
    g <- h[h$space == s, ]
    p <- add_bars(p, x = g$mid, y = g$density, name = s, marker = list(color = cols[[s]]), opacity = 0.6,
                  hovertemplate = paste0(s, "<br>distance ÷ average: %{x:.2f}<extra></extra>"))
  }
  p |>
    layout(barmode = "overlay", bargap = 0,
           xaxis = list(title = "Distance between two nuclei ÷ average distance", range = c(0, 1.6)),
           yaxis = list(title = "", showticklabels = FALSE),
           legend = list(orientation = "h", x = 0, y = 1.12)) |>
    plotly_defaults()
}

# Line segments for a set of edges, as one trace (NA breaks the line between segments).
edge_xy <- function(e, d) {
  n <- nrow(e)
  list(x = as.vector(rbind(d$UMAP1[e$from], d$UMAP1[e$to], NA)),
       y = as.vector(rbind(d$UMAP2[e$from], d$UMAP2[e$to], NA)))
}

# Drop plotly's copy of the inputs (attrs) after building: halves the page size for big traces.
slim <- function(p) { p <- plotly_build(p); p$x$attrs <- NULL; p }

# Step 2: the kNN graph on the week 2 microglia map. Trace order: 4 edge traces (k = 5 one-way, k = 5 mutual,
# k = 15 one-way, k = 15 mutual), 6 supertypes, 2 "isolated" overlays. Each mutual pair is drawn once and
# shared by the "all edges" and "mutual only" views; the buttons switch visibility.
plot_knn_graph <- function(d, edges, isolated) {
  edge_sets <- list(c(k = 5, mutual = 0), c(k = 5, mutual = 1), c(k = 15, mutual = 0), c(k = 15, mutual = 1))
  views <- list(list(k = 5, mutual = FALSE, label = "k = 5, all edges"),
                list(k = 5, mutual = TRUE, label = "k = 5, mutual only"),
                list(k = 15, mutual = FALSE, label = "k = 15, all edges"),
                list(k = 15, mutual = TRUE, label = "k = 15, mutual only"))
  start <- 3
  p <- plot_ly()
  for (es in edge_sets) {
    e <- edges[edges$k == es[["k"]] & edges$mutual == as.logical(es[["mutual"]]), ]
    xy <- edge_xy(e, d)
    p <- add_trace(p, x = round(xy$x, 2), y = round(xy$y, 2), type = "scattergl", mode = "lines",
                   line = list(color = "rgba(70,70,70,0.22)", width = 0.6), hoverinfo = "skip",
                   showlegend = FALSE, visible = es[["k"]] == views[[start]]$k)
  }
  levels <- intersect(names(SUPERTYPE_COLORS), unique(d$supertype))
  for (lv in levels) {
    g <- d[d$supertype == lv, ]
    p <- add_trace(p, x = g$UMAP1, y = g$UMAP2, type = "scattergl", mode = "markers", name = st_label(lv),
                   text = g$hover, hoverinfo = "text",
                   marker = list(color = SUPERTYPE_COLORS[[lv]], size = 5, opacity = 0.85))
  }
  for (k in c(5, 15)) {
    g <- d[isolated$cell[isolated$k == k], ]
    p <- add_trace(p, x = g$UMAP1, y = g$UMAP2, type = "scattergl", mode = "markers",
                   name = "No mutual neighbor", text = g$hover, hoverinfo = "text", visible = FALSE,
                   marker = list(color = "rgba(0,0,0,0)", size = 11, line = list(color = "black", width = 1.5)))
  }
  n_pts <- length(levels)
  vis <- function(v) {
    edge_vis <- sapply(edge_sets, function(es) es[["k"]] == v$k && (es[["mutual"]] == 1 || !v$mutual))
    c(edge_vis, rep(TRUE, n_pts), v$mutual & c(5, 15) == v$k)
  }
  buttons <- lapply(views, function(v)
    list(method = "restyle", label = v$label, args = list(list(visible = as.list(vis(v))))))
  p |>
    layout(xaxis = list(title = "UMAP1", zeroline = FALSE), yaxis = list(title = "UMAP2", zeroline = FALSE),
           legend = list(title = list(text = "<b>SEA-AD supertype</b>"), itemsizing = "constant"),
           updatemenus = list(list(type = "buttons", direction = "right", x = 0, y = 1.13, xanchor = "left",
                                   yanchor = "top", showactive = TRUE, active = start - 1, buttons = buttons)),
           margin = list(t = 60)) |>
    plotly_defaults() |>
    slim()
}

# Step 3: each unknown nucleus's 15 neighbors, as a stacked bar of votes.
plot_unknown_votes <- function(u) {
  p <- plot_ly()
  for (lv in intersect(names(SUPERTYPE_COLORS), unique(u$neighbor_label))) {
    g <- u[u$neighbor_label == lv, ]
    p <- add_bars(p, y = g$nucleus, x = g$votes, orientation = "h", name = st_label(lv),
                  marker = list(color = SUPERTYPE_COLORS[[lv]]),
                  hovertemplate = paste0("%{x} of 15 neighbors: ", st_label(lv), "<extra></extra>"))
  }
  p |>
    layout(barmode = "stack", xaxis = list(title = "Votes from the 15 nearest labeled neighbors", dtick = 3),
           yaxis = list(title = "", autorange = "reversed"),
           legend = list(title = list(text = "<b>Neighbor's label</b>"))) |>
    plotly_defaults()
}

# Step 4a: accuracy vs k on held-out donors.
plot_accuracy_k <- function(acc) {
  plot_ly(acc, x = ~k, y = ~accuracy, type = "scatter", mode = "lines+markers",
          line = list(color = "#0072B2"), marker = list(color = "#0072B2", size = 9),
          hovertemplate = "k = %{x}: %{y:.1f}% correct<extra></extra>") |>
    layout(xaxis = list(title = "k (number of neighbors, log scale)", type = "log", tickvals = acc$k),
           yaxis = list(title = "% of held-out nuclei labeled correctly", range = c(85, 100))) |>
    plotly_defaults()
}

# Step 4b: confusion matrix (rows = true supertype, % of row as color, counts as text).
plot_confusion <- function(pred) {
  lv <- names(SUPERTYPE_COLORS)
  tab <- table(factor(pred$true, lv), factor(pred$predicted, lv))
  pct <- round(100 * tab / rowSums(tab), 1)
  nm <- paste0(SUPERTYPE_NAMES[lv])
  plot_ly(x = nm, y = nm, z = unclass(pct), type = "heatmap", colors = c("#FFFFFF", "#0072B2"),
          zmin = 0, zmax = 100, text = unclass(tab),
          hovertemplate = "True: %{y}<br>Predicted: %{x}<br>%{text} nuclei (%{z:.0f}% of row)<extra></extra>",
          colorbar = list(title = list(text = "% of row"))) |>
    add_annotations(x = rep(nm, each = length(nm)), y = rep(nm, times = length(nm)),
                    text = ifelse(as.vector(t(tab)) > 0, as.vector(t(tab)), ""), showarrow = FALSE) |>
    layout(xaxis = list(title = "Predicted from neighbors"), yaxis = list(title = "True (SEA-AD label)", autorange = "reversed"),
           margin = list(l = 160)) |>
    plotly_defaults()
}

# Step 5: held-out nuclei on the map, colored by how much their neighbors agree.
plot_confidence <- function(d, pred) {
  pred <- pred[order(-pred$confidence), ]
  hover <- sprintf("<b>True:</b> %s<br><b>Predicted:</b> %s<br>%d of 15 neighbors agree (%.0f%%)",
                   st_label(pred$true), st_label(pred$predicted), round(15 * pred$confidence), 100 * pred$confidence)
  plot_ly() |>
    add_trace(x = d$UMAP1, y = d$UMAP2, type = "scattergl", mode = "markers", name = "Reference nuclei",
              marker = list(color = "#DDDDDD", size = 4), hoverinfo = "skip") |>
    add_trace(x = pred$UMAP1, y = pred$UMAP2, type = "scattergl", mode = "markers", name = "Held-out nuclei",
              text = hover, hoverinfo = "text",
              marker = list(color = pred$confidence, colorscale = "Viridis", reversescale = TRUE, cmin = 0.3, cmax = 1,
                            size = 7, showscale = TRUE, colorbar = list(title = list(text = "Vote share")))) |>
    layout(xaxis = list(title = "UMAP1", zeroline = FALSE), yaxis = list(title = "UMAP2", zeroline = FALSE),
           legend = list(orientation = "h", x = 0, y = 1.08)) |>
    plotly_defaults()
}

# Step 6: same-donor neighbors vs chance.
plot_donor_mixing <- function(m) {
  plot_ly(m, x = ~paste("k =", k)) |>
    add_bars(y = ~same_donor_pct, name = "Observed", marker = list(color = "#D55E00"),
             hovertemplate = "%{y:.1f}% from the same donor<extra></extra>") |>
    add_bars(y = ~chance_pct, name = "Expected by chance", marker = list(color = "#999999"),
             hovertemplate = "%{y:.1f}% expected<extra></extra>") |>
    layout(barmode = "group", xaxis = list(title = "", categoryorder = "array", categoryarray = paste("k =", m$k)),
           yaxis = list(title = "% of same-supertype neighbors from the same donor"),
           legend = list(orientation = "h", x = 0, y = 1.1)) |>
    plotly_defaults()
}
