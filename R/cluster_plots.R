# Shared helpers for the week 4 clustering pages.
# Sourced by weeks/04-louvain-leiden/*.qmd via source(here::here("R/cluster_plots.R")).
# Data: weeks/04-louvain-leiden/data/ (written by data-raw/04-clustering.R) plus the week 2 brain map.

source(here::here("R/umap_plots.R"))   # SUBCLASS_COLORS, ADNC_COLORS, plotly_defaults(), load_umap_data()

SEX_COLORS <- c(female = "#0072B2", male = "#E69F00")

load_cluster_data <- function(dir = here::here("weeks/04-louvain-leiden/data")) {
  rd <- function(f) read_csv(file.path(dir, f), show_col_types = FALSE)
  list(clusters = rd("clusters.csv"), summary = rd("summary.csv"), drivers = rd("split_drivers.csv"),
       markers = rd("markers.csv"), sex_genes = rd("sex_genes.csv")$gene, control = rd("control.csv"),
       shuffled = rd("shuffled_umap.csv"), robust = rd("robustness.csv"))
}

# Cluster names are "<cell type>" or "<cell type> a/b/c/d". Each cell type keeps its color; its pieces get shades.
cluster_type <- function(x) sub(" [a-z]$", "", x)
mix_color <- function(hex, with, amount) {
  m <- (1 - amount) * col2rgb(hex) + amount * col2rgb(with)
  rgb(m[1], m[2], m[3], maxColorValue = 255)
}
cluster_color <- function(x) {
  base <- SUBCLASS_COLORS[[cluster_type(x)]]
  piece <- if (grepl(" [a-z]$", x)) sub(".* ", "", x) else "a"
  switch(piece, a = base, b = mix_color(base, "black", 0.5), c = mix_color(base, "white", 0.5),
         mix_color(base, "black", 0.75))
}

# Drop plotly's copy of the inputs after building, which halves the page size.
slim <- function(p) { p <- plotly_build(p); p$x$attrs <- NULL; p }

# Steps 1-2: one map whose buttons recolor and relabel it. `views` is a named list: button label -> vector of names.
# Cluster names are annotations (drawn above the points), placed just above each cluster; the buttons swap them.
plot_cluster_map <- function(d, views, start = 1) {
  cols <- lapply(views, function(v) unname(sapply(unique(v), cluster_color)[v]))
  labels <- lapply(views, function(v) {
    l <- d |> group_by(name = v) |>
      summarise(x = round(median(UMAP1), 2), y = round(quantile(UMAP2, 0.95), 2), .groups = "drop")
    lapply(seq_len(nrow(l)), function(i) list(x = l$x[i], y = l$y[i], text = paste0("<b>", l$name[i], "</b>"),
      showarrow = FALSE, yanchor = "bottom", yshift = 3, font = list(size = 11, color = "#111111"),
      bgcolor = "rgba(255,255,255,0.65)", borderpad = 0))
  })
  buttons <- lapply(seq_along(views), function(i) list(method = "update", label = names(views)[i], args = list(
    list(text = list(views[[i]]), marker.color = list(cols[[i]])), list(annotations = labels[[i]]))))
  plot_ly() |>
    add_trace(x = d$UMAP1, y = d$UMAP2, type = "scattergl", mode = "markers", text = views[[start]], customdata = d$hover,
              hovertemplate = "<b>Cluster: %{text}</b><br>%{customdata}<extra></extra>", showlegend = FALSE,
              marker = list(color = cols[[start]], size = 5, opacity = 0.75)) |>
    layout(xaxis = list(title = "UMAP1", zeroline = FALSE), yaxis = list(title = "UMAP2", zeroline = FALSE),
           annotations = labels[[start]],
           updatemenus = list(list(type = "buttons", direction = "right", x = 0, y = 1.13, xanchor = "left",
                                   yanchor = "top", showactive = TRUE, active = start - 1, buttons = buttons)),
           margin = list(t = 60)) |>
    plotly_defaults() |>
    slim()
}

# Step 2: how many clusters each cell type is split into (pieces with at least 15 nuclei), by resolution.
count_pieces <- function(d, views, min_n = 15) {
  bind_rows(lapply(names(views), function(v)
    tibble(view = v, subclass = d$subclass, cluster = views[[v]]) |>
      count(view, subclass, cluster) |> filter(n >= min_n) |> count(view, subclass, name = "pieces")))
}
plot_pieces <- function(pieces, view_order) {
  ty <- rev(names(SUBCLASS_COLORS))
  m <- sapply(view_order, function(v) { p <- pieces[pieces$view == v, ]; p$pieces[match(ty, p$subclass)] })
  plot_ly(x = view_order, y = ty, z = m, type = "heatmap", colors = c("#F2F2F2", "#56B4E9"), zmin = 1, zmax = 4,
          showscale = FALSE, hovertemplate = "%{y}, resolution %{x}: %{z} cluster(s)<extra></extra>") |>
    # positions are 0-based category indexes, because a label like "0.1" would be read as a number
    add_annotations(x = rep(seq_along(view_order) - 1, each = length(ty)), y = rep(ty, times = length(view_order)), text = as.vector(m),
                    showarrow = FALSE) |>
    layout(xaxis = list(title = "Leiden resolution", type = "category"), yaxis = list(title = ""),
           margin = list(l = 120)) |>
    plotly_defaults()
}

# Step 3: what are the two halves of a split cell type made of? Buttons switch the property.
plot_split_makeup <- function(d, cluster, props) {
  pal <- function(levels) setNames(c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9")[seq_along(levels)], levels)
  p <- plot_ly()
  owner <- c()
  for (pr in names(props)) {
    tab <- tibble(cluster = cluster, value = as.character(d[[props[[pr]]]])) |> count(cluster, value) |>
      group_by(cluster) |> mutate(pct = 100 * n / sum(n)) |> ungroup()
    lv <- if (pr == "AD pathology") names(ADNC_COLORS) else sort(unique(tab$value))
    cl <- if (pr == "AD pathology") ADNC_COLORS else if (pr == "Sex") SEX_COLORS else pal(lv)
    for (v in lv) {
      g <- tab[tab$value == v, ]
      p <- add_bars(p, y = g$cluster, x = g$pct, orientation = "h", name = v, marker = list(color = cl[[v]]),
                    text = g$n, textposition = "none", visible = pr == names(props)[1],
                    hovertemplate = paste0("%{y}: %{x:.0f}% ", v, " (%{text} nuclei)<extra></extra>"))
      owner <- c(owner, pr)
    }
  }
  buttons <- lapply(names(props), function(pr)
    list(method = "restyle", label = pr, args = list(list(visible = as.list(owner == pr)))))
  p |>
    layout(barmode = "stack", xaxis = list(title = "% of the cluster's nuclei", range = c(0, 100)),
           yaxis = list(title = "", autorange = "reversed"), showlegend = TRUE,
           updatemenus = list(list(type = "buttons", direction = "right", x = 0, y = 1.25, xanchor = "left",
                                   yanchor = "top", showactive = TRUE, buttons = buttons)),
           margin = list(t = 70, l = 110)) |>
    plotly_defaults()
}

# Step 4: dot plot. Size = % of nuclei with the gene detected, color = mean expression.
plot_dots <- function(m) {
  cl <- rev(unique(m$cluster)); ge <- unique(m$gene)
  plot_ly(x = factor(m$gene, ge), y = factor(m$cluster, cl), type = "scatter", mode = "markers",
          text = sprintf("<b>%s</b> in %s<br>detected in %d%% of nuclei<br>mean expression %.2f", m$gene, m$cluster,
                         as.integer(m$pct), m$mean), hoverinfo = "text",
          marker = list(size = 4 + m$pct / 4, color = m$mean, colorscale = list(c(0, "#E8E8E8"), c(1, "#0072B2")),
                        showscale = TRUE, colorbar = list(title = list(text = "Mean<br>expression")),
                        line = list(color = "#777777", width = 0.5))) |>
    layout(xaxis = list(title = "", categoryorder = "array", categoryarray = ge),
           yaxis = list(title = "", categoryorder = "array", categoryarray = cl), margin = list(l = 110)) |>
    plotly_defaults()
}

# Step 5: % female in every cluster, before and after removing the sex-linked genes.
female_by_cluster <- function(d, v) {
  tibble(cluster = v, sex = d$sex) |> group_by(cluster) |>
    summarise(n = n(), female = 100 * mean(sex == "female"), .groups = "drop") |>
    arrange(desc(match(cluster_type(cluster), names(SUBCLASS_COLORS))), desc(cluster))
}
plot_female <- function(d, views, start = 1) {
  overall <- 100 * mean(d$sex == "female")
  f <- lapply(views, function(v) female_by_cluster(d, v))
  p <- plot_ly()
  for (i in seq_along(f)) {
    g <- f[[i]]
    p <- add_trace(p, x = g$female, y = g$cluster, type = "scatter", mode = "markers", visible = i == start,
                   showlegend = FALSE, hoverinfo = "text",
                   text = sprintf("%s: %.0f%% of %d nuclei from female donors", g$cluster, g$female, g$n),
                   marker = list(size = 12, color = sapply(g$cluster, cluster_color),
                                 line = list(color = "#333333", width = 1)))
  }
  axis_for <- function(i) list(title = "", type = "category", categoryorder = "array", categoryarray = f[[i]]$cluster,
                               range = c(-0.7, nrow(f[[i]]) - 0.3), tickmode = "array", tickvals = f[[i]]$cluster)
  buttons <- lapply(seq_along(f), function(i) list(method = "update", label = names(views)[i], args = list(
    list(visible = as.list(seq_along(f) == i)), list(yaxis = axis_for(i)))))
  p |>
    layout(xaxis = list(title = "% of the cluster's nuclei that come from female donors", range = c(-4, 104)),
           yaxis = axis_for(start),
           shapes = list(list(type = "line", x0 = overall, x1 = overall, y0 = 0, y1 = 1, yref = "paper",
                              line = list(color = "#555555", dash = "dash"))),
           annotations = list(list(x = overall, y = 1, yref = "paper", yanchor = "bottom", showarrow = FALSE,
                                   text = sprintf("all nuclei: %.0f%%", overall))),
           updatemenus = list(list(type = "buttons", direction = "right", x = 0, y = 1.14, xanchor = "left",
                                   yanchor = "top", showactive = TRUE, active = start - 1, buttons = buttons)),
           margin = list(t = 80, l = 120)) |>
    plotly_defaults()
}

# Step 6: the shuffled data's map, colored by its Leiden clusters.
plot_shuffled <- function(s) {
  pal <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#999999", "#333333")
  p <- plot_ly()
  for (k in sort(unique(s$cluster))) {
    g <- s[s$cluster == k, ]
    p <- add_trace(p, x = g$UMAP1, y = g$UMAP2, type = "scattergl", mode = "markers", name = paste("Cluster", k),
                   hoverinfo = "name", marker = list(color = pal[[k]], size = 5, opacity = 0.75))
  }
  p |>
    layout(xaxis = list(title = "UMAP1", zeroline = FALSE), yaxis = list(title = "UMAP2", zeroline = FALSE),
           legend = list(itemsizing = "constant")) |>
    plotly_defaults() |>
    slim()
}
