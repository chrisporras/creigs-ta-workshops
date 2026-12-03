# Shared helpers for the week 2 UMAP / brain-cell pages.
# Sourced by weeks/02-umap/*.qmd via source(here::here("R/umap_plots.R")).
# Data: weeks/02-umap/data/, written by data-raw/02-seaad_subset.{py,R}.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(plotly)
})

# Fixed colours per brain subclass, grouped by family: excitatory neurons blue, inhibitory purple,
# oligodendrocyte lineage green, astrocytes orange, immune red, vascular brown/grey.
SUBCLASS_COLORS <- c("L5 ET" = "#0072B2", "L6b" = "#56B4E9", "Chandelier" = "#7B3294",
                     "Sst Chodl" = "#C2A5CF", "Oligodendrocyte" = "#009E73", "OPC" = "#8FD175",
                     "Astrocyte" = "#E69F00", "Microglia-PVM" = "#D55E00",
                     "Endothelial" = "#8C510A", "VLMC" = "#999999")
SUPERTYPE_COLORS <- c("Micro-PVM_2" = "#009E73", "Micro-PVM_3-SEAAD" = "#D55E00",
                      "Micro-PVM_2_1-SEAAD" = "#F0E442", "Micro-PVM_1" = "#E69F00",
                      "Micro-PVM_1_1-SEAAD" = "#56B4E9", "Micro-PVM_2_2-SEAAD" = "#CC79A7")
ADNC_COLORS <- c("Not AD" = "#999999", "Low" = "#F0E442", "Intermediate" = "#E69F00", "High" = "#D55E00")

# What each SEA-AD supertype looks like, judged ONLY from marker genes in our sample
# (see data-raw/02-seaad_subset.R output). Shown in reveal callouts, not on the maps.
SUPERTYPE_GUESS <- tribble(
  ~supertype,             ~looks_like,                                   ~markers,
  "Micro-PVM_2",          "Homeostatic microglia",                      "P2RY12, CX3CR1, CECR2",
  "Micro-PVM_3-SEAAD",    "GPNMB-high microglia (like our ADAM/GPNMB)", "GPNMB, MITF, PTPRG",
  "Micro-PVM_2_1-SEAAD",  "Proliferating microglia",                    "MKI67",
  "Micro-PVM_1",          "Perivascular macrophages (PVM)",             "CD163, F13A1",
  "Micro-PVM_1_1-SEAAD",  "Monocytes (not microglia)",                  "VCAN, FCN1, KYNU",
  "Micro-PVM_2_2-SEAAD",  "T cells (not microglia)",                    "CD247, THEMIS, BCL11B")

load_umap_data <- function(set = c("brain", "microglia"), dir = here::here("weeks/02-umap/data")) {
  set <- match.arg(set)
  d <- read_csv(file.path(dir, paste0("umap_", set, ".csv")), show_col_types = FALSE) |>
    mutate(ADNC = factor(ADNC, levels = names(ADNC_COLORS)),
           hover = sprintf("<b>%s</b><br>Supertype: %s<br>Donor: %s<br>AD neuropathology: %s · %s",
                           subclass, supertype, donor_id, ADNC, braak))
  ve <- read_csv(file.path(dir, paste0("variance_", set, ".csv")), show_col_types = FALSE)
  attr(d, "ve") <- setNames(ve$variance_pct, ve$PC)
  d
}

pc_label <- function(pc, ve) sprintf("%s (%.1f%% of variance)", pc, ve[[pc]])

plotly_defaults <- function(p) {
  config(p, displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d"))
}

# One trace per group (so the legend can hide groups). A button bar switches every trace
# between UMAP and PC1 x PC2 coordinates: restyle arrays are indexed by TRACE ORDER = levels.
plot_map <- function(d, group, colors, legend_title, toggle_pca = TRUE, size = 5) {
  levels <- intersect(names(colors), unique(as.character(d[[group]])))
  p <- plot_ly()
  for (lv in levels) {
    g <- d[as.character(d[[group]]) == lv, ]
    p <- add_trace(p, data = g, x = ~UMAP1, y = ~UMAP2, type = "scattergl", mode = "markers",
                   name = lv, text = ~hover, hoverinfo = "text",
                   marker = list(color = colors[[lv]], size = size, opacity = 0.7))
  }
  coords <- function(col) lapply(levels, function(lv) d[[col]][as.character(d[[group]]) == lv])
  ve <- attr(d, "ve")
  btn <- function(label, x, y, xt, yt) list(method = "update", label = label,
    args = list(list(x = coords(x), y = coords(y)),
                list(xaxis = list(title = xt, zeroline = FALSE), yaxis = list(title = yt, zeroline = FALSE))))
  menus <- if (toggle_pca) list(list(type = "buttons", direction = "right", x = 0, y = 1.13,
    xanchor = "left", yanchor = "top", showactive = TRUE, buttons = list(
      btn("UMAP", "UMAP1", "UMAP2", "UMAP1", "UMAP2"),
      btn("PC1 × PC2", "PC1", "PC2", pc_label("PC1", ve), pc_label("PC2", ve))))) else list()
  p |>
    layout(xaxis = list(title = "UMAP1", zeroline = FALSE), yaxis = list(title = "UMAP2", zeroline = FALSE),
           legend = list(title = list(text = paste0("<b>", legend_title, "</b>")), itemsizing = "constant"),
           updatemenus = menus, margin = list(t = 60)) |>
    plotly_defaults()
}

# Colour the map by one gene at a time (a "feature plot"). Only the colour array is restyled per gene
# (keeps the page small); the hover reads the colour value, so it always shows the selected gene.
plot_gene_map <- function(d, genes, start = genes[1]) {
  genes <- intersect(genes, names(d))
  buttons <- lapply(genes, function(g) list(method = "restyle", label = g,
    args = list(list(marker.color = list(round(d[[g]], 2)), marker.colorbar.title.text = g,
                     hovertemplate = paste0("%{text}<br><b>", g, "</b> = %{marker.color:.2f}<extra></extra>")))))
  plot_ly(x = d$UMAP1, y = d$UMAP2, text = d$hover, type = "scattergl", mode = "markers",
          hovertemplate = paste0("%{text}<br><b>", start, "</b> = %{marker.color:.2f}<extra></extra>"),
          marker = list(color = round(d[[start]], 2), colorscale = "Viridis", size = 5, opacity = 0.85,
                        showscale = TRUE, colorbar = list(title = list(text = start)))) |>
    layout(xaxis = list(title = "UMAP1", zeroline = FALSE), yaxis = list(title = "UMAP2", zeroline = FALSE),
           updatemenus = list(list(type = "dropdown", x = 0, y = 1.13, xanchor = "left", yanchor = "top",
                                   active = match(start, genes) - 1, buttons = buttons)),
           margin = list(t = 60)) |>
    plotly_defaults()
}

# Per-donor composition from ALL microglia/PVM nuclei (not the capped map sample):
# % of each donor's microglia/PVM nuclei in a supertype, by ADNC. One box trace per supertype,
# the dropdown shows one at a time.
donor_composition <- function(dir = here::here("weeks/02-umap/data")) {
  read_csv(file.path(dir, "microglia_supertype_counts.csv"), show_col_types = FALSE) |>
    complete(nesting(donor_id, ADNC, braak), supertype, fill = list(n_cells = 0)) |>
    group_by(donor_id) |>
    mutate(pct = 100 * n_cells / sum(n_cells), total = sum(n_cells)) |>
    ungroup() |>
    mutate(ADNC = factor(ADNC, levels = names(ADNC_COLORS)))
}

plot_composition <- function(comp, start = "Micro-PVM_3-SEAAD") {
  sts <- names(SUPERTYPE_COLORS)
  p <- plot_ly()
  for (st in sts) {
    g <- filter(comp, supertype == st)
    p <- add_trace(p, data = g, x = ~ADNC, y = ~pct, type = "box", boxpoints = "all", jitter = 0.4,
                   pointpos = 0, name = st, visible = st == start, showlegend = FALSE,
                   marker = list(color = SUPERTYPE_COLORS[[st]], size = 6), line = list(color = "#555555"),
                   fillcolor = "rgba(0,0,0,0)",
                   text = ~sprintf("Donor %s<br>%s: %d of %d nuclei (%.1f%%)", donor_id, st, n_cells, total, pct),
                   hoverinfo = "text")
  }
  buttons <- lapply(sts, function(st) list(method = "update", label = st,
    args = list(list(visible = as.list(sts == st)),
                list(yaxis = list(title = paste("% of donor's microglia/PVM in", st), rangemode = "tozero")))))
  p |>
    layout(xaxis = list(title = "AD neuropathologic change (ADNC)"),
           yaxis = list(title = paste("% of donor's microglia/PVM in", start), rangemode = "tozero"),
           updatemenus = list(list(type = "dropdown", x = 0, y = 1.13, xanchor = "left", yanchor = "top",
                                   active = match(start, sts) - 1, buttons = buttons)),
           margin = list(t = 60)) |>
    plotly_defaults()
}
