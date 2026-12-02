# Shared helpers for the week 1 PCA / ancestry pages.
# Sourced by weeks/01-pca/*.qmd via source(here::here("R/pca_plots.R")).

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(plotly)
})

# Okabe-Ito colours (colour-blind safe), fixed per super-population across every plot.
SUPERPOP_COLORS <- c(AFR = "#E69F00", AMR = "#CC79A7", EAS = "#009E73",
                     EUR = "#0072B2", SAS = "#D55E00")
SUPERPOP_ORDER  <- names(SUPERPOP_COLORS)
UNKNOWN_STYLE   <- list(color = "black", size = 9, symbol = "diamond",
                        line = list(color = "white", width = 1.5))

load_pca_data <- function(dir = here::here("weeks/01-pca/data")) {
  superpops <- read_csv(file.path(dir, "superpopulations.csv"), show_col_types = FALSE)
  pcs <- read_csv(file.path(dir, "pca_1kg.csv"), show_col_types = FALSE) |>
    left_join(superpops, by = "Super_Population") |>
    mutate(hover = if_else(
      Super_Population == "UNKNOWN",
      "<b>THE UNKNOWN</b><br>Who is this most similar to?",
      sprintf("<b>%s</b><br>Population: %s<br>Super-population: %s (%s)<br>Sample: %s",
              Population_Description, Population,
              Super_Population_Description, Super_Population, Sample_ID)))
  ve <- read_csv(file.path(dir, "variance_explained.csv"), show_col_types = FALSE)
  list(pcs = pcs, ve = setNames(ve$variance_explained, ve$PC), superpops = superpops)
}

# "PC1 (3.0% of variance)": one decimal so PC3 (0.35%) is not shown as 0%.
pc_label <- function(pc, ve) sprintf("%s (%.1f%% of variance)", pc, 100 * ve[[pc]])

add_group_traces <- function(p, d, superpops, three_d, opacity) {
  for (sp in SUPERPOP_ORDER) {
    g <- filter(d, Super_Population == sp)
    name <- sprintf("%s: %s", sp, superpops$Super_Population_Description[superpops$Super_Population == sp])
    args <- list(p, data = g, x = ~PC1, y = ~PC2, name = name, text = ~hover,
                 hoverinfo = "text", marker = list(color = SUPERPOP_COLORS[[sp]], size = if (three_d) 3 else 6,
                                                   opacity = opacity))
    if (three_d) args <- c(args, list(z = ~PC3, type = "scatter3d", mode = "markers"))
    else         args <- c(args, list(type = "scattergl", mode = "markers"))
    p <- do.call(add_trace, args)
  }
  p
}

add_unknown_trace <- function(p, d, three_d) {
  u <- filter(d, Super_Population == "UNKNOWN")
  marker <- UNKNOWN_STYLE
  if (three_d) { marker$size <- 7; marker$line <- NULL }
  else marker$size <- 14
  args <- list(p, data = u, x = ~PC1, y = ~PC2, name = "UNKNOWN", text = ~hover,
               hoverinfo = "text", marker = marker)
  if (three_d) args <- c(args, list(z = ~PC3, type = "scatter3d", mode = "markers"))
  else         args <- c(args, list(type = "scatter", mode = "markers"))
  do.call(add_trace, args)
}

# Dropdown that fades every super-population except one (replaces "double-click the legend").
highlight_menu <- function(opacity, y = 1.12) {
  n <- length(SUPERPOP_ORDER)
  btn <- function(label, op) list(method = "restyle", label = label,
                                  args = list(list(marker.opacity = as.list(c(op, 1)))))
  buttons <- c(list(btn("Show all groups", rep(opacity, n))),
               lapply(SUPERPOP_ORDER, function(sp)
                 btn(paste("Highlight", sp), ifelse(SUPERPOP_ORDER == sp, 0.9, 0.04))))
  list(type = "dropdown", x = 0, y = y, xanchor = "left", yanchor = "top",
       buttons = buttons, showactive = TRUE)
}

plot_pca_2d <- function(dat, x = "PC1", y = "PC2") {
  d <- dat$pcs
  d$PC1 <- d[[x]]; d$PC2 <- d[[y]]        # traces always read PC1/PC2 columns
  opacity <- 0.45
  plot_ly() |>
    add_group_traces(d, dat$superpops, three_d = FALSE, opacity = opacity) |>
    add_unknown_trace(d, three_d = FALSE) |>
    layout(xaxis = list(title = pc_label(x, dat$ve), zeroline = FALSE),
           yaxis = list(title = pc_label(y, dat$ve), zeroline = FALSE),
           legend = list(title = list(text = "<b>Super-population</b>")),
           updatemenus = list(highlight_menu(opacity)),
           margin = list(t = 60)) |>
    config(displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d"))
}

plot_pca_3d <- function(dat) {
  opacity <- 0.5
  cam <- function(label, eye, up = list(x = 0, y = 0, z = 1))
    list(method = "relayout", label = label,
         args = list(list(scene.camera = list(eye = eye, up = up, center = list(x = 0, y = 0, z = 0)))))
  views <- list(type = "buttons", direction = "right", x = 1, y = 1.12, xanchor = "right", yanchor = "top",
                showactive = FALSE, buttons = list(
                  cam("3D view",   list(x = 1.6, y = 1.6, z = 0.9)),
                  cam("PC1 × PC2", list(x = 0, y = 0, z = 2.5), up = list(x = 0, y = 1, z = 0)),
                  cam("PC1 × PC3", list(x = 0, y = -2.5, z = 0)),
                  cam("PC2 × PC3", list(x = 2.5, y = 0, z = 0))))
  plot_ly() |>
    add_group_traces(dat$pcs, dat$superpops, three_d = TRUE, opacity = opacity) |>
    add_unknown_trace(dat$pcs, three_d = TRUE) |>
    layout(scene = list(xaxis = list(title = pc_label("PC1", dat$ve)),
                        yaxis = list(title = pc_label("PC2", dat$ve)),
                        zaxis = list(title = pc_label("PC3", dat$ve)),
                        camera = list(eye = list(x = 1.6, y = 1.6, z = 0.9))),
           legend = list(title = list(text = "<b>Super-population</b>")),
           updatemenus = list(highlight_menu(opacity), views),
           margin = list(t = 60, l = 0, r = 0, b = 0)) |>
    config(displaylogo = FALSE)
}

# Pick a super-population from the dropdown: its populations get their own colours,
# everything else turns grey. Used after the reveal to go from super-population to population.
plot_pca_drilldown <- function(dat, start = "EUR") {
  d <- dat$pcs
  pop_palette <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d")
  p <- plot_ly()
  owner <- character()   # which super-population "owns" each trace; "grey:<sp>" for background
  for (sp in SUPERPOP_ORDER) {
    pops <- d |> filter(Super_Population == sp) |> distinct(Population, Population_Description) |> arrange(Population)
    for (i in seq_len(nrow(pops))) {
      g <- filter(d, Population == pops$Population[i])
      p <- add_trace(p, data = g, x = ~PC1, y = ~PC2, z = ~PC3, type = "scatter3d", mode = "markers",
                     name = sprintf("%s: %s", pops$Population[i], pops$Population_Description[i]),
                     text = ~hover, hoverinfo = "text", visible = sp == start,
                     marker = list(size = 3.5, color = pop_palette[i], opacity = 0.85))
      owner <- c(owner, sp)
    }
  }
  for (sp in SUPERPOP_ORDER) {
    g <- filter(d, Super_Population == sp)
    p <- add_trace(p, data = g, x = ~PC1, y = ~PC2, z = ~PC3, type = "scatter3d", mode = "markers",
                   name = paste("other:", sp), showlegend = FALSE, text = ~hover, hoverinfo = "text",
                   visible = sp != start, marker = list(size = 2, color = "#bbbbbb", opacity = 0.25))
    owner <- c(owner, paste0("grey:", sp))
  }
  p <- add_unknown_trace(p, d, three_d = TRUE); owner <- c(owner, "unknown")
  vis_for <- function(sp) as.list(owner == sp | (startsWith(owner, "grey:") & owner != paste0("grey:", sp)) | owner == "unknown")
  buttons <- lapply(SUPERPOP_ORDER, function(sp) list(
    method = "restyle", label = paste("Populations in", sp), args = list(list(visible = vis_for(sp)))))
  p |>
    layout(scene = list(xaxis = list(title = pc_label("PC1", dat$ve)),
                        yaxis = list(title = pc_label("PC2", dat$ve)),
                        zaxis = list(title = pc_label("PC3", dat$ve)),
                        camera = list(eye = list(x = 1.6, y = 1.6, z = 0.9))),
           legend = list(title = list(text = "<b>Population</b>")),
           updatemenus = list(list(type = "dropdown", x = 0, y = 1.12, xanchor = "left", yanchor = "top",
                                   active = match(start, SUPERPOP_ORDER) - 1, buttons = buttons)),
           margin = list(t = 60, l = 0, r = 0, b = 0)) |>
    config(displaylogo = FALSE)
}
