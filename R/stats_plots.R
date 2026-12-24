# Shared helpers for the week 5 statistics pages.
# Sourced by weeks/05-basic-stats/*.qmd via source(here::here("R/stats_plots.R")).
# Data: weeks/05-basic-stats/data/ (written by data-raw/05-basic-stats.R).

source(here::here("R/umap_plots.R"))   # ADNC_COLORS, plotly_defaults(), dplyr/readr/plotly

CELL_COLOR <- "#D55E00"    # "by cell" results
DONOR_COLOR <- "#0072B2"   # "by donor" results
ADNC_LEVELS <- names(ADNC_COLORS)

# Donor table with the derived columns every page uses.
load_stats_data <- function(dir = here::here("weeks/05-basic-stats/data")) {
  rd <- function(f) read_csv(file.path(dir, f), show_col_types = FALSE)
  donors <- rd("donors.csv") |>
    mutate(share = n_gpnmb / n_microglia,
           AD = ifelse(ADNC %in% c("Intermediate", "High"), "AD", "No AD"),
           ADNC = factor(ADNC, ADNC_LEVELS),
           cognitive_status = factor(cognitive_status, c("No dementia", "Dementia")))
  list(donors = donors, fake = rd("fake_splits.csv"), pvalues = rd("pvalues.csv"))
}

# Compact p-values for prose: plain decimals down to 0.0001 ("0.0004"), then short scientific notation ("5e-70", "3e-6").
fmt_p <- function(p) ifelse(p >= 1e-4, formatC(signif(p, 2), format = "fg"), sub("e-0", "e-", sprintf("%.0e", p)))
pct <- function(x, d = 1) sprintf(paste0("%.", d, "f%%"), 100 * x)

# Step 1: one dot per donor, GPNMB-high share by AD pathology level.
plot_donor_shares <- function(d) {
  set.seed(1)
  x <- as.integer(d$ADNC) + runif(nrow(d), -0.18, 0.18)
  hover <- sprintf("<b>Donor %s</b><br>%s pathology, %s<br>%s of %s microglia are GPNMB-high (%s)",
                   d$donor_id, d$ADNC, tolower(d$cognitive_status), format(d$n_gpnmb, big.mark = ","),
                   format(d$n_microglia, big.mark = ","), pct(d$share))
  p <- plot_ly()
  for (i in seq_along(ADNC_LEVELS)) {
    g <- d$ADNC == ADNC_LEVELS[i]
    p <- p |>
      add_trace(x = rep(i, sum(g)), y = 100 * d$share[g], type = "box", boxpoints = FALSE, name = ADNC_LEVELS[i],
                fillcolor = "rgba(0,0,0,0)", line = list(color = "#777777"), hoverinfo = "skip", showlegend = FALSE) |>
      add_trace(x = x[g], y = 100 * d$share[g], type = "scatter", mode = "markers", name = ADNC_LEVELS[i],
                text = hover[g], hoverinfo = "text", showlegend = FALSE,
                marker = list(color = ADNC_COLORS[[i]], size = 9, line = list(color = "#333333", width = 0.7)))
  }
  p |>
    layout(xaxis = list(title = "AD pathology (ADNC)", tickvals = seq_along(ADNC_LEVELS),
                        ticktext = sprintf("%s<br>(%d donors)", ADNC_LEVELS, as.vector(table(d$ADNC))), zeroline = FALSE),
           yaxis = list(title = "GPNMB-high share of the donor's microglia (%)", rangemode = "tozero")) |>
    plotly_defaults()
}

# Step 3: % of genes "significant" for made-up groups, by cell vs. by donor, as nuclei per donor grow.
plot_fake_rates <- function(f) {
  lv <- c("2", "5", "10", "20", "all")
  lab <- c("at most 2", "at most 5", "at most 10", "at most 20", "all<br>(5 to 90)")
  f <- f |> mutate(x = match(per_donor, lv))
  m <- f |> group_by(x) |> summarise(cell = mean(pct_cell), donor = mean(pct_donor), .groups = "drop")
  set.seed(2)
  jit <- runif(nrow(f), -0.12, 0.12)
  p <- plot_ly()
  for (w in c("cell", "donor")) {
    col <- if (w == "cell") CELL_COLOR else DONOR_COLOR
    nm <- if (w == "cell") "Each nucleus counted once" else "One average per donor"
    y <- f[[paste0("pct_", w)]]
    p <- p |>
      add_trace(x = f$x + jit, y = y, type = "scatter", mode = "markers", legendgroup = w, showlegend = FALSE,
                marker = list(color = col, size = 6, opacity = 0.35),
                text = sprintf("Split %d: %.1f%% of genes", f$seed, y), hoverinfo = "text") |>
      add_trace(x = m$x, y = m[[w]], type = "scatter", mode = "lines+markers", name = nm, legendgroup = w,
                line = list(color = col, width = 3), marker = list(color = col, size = 10),
                text = sprintf("%s: average %.1f%% of genes", nm, m[[w]]), hoverinfo = "text")
  }
  p |>
    layout(xaxis = list(title = "Nuclei used from each donor", tickvals = 1:5, ticktext = lab, zeroline = FALSE),
           yaxis = list(title = "% of genes with p < 0.05", rangemode = "tozero"),
           shapes = list(list(type = "line", x0 = 0.6, x1 = 5.4, y0 = 5, y1 = 5,
                              line = list(color = "#555555", dash = "dash", width = 1.5))),
           annotations = list(list(x = 5.4, y = 5, text = "5%: what chance alone gives", showarrow = FALSE,
                                   xanchor = "right", yanchor = "bottom", font = list(size = 12, color = "#555555"))),
           legend = list(orientation = "h", x = 0, y = 1.12)) |>
    plotly_defaults()
}

# Step 4 and Step 5: estimates with 95% confidence intervals. `e` has columns label, est, lo, hi, color, hover.
plot_estimates <- function(e, xlab, zero = TRUE) {
  e$label <- factor(e$label, rev(e$label))
  p <- plot_ly(e, x = ~est, y = ~label, type = "scatter", mode = "markers", text = ~hover, hoverinfo = "text",
               marker = list(color = e$color, size = 13),
               error_x = list(type = "data", symmetric = FALSE, array = e$hi - e$est, arrayminus = e$est - e$lo,
                              color = "#333333", thickness = 2, width = 8))
  if (zero) p <- p |> layout(shapes = list(list(type = "line", x0 = 0, x1 = 0, yref = "paper", y0 = 0, y1 = 1,
                                                 line = list(color = "#999999", dash = "dash"))))
  p |>
    layout(xaxis = list(title = xlab, rangemode = "tozero", zeroline = FALSE), yaxis = list(title = ""),
           showlegend = FALSE, margin = list(l = 220)) |>
    plotly_defaults()
}

# Step 6: histogram of per-gene p-values for one made-up split. Buttons switch by cell / by donor.
plot_p_hist <- function(pv) {
  brks <- seq(0, 1, by = 0.05)
  flat <- nrow(pv) / (length(brks) - 1)
  hist_n <- function(p) as.vector(table(cut(p, brks, include.lowest = TRUE)))
  mids <- brks[-1] - 0.025
  p <- plot_ly()
  for (w in c("cell", "donor")) {
    n <- hist_n(pv[[paste0("p_", w)]])
    p <- p |> add_bars(x = mids, y = n, width = 0.045, name = w, visible = w == "cell",
                       marker = list(color = if (w == "cell") CELL_COLOR else DONOR_COLOR),
                       text = sprintf("p from %.2f to %.2f: %d genes", mids - 0.025, mids + 0.025, n),
                       hoverinfo = "text", textposition = "none")
  }
  buttons <- list(
    list(method = "restyle", label = "Each nucleus counted once", args = list(list(visible = list(TRUE, FALSE)))),
    list(method = "restyle", label = "One average per donor", args = list(list(visible = list(FALSE, TRUE)))))
  p |>
    layout(xaxis = list(title = "p-value", range = c(0, 1)), yaxis = list(title = "Number of genes"), showlegend = FALSE,
           shapes = list(list(type = "line", x0 = 0, x1 = 1, y0 = flat, y1 = flat,
                              line = list(color = "#555555", dash = "dash", width = 1.5))),
           annotations = list(list(x = 1, y = flat, text = "flat: nothing going on", showarrow = FALSE,
                                   xanchor = "right", yanchor = "bottom", font = list(size = 12, color = "#555555"))),
           updatemenus = list(list(type = "buttons", direction = "right", x = 0, y = 1.15, xanchor = "left",
                                   yanchor = "top", showactive = TRUE, buttons = buttons)),
           margin = list(t = 60)) |>
    plotly_defaults()
}
