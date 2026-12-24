# Week 5 slide figures, written to slides/05-basic-stats/img/ (gitignored; local only).
# Reads weeks/05-basic-stats/data/. data-raw/05-basic-stats.R sources this file at the end;
# it can also be run on its own from the repo root: Rscript data-raw/05-slide_figures.R
suppressPackageStartupMessages(library(ggplot2))
source(here::here("R/stats_plots.R"))
img <- here::here("slides/05-basic-stats/img")
dir.create(img, showWarnings = FALSE, recursive = TRUE)

sd5 <- load_stats_data()
d <- sd5$donors
ad <- d$AD == "AD"
save_fig <- function(p, file, w = 7, h = 5) ggsave(file.path(img, file), p, width = w, height = h, dpi = 200)
theme_slide <- theme_minimal(base_size = 16) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5), plot.background = element_rect(fill = "white", colour = NA),
        panel.grid.minor = element_blank())

# 1. One dot per donor
set.seed(1)
p <- ggplot(d, aes(ADNC, 100 * share)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, colour = "#777777") +
  geom_jitter(aes(fill = ADNC), width = 0.15, height = 0, shape = 21, size = 3, colour = "#333333") +
  scale_fill_manual(values = ADNC_COLORS, guide = "none") +
  labs(x = "AD pathology", y = "GPNMB-high share of microglia (%)", title = "Each dot is one donor (80)") + theme_slide
save_fig(p, "donor_shares.png")

# 2. Made-up groups
f <- sd5$fake |>
  mutate(x = factor(per_donor, c("2", "5", "10", "20", "all"), c("≤2", "≤5", "≤10", "≤20", "all"))) |>
  tidyr::pivot_longer(c(pct_cell, pct_donor), names_to = "way", values_to = "pct") |>
  mutate(way = c(pct_cell = "Each nucleus counted once", pct_donor = "One average per donor")[way])
m <- f |> group_by(x, way) |> summarise(pct = mean(pct), .groups = "drop")
p <- ggplot(f, aes(x, pct, colour = way)) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = "#555555") +
  geom_jitter(width = 0.12, height = 0, alpha = 0.35, size = 2) +
  geom_line(data = m, aes(group = way), linewidth = 1.3) + geom_point(data = m, size = 4) +
  scale_colour_manual(values = c("Each nucleus counted once" = CELL_COLOR, "One average per donor" = DONOR_COLOR)) +
  labs(x = "Nuclei used from each donor", y = "% of genes with p < 0.05", colour = NULL,
       title = "Made-up groups: nothing should differ", subtitle = "Dashed line: the 5% expected by chance") + theme_slide +
  theme(plot.subtitle = element_text(hjust = 0.5, colour = "#555555")) + theme(legend.position = "top")
save_fig(p, "fake_groups.png")

# 3. Effect with CI: by cell vs. by donor
cells <- rbind(c(sum(d$n_gpnmb[ad]), sum(d$n_microglia[ad])), c(sum(d$n_gpnmb[!ad]), sum(d$n_microglia[!ad])))
pc <- prop.test(cells[, 1], cells[, 2])
tr <- t.test(d$share[ad], d$share[!ad])
e <- tibble(label = factor(c("Each nucleus\n(41,187)", "One share per\ndonor (80)"), c("One share per\ndonor (80)", "Each nucleus\n(41,187)")),
            est = 100 * c(diff(rev(pc$estimate)), diff(rev(tr$estimate))),
            lo = 100 * c(pc$conf.int[1], tr$conf.int[1]), hi = 100 * c(pc$conf.int[2], tr$conf.int[2]))
p <- ggplot(e, aes(est, label, colour = label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#999999") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, linewidth = 1.2, orientation = "y") + geom_point(size = 5) +
  scale_colour_manual(values = c(DONOR_COLOR, CELL_COLOR), guide = "none") +
  scale_x_continuous(limits = c(0, 5)) +
  labs(x = "AD minus no AD (percentage points), 95% CI", y = NULL, title = "Same effect, honest uncertainty") + theme_slide
save_fig(p, "effect_ci.png", w = 9, h = 3.6)

# 4. Dementia, alone vs. adjusted
m1 <- lm(asin(sqrt(share)) ~ cognitive_status, data = d)
m2 <- lm(asin(sqrt(share)) ~ cognitive_status + ADNC + age_group + sex + APOE4, data = d)
k <- "cognitive_statusDementia"
e2 <- tibble(label = factor(c("Dementia alone", "Adjusted for pathology,\nage, sex, APOE4"),
                            c("Adjusted for pathology,\nage, sex, APOE4", "Dementia alone")),
             est = c(coef(m1)[k], coef(m2)[k]), lo = c(confint(m1)[k, 1], confint(m2)[k, 1]),
             hi = c(confint(m1)[k, 2], confint(m2)[k, 2]),
             p = c(coef(summary(m1))[k, 4], coef(summary(m2))[k, 4]))
p <- ggplot(e2, aes(est, label, colour = label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#999999") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, linewidth = 1.2, orientation = "y") + geom_point(size = 5) +
  geom_text(aes(label = paste("p =", fmt_p(p))), vjust = -1.2, size = 4.5, show.legend = FALSE) +
  scale_colour_manual(values = c(DONOR_COLOR, "#777777"), guide = "none") +
  labs(x = "Effect of dementia (transformed share), 95% CI", y = NULL, title = "Dementia, before and after adjusting") +
  theme_slide
save_fig(p, "dementia_adjusted.png", w = 9, h = 3.6)

# 5. p-value histograms for one made-up split (backup)
pv <- sd5$pvalues |>
  tidyr::pivot_longer(c(p_cell, p_donor), names_to = "way", values_to = "p") |>
  mutate(way = c(p_cell = "Each nucleus counted once", p_donor = "One average per donor")[way])
p <- ggplot(pv, aes(p, fill = way)) + geom_histogram(breaks = seq(0, 1, 0.05), colour = "white") +
  geom_hline(yintercept = nrow(sd5$pvalues) / 20, linetype = "dashed", colour = "#555555") +
  facet_wrap(~way) + scale_fill_manual(values = c(CELL_COLOR, DONOR_COLOR), guide = "none") +
  labs(x = "p-value", y = "Number of genes", title = "714 genes, made-up groups") + theme_slide
save_fig(p, "p_histograms.png", w = 9, h = 4)

message("slide figures written to ", img)
