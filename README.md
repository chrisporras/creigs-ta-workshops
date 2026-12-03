# CREiGS TA Workshops

Weekly TA sessions for the CREiGS 11-week online course (computational genomics / single-cell RNA-seq), by Chris Porras.

**Website:** https://chrisporras.github.io/creigs-ta-workshops/

| Weeks | Topic | Materials |
|---|---|---|
| 1 | PCA | [Explorer](weeks/01-pca/index.qmd) · [Worksheet](weeks/01-pca/worksheet.qmd) |
| 2 | UMAP | [Explorer](weeks/02-umap/index.qmd) · [Worksheet](weeks/02-umap/worksheet.qmd) |

## Building the site

Requires R (`tidyverse`, `plotly`, `here`, `uwot`) and [Quarto](https://quarto.org).

```sh
quarto preview                 # live local preview
quarto render                  # build into _site/
quarto publish gh-pages        # build and publish to GitHub Pages
```

Slide decks are shared through Google Slides and kept out of this repo.

Replaces the 2023 repos `creigs_ta_2023` and `creigs_2023_dream`.
