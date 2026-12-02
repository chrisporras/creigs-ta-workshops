# CREiGS TA Workshops

Weekly TA sessions for the CREiGS 11-week online course (computational genomics / single-cell RNA-seq), by Chris Porras.

**Website:** https://chrisporras.github.io/creigs-ta-workshops/

| Weeks | Topic | Materials |
|---|---|---|
| 1–2 | PCA & UMAP | [Explorer](weeks/01-pca/index.qmd) · [Worksheet](weeks/01-pca/worksheet.qmd) · [Slides](slides/01-pca/) |

## Building the site

Requires R (`tidyverse`, `plotly`, `here`) and [Quarto](https://quarto.org).

```sh
quarto preview                 # live local preview
quarto render                  # build into _site/
quarto publish gh-pages        # build and publish to GitHub Pages
```

Replaces the 2023 repos `creigs_ta_2023` and `creigs_2023_dream`.
