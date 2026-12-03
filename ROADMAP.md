# CREiGS TA modules: revamp roadmap

Status as of 2026-12-03: **Weeks 1 and 2 built and published** (see the progress list at the end).
Background is in `CLAUDE.md`.

## 1. New repo and framework

- Create one new repo (working name `creigs-ta`). It replaces both `creigs_ta_2023` and `creigs_2023_dream`, which stay archived as references.
- **Quarto website published to GitHub Pages.** It gives students a single link per week with no zip downloads and no `setwd()`. The interactive plots are pre-rendered into the page, so students can explore them without installing R.
- Proposed structure:
  ```
  _quarto.yml           # site config, one nav entry per week
  index.qmd             # course landing / how to use these pages
  setup.qmd             # one-time R + package install guide (replaces "download zip")
  weeks/01-pca/         # page.qmd (explore), worksheet.qmd (assignment), solutions.qmd, data/
  weeks/02-umap/ ...
  data-raw/             # scripts that REGENERATE data from public sources (provenance)
  R/                    # shared helpers (e.g. plotting theme, pca_plot())
  renv.lock             # pinned package versions
  ```
- Each week follows the same pattern: **explore page** (story plus interactive figures, no coding needed), **worksheet** (a supplemental coding assignment with `here::here()` paths), and **solutions** (rendered after the session).

## 2. Weeks 1–2 (PCA → UMAP): first deliverable

### Slides
Reuse `../legacy/slides/PCA_workshop_creigs.pptx` mostly unchanged. Small edits:
- Point the "Activity" slides (15–19) at the new site URL / QR code.
- Fix the typo "Principle components" (slides 4–5).
- Decide how to frame the "unknown" (see the open question below).

### Kennewick PCA code update
Fixes to the legacy Rmd:
- Remove `setwd()` and use project-relative paths.
- Rename the columns to `PC1/PC2/PC3` and read the variance explained from the loading file instead of the column names. Show one decimal place, so PC3 stops displaying "0%".
- Replace the three copy-pasted ggplots with one function, or a faceted pairs plot.
- Keep the answer key (`*_noanon`) out of the student-facing data.

### Beginner-friendly plotly
- Hover tooltips showing sample ID, population code and full description, e.g. "Puerto Rican in Puerto Rico".
- The UNKNOWN sample drawn as a large, distinctly coloured diamond, always on top.
- A dropdown or buttons to highlight one super-population, which replaces the instruction "double-click the legend". Also "reset view" and preset camera angles.
- A plain-language "how to use this plot" callout: rotate, zoom, hide groups.
- A guess-the-ancestry checkpoint. It reveals the answer, then drills down from super-population to population.

### Extension ideas (beyond lecture content)
- **Week 1: PCA on genotypes vs on expression.** Compare what a PC "means" in each case (ancestry clines vs cell-type programs). Also cover how PCA can mislead (Elhaik 2022, which the slides already cite) and the effect of sample-size imbalance between populations. Assignment: drop or downsample one super-population and watch the PCs shift.
- **Week 2 (superseded 2026-12-03, see decision 6):** UMAP on the same 1000 Genomes data (cf. Diaz-Papkovich et al. 2019, *PLoS Genet*). This bridges the Kennewick story to UMAP: where does the unknown land, how do n_neighbors/min_dist change clusters, and which distances can be trusted? Pair it with the "specious art" critique of UMAP in single-cell work (Chari & Pachter 2023). Assignment: run `uwot::umap` on the top PCs and vary the parameters.
- **Data prerequisite:** the legacy CSV holds only 3 precomputed PCs from an unknown pipeline, which is too few for UMAP. Add a `data-raw/` script that recomputes about 20 PCs from public 1000 Genomes phase 3 genotypes (LD-pruned SNPs, plink2) and saves a small CSV. That also gives the data proper provenance.

## 3. Weeks 3–11: salvage map from legacy material

| Weeks | Reusable legacy material | Gap / idea |
|---|---|---|
| 3–5 KNN, Louvain/Leiden, integration | none | New. Idea: build a KNN graph on the 1000 Genomes PCs, then cluster with Leiden, and ask whether the clusters match population labels. Treat batch as "ancestry" to motivate integration. |
| 6–8 stats, GLMs, MAST | stat-gen and biostats decks (linear regression, p-values); R crash course; dream/variancePartition tutorial and LMM deck | Update dream for pseudobulk scRNA DE (mixed models as an extension beyond MAST). Recycle the crash-course regression exercises as a warm-up. |
| 9–11 public data / careers | none | New. Pull a Tabula Sapiens / CELLxGENE subset, then do a guided re-analysis mini-project. |

The R crash course (`../legacy/repos/creigs_ta_2023/crash-course`, and see the note in `../legacy/README.md` about the two versions) can become a **week 0 / setup** page.

## 4. Decisions (2026-12-01)

1. Repo name: `creigs-ta-workshops`. The site URL assumed on the slides is `chrisporras.github.io/creigs-ta-workshops`. Published with `quarto publish gh-pages`.
2. Keep HG01073 (PUR) as the stand-in UNKNOWN. It is an example, not Kennewick Man's genome, and the pages say so.
3. Interactivity: pre-rendered plotly only. No webR.
4. Slides: the TA's Google Slides deck is the real copy. (2026-12-03: the whole `slides/` folder is gitignored and kept locally.) Edits are delivered as a `.pptx` that can be imported, plus `CHANGES.md` with text that can be pasted.
5. (2026-12-03) Week 2 has its own short deck (`slides/02-umap/`), about 20 minutes.
6. (2026-12-03) Week 2 is about **UMAP on scRNA-seq**, not 1000 Genomes. The case study is our microglia plasticity preprint. The data is a public SEA-AD (DLPFC) subset, because PsychAD is controlled access. The worksheet uses `prcomp` + `uwot`, like the lecture, not Seurat.

## 5. Suggested order of work

1. Scaffold the new repo: Quarto site, `renv`, and a GitHub Pages workflow.
2. Port the Kennewick data and code into `weeks/01-pca/`, applying the fixes and the beginner plotly features.
3. Write the `data-raw/` 1000 Genomes PC script, then build the week 2 UMAP page on top of it.
4. Port the crash course into `setup`/week 0.
5. Draft weeks 3–5 next. They are the largest gap.

## Progress

- [x] Repo scaffold: Quarto site, `.Rproj`, `here`-based paths, `freeze: auto`
- [x] Week 1 slides: `slides/01-pca/PCA_and_Ancestry.pptx` and `CHANGES.md`
- [x] Week 1 explorer: `weeks/01-pca/index.qmd`, built on the `R/pca_plots.R` helpers
- [x] Week 1 worksheet and solutions (solutions are behind spoiler folds and linked only from the end of the worksheet)
- [x] Pushed to GitHub and published on Pages (2026-12-01): https://chrisporras.github.io/creigs-ta-workshops/
- [ ] Scan the slide QR code with a phone and try the plots on mobile
- [ ] Check the slides by eye in Google Slides
- [x] Legacy material moved to `../legacy/` (local workspace only; nothing deleted, indexed in `../legacy/README.md`)
- [x] Week 2 plan: `weeks/02-umap/PLAN.md`
- [x] Week 2 data: `data-raw/02-seaad_subset.{py,R}` (SEA-AD subset, 2026-12-03)
- [x] Week 2 explorer, worksheet, solutions (`weeks/02-umap/`) and deck (`slides/02-umap/`)
- [x] Week 2 pushed and published (2026-12-03); worksheet verified against the live GitHub URLs
- [ ] Week 2: check the deck by eye in Google Slides and test the QR code on a phone
- [ ] ~~`data-raw/` script for 1000 Genomes PCs~~ (dropped with the week 2 change; optional for a later week)
