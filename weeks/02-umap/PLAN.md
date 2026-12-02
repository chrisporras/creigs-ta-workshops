# Week 2 plan: UMAP on the same 1000 Genomes data

Status: **plan only** (drafted 2026-12-01). This file isn't rendered on the site. The pages here should
follow the week 1 pattern: an explore page, a worksheet, solutions behind spoiler folds, and a short
deck that can be imported into Google Slides.

## The idea

Week 1 ended with "where does the UNKNOWN land, and which PCs do you need to see it?" Week 2 runs
**UMAP on the same 2,504 people** and asks *what UMAP keeps and what it distorts*. Lectures will teach
UMAP on cells. The TA session moves it to genomes (Diaz-Papkovich et al. 2019, *PLoS Genet*) and puts the
"specious art" critique (Chari & Pachter 2023, *PLoS Comput Biol*) up for discussion. It also sets up
week 3, because UMAP's first step is building a **KNN graph**.

Questions students should be able to answer by the end:
1. Which UMAP features can I trust (local neighbours) and which can't I (distances between clusters,
   cluster sizes, empty space)?
2. How do `n_neighbors`, `min_dist`, the number of input PCs, and the random seed change the picture?
3. Where do admixed people (AMR, including the UNKNOWN) end up? Bridges, their own clusters, or pulled
   into a neighbouring cluster?

## Deliverables

### 1. Data: `data-raw/02-1kg_pca.sh` + `data-raw/02-umap_grid.R`
The week 1 file has only 3 standardized PCs, so UMAP needs a fresh PCA.

- **Source:** 1000 Genomes phase 3 genotypes, restricted to the same 2,504 unrelated samples. The
  plink2 resources page offers a ready-made phase 3 `.pgen` set. **Check its URL and download size
  before starting.** The workspace has about 500 GB of disk, 6 CPUs and 62 GB of RAM, which is plenty.
- **Install** `plink2` (it is not in the container yet) and the `uwot` R package.
- **Pipeline:** keep autosomes and biallelic SNPs with MAF ≥ 5%, LD-prune
  (`--indep-pairwise 200 50 0.2`), run `--pca 20`, and save the eigenvectors and eigenvalues.
- **Sanity check against week 1:** PC1–3 should correlate with the legacy PCs at |r| > 0.95. Flip signs
  to match. HG01073 should land in the same place. Mask its ID exactly as week 1 does.
- **Precompute a UMAP grid**, so the page stays pre-rendered plotly with no R in the browser:
  `n_neighbors ∈ {5, 15, 50, 200}` × `min_dist ∈ {0.01, 0.3, 0.8}` on 20 PCs; input PCs `{3, 10, 20}`
  at the defaults; 3 seeds at the defaults. That's about 20 embeddings × 2,504 × 2 numbers, roughly a
  1–2 MB CSV.
- **Outputs** go in `weeks/02-umap/data/`: `pca20_1kg.csv`, `variance_explained.csv` and
  `umap_grid.csv` (long format: `setting, Sample_ID, UMAP1, UMAP2`).

### 2. Explore page `weeks/02-umap/index.qmd`
Reuse the `R/pca_plots.R` colours, hover text and UNKNOWN styling. The UMAP helpers go in a new
`R/umap_plots.R`.
1. **Same people, new map.** Show PCA (PC1 × PC2) next to UMAP, with the same colours and highlight
   dropdown.
2. **Parameter explorer.** One plotly figure with a slider for `n_neighbors` and buttons for
   `min_dist`, switching between the precomputed embeddings.
3. **What can you trust?** Show three seeds side by side (clusters move, neighbours don't). Colour UMAP
   by PC1 value to show which large-scale structure survives. Compare UMAP on 3 vs. 20 PCs.
4. **Where is the UNKNOWN now?** Add a reveal callout about admixed individuals in UMAP.
5. **Discuss.** Topics: the specious-art critique; in Seurat, clustering runs on the KNN graph and not
   on the UMAP (a lead-in to week 3); which figures in a paper should *never* be read off a UMAP.

### 3. Worksheet `weeks/02-umap/worksheet.qmd` (fill-in-the-blank, data loaded from GitHub raw URLs)
1. Run `uwot::umap()` on the 20 PCs with the defaults and plot it.
2. Change `n_neighbors` to 5 and to 200 and describe what changes.
3. **Measure it.** For each person, take their 15 nearest neighbours in PC space and compute the
   fraction that are still among their 15 nearest in the 2D map. Do this for UMAP and for a plain
   PC1 × PC2 plot. Which keeps local structure better? Base `dist()` is fine at n = 2,504.
4. **Bonus (global structure).** Correlate the distances between population centroids in PC space with
   the same distances in UMAP space. What does this say about reading distances between clusters?
5. **Bridge to week 3.** UMAP just built a KNN graph. What would clustering that graph give you?

### 4. Solutions `weeks/02-umap/solutions.qmd`
Same pattern as week 1: linked only from a "Finished?" callout, a spoiler warning at the top, and each
answer folded.

### 5. Slides `slides/02-umap/` (about 7 slides, using the PCA deck's Google Slides layouts)
The slides should not re-teach the UMAP algorithm, because the lecture already does that.
1. Title.
2. Week 1 recap: who the UNKNOWN was, and why PC3 mattered.
3. "Same people, new map": a PCA vs. UMAP screenshot.
4. Activity: QR code to `…/weeks/02-umap/`.
5. What you can and can't read off a UMAP (based on Chari & Pachter 2023).
6. Discussion and assignment.
7. Next week: UMAP's hidden first step, the KNN graph.

Deliver it the week 1 way: a `.pptx` plus a `CHANGES.md` with text that can be pasted.

### 6. Site wiring
Add week 2 to the `_quarto.yml` navbar and the home-page table. Render, then publish with
`quarto publish gh-pages`.

## Order of work (about 1–2 sessions)

1. Install plink2 and uwot. Download the genotypes, build the 20-PC file and validate it against week 1.
   *This is the main risk: if the download or alignment is a problem, fall back to UMAP on the 3 legacy
   PCs and add a note on the page.*
2. Precompute the UMAP grid, then build `R/umap_plots.R` and the explore page.
3. Write the worksheet, check every blank by running the solutions, and write the solutions.
4. Make the slides and `CHANGES.md`, then QR-test on a phone.
5. Update the navbar, render, publish, and tick off `ROADMAP.md`.

## Open questions for Chris

- When is the week 2 session? That sets the deadline.
- Do you have the week 2 UMAP lecture outline? The less overlap the better, especially on how the
  algorithm works.
- Should the slides be a separate short deck (this plan's assumption) or new slides appended to the
  week 1 deck?
