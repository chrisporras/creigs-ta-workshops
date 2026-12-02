# Week 2 plan: UMAP on the same 1000 Genomes data

Status: **plan only.** Revised 2026-12-01 after reviewing the week 2 lecture. The detailed comparison is
in the local, untracked `LECTURE_ALIGNMENT.md`. This file isn't rendered on the site. The pages should
follow the week 1 pattern: an explore page, a worksheet, solutions behind spoiler folds, and a short
deck that can be imported into Google Slides.

## The idea

The lecture teaches how UMAP works, how its settings and seeds change the picture, and how to report
it, all on simulated expression data. The TA session moves UMAP onto **real genomes**: the same 2,504
people from week 1. It then **measures** what the lecture warns about (neighbour fidelity, distances
between clusters) and continues the Kennewick story by **projecting the UNKNOWN onto a reference
UMAP**.

**Not repeated from the lecture:** sweeps over `n_neighbors` / `min_dist`, seed comparisons, or how the
algorithm works.

Questions students should be able to answer by the end:
1. How well does a UMAP keep each person's genetic neighbours, compared with a plain PC1 × PC2 plot?
2. Do distances between clusters on a UMAP mean anything? (Measured, not just asserted.)
3. Where do admixed people (AMR, including the UNKNOWN) end up, and does the answer depend on whether
   the UNKNOWN was part of the fit?

## Deliverables

### 1. Data: `data-raw/02-1kg_genotypes.sh` + `data-raw/02-1kg_pca_umap.R` (now required)
- **Source:** 1000 Genomes phase 3 genotypes for the same 2,504 people. The plink2 resources page has
  a phase 3 `.pgen` set; **check its URL and download size first.** Install `plink2` and `uwot`.
- **Pipeline:** autosomes, biallelic SNPs, MAF ≥ 5%, LD-prune (`--indep-pairwise 200 50 0.2`).
- **Student genotype matrix.** Sample a few thousand pruned SNPs, coded 0/1/2, saved as a few-MB
  `.rds` that loads from a GitHub raw URL. Students run `prcomp` on it themselves. Check that its PCs
  reproduce the full-SNP PCs closely enough. If they don't, increase the SNP count.
- **Reference PCs:** 20 **unscaled** PCs plus variance explained. Sanity-check PC1–3 against week 1
  (|r| > 0.95, allowing for sign flips) and mask HG01073 as in week 1.
- **Precomputed embeddings for the explore page**, all with `n_neighbors = 15`, `min_dist = 0.2`,
  `n_epochs = 500`, a PCA-based init, seed 42 and one thread:
  - on 3 PCs;
  - on 20 PCs;
  - on 20 PCs fitted *without* the UNKNOWN, with the UNKNOWN then placed by `umap_transform()`.
- **Outputs:** `weeks/02-umap/data/` gets `genotypes_1kg.rds`, `pca20_1kg.csv`,
  `variance_explained.csv` and `umap_1kg.csv`.

### 2. Explore page `weeks/02-umap/index.qmd`
Reuse the week 1 colours, hover text and UNKNOWN styling. New helpers go in `R/umap_plots.R`.
1. **Same people, new map.** PC1 × PC2 next to UMAP on 20 PCs, with the same highlight dropdown.
2. **3 PCs (the week 1 view) vs. 20 PCs.** What fine structure appears within each continent?
   (Diaz-Papkovich et al. 2019, *PLoS Genet*.)
3. **Where is the UNKNOWN now?** A reveal callout about admixed individuals in UMAP.
4. **Projecting a new genome.** The UNKNOWN's position when included in the fit vs. when projected
   onto a reference map with `umap_transform()`. This is the same move Rasmussen et al. 2015 made with
   Kennewick Man on PCA.
5. **Do gaps mean anything?** An interactive scatter of population-pair distances, PC space vs. UMAP,
   with each point labelled by the two populations it compares.
6. **Discuss.** Becht et al. 2019 (UMAP for single-cell) vs. Chari & Pachter 2023 ("The specious art of
   single-cell genomics"). Do unsupervised UMAP clusters of people risk reviving race categories?
- *Optional, only if time:* a small parameter playground at the bottom of the page.

### 3. Worksheet `weeks/02-umap/worksheet.qmd` (fill-in-the-blank; data loaded from GitHub raw URLs)
1. **Your own PCA on real genotypes.** Run `prcomp` on the genotype matrix, then make a scree plot. Do
   your PC1–3 match week 1? Why might a sign be flipped?
2. **UMAP with the lecture's settings.** Run `uwot::umap()` on 20 PCs and plot it.
3. **Neighbour fidelity.** For each person, compute the fraction of their 15 nearest neighbours in
   20-PC space that stay among their 15 nearest in UMAP, and the same for PC1 × PC2. Which keeps local
   structure better?
4. **Global distances.** Correlate distances between population centroids in 20-PC space with the
   same distances in UMAP space.
5. **Project the UNKNOWN.** Fit with `ret_model = TRUE` leaving the UNKNOWN out, then use
   `umap_transform()`. Does it land where the full fit put it?
6. **Report it.** Write a 3-sentence Methods/Results paragraph for your genotype UMAP.
- **Bridge to week 3:** UMAP built a neighbour graph. What would clustering that graph directly give
  you?

### 4. Solutions `weeks/02-umap/solutions.qmd`
Same pattern as week 1: linked only from a "Finished?" callout, a spoiler warning at the top, and each
answer folded.

### 5. Slides `slides/02-umap/` (about 7 main slides plus backups, using the PCA deck's Google Slides layouts)
1. Title.
2. Week 1 recap: who the UNKNOWN was, and why PC3 mattered.
3. "Same people, new map": a PCA vs. UMAP screenshot.
4. Activity: QR code to `…/weeks/02-umap/`.
5. **Audit the claim.** Five statements about the genotype UMAP. Students vote "supported by the map"
   or "needs more analysis".
6. **Debate:** Becht 2019 vs. Chari & Pachter 2023; UMAP clusters and race categories.
7. Discussion and assignment. Next week: clustering the neighbour graph directly.
- **Backup Q&A slides:**
  - why fix `init`, seed and threads;
  - `min_dist` is not a distance threshold;
  - why UMAP has no loadings or variance explained;
  - PCs vs. genes as input;
  - `n_components` > 2.

Deliver it the week 1 way: a `.pptx` plus a `CHANGES.md` with text that can be pasted.

### 6. Site wiring
Add week 2 to the `_quarto.yml` navbar and the home-page table. Render, then publish with
`quarto publish gh-pages`.

## Order of work

1. **Data pipeline first.** Everything depends on unscaled 20 PCs and the genotype matrix.
   - *Fallback:* rescale the legacy 3 PCs by √(variance explained) and add a note. That loses steps
     2.2, worksheet 1 and the fine-structure story.
2. Precompute the embeddings, then build `R/umap_plots.R` and the explore page.
3. Write the worksheet, check every blank by running the solutions, and write the solutions.
4. Make the slides and `CHANGES.md`, then QR-test on a phone.
5. Update the navbar, render, publish, and tick off `ROADMAP.md`.

## Open questions for Chris

- When is the week 2 session?
- Should the slides be a separate short deck (this plan's assumption) or new slides appended to the
  week 1 deck?
- Should "students run PCA on real genotypes" also be added to the week 1 worksheet, or only open
  week 2?
