# CREiGS TA modules: revamp roadmap

Status as of 2026-12-23: **Weeks 1–5 are built and published** (week 5 plan in `weeks/05-basic-stats/PLAN.md`).
The TA swapped the schedule's weeks 5 and 6 (decision 9): week 5 is basic statistics (done), and week 6, data integration, is next: see section 8.
The progress list is at the end.
Background, and the step-by-step pattern for building a week, are in `CLAUDE.md`.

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
- The UNKNOWN sample drawn as a large, distinctly colored diamond, always on top.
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
| 3–5 KNN, Louvain/Leiden, integration | none | New. (Updated 2026-12-10.) Continue with the week 2 SEA-AD nuclei, not 1000 Genomes: week 3 builds the kNN graph on the same 20 PCs (**done**, see decision 7), week 4 clusters it with Louvain/Leiden and compares the clusters with the SEA-AD labels, and week 5 treats donors as the "batch" to motivate integration. See section 6. |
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
7. (2026-12-10) Week 3 is **"Name that nucleus"**: kNN **label transfer** to 20 held-out SEA-AD donors as the
   main story, a short warm-up on the lecture's methods using real cells (distances in genes vs. PCs, directed vs. mutual
   vs. weighted graphs, a k-robustness check) and a teaser on same-donor neighbors. Theme: **state vs. cell
   type** (uncertain calls sit on the GPNMB-high/homeostatic border). Reuses the week 2 data; uses `FNN`
   (installed with `uwot`), no new packages. Integration methods are kept for week 5. About 20-minute deck.
8. (2026-12-18) Week 4 is **"New cell type, or just a new donor?"**: cluster the week 2 **whole-brain** sample (10
   diverse cell types, at the TA's request) with Louvain and Leiden. At high resolution several "new clusters" are
   donor sex. Students find the culprit, remove 8 sex-linked genes and recluster. Adds a shuffled control and a short
   callback to the microglia preprint. New package: `igraph`. About 20-minute deck.
9. (2026-12-23) The TA **swapped weeks 5 and 6**: week 5 is basic statistical methods, week 6 is data integration.
   Week 5 is **"Count donors, not cells"** (`weeks/05-basic-stats/PLAN.md`): do GPNMB-high microglia rise with AD
   pathology in SEA-AD? Per-cell tests (p = 5e-70) vs. a fake-group test vs. one number per donor, with the lecture's
   tests, confounding in `lm`, effect sizes with CIs and BH. Light causal-inference framing; fine mapping deferred
   to weeks 9-11. No mixed or count models. About 20-minute deck.
10. (2026-12-23) Slides and QR codes use the TA's domain: `https://christianporras.com/creigs-ta-workshops/`
    (the github.io address redirects there).

## 5. Suggested order of work

1. Scaffold the new repo: Quarto site, `renv`, and a GitHub Pages workflow.
2. Port the Kennewick data and code into `weeks/01-pca/`, applying the fixes and the beginner plotly features.
3. Write the `data-raw/` 1000 Genomes PC script, then build the week 2 UMAP page on top of it.
4. Port the crash course into `setup`/week 0.
5. ~~Draft weeks 3–5 next.~~ Week 3 done (2026-12-10). Next: week 4 (section 7), then week 5, each with
   `/build-week <N>`.

## 6. Week 3: K-nearest neighbor networks

**Done (2026-12-10).** This section is the pre-lecture draft, kept for the record. The lecture turned out to
be two videos with no code; the agreed and built plan is `weeks/03-knn/PLAN.md` (decision 7).

The schedule (`../CREiGS_Online_Schedule.pdf`) lists weeks 3–5 as **K-nearest neighbor networks**,
**Louvain & Leiden clustering** and **data integration**, each covering application, theory and
implementation in R. Week 3 is the KNN lecture.

### Before building: get the lecture
The week 3 lecture zip is **not in `../lecture-materials/` yet** (only weeks 1–2 are). Ask the TA for it,
then follow step 1 of "Building a new week" in `CLAUDE.md`: extract it, review it, and write
`weeks/03-knn/LECTURE_ALIGNMENT.md`. The proposals below are drafts until that review is done. In
particular, check whether the lecture treats KNN as a **classifier** (predict a label from the k nearest
labeled points), as a **graph** (the network that clustering and UMAP use), or both, and which R
packages and settings its code uses.

### Proposed angle (to confirm against the lecture and with the TA)
Week 2 already sets this up. The explore page says UMAP builds "its neighbor graph from all 20 PCs", and
the worksheet bonus (`ret_nn = TRUE`) ends with "Next week, clustering methods work directly on this
graph." Week 3 makes that graph the subject, on the **same SEA-AD nuclei and the same 20 PCs**, so students
already know the cells and the story (microglia, the monocyte and T-cell islands, GPNMB-high microglia, AD).

Candidate pieces, to cut, reframe or keep after the lecture review:
- **See the graph.** Draw each nucleus's k nearest-neighbor edges on top of the week 2 UMAP, so students
  see what UMAP was built from. Edges that jump between distant islands are worth asking about.
- **KNN label transfer.** Hide the labels for some nuclei and predict each one from its k neighbors' labels,
  as in reference mapping (Azimuth or Seurat `TransferData`). Vary k and look at the accuracy and the
  confusion matrix: which cell types get mixed up?
- **Uncertain cells.** Nuclei whose neighbors disagree: are they transitional states, doublets, or a sign
  that k is too small or too large? This connects back to the GPNMB-high "state vs. cell type" question.
- **Donor mixing, a preview of week 5.** What fraction of each nucleus's neighbors come from the same donor?
  This is a simple version of the kBET/LISI idea, and it sets up integration.
- **Our study.** The preprint's clusters came from a kNN graph on batch-corrected PCs (Methods). Show where
  k and the PCs entered our real pipeline.
- **The UNKNOWN, revisited (optional).** Week 1 placed an unknown person among populations. Here we
  classify an "unknown" nucleus by its neighbors, in the same guess-then-reveal style.

### Data
Probably **no new download**: reuse `weeks/02-umap/data/` (`expr_brain.rds`, `expr_microglia.rds`, metadata
and the PCA settings). Any precomputed neighbor indices or edge lists for the explore page go in
`weeks/03-knn/data/`, written by a `data-raw/03-*.R` script that starts from the week 2 files. Neighbor
search: `uwot`'s `ret_nn` (already installed, and what week 2 used) unless the lecture uses another package
(`FNN`, `RANN`, `BiocNeighbors`, `dbscan`). Match the lecture.

### Deliverables (same pattern as week 2)
`weeks/03-knn/` with `PLAN.md`, `index.qmd`, `worksheet.qmd`, `solutions.qmd` and `data/`;
`R/knn_plots.R`; `data-raw/03-*.R`; a local deck in `slides/03-knn/` (`build_deck.py`, `PRESENTER_GUIDE.md`,
`CHANGES.md`, `img/`, a QR code to `weeks/03-knn/`); and a navbar entry. The current "Weeks 1–2" menu
probably becomes a separate "Weeks 3–5: KNN, clustering & integration" menu.

### Open questions for the TA
1. Does week 3 continue the week 2 SEA-AD data (proposed), or use a new dataset?
2. Classifier, graph or both, depending on what the lecture emphasizes?
3. Is there a week 3 deck, and about 20 minutes like week 2?
4. Should weeks 3–5 share one evolving dataset and story, as proposed in section 3?

## 7. Week 4: Louvain & Leiden clustering

**Done (2026-12-18).** Kept for the record; the built plan is `weeks/04-louvain-leiden/PLAN.md` (decision 8).

Before the build: **first step,** the TA adds `Week 4 - *.zip` to `../lecture-materials/` (not there yet), then
run `/build-week 4` from the workspace. The skill digests the lecture and pitches angles; nothing below is
agreed.

Hooks already planted in week 3, to pick up or drop after the lecture review:
- Same nuclei, same 20 PCs, same k = 15 exact kNN graph (`data-raw/03-knn.R`): week 4 can cluster the very
  graph students drew in Step 2 and compare clusters with the SEA-AD supertypes.
- The week 3 explore page's Discuss section says our study "defined its 13 microglia subtypes by clustering
  a kNN graph (next week's topic)", and the theme "state vs. cell type" (GPNMB-high vs. homeostatic)
  carries over: does clustering split them, and does the answer change with resolution or k?
- Week 3's same-donor teaser should stay a teaser: donor effects and integration are week 5.

Package check (2026-12-10): `igraph`, `leiden`, `bluster` and `Seurat` are **not installed** in
`~/R/library`. Match whatever the lecture's code uses (likely `igraph::cluster_louvain` /
`cluster_leiden`), and tell students in the worksheet's "Get started" tip if it is a new install.

## 8. Week 6: data integration (swapped with week 5 on 2026-12-23)

Not started. **First step:** the TA adds the integration lecture zip to `../lecture-materials/`, then run `/build-week 6`.
Nothing below is agreed.

Hooks already planted, to pick up or drop after the lecture review:
- Week 4 removed 8 genes by hand to undo a donor-sex split. What do you do when you can't name the genes?
- Week 4's Discuss section asks how you'd notice a donor or lab difference that nobody had recorded.
- Week 3's teaser: about 16% of a nucleus's same-supertype neighbors come from its own donor, vs. about 3% by chance. Is that a
  batch effect or biology?
- Week 4's theme carries over: integration can also remove real biology, such as sex or disease.
- Week 5 (statistics) showed the same donor effect from the statistics side: with made-up donor groups, per-nucleus tests call ~27%
  of genes "different" vs. ~4% per donor. Its Discuss section asks whether a donor difference is a nuisance or biology.

Hooks for later weeks, from week 5:
- Weeks 7-8 (GLMs, MAST): week 5 used one share per donor and `lm()`; odds ratios (APOE4 x AD has a zero cell) and mixed models
  that keep every cell were named as "later in the course".
- Weeks 9-11 (public data): students asked about **fine mapping** and **causal inference**. Week 5 gave causal inference a light
  touch (confounding, arrows, a backup slide). Fine mapping needs genotypes / GWAS summary statistics: e.g., GWAS Catalog plus a
  microglia eQTL near an AD risk gene.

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
- [x] American English throughout the site (2026-12-10, PR #1)
- [x] Week 2 Step 4: monocyte (VCAN, FCN1) and T-cell (CD247, THEMIS, BCL11B) markers added to the microglia dropdown, backing audit claim 1 (2026-12-10, PR #1, published)
- [x] `CLAUDE.md` "Building a new week" checklist and week 3 plan (section 6) written (2026-12-10)
- [x] Week 3: lecture digested (videos transcribed, `LECTURE_ALIGNMENT.md`), angle agreed, `PLAN.md` approved (2026-12-10)
- [x] Week 3: data (`data-raw/03-knn.R`), explore page, worksheet, solutions, deck and presenter guide built (2026-12-10)
- [x] Week 3: TA review, pushed (PR #3), published (2026-12-10); worksheet verified against the live GitHub URLs
- [ ] Week 3: check the deck by eye in Google Slides and the explore page on a phone
- [x] Home page table links week 3 and lists weeks 4 and 5 separately (2026-12-10, PR #5)
- [x] `CLAUDE.md` week 3 data notes, `ROADMAP` section 7 (week 4 hooks), workspace `CLAUDE.md` status (2026-12-10)
- [x] Week 4: lecture digested, angle agreed, `PLAN.md` approved (2026-12-18)
- [x] Week 4: data, explore page, worksheet, solutions, deck and presenter guide built (2026-12-18)
- [x] Week 4: TA review, pushed (PR #7), published (2026-12-18); worksheet verified against the live GitHub URLs
- [ ] Week 4: check the deck by eye in Google Slides and the explore page on a phone
- [ ] Weeks 2 and 3 decks: some text boxes have a saved height of 0 (week 2 slides 8–9; week 3 slides 3, 6, 7, 10); check them in Google Slides
- [x] Week 5 (basic statistics; weeks 5 and 6 swapped): lecture digested, angle agreed, `PLAN.md` approved (2026-12-23)
- [x] Week 5: data, explore page, worksheet, solutions, deck and presenter guide built (2026-12-23); week 3/4 pages now point to integration as week 6
- [x] Week 5: TA review, pushed (PR #9), published (2026-12-23); worksheet verified against the live GitHub URLs; live pages checked on christianporras.com
- [ ] Week 5: check the deck by eye in Google Slides and test the QR code (christianporras.com URL) on a phone
- [ ] Week 6 (data integration): lecture zip from the TA, then `/build-week 6`
