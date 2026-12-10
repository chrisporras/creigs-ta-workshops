# Week 3 plan: name that nucleus, kNN graphs on brain cells

Status: **approved and built 2026-12-10** (explore page, worksheet, solutions, deck); awaiting TA review.
Not rendered on the site.
The comparison with the faculty lecture is in the local, untracked `LECTURE_ALIGNMENT.md`.

## The idea

The lecture (Martin Hemberg, two videos, concepts only, no code) explains how a kNN graph is built
(distances, PCA first, choosing k, directed/mutual/weighted/approximate graphs) and lists what it is used
for (UMAP, imputation, integration, trajectories, clustering), all on toy data. The TA session puts
**real brain nuclei** through a kNN graph and uses it for the one everyday job the lecture never mentions:
**label transfer**, naming new cells from their labeled neighbors (what Azimuth or Seurat `TransferData`
do when you map a dataset onto a reference atlas).

Agreed angle (TA, 2026-12-10): **label transfer as the main story, a short warm-up on the method using
real cells, and a closing teaser on donor effects.** Theme: **state vs. cell type**. The places where
neighbors disagree are exactly the GPNMB-high / homeostatic boundary, which continues week 2's open
question ("Is it a separate cell type, or a state that homeostatic microglia can shift into?").

What it adds beyond the lecture:
- the curse of dimensionality and "PCA first" **measured on real nuclei**, not random points;
- directed vs. mutual (and weighted) graphs on real cells: who gets left without neighbors;
- **label transfer** to donors the reference has never seen, with accuracy and a confusion matrix;
- an explicit test of the lecture's claim that **results are robust to k**;
- uncertain calls as evidence about **states vs. types**;
- a teaser (not a lesson) for week 5: the graph remembers the donor.

Kept out on purpose: integration methods and metrics in depth (week 5), Louvain/Leiden (week 4),
imputation (only mentioned), trajectories.

## Data

**No new download.** Week 3 reuses the week 2 SEA-AD microglia/PVM files
(`weeks/02-umap/data/expr_microglia.rds`, `meta_microglia.csv`; the brain-wide files only for the
Step 1 warm-up). PCs are computed exactly as in week 2 (`prcomp`, centered, not scaled, 20 PCs).
Packages: `tidyverse`, `Matrix`, `uwot` and **`FNN`**, which is installed with `uwot`, so nothing new
for students. `FNN::get.knn()` builds the graph and `FNN::knn()` is the classifier.

A small `data-raw/03-knn.R` script precomputes what the explore page shows (held-out donor list, kNN
indices for k = 5/15/50, label-transfer results across k, vote confidence, same-donor fractions) into
`weeks/03-knn/data/` as small CSVs, and writes the slide figures to `slides/03-knn/img/`. The held-out
donors are fixed in that script, so the explore page, worksheet and solutions agree.

Numbers (exact kNN on 20 PCs; checked in the build, and the pages compute them inline):
- farthest/nearest distance ratio (300 nuclei, seed 1): brain 2.2 with all ~2,000 genes vs. 10.1 with
  20 PCs (explore page); microglia 1.6 vs. 4.7 (worksheet);
- mutual graph: 137 microglia/PVM nuclei with no mutual neighbor at k = 5, 13 at k = 15, 1 at k = 50;
- label transfer to 20 held-out donors: about 94% at every k from 5 to 50 (93% at k = 1);
- errors: GPNMB-high (`Micro-PVM_3-SEAAD`) → homeostatic (12 of 87), proliferating → homeostatic (6);
  low-confidence votes (< 60%): 21 nuclei, 11 of them GPNMB-high, only 48% correct (vs. 99% when ≥ 90%);
- same-donor neighbors among same-supertype neighbors: 15.8% vs. 2.8% for a random same-supertype nucleus.

## Explore page outline (`index.qmd`)

Intro: last week UMAP built "a neighbor graph from all 20 PCs", and the worksheet bonus pulled it out
with `ret_nn`. This week the graph is the subject.

1. **Step 1: Why "nearest" needs PCs first.** Overlaid histograms of pairwise distances (scaled by the
   average, as in the lecture) with all genes vs. 20 PCs. *Question: in which space can you tell a
   near neighbor from a far one?*
2. **Step 2: Meet the neighbors.** The microglia UMAP with each nucleus's k nearest-neighbor edges
   drawn (from the 20-PC graph, not the 2-D map). Buttons: k = 5 / 15 / 50; directed vs. **mutual**;
   nuclei left with no mutual neighbor highlighted. Collapsed callout: **weighted** edges (Gaussian
   weights from the distances) shown as edge opacity. *Question: which cells lose their neighbors in a
   strict (mutual) graph, and why might that matter for rare cell types?*
3. **Step 3: Name that nucleus.** Four "unknown" nuclei from held-out donors, each shown with its
   15 neighbors' labels as a vote bar (no answer shown). Students guess; collapsed **Reveal**. One is
   a clear PVM, one a T cell, one a split vote on the GPNMB-high / homeostatic boundary.
4. **Step 4: Map 20 donors the reference has never seen.** Accuracy vs. k (1 to 100) for held-out
   donors: the **k-robustness check**. Confusion matrix (heatmap) at k = 15. *Question: is the
   lecture right that k doesn't matter much? Which supertypes get confused?*
5. **Step 5: Where the neighbors disagree.** The UMAP colored by vote confidence; uncertain nuclei sit
   between homeostatic and GPNMB-high. Reveal callout on **state vs. type**: a sharp boundary gives
   confident votes, a continuum gives split votes. Link to week 2 Step 4 and our study's
   plasticity findings.
6. **Step 6 (teaser): The graph remembers the donor.** About 16% of a nucleus's same-supertype
   neighbors come from its own donor, vs. about 3% by chance. Batch effect or real donor biology?
   "Week 5 is about this." Short, no metrics lesson.
7. **Audit the claim** (week 2 format, with a collapsed answer):
   1. "94% accuracy means the six supertypes are distinct cell types."
   2. "The nuclei with split votes must be a new subtype."
   3. "k = 15 is the right k for this dataset."
   4. "A mutual graph is always better, because it is stricter."
   5. "Neighbors from the same donor prove there is a batch effect."
8. **Discuss** and **Try it in R** (link to the worksheet).

## Worksheet outline (`worksheet.qmd`)

Reads the week 2 microglia files from `raw.githubusercontent.com` (no new data files to publish).

0. **Load the data** and compute 20 PCs (same code as week 2).
1. **Distances: genes vs. PCs.** `dist()` on 300 nuclei, two histograms.
   **Q1.** Farthest/nearest ratio in each space: where does "nearest" mean more?
2. **Build the graph.** `FNN::get.knn(pcs, k = 15)`; turn `nn.index` into an adjacency matrix with
   `Matrix::sparseMatrix()`; keep only mutual edges.
   **Q2.** What fraction of edges are mutual? How many nuclei have no mutual neighbor at k = 5 vs. 15?
3. **Label transfer.** Hold out the given 20 donors; `FNN::knn(train, test, cl, k = 15, prob = TRUE)`.
   **Q3.** Accuracy on donors the reference never saw?
4. **Is k robust?** Loop over k = 1, 5, 15, 30, 50, 100 and plot accuracy.
   **Q4.** Does the lecture's claim hold? What happens at k = 1?
5. **Where it fails.** `table(true, predicted)` and the vote confidence (`attr(, "prob")`).
   **Q5.** Which supertypes get confused, and what does that suggest about states vs. types?

**Bonus A (weighted vote).** Weight each neighbor by `exp(-d^2 / (2 * sigma^2))` from `nn.dist`;
does accuracy change for small vs. large sigma? **Bonus B (teaser).** Fraction of same-donor neighbors
vs. chance.

## Deck outline (`slides/03-knn/`, local only, about 20 minutes)

| # | Slide | Time |
|---|---|---|
| 1 | Title: Name that nucleus, kNN graphs on brain cells | 0.5 min |
| 2 | Last week the picture, this week the graph underneath it | 1 min |
| 3 | Why PCs first: distances in real nuclei (genes vs. PCs) | 2 min |
| 4 | Directed vs. mutual graphs on real cells (who gets stranded) | 2 min |
| 5 | The everyday job the lecture skipped: label transfer / reference mapping | 2 min |
| 6 | Activity: name that nucleus (QR to the explore page) | 5–7 min |
| 7 | 20 unseen donors: about 94%, and flat across k | 2 min |
| 8 | Where neighbors disagree: GPNMB-high ↔ homeostatic, state or type? | 2 min |
| 9 | Audit the claim (vote) | 3 min |
| 10 | Teaser: the graph remembers the donor → week 5 | 1 min |
| 11 | Takeaways + worksheet | 1 min |
| B1–B5 | Backup: weighted graphs (σ); approximate kNN; full confusion matrix; Azimuth / `TransferData` in practice; glossary | — |

Plus `PRESENTER_GUIDE.md` (before the session, the one big idea, glossary, slide by slide with
timings and likely questions, activity, wrap-up), `CHANGES.md`, `build_deck.py` (from week 2's),
`img/` and an activity QR code to `weeks/03-knn/`.

**One big idea:** *A cell's neighbors are evidence about what it is. When they agree you can trust the
label; when they disagree, the disagreement itself tells you something (here, a continuum of states).*

## Deliverables

| File | Contents |
|---|---|
| `index.qmd` | Explore page (Steps 1–6, audit, discuss) |
| `worksheet.qmd` | Q1–Q5 plus two bonuses |
| `solutions.qmd` | Executed answers, folded |
| `data/` | Small precomputed CSVs for the explore page |
| `../../R/knn_plots.R` | Plot helpers |
| `../../data-raw/03-knn.R` | Precompute + slide figures |
| `../../slides/03-knn/` (local only) | Deck, `PRESENTER_GUIDE.md`, `CHANGES.md`, `build_deck.py`, `img/`, QR |

## Decisions

- 2026-12-10: angle = label transfer + method warm-up + donor teaser; theme = state vs. cell type;
  ~20-minute deck; integration kept for week 5; no new packages; include weighted/mutual graphs and a
  k-robustness check. Plan approved by the TA the same day.
- Build: no new data files beyond small CSVs; `knn()` calls are seeded (it breaks ties at random) in the
  script, worksheet and solutions so all three agree. The Step 2 graph widget drops plotly's `attrs` copy
  and draws mutual edges once (page 3.4 MB, like week 2).
- Unknown nuclei C and D were chosen to be split votes with homeostatic microglia (the theme).

## Still to do

- TA review of the built pages and deck.
- After publishing: check the deck by eye in Google Slides and the explore page on a phone.
