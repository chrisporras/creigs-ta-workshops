# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Purpose

This repo holds the TA session materials for the CREiGS 11-week **asynchronous online** course. The course schedule is in `../CREiGS_Online_Schedule.pdf`. Each week has a TA session where students ask about that week's lecture topic. The TA also adds **their own extensions and an optional R coding assignment**. Content should extend the lectures, not repeat them. The audience includes R beginners. `ROADMAP.md` has the plan and current status.

## Structure

The repo is a **Quarto website** published to GitHub Pages. Since week 5 the TA's own domain is used on slides and QR codes: `https://christianporras.com/creigs-ta-workshops/` (the old `chrisporras.github.io/creigs-ta-workshops` redirects there, so earlier decks still work). The URL is printed as a QR code on the slides, so **don't rename `weeks/01-pca/index.qmd`** or change the site path.

Each week has a folder `weeks/NN-topic/` containing:
- `index.qmd`: the **explore page**. It sets `echo: false` and holds the story and interactive plots, so students need nothing installed.
- `worksheet.qmd`: the coding assignment. It sets `eval: false` and contains `___` blanks for students to fill in. It reads data from `raw.githubusercontent.com/.../main/...`, so students never download data or call `setwd()`. That means data changes only reach students after they are pushed to `main`.
- `solutions.qmd`: published, but deliberately hard to stumble on. It isn't in the navbar. The only link is a collapsed "Finished?" callout at the end of the worksheet. The page opens with a spoiler warning, and each answer is in its own collapsed callout. Nothing is graded, so this relies on the honor system.
- `data/`: small, student-safe data files.

Other folders:
- `R/`: helpers shared across pages, loaded with `source(here::here("R/..."))`. The `here` package finds the repo root through the `.Rproj` file.
- `data-raw/`: scripts that regenerate `weeks/*/data` from upstream sources.
- `slides/NN-topic/` (**gitignored: the whole `slides/` folder is local only, never commit it**): `.pptx` decks plus a `CHANGES.md` listing the slide text so it can be pasted by hand. The **real copy of each deck is the TA's Google Slides**. The `.pptx` here is a snapshot or a set of proposed edits. Keep every slide change easy to copy into Google Slides: use the deck's own layouts, text that can be pasted, and a list of edits in `CHANGES.md`. `slides/` and `data-raw/` are excluded from the site render.

## Building a new week (the pattern weeks 1–3 followed)

Work through these in order. `ROADMAP.md` has the status and the plan for the next week. In practice, run the workspace skill **`/build-week <N>`** (in `../.claude/skills/build-week/`): it follows this checklist, digests lecture videos into transcripts and slide frames, and stops at three gates for the TA (angle, plan, review) before anything ships.

1. **Review the lecture first.** The faculty lecture arrives as a zip (for example `Week 2 - UMAP.zip`). Put it in `../lecture-materials/` and extract it to `../lecture-materials/week-NN-topic/`. Never copy anything from it into this repo. Write `weeks/NN-topic/LECTURE_ALIGNMENT.md` (gitignored, local only): what the lecture covers (slides, Rmd, which packages and settings), then a table of the plan's items marked **cut**, **reframe** or **keep**, so the TA material extends the lecture rather than repeating it. The weeks 1–3 files show the format.
2. **Write `weeks/NN-topic/PLAN.md`** (committed): the idea, what it adds beyond the lecture, the data source and how it is regenerated, a deliverables table, and a "Still to do" list. `weeks/02-umap/PLAN.md` is the template. Agree on the angle with the TA before building.
3. **Data.** Write a `data-raw/NN-*.{R,py}` script that regenerates `weeks/NN-topic/data/` from a public source, with the download URLs in its header. Keep files small (a few MB each) and student-safe: no answers in student data. Save `.rds` with gzip. Reuse an earlier week's data when the story continues (weeks 3–5 can build on the week 2 SEA-AD files).
4. **Helpers in `R/<topic>_plots.R`**: pre-rendered plotly only (no webR), `scattergl` for large point clouds, colorblind-safe fixed palettes (Okabe-Ito), and a dropdown or buttons instead of "double-click the legend". Menus that `restyle` by **trace order** must be kept in step with the traces.
5. **`index.qmd`, the explore page**, with `echo: false`. Structure: a link back to last week's story, a "How to use these plots" tip, `## Step 1…N` sections that each ask one question, collapsed `callout-important` **Reveal** answers, a `## Audit the claim` exercise, `## Discuss` questions, and a `## Try it in R` link to the worksheet.
6. **`worksheet.qmd`**, with `eval: false`. It opens with a "Get started" tip (do the explore page first, download link, packages), then `## 0. Load the data` from `raw.githubusercontent.com` URLs, numbered steps with `___` blanks and **Q1, Q2…** questions, a **Bonus**, and the collapsed "Finished? Check your answers" callout that links to the solutions. Use the **same function calls and settings as the lecture's own R code** (week 2 used `prcomp` and `uwot`, not Seurat).
7. **`solutions.qmd`**: a spoiler warning, then executed answers in collapsed callouts. It reads the same files locally through `here::here()`.
8. **Deck (local only, in `slides/NN-topic/`)**: about 20 minutes. `build_deck.py` (python-pptx, run with `~/.venvs/creigs/bin/python -I`) writes the `.pptx` and `CHANGES.md`. Every slide gets speaker notes with a timing. Include a `PRESENTER_GUIDE.md`, an `img/` folder and an activity QR code that links to the explore page.
9. **Publish.** Add the week's explore page and worksheet to the navbar in `_quarto.yml`, **link the week in
   the table on the home page (`index.qmd`)**, replacing its "coming soon" entry, and run `quarto render` (full site), commit `_freeze/`, push to `main` (the worksheet's data URLs only work after this), run `quarto publish gh-pages`, then run the worksheet against the live URLs and check the live home page links the week. The gitignored files (`slides/NN-topic/`, `LECTURE_ALIGNMENT.md`) exist only where they were made: if you built in a git worktree, copy them to the main checkout before removing it.

**Style:** American English. The writing is for R beginners: short sentences, plain words, and a jargon term explained the first time it appears. The pages extend the lecture with real data and our own research as the case study, and they say plainly when a picture can't support a claim.

## Week 1 PCA data: things that aren't obvious

- The UNKNOWN is a stand-in example: 1000 Genomes sample HG01073 (AMR/PUR). This is intentional; it is not Kennewick Man's genome. Its ID is masked in `pca_1kg.csv`, so keep the answer out of student data. The answer appears only in the collapsed reveal callout and in the solutions.
- The PCs were precomputed in 2023 (pipeline unknown). Each one is scaled to SD 1. `variance_explained.csv` holds the fractions (PC1 is about 3.0%, PC3 about 0.35%).
- Using PC1–2 only, the UNKNOWN looks close to South Asian populations (GIH, PJL). PC3 is what separates it out. The explore page and worksheet are built around this.
- In `R/pca_plots.R` the plotly menus use `restyle` with arrays indexed by **trace order**: the super-populations in `SUPERPOP_ORDER`, then the UNKNOWN. Adding traces means updating the menu vectors too.

## Week 2 UMAP data: things that aren't obvious

- The data is a **SEA-AD** (Allen Institute) DLPFC subset from CELLxGENE (CC-BY 4.0), a public stand-in for PsychAD, which is controlled access. Regenerate it with `data-raw/02-seaad_subset.py <h5ad dir> <tmp>` and then `Rscript data-raw/02-seaad_subset.R <tmp>`. The h5ads are about 8 GB and are not kept. Download URLs are in the script docstring.
- The microglia map **caps each supertype at 350 nuclei**, so it is not to scale. Composition questions use `microglia_supertype_counts.csv` (all ~41k nuclei). Young "Reference" donors are excluded.
- From marker genes in this sample: `Micro-PVM_1_1-SEAAD` = monocytes and `Micro-PVM_2_2-SEAAD` = T cells (not microglia); `Micro-PVM_3-SEAAD` = GPNMB/MITF/PTPRG-high, which matches our ADAM/GPNMB subtype; `Micro-PVM_1` = PVM; `Micro-PVM_2_1-SEAAD` = proliferating. The labels are kept in `SUPERTYPE_GUESS` in `R/umap_plots.R`.
- `umap_microglia.csv` also carries the non-microglia markers in `MARKERS_NONMG` (VCAN and FCN1 for monocytes; CD247, THEMIS and BCL11B for T cells) for Step 4 and audit claim 1. They were added on 2026-12-10 by appending columns from `expr_microglia.rds`, not by rerunning the pipeline. They are already highly variable genes, so a rerun gives the same PCA and UMAP. KYNU is higher in monocytes but also expressed in microglia and PVM, so it isn't used as a marker.
- `.rds` files are **gzip**, not xz: `readRDS(url(...))` can't read xz. Students must `library(Matrix)` before reading them.
- The PCA/UMAP call in the data-raw script, the worksheet and the solutions is identical, so student maps match the explore page.
- Deck (local only, like all of `slides/`): `slides/02-umap/` holds the deck, `PRESENTER_GUIDE.md` (for the TA presenting it), `CHANGES.md`, `build_deck.py` and `img/`. Edit the text in `build_deck.py` and rerun it (it rewrites the `.pptx` and `CHANGES.md`). Paper figure crops come from the medRxiv v2 PDF.

## Week 3 kNN data: things that aren't obvious

- `data-raw/03-knn.R` downloads nothing: it reads the week 2 files in `weeks/02-umap/data/` and writes small CSVs to `weeks/03-knn/data/` (plus slide figures to the local `slides/03-knn/img/`). Rerun it if the week 2 data ever changes. It uses `FNN`, which comes with `uwot`, so there are no new packages.
- The 20 **held-out donors** (the "new data" for label transfer) are drawn with `set.seed(3)` and saved in `heldout_donors.csv`, which the worksheet also reads. Changing them changes every number on the page.
- `FNN::knn()` **breaks tied votes at random**, so `set.seed(42)` comes right before every `knn()` call in the data script, the worksheet and the solutions. Keep it that way, or the three stop agreeing.
- Neighbors are exact (`get.knn`), Euclidean, on the same 20 PCs as week 2 (`uwot` also uses exact neighbors below 4,096 cells).
- Step 1's distance ratio uses 300 nuclei from the whole brain sample (`set.seed(1)`: 10.1× in PCs vs. 2.2× in genes); the worksheet uses microglia (4.7× vs. 1.6×). The difference is deliberate, and the solutions say so.
- Unknown nuclei C and D in Step 3 were picked as **split votes with homeostatic microglia** (C is 8 vs. 7 and right; D is outvoted and wrong), to set up the theme "state vs. cell type".
- The Step 2 graph (`plot_knn_graph()` in `R/knn_plots.R`) has 12 traces in this order: 4 edge traces (k = 5 one-way, k = 5 mutual, k = 15 one-way, k = 15 mutual), 6 supertypes, then 2 "no mutual neighbor" overlays. Its buttons `restyle` by that order. Mutual pairs are drawn once, and `slim()` drops plotly's `attrs` copy, which keeps the page at about 3.4 MB; k = 50 edges were left out for size (the text gives its numbers).
- Every number in the explore page and solutions prose is computed inline from the CSVs, so a data rerun updates the text.
- Same-donor teaser (Step 6): the page compares neighbors **within a supertype** (16% vs. about 3% by chance); worksheet Bonus B uses all neighbors (16.0% vs. 1.7%). Donor effects are left for week 5 (integration).
- Deck (local only): `slides/03-knn/` holds `Name_that_nucleus.pptx`, `build_deck.py`, `CHANGES.md`, `PRESENTER_GUIDE.md`, `img/` and the QR code.

## Week 4 clustering data: things that aren't obvious

- `data-raw/04-clustering.R` downloads nothing: it reads the week 2 **whole-brain** files and writes CSVs to
  `weeks/04-louvain-leiden/data/`, then sources `data-raw/04-slide_figures.R` (local slide figures). It runs for about a minute (three PCAs).
- Week 4 adds **`igraph`**, the first new package since week 2. Leiden must be called with `objective_function = "modularity"`,
  because igraph's default is CPM. `set.seed(42)` comes right before every clustering call in the script, worksheet and solutions.
- Load `igraph` **last** in student code: it masks `simplify()` and `compare()` as the worksheet needs.
- Clusters are **named** after their most common cell type, with a, b, c by size (`name_clusters()`), because igraph's cluster
  numbers are arbitrary. `cluster_color()` in `R/cluster_plots.R` reads those names.
- The sex splits (Chandelier, OPC, L5 ET, L6b, part of Sst Chodl) appear at k = 15 and resolution 1 with both methods and every seed tried;
  at k = 30 only Chandelier still splits (`robustness.csv`).
- The map is week 2's UMAP, which includes the sex genes, so male and female halves are visible on it.
- The shuffled control permutes each gene separately with `set.seed(1)`.
- TA preference: student pages and slides don't say what the lecture did or didn't cover.
- In `build_deck.py`, resize placeholders with `set_width()`. Setting only `.width` gives them a height of 0.
- Deck (local only): `slides/04-louvain-leiden/` holds `New_cell_type_or_new_donor.pptx`, `build_deck.py`, `CHANGES.md`,
  `PRESENTER_GUIDE.md`, `img/` and the QR code.

## Week 5 statistics data: things that aren't obvious

- **The schedule's weeks 5 and 6 are swapped** (TA decision, 2026-12-23): week 5 = basic statistical methods, week 6 = data
  integration. The faculty deck still says "Week 6".
- `data-raw/05-basic-stats.R` downloads nothing. It reads the week 2 microglia files and writes `donors.csv` (80 donors, counts from
  **all** ~41k nuclei in `microglia_supertype_counts.csv`, not the capped map sample), `fake_splits.csv` and `pvalues.csv`, then
  sources `data-raw/05-slide_figures.R`. It runs for about 40 seconds.
- "GPNMB-high" = `Micro-PVM_3-SEAAD`. "AD" = ADNC Intermediate or High (59 donors); "no AD" = Not AD or Low (21).
- Made-up groups: `donor_ids <- sort(unique(meta$donor_id))`, then `set.seed(s); sample(donor_ids, 40)`. The explore page shows 20 seeds;
  the worksheet and solutions use **seed 4**, which is close to the average (28.6% vs. 3.9%; 99 vs. 0 genes after BH). Seed 1 is milder (11%).
  Genes: detected in > 10% of the 1,973 nuclei (714). Per-donor tests use the mean of each gene over a donor's nuclei.
- The solutions check that their p-values match `pvalues.csv` (`stopifnot`), so the worksheet, solutions and page stay in step.
- Base R tests only, as in the lecture. Shares are transformed with `asin(sqrt())` for t-tests, ANOVA and `lm()`; effect sizes and CIs
  use plain shares (`t.test` on shares; `prop.test` for the per-nucleus CI) so they read in percentage points.
- `cognitive_status` is a factor with "No dementia" first, so the `lm()` term is `cognitive_statusDementia`.
- Mermaid diagrams (`{mermaid}` chunks) draw the test checklist and the confounding arrows on the explore page.
- Deck (local only): `slides/05-basic-stats/` holds `Count_donors_not_cells.pptx`, `build_deck.py`, `CHANGES.md`, `PRESENTER_GUIDE.md`,
  `img/` (including `paper_fig2B.png` from week 2) and the QR code to the christianporras.com URL.

## Commands

```sh
export R_LIBS_USER=~/R/library PATH=~/.local/bin:$PATH   # plotly/here and quarto are user-installed in this dev container
quarto render                          # full site -> _site/
quarto render weeks/01-pca/index.qmd   # one page
quarto preview
quarto publish gh-pages
Rscript data-raw/01-pca_from_legacy.R ../legacy/repos/creigs_ta_2023/kennewick-pca/data   # regenerate week 1 data
Rscript data-raw/03-knn.R              # regenerate week 3 data (reads the week 2 files)
Rscript data-raw/04-clustering.R       # regenerate week 4 data (reads the week 2 files)
Rscript data-raw/05-basic-stats.R      # regenerate week 5 data (reads the week 2 files)
~/.venvs/creigs/bin/python -I slides/03-knn/build_deck.py   # rebuild a week's deck and CHANGES.md
```

`execute: freeze: auto` is set, so commit `_freeze/`. Pages only re-execute when their source changes.

python-pptx, qrcode, pillow and faster-whisper are in the venv `~/.venvs/creigs` (not system-wide). LibreOffice Impress is not installed, so slides **can't be rendered to images** for a visual check.
