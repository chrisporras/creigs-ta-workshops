# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Purpose

This repo holds the TA session materials for the CREiGS 11-week **asynchronous online** course. The course schedule is in `../CREiGS_Online_Schedule.pdf`. Each week has a TA session where students ask about that week's lecture topic. The TA also adds **their own extensions and an optional R coding assignment**. Content should extend the lectures, not repeat them. The audience includes R beginners. `ROADMAP.md` has the plan and current status.

## Structure

The repo is a **Quarto website** published to GitHub Pages at `chrisporras.github.io/creigs-ta-workshops`. The URL is printed as a QR code on the slides, so **don't rename `weeks/01-pca/index.qmd`** or change the site path.

Each week has a folder `weeks/NN-topic/` containing:
- `index.qmd`: the **explore page**. It sets `echo: false` and holds the story and interactive plots, so students need nothing installed.
- `worksheet.qmd`: the coding assignment. It sets `eval: false` and contains `___` blanks for students to fill in. It reads data from `raw.githubusercontent.com/.../main/...`, so students never download data or call `setwd()`. That means data changes only reach students after they are pushed to `main`.
- `solutions.qmd`: published, but deliberately hard to stumble on. It isn't in the navbar. The only link is a collapsed "Finished?" callout at the end of the worksheet. The page opens with a spoiler warning, and each answer is in its own collapsed callout. Nothing is graded, so this relies on the honour system.
- `data/`: small, student-safe data files.

Other folders:
- `R/`: helpers shared across pages, loaded with `source(here::here("R/..."))`. The `here` package finds the repo root through the `.Rproj` file.
- `data-raw/`: scripts that regenerate `weeks/*/data` from upstream sources.
- `slides/NN-topic/` (**gitignored: the whole `slides/` folder is local only, never commit it**): `.pptx` decks plus a `CHANGES.md` listing the slide text so it can be pasted by hand. The **real copy of each deck is the TA's Google Slides**. The `.pptx` here is a snapshot or a set of proposed edits. Keep every slide change easy to copy into Google Slides: use the deck's own layouts, text that can be pasted, and a list of edits in `CHANGES.md`. `slides/` and `data-raw/` are excluded from the site render.

## Week 1 PCA data: things that aren't obvious

- The UNKNOWN is a stand-in example: 1000 Genomes sample HG01073 (AMR/PUR). This is intentional; it is not Kennewick Man's genome. Its ID is masked in `pca_1kg.csv`, so keep the answer out of student data. The answer appears only in the collapsed reveal callout and in the solutions.
- The PCs were precomputed in 2023 (pipeline unknown). Each one is scaled to SD 1. `variance_explained.csv` holds the fractions (PC1 is about 3.0%, PC3 about 0.35%).
- Using PC1–2 only, the UNKNOWN looks close to South Asian populations (GIH, PJL). PC3 is what separates it out. The explore page and worksheet are built around this.
- In `R/pca_plots.R` the plotly menus use `restyle` with arrays indexed by **trace order**: the super-populations in `SUPERPOP_ORDER`, then the UNKNOWN. Adding traces means updating the menu vectors too.

## Week 2 UMAP data: things that aren't obvious

- The data is a **SEA-AD** (Allen Institute) DLPFC subset from CELLxGENE (CC-BY 4.0), a public stand-in for PsychAD, which is controlled access. Regenerate it with `data-raw/02-seaad_subset.py <h5ad dir> <tmp>` and then `Rscript data-raw/02-seaad_subset.R <tmp>`. The h5ads are about 8 GB and are not kept. Download URLs are in the script docstring.
- The microglia map **caps each supertype at 350 nuclei**, so it is not to scale. Composition questions use `microglia_supertype_counts.csv` (all ~41k nuclei). Young "Reference" donors are excluded.
- From marker genes in this sample: `Micro-PVM_1_1-SEAAD` = monocytes and `Micro-PVM_2_2-SEAAD` = T cells (not microglia); `Micro-PVM_3-SEAAD` = GPNMB/MITF/PTPRG-high, which matches our ADAM/GPNMB subtype; `Micro-PVM_1` = PVM; `Micro-PVM_2_1-SEAAD` = proliferating. The labels are kept in `SUPERTYPE_GUESS` in `R/umap_plots.R`.
- `.rds` files are **gzip**, not xz: `readRDS(url(...))` can't read xz. Students must `library(Matrix)` before reading them.
- The PCA/UMAP call in the data-raw script, the worksheet and the solutions is identical, so student maps match the explore page.
- Deck (local only, like all of `slides/`): `slides/02-umap/` holds the deck, `PRESENTER_GUIDE.md` (for the TA presenting it), `CHANGES.md`, `build_deck.py` and `img/`. Edit the text in `build_deck.py` and rerun it (it rewrites the `.pptx` and `CHANGES.md`). Paper figure crops come from the medRxiv v2 PDF.

## Commands

```sh
export R_LIBS_USER=~/R/library PATH=~/.local/bin:$PATH   # plotly/here and quarto are user-installed in this dev container
quarto render                          # full site -> _site/
quarto render weeks/01-pca/index.qmd   # one page
quarto preview
quarto publish gh-pages
Rscript data-raw/01-pca_from_legacy.R ../legacy/repos/creigs_ta_2023/kennewick-pca/data   # regenerate week 1 data
```

`execute: freeze: auto` is set, so commit `_freeze/`. Pages only re-execute when their source changes.

To edit a `.pptx`, python-pptx is not installed system-wide, so create a venv. LibreOffice Impress is not installed, so slides **can't be rendered to images** for a visual check.
