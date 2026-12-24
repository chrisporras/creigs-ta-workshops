# Week 5 plan: count donors, not cells

Status: **built 2026-12-23, in TA review** (explore page, worksheet, solutions, deck). The comparison with the faculty lecture is in the local,
untracked `LECTURE_ALIGNMENT.md`.

**Schedule note.** The TA swapped weeks 5 and 6 of the schedule: week 5 is now **basic statistical methods**
and week 6 is data integration. The week 4 integration hooks move to week 6 (`ROADMAP.md` section 8).

## The idea

Ask one real question from our microglia preprint, on public SEA-AD data: **do GPNMB-high microglia become
more common as Alzheimer's pathology increases?** Students first answer it the tempting way, treating each of
41,187 nuclei as one observation, and get p = 5e-70. Then a test on **made-up groups** shows that counting
cells gives "significant" results when there is nothing to find. They redo the analysis with one number per
donor, using the lecture's tests (t-test on transformed proportions, Wilcoxon, Kruskal-Wallis with Holm,
chi-squared vs. Fisher, `lm`), and get an honest answer: still yes, p ~ 1e-6, with an effect size and a
confidence interval. A confounding step (dementia vs. pathology) and a short multiple-testing step round it out.

Agreed angle (2026-12-23): **pitch B (GPNMB-high case study) with pitch A's fake-donor test as the twist.**
TA emphasis: confounding in `lm`, effect size + CI, multiple testing (BH), choosing a test. ~20-minute deck.

**One big idea:** *Count donors, not cells. Your sample size is the number of people, and a p-value is only as
honest as the n behind it.*

### Rules from the TA
- No mixed models (dream, lme4) and no count models (Poisson, NB, logistic): teasers only, for later weeks.
- Keep the math light: no formulas beyond what the lecture shows.
- Teach directly, without commenting on what the lecture does or doesn't include.

### Fine mapping and causal inference (students asked; TA asked whether they fit)
- **Causal inference: a light version fits this week.** The confounding step already raises it. Add plain
  arrows (pathology -> dementia, pathology -> microglia), one audit claim ("GPNMB-high microglia rise with
  pathology, so they cause Alzheimer's"), a Discuss question on reverse causation, and one backup slide that
  names the real tools (randomized experiments, Mendelian randomization, DAGs) without teaching them.
- **Fine mapping: better in a later week.** It needs genotypes and GWAS/eQTL summary statistics
  (credible sets, SuSiE, colocalization). The SEA-AD subset has only APOE4 status, so nothing here can show it
  honestly. Best fit: weeks 9-11 (public data), for example GWAS Catalog plus a microglia eQTL around an AD
  risk gene. Mention it on the backup slide and record it in `ROADMAP.md` as a hook.

## Data

**No new download.** `data-raw/05-basic-stats.R` reads the week 2 files (`microglia_supertype_counts.csv`,
`meta_microglia.csv`, `expr_microglia.rds`) and writes small CSVs to `weeks/05-basic-stats/data/`, plus
slide figures to the local `slides/05-basic-stats/img/`.

| File | Contents | Student-safe? |
|---|---|---|
| `donors.csv` | 80 donors: ADNC, Braak, cognitive status, age group, sex, APOE4, `n_microglia`, `n_gpnmb` | yes: raw counts and metadata; students compute shares and tests |
| `fake_splits.csv` | for the explore page: % of genes p < 0.05 (and BH) by cell vs. by donor, over 20 seeded random splits and 2/5/10/20 cells per donor | yes (no answer to a question asked) |
| `pvalues.csv` | p-values for one seeded fake split, by cell and by donor (Step 6 histogram) | yes |

The worksheet's fake-group step uses the week 2 microglia files directly (raw GitHub URLs), seeded with the
same `set.seed()` as the data script. "GPNMB-high" = `Micro-PVM_3-SEAAD` (as in weeks 2-3). AD = ADNC
Intermediate or High. Genes tested: expressed in > 10% of nuclei (714 genes).

| Precomputed for the explore page | Computed by students |
|---|---|
| fake-split rates across seeds and cells per donor; all test results, quoted inline from the CSVs | per-donor shares, every test, `lm` + `confint`, one fake split by cell and by donor; BH as a bonus |

Numbers from the feasibility checks (to be recomputed and quoted inline by the pages):
- GPNMB-high share, median by ADNC: Not AD 0.7%, Low 0.9%, Intermediate 2.6%, High 4.0%.
- By cell, AD vs. not (chi-squared, 41,187 nuclei): p = 5e-70. By donor: Welch t on asin(sqrt) p = 5e-9,
  Wilcoxon p = 3e-6, Kruskal-Wallis over 4 levels p = 9e-6.
- Fake groups, all 1,973 microglia: ~25% of genes p < 0.05 by cell vs. ~4% by donor; ~78 of 714 genes still
  pass BH by cell vs. ~0 by donor. With ~4 cells per donor: 9% vs. 5%.
- APOE4 x AD: all 23 carriers have AD; smallest expected count 6.0; chi-squared p = 0.002, Fisher p = 0.0004.
  Sex x AD: Fisher p = 0.80.
- `lm(asin(sqrt(share)) ~ ADNC + age_group + sex + APOE4)`: High vs. Not AD 0.15 (p = 1e-5); age, sex,
  APOE4 not significant. Dementia alone: -0.081 (p = 7e-5); adjusted for ADNC: -0.043 (p = 0.04).

## Explore page outline (`index.qmd`)

Opens with a link back to week 4 ("clusters are questions; this week we test one").

1. **Step 1: Look before you test.** *What is one observation here, and which test fits?* Each donor as a
   dot: GPNMB-high share by ADNC (jittered strip + box). A small "choosing a test" chart (outcome type ->
   groups -> independent?) that later steps refer back to.
2. **Step 2: The tempting test.** *Should you trust p = 5e-70?* The 2 x 2 table of 41,187 nuclei (GPNMB-high
   or not x AD or not) and its chi-squared result. Guess first; the answer comes in Step 3.
3. **Step 3: A question with no answer.** *If the groups are made up, how many genes "differ"?* Bar chart:
   % of genes p < 0.05 by cell vs. by donor (20 random splits), and a line of the rate vs. cells per donor
   (2/5/10/20). Collapsed **Reveal**: cells from one person share that person's genetics, age, tissue
   handling and sequencing run, so they are not independent.
4. **Step 4: Ask again, one number per donor.** *Is the effect still there, and how big is it?* Lecture tests
   on donor shares (t on transformed shares, Wilcoxon, Kruskal-Wallis + Holm pairwise). Plot: the AD vs. not
   difference with its 95% CI, by cell (very narrow) vs. by donor (honest). Plain words on effect size vs. p.
5. **Step 5: Who else is different?** *Is it pathology, dementia, or APOE4?* APOE4 x AD table (expected
   counts, chi-squared vs. Fisher), then `lm` coefficients with CIs: dementia alone vs. adjusted for
   pathology (shrinks by about half). Simple arrows diagram; association is not causation.
6. **Step 6: A p-value for every gene.** *Can multiple-testing correction rescue the per-cell test?*
   p-value histograms for the fake split (by cell piles up near 0; by donor is flat); BH counts. Answer: no,
   BH fixes the number of tests, not the wrong n.
7. **Audit the claim** (five claims):
   1. "p = 5e-70 across 41,000 nuclei, so this is a rock-solid finding."
   2. "Wilcoxon is nonparametric, so it doesn't matter that cells come from the same donor."
   3. "After adjusting for pathology, dementia is barely significant, so dementia has nothing to do with GPNMB-high microglia."
   4. "We corrected for multiple testing, so the per-cell results are safe."
   5. "GPNMB-high microglia rise with pathology, so they cause Alzheimer's."
8. **Discuss**: what checks would you want on a composition claim in a paper (including our preprint); which
   came first, pathology or the microglia response, and what kind of study could tell; fine mapping and
   causal inference as "coming later". Then **Try it in R**.

## Worksheet outline (`worksheet.qmd`)

Base R only, the lecture's functions. No new packages (`Matrix` for the week 2 expression file).

0. **Load the data**: `donors.csv`; week 2 microglia metadata and expression.
1. **Look first.** Compute each donor's share; boxplot by ADNC. **Q1.** What is one observation, and which
   tests from the lecture fit (two groups? four levels?)?
2. **The per-cell test.** `xtabs` + `chisq.test` on nuclei. **Q2.** What p-value do you get, and how many
   observations did the test think it had?
3. **Made-up groups.** Split donors at random (`set.seed`), `wilcox.test` per gene by cell and by donor mean.
   **Q3.** What fraction of genes is "significant" each way? Which matches the 5% you'd expect?
4. **One number per donor.** `t.test` on `asin(sqrt())`, `wilcox.test(exact = FALSE)`, `kruskal.test`,
   `pairwise.wilcox.test(p.adjust.method = "holm")`. **Q4.** Report the difference with its 95% CI. Which
   pathology levels differ?
5. **Two categorical variables.** APOE4 x AD: `table`, `chisq.test()$expected`, `fisher.test`. **Q5.** Which
   test would you report, and why?
6. **Adjust for the other differences.** `lm(... ~ cognitive_status)` vs. `+ ADNC + age_group + sex + APOE4`;
   `confint`. **Q6.** What happens to the dementia coefficient, and what does that suggest?

**Bonus A:** `p.adjust(method = "BH")` on Step 3's p-values, by cell and by donor.
**Bonus B:** `aov` + `TukeyHSD` across the four ADNC levels; compare with Kruskal-Wallis + Holm.

## Deck outline (`slides/05-basic-stats/`, local only, about 20 minutes)

| # | Slide | Time |
|---|---|---|
| 1 | Title: Count donors, not cells | 0.5 min |
| 2 | From clusters to a question: the story so far | 1 min |
| 3 | Our question: GPNMB-high microglia and Alzheimer's (preprint) | 1.5 min |
| 4 | 41,187 nuclei, p = 5e-70: would you trust it? (vote) | 1.5 min |
| 5 | Activity: explore page (QR) | 6 min |
| 6 | Made-up groups: 25% of genes "significant" by cell, 4% by donor | 2 min |
| 7 | Asked again by donor: still there, with an honest CI | 2 min |
| 8 | Dementia or pathology? Adjusting changes the answer (arrows) | 2 min |
| 9 | Audit the claim (vote) | 2 min |
| 10 | Choosing a test in single-cell work: a checklist | 1 min |
| 11 | Takeaways, worksheet, and next week (integration) | 0.5 min |
| B1-B5 | Backup: arcsine square root in plain words; BH in plain words; beyond one-number-per-donor (pseudobulk, mixed models: later weeks); causal inference and fine mapping: where they fit; glossary | - |

## Deliverables

`index.qmd`, `worksheet.qmd`, `solutions.qmd`, `data/`, `R/stats_plots.R`, `data-raw/05-basic-stats.R`, navbar
and home-page links (the home page row becomes week 5 = basic statistics; week 6 = integration), and the
local deck folder with `PRESENTER_GUIDE.md`, `CHANGES.md`, `build_deck.py`, `img/` and a QR code.

## Decisions

- 2026-12-23: weeks 5 and 6 swapped by the TA; week 5 = basic statistical methods.
- 2026-12-23: angle = B + A twist; emphasis on confounding, effect size + CI, BH, choosing a test; ~20-minute
  deck; no mixed or count models; light math.
- Light causal-inference framing this week; fine mapping deferred to weeks 9-11.
- Folder `weeks/05-basic-stats/`; title "Count donors, not cells".
- The donor's share is computed from all ~41k microglia (`microglia_supertype_counts.csv`), not the
  capped 350-per-supertype map sample, which isn't to scale.

- 2026-12-23: the TA approved the plan.
- 2026-12-23: QR codes and slides use the TA's domain, `christianporras.com/creigs-ta-workshops/` (github.io redirects there).

### Changes made while building
- The worksheet and solutions use made-up split **seed 4** (28.6% vs. 3.9% of genes; 99 vs. 0 after BH), which is close to the
  average of the 20 splits on the explore page. Seed 1 is milder (11% vs. 1.8%).
- The cells-per-donor line uses "at most 2/5/10/20 nuclei per donor, or all" (all = 5 to 90 per donor).
- Effect sizes and CIs use plain shares (percentage points): Welch `t.test` by donor and `prop.test` by nucleus. Tests on the
  transformed shares give the p-values, as in the lecture.
- The worksheet's per-donor means use `aggregate()`; the solutions check that its p-values match `pvalues.csv`.
- Weeks 3 and 4 pages now say integration is week 6; the navbar has a "Weeks 5–8" menu; the home page lists week 5 (statistics),
  week 6 (integration) and weeks 7–8.

## Still to do

- [ ] TA review, then push, publish and check the live pages
- [ ] Check the deck by eye in Google Slides and test the QR code on a phone
