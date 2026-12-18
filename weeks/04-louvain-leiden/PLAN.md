# Week 4 plan: new cell type, or just a new donor?

Status: **approved and built 2026-12-18, waiting for the TA's review** (not published yet). Not rendered on the site.
The comparison with the faculty lecture is in the local, untracked `LECTURE_ALIGNMENT.md`.

## The idea

Cluster week 2's 10 diverse brain cell types with Louvain and Leiden. At low resolution the clusters match
the known cell types. Turn the resolution up and "new" clusters appear. Students investigate them and find
that several are **male vs. female donors**, not cell types. They remove the sex-linked genes, recluster,
and see which splits survive.

The TA's brief: "continue using the sea AD data but this time with more diverse celltypes than just
microglia to better illustrate clustering methods". Agreed angle (2026-12-18): pitch A (donor-sex detective
story) plus one short step with a **shuffled control**, and a short callback to the microglia preprint.

**One big idea:** *A cluster is a question, not an answer. Before you name it, ask what its cells share:
a cell type, a state, or just the people they came from.*

### Rules from the TA
- Keep algorithm details light: no walk-through of how Louvain and Leiden work.
- Teach the material directly, without commenting on what the lecture does or doesn't include.

Kept out: batch-correction methods (week 5), a full microglia clustering step, rare-cell detection limits.

## Data

**No new download.** Reads `weeks/02-umap/data/expr_brain.rds`, `meta_brain.csv` and `umap_brain.csv`:
3,000 SEA-AD nuclei, 300 from each of 10 subclasses, with the same 20 PCs as weeks 2 and 3.
`data-raw/04-clustering.R` writes small CSVs to `weeks/04-louvain-leiden/data/` and slide figures to
`slides/04-louvain-leiden/img/`.

**One new package for students: `igraph`.** Graph: undirected, unweighted, k = 15 (`FNN::get.knn`).
Clustering: `cluster_louvain()` and `cluster_leiden(objective_function = "modularity")`. The objective must be
set, because igraph's default for Leiden is a different score (CPM). Every call is seeded.

| Precomputed for the explore page | Computed by students |
|---|---|
| clusters at each resolution, marker averages, reclustering without sex genes, shuffled control | graph, Louvain and Leiden, ARI, cluster tables, markers, reclustering; the control is a bonus |

Numbers (the explore page computes them inline from the CSVs):
- resolution 0.1: 11 clusters, ARI 0.97 with the 10 subclasses; VLMC splits into its two main supertypes;
- resolution 1: 21 clusters, ARI 0.76; OPC, L5 ET, L6b and Chandelier split by sex (Cramer's V 0.96-0.99);
- this happens with Louvain and Leiden in all 3 seeds tried at k = 15; at k = 30 only Chandelier splits by sex;
- without 8 sex-linked genes (XIST, UTY, TTTY14, USP9Y, NLGN4Y, PRKY, PCDH11Y, LINC00278): no sex splits in
  12 of 12 runs, and L6b divides along its supertypes instead (V 0.52 -> 0.86);
- shuffled genes: 1 cluster at resolution 0.1, but 6-9 at resolution 1 with Q = 0.41; agreement between seeds
  0.43, vs. 0.97 for the real data.

## Explore page outline (`index.qmd`)

1. **Step 1: From neighbors to clusters.** *Do the clusters match the cell types?* Brain UMAP with buttons:
   SEA-AD labels / Louvain / Leiden, at resolution 0.1.
2. **Step 2: Turn up the resolution.** *Which cell types break apart first?* Map with resolution buttons, plus
   a cluster-by-cell-type heatmap.
3. **Step 3: Who's in the new clusters?** *What separates the two Chandelier clusters?* Guess first from
   bars of supertype, AD pathology and sex for each half. Collapsed **Reveal**: sex.
4. **Step 4: Ask the genes.** *Which genes mark each cluster?* Dot plot: XIST vs. Y genes, next to real
   subtype markers for the VLMC split.
5. **Step 5: Take the sex genes out.** *Which splits survive?* Before/after heatmap: the sex splits go, VLMC
   stays, and L6b now follows its known subtypes.
6. **Step 6: What if there were nothing to find?** *Can you spot the shuffled data?* Real vs. shuffled
   clusters, then agreement between seeds.
7. **Audit the claim** (five claims):
   1. "Leiden found 20 clusters, so there are 20 cell types."
   2. "The two Chandelier clusters have significant marker genes, so they're two subtypes."
   3. "Sex genes should always be removed before clustering."
   4. "High modularity proves that the clusters are real."
   5. "Louvain and Leiden agree, so the clusters are biology."
8. **Discuss**, with the microglia callback: what checks would you want on the preprint's microglia subtypes?
   Then **Try it in R**.

## Worksheet outline (`worksheet.qmd`)

0. **Load the data** and compute 20 PCs.
1. **Build and cluster the graph.** **Q1.** How many clusters do Louvain and Leiden find at resolution 0.1, and
   do they agree?
2. **Compare with the labels** (table and ARI). **Q2.** Which cell type is split, and into what?
3. **Turn up the resolution** to 1. **Q3.** Which cell types break apart?
4. **Find the culprit.** Test the Chandelier clusters against each metadata column. **Q4.** Which one explains
   the split?
5. **Check the genes.** Compare average expression between the two clusters. **Q5.** What do the top genes say?
6. **Fix it and recluster** without the sex genes. **Q6.** Which splits disappear, and which remain?

**Bonus A:** shuffle every gene and cluster again. **Bonus B:** repeat with k = 30.

## Deck outline (`slides/04-louvain-leiden/`, local only, about 20 minutes)

| # | Slide | Time |
|---|---|---|
| 1 | Title: New cell type, or just a new donor? | 0.5 min |
| 2 | From neighbors to clusters: the story so far | 1 min |
| 3 | Ten cell types in, eleven clusters out | 2 min |
| 4 | Turn up the resolution: about 20 clusters | 1.5 min |
| 5 | Activity: what are the new clusters? (QR) | 6 min |
| 6 | The culprit: donor sex | 2 min |
| 7 | Take out 8 genes and recluster | 2 min |
| 8 | Clusters from shuffled data | 1.5 min |
| 9 | Audit the claim (vote) | 2 min |
| 10 | Before you name a cluster: a checklist, and our microglia subtypes | 1 min |
| 11 | Takeaways, worksheet, and next week | 0.5 min |
| B1-B4 | Backup: ARI in plain words; effect of k; when to keep sex genes; glossary | - |

## Deliverables

`index.qmd`, `worksheet.qmd`, `solutions.qmd`, `data/`, `R/cluster_plots.R`, `data-raw/04-clustering.R`, navbar
and home-page links, `igraph` added to `setup.qmd`, and the local deck folder with `PRESENTER_GUIDE.md`,
`CHANGES.md`, `build_deck.py`, `img/` and a QR code.

## Decisions

- 2026-12-18: angle = A + shuffled control; short microglia callback; ~20-minute deck; the TA rules above.
- Proposed: the folder is `weeks/04-louvain-leiden/`, and its URL goes on the QR code.
- Proposed: sex genes are removed to test a split, not as a rule. Sex is real biology, and in other studies it
  may be the question.

- 2026-12-18: the TA approved the plan.

### Changes made while building
- Step 2 shows a table of how many pieces each cell type is in, by resolution, instead of a cluster-by-cell-type heatmap. It answers
  "which breaks apart first?" directly.
- Step 5 shows the % of female donors in each cluster, before and after, instead of two heatmaps.
- Step 6 asks students to guess how many clusters shuffled data gives, instead of spotting the shuffled data (its map
  would give it away).
- Part of Sst Chodl also splits by sex, and L5 ET keeps a split that isn't about sex and that we can't explain. The pages say so.
- The data script is split in two: `04-clustering.R` (data) and `04-slide_figures.R` (local slide figures).

## Still to do

- [ ] TA review, then publish
- [ ] Check the deck by eye in Google Slides and the explore page on a phone
