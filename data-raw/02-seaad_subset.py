"""Week 2 data, step 1 of 2: sample nuclei from SEA-AD (DLPFC) h5ad files.

Source: Seattle Alzheimer's Disease Brain Cell Atlas (SEA-AD), Gabitto et al. 2024,
Nat Neurosci doi:10.1038/s41593-024-01774-5. CELLxGENE collection
1ca90a2d-2943-483d-b678-b809bf464c30 (CC-BY 4.0). One h5ad per subclass, DLPFC region.

Usage (any Python with anndata, scipy, pandas):
    python -I data-raw/02-seaad_subset.py <h5ad_dir> <out_dir>

<h5ad_dir> must hold the DLPFC files, named by subclass, e.g. Microglia-PVM.h5ad, Astrocyte.h5ad
(download URLs: https://api.cellxgene.cziscience.com/curation/v1/collections/1ca90a2d-2943-483d-b678-b809bf464c30).
Writes raw counts (Matrix Market, cells x genes) + metadata CSVs to <out_dir>; step 2
(02-seaad_subset.R) normalises, picks genes, runs PCA/UMAP and writes weeks/02-umap/data/.
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

SEED = 2026
BRAIN_SUBCLASSES = ["Astrocyte", "Oligodendrocyte", "OPC", "Microglia-PVM", "Endothelial", "VLMC",
                    "L5_ET", "L6b", "Chandelier", "Sst_Chodl"]
PER_SUBCLASS = 300          # whole-brain map: balanced sample per subclass
PER_SUPERTYPE_CAP = 350     # microglia map: cap per supertype so rare supertypes are visible
META_COLS = {"donor_id": "donor_id", "Class": "class_broad", "Subclass": "subclass",
             "Supertype": "supertype", "ADNC": "ADNC", "Braak stage": "braak",
             "Cognitive status": "cognitive_status", "Age at death": "age_group", "sex": "sex",
             "APOE4 status": "APOE4", "Number of UMIs": "n_umi", "Genes detected": "n_genes"}


def load(path):
    a = ad.read_h5ad(path, backed="r")
    keep = (a.obs["ADNC"].astype(str) != "Reference").to_numpy()  # drop the young neurotypical reference donors
    return a, np.flatnonzero(keep)


def extract(a, rows, label):
    rows = np.sort(rows)
    counts = sp.csr_matrix(a.raw.X[rows, :])  # raw UMI counts (X is CELLxGENE-normalised)
    meta = a.obs.iloc[rows][list(META_COLS)].rename(columns=META_COLS)
    meta.insert(0, "cell_id", [f"{label}_{i}" for i in rows])
    genes = a.raw.var["feature_name"].astype(str).to_numpy() if "feature_name" in a.raw.var else a.var["feature_name"].astype(str).to_numpy()
    return counts, meta.reset_index(drop=True), genes


def write(out, name, parts):
    genes = parts[0][2]
    assert all((p[2] == genes).all() for p in parts), "gene order differs between files"
    scipy.io.mmwrite(out / f"{name}_counts.mtx", sp.vstack([p[0] for p in parts]).tocoo())
    pd.concat([p[1] for p in parts]).to_csv(out / f"{name}_meta.csv", index=False)
    pd.Series(genes).to_csv(out / f"{name}_genes.csv", index=False, header=["gene"])


def main(h5ad_dir, out_dir):
    h5ad_dir, out = Path(h5ad_dir), Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    # 1. Whole-brain map: PER_SUBCLASS nuclei from each subclass file.
    parts = []
    for sc in BRAIN_SUBCLASSES:
        a, ok = load(h5ad_dir / f"{sc}.h5ad")
        parts.append(extract(a, rng.choice(ok, PER_SUBCLASS, replace=False), sc))
        print(sc, a.n_obs, "->", PER_SUBCLASS)
    write(out, "brain", parts)

    # 2. Microglia/PVM map: cap each supertype so rare ones are visible (NOT natural proportions).
    a, ok = load(h5ad_dir / "Microglia-PVM.h5ad")
    st = a.obs["Supertype"].astype(str).to_numpy()
    rows = np.concatenate([rng.choice(idx, min(len(idx), PER_SUPERTYPE_CAP), replace=False)
                           for s in sorted(set(st[ok])) for idx in [ok[st[ok] == s]]])
    write(out, "microglia", [extract(a, rows, "MG")])
    print("microglia map:", len(rows))

    # 3. Natural composition from ALL microglia/PVM nuclei: counts per donor x supertype.
    obs = a.obs.iloc[ok]
    comp = (obs.groupby(["donor_id", "ADNC", "Braak stage", "Supertype"], observed=True).size()
              .rename("n_cells").reset_index()
              .rename(columns={"Braak stage": "braak", "Supertype": "supertype"}))
    comp.to_csv(out / "microglia_supertype_counts.csv", index=False)
    print("composition rows:", len(comp), "donors:", comp.donor_id.nunique(), "cells:", comp.n_cells.sum())


if __name__ == "__main__":
    main(*sys.argv[1:3])
