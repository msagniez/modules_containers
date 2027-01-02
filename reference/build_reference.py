#!/usr/bin/env python3
"""Makes reference.tsv.gz and cell_states.tsv. Not used by the pipeline: kept to know how they were made.

    python3 build_reference.py <directory of the 3 files below> <output directory>

  atlas.h5ad      BoneMarrowMap, healthy bone marrow, 263,159 cells (CC BY 4.0)
                  https://datasets.cellxgene.cziscience.com/2cf4ad28-177f-4326-ab49-c4cb012c295d.h5ad
  ts_bm.h5ad      Tabula Sapiens, bone marrow: neutrophils, not in the previous one (CC BY 4.0)
                  https://datasets.cellxgene.cziscience.com/4aedb645-7487-4ab0-ad95-ee4db1b8eccd.h5ad
  corces.txt.gz   sorted cells of healthy bone marrow and blood in bulk RNA-seq (GSE74246)
                  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE74nnn/GSE74246/suppl/GSE74246_RNAseq_All_Counts.txt.gz

Needs h5py, numpy, pandas and scipy, and about 8 GB of memory.
"""
import re
import sys

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

GROUPS = {
    "HSC and early progenitors": ["HSC", "MPP-MkEry", "MPP-MyLy", "LMPP", "Cycling Progenitor", "MEP"],
    "Lymphoid progenitors": ["MLP", "MLP-II", "CLP", "Pre-ProB"],
    "Granulocyte-monocyte progenitors": ["Early GMP", "GMP-Mono", "GMP-Neut", "GMP-Cycle"],
    "Promonocytes": ["Early ProMono", "Late ProMono"],
    "Monocytes": ["CD14 Mono", "CD16 Mono"],
    "Dendritic cells": ["cDC2", "Pre-cDC", "cDC1", "ASDC"],
    "Plasmacytoid dendritic cells": ["pDC", "Pre-pDC", "Pre-pDC Cycling"],
    "Erythroid cells": ["Pro-Erythroblast", "CFU-E", "BFU-E", "Basophilic Erythroblast", "Polychromatic Erythroblast", "Orthochromatic Erythroblast"],
    "Megakaryocytes": ["Megakaryocyte Precursor", "Megakaryocyte"],
    "Eosinophil/basophil/mast precursors": ["EoBasoMast Precursor"],
    "B precursors": ["Pro-B VDJ", "Pro-B Cycling", "Large Pre-B", "Small Pre-B"],
    "B cells": ["Immature B", "Mature B"],
    "Plasma cells": ["Plasma Cell"],
    "T cells": ["CD4 Naive", "CD4 Central Memory", "CD8 Naive", "CD8 Effector Memory 2", "CD4 Effector Memory", "CD8 Effector Memory 1",
                "CD8 Central Memory", "CD4 Regulatory", "CD8 Tissue Resident Memory", "T Proliferating"],
    "NK cells": ["NK", "NK CD56high", "NK Proliferating"],
    "Stromal cells": ["Stromal"],
}
# Can't be told apart with Nanopore reads: one group in the results, two in the calculations below
REPORTED = {"Promonocytes": "Promonocytes and monocytes", "Monocytes": "Promonocytes and monocytes"}
# Abundance set by the protocol or the patient rather than by the cell type
EXCLUDED = r"^(MT-|MTRNR|RP[LS]\d|RPLP|RPSA|MRP[LS]\d|MALAT1$|NEAT1$|HB[ABGDEZMQ]\d?$|HBA|XIST$|IG[HKL][VDJ]|TR[ABGD][VDJ])"


def text(x):
    return np.array([v.decode() if isinstance(v, bytes) else v for v in x])


def column(table, name):
    c = table[name]
    return text(c["categories"][:])[c["codes"][:]] if isinstance(c, h5py.Group) else text(c[:])


def sums(path, label, keep):
    """Sum of the counts of the cells of each label: [labels x genes], labels, number of cells"""
    with h5py.File(path, "r") as f:
        x, lab = f["raw/X"], label(f["obs"])
        start, genes = x["indptr"][:], text(f["raw/var"][f["raw/var"].attrs["_index"]][:])
        levels = sorted({v for v in lab if keep(v)})
        codes = pd.Index(levels).get_indexer(lab)
        out = np.zeros((len(levels), len(genes)))
        for a in range(0, len(lab), 10000):
            b = min(a + 10000, len(lab))
            s, e = start[a], start[b]
            m = sp.csr_matrix((x["data"][s:e].astype("f8"), x["indices"][s:e], start[a : b + 1] - s), shape=(b - a, len(genes)))
            k = np.where(codes[a:b] >= 0)[0]
            out += (sp.csr_matrix((np.ones(len(k)), (codes[a:b][k], k)), shape=(len(levels), b - a)) @ m).toarray()
        return out, levels, np.bincount(codes[codes >= 0], minlength=len(levels)), genes


def cpm(x):
    return x / x.sum(-1, keepdims=True) * 1e6


def main(data, output):
    # 1. Mean profile of the 55 cell states of BoneMarrowMap
    group_of = {state: group for group, states in GROUPS.items() for state in states}
    order = list(group_of)
    atlas, levels, n, ids = sums(f"{data}/atlas.h5ad", lambda obs: column(obs, "AuthorCellType"), lambda v: True)
    assert set(levels) == set(order)
    i = [levels.index(s) for s in order]
    atlas, n = atlas[i], n[i]
    with h5py.File(f"{data}/atlas.h5ad", "r") as f:
        names = column(f["raw/var"], "feature_name")
        length = column(f["raw/var"], "feature_length").astype(float)
    group = np.array([group_of[s] for s in order])
    size = atlas.sum(1) / n

    # 2. Neutrophils of Tabula Sapiens (10x cells), one profile per donor
    def label(obs):
        ok = np.char.startswith(column(obs, "assay").astype(str), "10x")
        return np.where(ok, np.char.add(np.char.add(column(obs, "cell_type").astype(str), "|"), column(obs, "donor_id").astype(str)), "")
    other, lev, m, other_ids = sums(f"{data}/ts_bm.h5ad", label, lambda v: v != "")
    k = m >= 20
    other = pd.DataFrame(other[k].T, index=other_ids, columns=np.array(lev)[k]).reindex(ids)
    m = dict(zip(np.array(lev)[k], m[k]))
    in_other = other.notna().all(axis=1).values
    other = other.fillna(0)
    neutrophils = [c for c in other if c.startswith("neutrophil|") and m[c] >= 250]
    usable = ~pd.Series(names).str.match(EXCLUDED).values & in_other

    #    Difference between both laboratories, for each gene, from the cell types that both have
    pairs = {"T cells": ["CD4-positive, alpha-beta T cell", "CD8-positive, alpha-beta T cell"], "B cells": ["B cell"], "NK cells": ["natural killer cell"],
             "Plasma cells": ["plasma cell"], "Monocytes": ["classical monocyte", "monocyte"], "Dendritic cells": ["myeloid dendritic cell"],
             "HSC and early progenitors": ["hematopoietic stem cell"], "Erythroid cells": ["erythroid progenitor cell"]}
    ratio = []
    for g, types in pairs.items():
        b = other[[c for c in other if c.split("|")[0] in types]].sum(axis=1).values
        ratio.append(np.log((cpm(atlas[group == g].sum(0) * usable) + 5) / (cpm(b * usable) + 5)))
    laboratory = np.exp(np.median(ratio, axis=0))
    rows = []
    for c in neutrophils:
        x = other[c].values
        rows.append(x * laboratory * x.sum() / (x * laboratory).sum())
    #    RNA per cell, relative to the T cells
    per_cell = lambda c: other[c].sum() / m[c]
    scale = size[group == "T cells"].mean() / np.mean([per_cell(c) for c in other if "alpha-beta T cell" in c])
    x = np.vstack([atlas, rows])
    uncorrected = cpm(np.vstack([atlas, other[neutrophils].values.T]))
    size = np.concatenate([size, [per_cell(c) * scale for c in neutrophils]])
    states = order + ["Neutrophil " + c.split("|")[1] for c in neutrophils]
    group = np.append(group, ["Neutrophils"] * len(neutrophils))

    # 3. From 3' single-cell sequencing to whole transcripts: factor of each gene (at most 3) from the same cell types in bulk
    bulk = pd.read_csv(f"{data}/corces.txt.gz", sep="\t", index_col=0)
    kinds = [("rHSC|Blast|LSC", None), ("HSC|MPP|LMPP|MEP|CMP", "HSC and early progenitors"), ("CLP", "Lymphoid progenitors"),
             ("GMP", "Granulocyte-monocyte progenitors"), ("Mono", "Monocytes"), ("Ery", "Erythroid cells"), ("CD[48]", "T cells"),
             ("NK", "NK cells"), ("Bcell", "B cells")]
    kind = np.array([next((g for p, g in kinds if re.search(p, c)), None) or "" for c in bulk])
    bulk = bulk.groupby(level=0).sum().reindex(names)
    in_bulk = bulk.notna().all(axis=1).values
    bulk = bulk.fillna(0).values.T
    ratio = []
    for g in sorted(set(kind) - {""}):
        a, b = bulk[kind == g].sum(0) / length, cpm(x[group == g] * usable).mean(0)
        ratio.append(np.log((cpm(a * usable * in_bulk) + 5) / (cpm(b * in_bulk) + 5)))
    x = x * np.where(in_bulk, np.exp(np.clip(np.median(ratio, axis=0), -np.log(3), np.log(3))), 1.0)

    # 4. Genes that differ between the cell types, before the corrections: best group at least 3 times the geometric mean of the groups, and over 5 CPM
    means = np.array([uncorrected[group == g].mean(0) for g in dict.fromkeys(group)])
    specific = (means + 1).max(0) / np.exp(np.log(means + 1).mean(0)) > 3
    keep = usable & in_bulk & specific & (means.max(0) > 5) & (x.sum(0) > 50)
    table = pd.DataFrame(cpm(x)[:, keep].T, index=names[keep], columns=states).round(3).rename_axis("gene")
    table = table[~table.index.duplicated(keep=False)]
    table.to_csv(f"{output}/reference.tsv.gz", sep="\t", compression={"method": "gzip", "mtime": 0})
    pd.DataFrame({"state": states, "group": [REPORTED.get(g, g) for g in group], "rna_per_cell": size.round(0).astype(int)}).to_csv(
        f"{output}/cell_states.tsv", sep="\t", index=False)
    print(f"{table.shape[0]} genes, {table.shape[1]} cell states")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
