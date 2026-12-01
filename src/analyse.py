"""Does an mg.C4-like microglial state expand with age in mouse brain?

Usage:
    python src/analyse.py --h5ad data/tms_microglia.h5ad --out results/

The mouse is the unit of analysis: cells are scored, then summarised per mouse
(separately for each assay), and age is tested across mice, not cells.
"""

import argparse
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(__file__))
from genesets import GENE_SETS  # noqa: E402
from score import log_normalise, score_genes  # noqa: E402


def parse_age_months(stage):
    """'18 month-old stage' -> 18.0; anything else -> NaN."""
    m = re.search(r"(\d+)\s*month", str(stage))
    return float(m.group(1)) if m else np.nan


def score_cells(X_counts, var_names, gene_sets=GENE_SETS, seed=0):
    Xn = log_normalise(X_counts)
    out, used = {}, {}
    for name, genes in gene_sets.items():
        try:
            out[name], used[name] = score_genes(Xn, var_names, genes, seed=seed)
        except ValueError:
            used[name] = []
    return pd.DataFrame(out), used


def per_mouse(obs, scores, high_q=0.95):
    """Per-mouse mean score and fraction of mg.C4-high cells.

    'High' = above the high_q quantile of mgc4 scores in the youngest age
    group of the same assay.
    """
    df = pd.concat([obs.reset_index(drop=True), scores.reset_index(drop=True)], axis=1)
    df["mgc4_high"] = False
    for assay, sub in df.groupby("assay", observed=True):
        young = sub["age_months"].min()
        thr = sub.loc[sub["age_months"] == young, "mgc4"].quantile(high_q)
        df.loc[sub.index, "mgc4_high"] = sub["mgc4"] > thr
    agg = {c: "mean" for c in scores.columns}
    agg.update(mgc4_high="mean", age_months="first", sex="first")
    g = df.groupby(["assay", "donor_id"], observed=True).agg(agg)
    g["n_cells"] = df.groupby(["assay", "donor_id"], observed=True).size()
    return g.rename(columns={"mgc4_high": "frac_mgc4_high"}).reset_index(), df


def age_tests(mice, min_cells=20):
    rows = []
    for assay, sub in mice[mice["n_cells"] >= min_cells].groupby("assay"):
        for col in [c for c in sub.columns if c in GENE_SETS or c == "frac_mgc4_high"]:
            if sub["age_months"].nunique() < 2:
                continue
            rho, p = stats.spearmanr(sub["age_months"], sub[col])
            rows.append(dict(assay=assay, measure=col, n_mice=len(sub),
                             ages=",".join(str(int(a)) for a in sorted(sub["age_months"].unique())),
                             spearman_rho=rho, p=p))
    return pd.DataFrame(rows)


def contamination_check(cells):
    """Per-cell correlation of mg.C4 score with an oligodendrocyte gene score
    built from genes outside the mg.C4 set."""
    rows = []
    for assay, sub in cells.groupby("assay", observed=True):
        if "oligo_control" in sub:
            rho, p = stats.spearmanr(sub["mgc4"], sub["oligo_control"])
            rows.append(dict(assay=assay, rho_mgc4_vs_oligo=rho, p=p, n_cells=len(sub)))
    return pd.DataFrame(rows)


def plot(mice, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    measures = [m for m in ["frac_mgc4_high", "mgc4", "mgc4_no_oligo", "oligo_control", "dam_core"]
                if m in mice]
    assays = list(mice["assay"].unique())
    fig, axes = plt.subplots(len(assays), len(measures),
                             figsize=(3 * len(measures), 2.8 * len(assays)), squeeze=False)
    for i, a in enumerate(assays):
        sub = mice[mice["assay"] == a]
        for j, m in enumerate(measures):
            ax = axes[i, j]
            ax.scatter(sub["age_months"], sub[m], s=18, color="#3b6ea5")
            ax.set_xlabel("age (months)")
            ax.set_title(f"{m}\n{a}", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "age_vs_scores.png"), dpi=150)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", default="data/tms_microglia.h5ad")
    ap.add_argument("--out", default="results")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    import anndata
    ad = anndata.read_h5ad(args.h5ad)
    obs = ad.obs[["donor_id", "development_stage", "sex", "assay"]].copy()
    obs["assay"] = obs["assay"].astype(str)
    obs["donor_id"] = obs["donor_id"].astype(str)
    obs["age_months"] = obs["development_stage"].map(parse_age_months)
    keep = obs["age_months"].notna().values
    ad, obs = ad[keep], obs[keep]

    scores, used = score_cells(ad.X, ad.var_names, seed=0)
    for k, v in used.items():
        print(f"{k}: {len(v)} genes used: {v}")
    mice, cells = per_mouse(obs, scores)
    tests = age_tests(mice)
    contam = contamination_check(cells)

    mice.to_csv(os.path.join(args.out, "per_mouse.csv"), index=False)
    tests.to_csv(os.path.join(args.out, "age_tests.csv"), index=False)
    contam.to_csv(os.path.join(args.out, "contamination_check.csv"), index=False)
    plot(mice, args.out)
    print(tests.to_string(index=False))
    print(contam.to_string(index=False))


if __name__ == "__main__":
    main()
