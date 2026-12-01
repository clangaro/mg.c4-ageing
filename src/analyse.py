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


def parse_age_months(donor_id, stage):
    """Age in months from the Tabula Muris Senis donor_id ('24_58_M' -> 24.0).

    The Census development_stage lumps the oldest mice into '20-month-old stage
    and over', so the donor_id is the only source of their exact age. The two are
    checked against each other and anything that doesn't parse or agree raises.
    """
    d = re.match(r"(\d+)_", str(donor_id))
    s = re.fullmatch(r"(\d+)-month-old stage( and over)?", str(stage))
    if not d or not s:
        raise ValueError(f"cannot parse age from donor_id={donor_id!r}, stage={stage!r}")
    age, stage_age = float(d.group(1)), float(s.group(1))
    if (age < stage_age) if s.group(2) else (age != stage_age):
        raise ValueError(f"donor_id={donor_id!r} disagrees with stage={stage!r}")
    return age


def add_age(obs):
    """Add age_months to obs (one parse per donor/stage pair)."""
    pairs = obs[["donor_id", "development_stage"]].astype(str).drop_duplicates()
    ages = {(d, s): parse_age_months(d, s) for d, s in pairs.itertuples(index=False)}
    obs["age_months"] = [ages[(str(d), str(s))]
                         for d, s in zip(obs["donor_id"], obs["development_stage"])]
    return obs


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


def ols_age(sub, col):
    """OLS of a per-mouse measure on age (+ sex when both sexes are present).

    Returns (formula, age coefficient, 95% CI low, high, p)."""
    import statsmodels.formula.api as smf

    # Plain strings: a Census categorical keeps unused levels, which would add
    # all-zero columns to the design matrix.
    sub = sub.assign(sex=sub["sex"].astype(str))
    formula = f"{col} ~ age_months" + (" + C(sex)" if sub["sex"].nunique() > 1 else "")
    fit = smf.ols(formula, data=sub).fit()
    lo, hi = fit.conf_int().loc["age_months"]
    return formula, fit.params["age_months"], lo, hi, fit.pvalues["age_months"]


def age_tests(mice, min_cells=20):
    """Per assay and measure: Spearman rho and OLS age coefficient across mice,
    with Benjamini-Hochberg q-values across the measures of each assay."""
    from statsmodels.stats.multitest import multipletests

    small = mice["n_cells"] < min_cells
    print(f"excluded {int(small.sum())} of {len(mice)} mice with fewer than {min_cells} cells"
          + (": " + ", ".join(mice.loc[small, "donor_id"]) if small.any() else ""))
    rows = []
    for assay, sub in mice[~small].groupby("assay"):
        if sub["age_months"].nunique() < 2:
            continue
        if sub["sex"].nunique() < 2:
            print(f"{assay}: only one sex present ({sub['sex'].iloc[0]}), OLS fitted without sex")
        block = []
        for col in [c for c in sub.columns if c in GENE_SETS or c == "frac_mgc4_high"]:
            rho, p = stats.spearmanr(sub["age_months"], sub[col])
            formula, coef, lo, hi, p_ols = ols_age(sub, col)
            block.append(dict(assay=assay, measure=col, n_mice=len(sub),
                              ages=",".join(str(int(a)) for a in sorted(sub["age_months"].unique())),
                              spearman_rho=rho, p_spearman=p,
                              ols_model=formula, age_coef=coef, age_ci_low=lo, age_ci_high=hi,
                              p_ols=p_ols))
        block = pd.DataFrame(block)
        block["q_spearman"] = multipletests(block["p_spearman"], method="fdr_bh")[1]
        block["q_ols"] = multipletests(block["p_ols"], method="fdr_bh")[1]
        rows.append(block)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def shared_genes_note(gene_sets=GENE_SETS, a="mgc4", b="dam_core"):
    shared = sorted(set(gene_sets[a]) & set(gene_sets[b]))
    if shared:
        return (f"note: {', '.join(shared)} appear(s) in both {a} and {b}, "
                "so these two scores are not independent")
    return f"note: {a} and {b} share no genes"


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
    obs = add_age(obs)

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
    print(shared_genes_note())
    print(tests.to_string(index=False))
    print(contam.to_string(index=False))


if __name__ == "__main__":
    main()
