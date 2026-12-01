"""Follow-up analyses of the mg.C4-high fraction.

Usage:
    python src/followup.py --h5ad data/tms_microglia.h5ad --out results/

1. mg.C4-high fraction per mouse vs age for the full set and two reduced sets.
2. Per-gene mean log-normalised expression per mouse vs age.
3. Full-mgc4 high cells vs other cells: dam_core, oligo_control, Plp1 > 0.
4. Step 1 in males only.

Writes results/followup_*.csv. The existing analyse.py outputs are untouched.
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, os.path.dirname(__file__))
from analyse import add_age, ols_age, score_cells  # noqa: E402
from genesets import DAM_CORE, MGC4_MOUSE, OLIGO_CONTROL  # noqa: E402
from score import log_normalise  # noqa: E402

DROP_SHARED = {"Cst7", "Ctsc"}
DROP_OLIGO = {"Plp1", "Sox10", "Mapt"}
HIGH_SETS = {
    "mgc4": MGC4_MOUSE,
    "mgc4_no_cst7_ctsc": [g for g in MGC4_MOUSE if g not in DROP_SHARED],
    "mgc4_no_oligo_cst7_ctsc": [g for g in MGC4_MOUSE if g not in DROP_SHARED | DROP_OLIGO],
}


def high_flags(cells, sets, high_q=0.95):
    """Per set, True where a cell's score is above the high_q quantile of the
    youngest (3-month) cells in `cells` (the rule used in analyse.per_mouse)."""
    young = cells["age_months"] == cells["age_months"].min()
    return pd.DataFrame({s: cells[s] > cells.loc[young, s].quantile(high_q) for s in sets})


def frac_high_tests(cells, sets, min_cells=20):
    """Per-mouse mg.C4-high fraction for each set vs age: Spearman and OLS,
    BH across the sets. Thresholds are taken from the cells passed in."""
    high = high_flags(cells, sets)
    df = pd.concat([cells[["donor_id", "age_months", "sex"]], high], axis=1)
    g = df.groupby("donor_id")
    mice = g[["age_months", "sex"]].first().join(g[list(sets)].mean())
    mice["n_cells"] = g.size()
    mice = mice[mice["n_cells"] >= min_cells]
    rows = []
    for s in sets:
        rho, p = stats.spearmanr(mice["age_months"], mice[s])
        formula, coef, lo, hi, p_ols = ols_age(mice.rename(columns={s: "frac_high"}), "frac_high")
        rows.append(dict(gene_set=s, n_genes=len(sets[s]), n_mice=len(mice),
                         spearman_rho=rho, p_spearman=p, ols_model=formula,
                         age_coef=coef, age_ci_low=lo, age_ci_high=hi, p_ols=p_ols))
    out = pd.DataFrame(rows)
    out["q_spearman"] = multipletests(out["p_spearman"], method="fdr_bh")[1]
    out["q_ols"] = multipletests(out["p_ols"], method="fdr_bh")[1]
    return out


def per_gene_tests(Xn, var_names, cells, genes, min_cells=20):
    """Per-mouse mean log-normalised expression of each gene vs age (Spearman,
    BH across genes)."""
    idx = {g: i for i, g in enumerate(var_names)}
    expr = pd.DataFrame(Xn[:, [idx[g] for g in genes]].toarray(), columns=genes)
    expr["donor_id"] = cells["donor_id"].values
    g = expr.groupby("donor_id")
    mice = g[genes].mean()
    mice["n_cells"] = g.size()
    mice["age_months"] = cells.groupby("donor_id")["age_months"].first()
    mice = mice[mice["n_cells"] >= min_cells]
    rows = []
    for gene in genes:
        # A gene with the same value in every mouse (e.g. no counts in any cell)
        # has no rank correlation; it is reported but left out of the BH set.
        constant = mice[gene].nunique() == 1
        rho, p = (np.nan, np.nan) if constant else stats.spearmanr(mice["age_months"], mice[gene])
        rows.append(dict(gene=gene, n_mice=len(mice), n_cells_pos=int((expr[gene] > 0).sum()),
                         spearman_rho=rho, p_spearman=p,
                         **{f"mean_{int(a)}m": mice.loc[mice["age_months"] == a, gene].mean()
                            for a in sorted(mice["age_months"].unique())},
                         note="constant across mice, not tested" if constant else ""))
    out = pd.DataFrame(rows)
    tested = out["p_spearman"].notna()
    out.loc[tested, "q_spearman"] = multipletests(out.loc[tested, "p_spearman"], method="fdr_bh")[1]
    return out


def high_vs_other(cells, plp1_pos):
    """Full-mgc4 high cells vs the rest, per age group (cells pooled across mice)."""
    df = cells.assign(group=np.where(high_flags(cells, ["mgc4"])["mgc4"], "mgc4_high", "other"),
                      plp1_pos=plp1_pos)
    g = df.groupby(["age_months", "group"])
    out = g.agg(n_cells=("dam_core", "size"), n_mice=("donor_id", "nunique"),
                dam_core=("dam_core", "mean"), oligo_control=("oligo_control", "mean"),
                frac_plp1_pos=("plp1_pos", "mean"))
    return out.reset_index()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", default="data/tms_microglia.h5ad")
    ap.add_argument("--out", default="results")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    import anndata
    ad = anndata.read_h5ad(args.h5ad)
    if ad.obs["assay"].nunique() != 1:
        raise SystemExit("followup.py assumes a single assay; split by assay first.")
    cells = add_age(ad.obs[["donor_id", "development_stage", "sex"]].astype(str).copy())
    cells = cells.reset_index(drop=True)

    sets = dict(HIGH_SETS, dam_core=DAM_CORE, oligo_control=OLIGO_CONTROL)
    scores, used = score_cells(ad.X, ad.var_names, gene_sets=sets, seed=0)
    for s in HIGH_SETS:
        print(f"{s}: {used[s]}")
    cells = pd.concat([cells, scores], axis=1)
    pd.set_option("display.width", 200)
    fmt = {"float_format": lambda v: f"{v:.3g}", "index": False}

    t1 = frac_high_tests(cells, HIGH_SETS)
    t1.to_csv(os.path.join(args.out, "followup_frac_high.csv"), index=False)
    print("\n1. mg.C4-high fraction vs age, all mice (BH across the 3 sets)")
    print(t1.drop(columns="ols_model").to_string(**fmt))

    Xn = log_normalise(ad.X)
    t2 = per_gene_tests(Xn, np.asarray(ad.var_names), cells, MGC4_MOUSE)
    t2.to_csv(os.path.join(args.out, "followup_per_gene.csv"), index=False)
    print("\n2. per-gene mean log-normalised expression vs age (BH across tested genes)")
    print(t2.to_string(**fmt))

    plp1 = np.asarray(ad.X[:, list(ad.var_names).index("Plp1")].toarray()).ravel() > 0
    t3 = high_vs_other(cells, plp1)
    t3.to_csv(os.path.join(args.out, "followup_high_vs_other.csv"), index=False)
    print("\n3. full-mgc4 high cells vs other cells, per age group")
    print(t3.to_string(**fmt))

    males = cells[cells["sex"] == "male"].reset_index(drop=True)
    t4 = frac_high_tests(males, HIGH_SETS)
    t4.to_csv(os.path.join(args.out, "followup_frac_high_males.csv"), index=False)
    print(f"\n4. mg.C4-high fraction vs age, males only ({males['donor_id'].nunique()} mice; "
          "thresholds from 3-month male cells; BH across the 3 sets)")
    print(t4.drop(columns="ols_model").to_string(**fmt))


if __name__ == "__main__":
    main()
