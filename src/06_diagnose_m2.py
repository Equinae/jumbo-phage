#!/usr/bin/env python3
"""06b_diagnose_m2.py
EXPLORATORY. Why does the jumbo coefficient in M2 differ from the raw numbers? It refits the jumbo comparison
with and without the covariates and with and without the family random intercept, and looks at how the jumbo
phages are spread over family groups. Nothing here replaces the registered models. Report every line, not a pick.
Run from the project folder:  python src/06b_diagnose_m2.py
"""
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

ROOT = Path(__file__).resolve().parents[1]
d = pd.read_csv(ROOT / "data" / "processed" / "phage_features.csv")
d = d[d["host_tier"] == 1].reset_index(drop=True)
d["jumbo"] = d["jumbo"].astype(int)
d["integrase_flag"] = d["integrase_flag"].astype(int)
COV = "gc_host_mean + C(gram) + integrase_flag + C(source)"

# ---- how the jumbo phages sit in family groups ----
g = d.groupby("family_group")["jumbo"].agg(n="size", nj="sum")
jumbo_groups = g[g["nj"] > 0]
mixed = jumbo_groups[jumbo_groups["nj"] < jumbo_groups["n"]]
only = jumbo_groups[jumbo_groups["nj"] == jumbo_groups["n"]]
print(f"family groups: {len(g)}   groups with a jumbo phage: {len(jumbo_groups)}")
print(f"  jumbo-only groups (no non-jumbo phage inside): {len(only)}, holding {int(only['nj'].sum())} jumbo phages")
print(f"  mixed groups (jumbo and non-jumbo together):    {len(mixed)}, holding {int(mixed['nj'].sum())} jumbo phages")

mixed_names = set(mixed.index)

# ---- hand calculation, no model at all: inside each mixed family group, jumbo mean minus non-jumbo mean ----
print("\nBy hand, no model: raw means over all phages")
print(d.groupby("jumbo")[["gc_dist_pp", "js4_dist"]].agg(["count", "mean"]).round(3).to_string())
hand = []
for name in mixed.index:
    sub = d[d["family_group"] == name]
    j, n = sub[sub["jumbo"] == 1], sub[sub["jumbo"] == 0]
    hand.append({"family_group": name, "n_jumbo": len(j), "n_nonjumbo": len(n),
                 "gc_jumbo": j["gc_dist_pp"].mean(), "gc_nonjumbo": n["gc_dist_pp"].mean(),
                 "gc_diff": j["gc_dist_pp"].mean() - n["gc_dist_pp"].mean(),
                 "js4_diff": j["js4_dist"].mean() - n["js4_dist"].mean()})
print("\nMixed family groups, jumbo minus non-jumbo (positive = jumbo farther from host):")
print(pd.DataFrame(hand).round(3).to_string(index=False))
dm = d[d["family_group"].isin(mixed_names)]
rows = []
print("\nrecord source by jumbo (non-jumbo phages were downloaded from RefSeq only):")
print(pd.crosstab(d["jumbo"], d["source"]))
dr = d[d["source"] == "RefSeq"]
COV2 = "gc_host_mean + C(gram) + integrase_flag"          # the covariates without record source


def add(outcome, label, res, n):
    ci = res.conf_int().loc["jumbo"]
    rows.append({"outcome": outcome, "fit": label, "n": n, "jumbo_coef": res.params["jumbo"], "ci_low": ci[0], "ci_high": ci[1]})


for y in ("gc_dist_pp", "js4_dist"):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        add(y, "A  raw difference (no covariates, no families)", smf.ols(f"{y} ~ jumbo", d).fit(), len(d))
        add(y, "B  covariates, no families", smf.ols(f"{y} ~ jumbo + {COV}", d).fit(), len(d))
        add(y, "B2 covariates WITHOUT record source, no families", smf.ols(f"{y} ~ jumbo + {COV2}", d).fit(), len(d))
        add(y, "C  family intercept, no covariates", smf.mixedlm(f"{y} ~ jumbo", d, groups=d["family_group"]).fit(reml=True), len(d))
        add(y, "D  family intercept + covariates (= M2)", smf.mixedlm(f"{y} ~ jumbo + {COV}", d, groups=d["family_group"]).fit(reml=True), len(d))
        add(y, "D2 family intercept, covariates WITHOUT record source", smf.mixedlm(f"{y} ~ jumbo + {COV2}", d, groups=d["family_group"]).fit(reml=True), len(d))
        add(y, "D3 RefSeq records only, family intercept + covariates", smf.mixedlm(f"{y} ~ jumbo + {COV2}", dr, groups=dr["family_group"]).fit(reml=True), len(dr))
        if len(mixed) >= 2:
            add(y, "E  same family only (mixed groups), covariates", smf.ols(f"{y} ~ jumbo + {COV} + C(family_group)", dm)
                .fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(dm["family_group"])[0]}), len(dm))
        add(y, "F  covariates + log10 length, no families", smf.ols(f"{y} ~ jumbo + log10_length + {COV}", d).fit(), len(d))
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for y in ("gc_dist_pp", "js4_dist"):
        rd = smf.mixedlm(f"{y} ~ jumbo + {COV}", d, groups=d["family_group"]).fit(reml=True)
        print(f"\nM2 on {y}: family variance {float(rd.cov_re.iloc[0, 0]):.3f}, residual variance {rd.scale:.3f}  (a large family variance makes the model lean on within-family comparisons)")
out = pd.DataFrame(rows)
print("\nJumbo coefficient (positive = jumbo phages farther from their host). Raw scale. All exploratory.")
print(out.round(3).to_string(index=False))