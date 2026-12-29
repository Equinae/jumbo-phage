#!/usr/bin/env python3
"""07_robustness.py
The planned robustness checks of the pre-registration, for the main comparison (jumbo coefficient in M2), reported in
one table with the words holds / weaker / fails, plus leave-one-family-out, the size-bin check, and the 10 largest distances.
It re-uses the model code of 06_models.py, so every fit is made the same way (mixed model, family intercept, skew rule).
Reads:  data/processed/phage_features.csv
Writes: results/robustness_summary.csv   one row per check and outcome
        results/lofo.csv                 leave-one-family-out estimates
        results/sizebin_model.csv        size-bin coefficients
        results/largest_distances.csv    the 10 phages with the largest distances, for reading their records by hand
Run from the project folder:  python src/07_robustness.py      (about 10 to 25 minutes, most of it the leave-one-family-out part)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib
m06 = importlib.import_module("06_models")                 # the registered model code (fit, skew rule, covariates)

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
RES.mkdir(exist_ok=True)
OUTCOMES = {"gc_dist_pp": 0.1, "js4_dist": 0.001}           # the two primary outcomes and their log constants
COV = m06.COV
COV_NO_SOURCE = "gc_host_mean + C(gram) + integrase_flag"
COV_NO_INTEGRASE = "gc_host_mean + C(gram) + C(source)"


def main_fit(formula, y, c, data, term):
    """Fits with the skew rule and returns the main fit's estimate for one term."""
    o = m06.fit_with_rule("M2", y, c, data, formula=formula)[-1]
    r = o["res"]
    ci = r.conf_int().loc[term]
    return {"scale": o["scale"], "coef": float(r.params[term]), "ci_low": float(ci[0]), "ci_high": float(ci[1]),
            "p": float(r.pvalues[term]), "flags": ";".join(o["flags"]), "n": int(r.nobs),
            "n_jumbo": int(data["jumbo"].sum()) if "jumbo" in data else np.nan}


def word(coef, lo, hi, ref_sign):
    if np.sign(coef) != ref_sign:
        return "fails"
    return "holds" if (lo > 0 or hi < 0) else "weaker"


def main():
    allp = pd.read_csv(ROOT / "data" / "processed" / "phage_features.csv")
    allp["jumbo"] = allp["jumbo"].astype(int)
    allp["jumbo_180"] = allp["jumbo_180"].astype(int)
    allp["integrase_flag"] = allp["integrase_flag"].astype(int)
    allp["fallback_to_genus"] = allp["fallback_to_genus"].astype(bool)
    d = allp[allp["host_tier"] == 1].reset_index(drop=True)                     # the registered main data
    print(f"main data (Tier 1 hosts): {len(d)} phages, {int(d['jumbo'].sum())} jumbo, {d['family_group'].nunique()} family groups")

    M2 = m06.FORMULAS["M2"]
    M2B = m06.FORMULAS["M2b"]
    M2_NOSRC = "{y} ~ jumbo + " + COV_NO_SOURCE
    M2_NOINT = "{y} ~ jumbo + " + COV_NO_INTEGRASE
    checks = [  # name, data, formula
        ("registered M2 (reference)", d, M2),
        ("M2b: size added to the model", d, M2B),
        ("jumbo cutoff 180 kb instead of 200 kb", d.assign(jumbo=d["jumbo_180"]), M2),
        ("Tier 1 plus Tier 2 hosts", allp, M2),
        ("RefSeq records only (source left out, it is constant)", d[d["source"] == "RefSeq"], M2_NOSRC),
        ("without integrase-carrying phages (integrase flag left out)", d[d["integrase_flag"] == 0], M2_NOINT),
        ("host reference at species level only (genus fallback dropped)", d[~d["fallback_to_genus"]], M2),
    ]
    rows = []
    ref = {}
    for name, data, formula in checks:
        for y, c in OUTCOMES.items():
            r = main_fit(formula, y, c, data.reset_index(drop=True), "jumbo")
            if name.startswith("registered"):
                ref[y] = np.sign(r["coef"])
            rows.append({"check": name, "outcome": y, **r, "reading": word(r["coef"], r["ci_low"], r["ci_high"], ref[y])})
    rob = pd.DataFrame(rows)
    rob.round(4).to_csv(RES / "robustness_summary.csv", index=False)

    # ---- size bins ----
    bins = [0, 5e4, 1e5, 1.8e5, 2e5, np.inf]
    labels = ["a_under_50kb", "b_50_100kb", "c_100_180kb", "d_180_200kb", "e_200kb_plus"]
    d["size_bin"] = pd.cut(d["length"], bins=bins, labels=labels, right=False).astype(str)
    sb_rows = []
    for which, data in (("non-jumbo phages only (the registered check)", d[d["jumbo"] == 0]), ("all phages (exploratory, adds the jumbo bin)", d)):
        data = data.reset_index(drop=True)
        for y, c in OUTCOMES.items():
            o = m06.fit_with_rule("M2", y, c, data, formula="{y} ~ C(size_bin) + " + COV)[-1]
            r = o["res"]
            ci = r.conf_int()
            for term in [t for t in r.params.index if t.startswith("C(size_bin)")]:
                sb_rows.append({"data": which, "outcome": y, "scale": o["scale"], "bin_vs_under_50kb": term.split("T.")[1].rstrip("]"),
                                "coef": float(r.params[term]), "ci_low": float(ci.loc[term, 0]), "ci_high": float(ci.loc[term, 1])})
    sb = pd.DataFrame(sb_rows)
    sb.round(4).to_csv(RES / "sizebin_model.csv", index=False)

    # ---- leave one family out (families that hold a jumbo phage, plus the 10 largest families) ----
    g = d.groupby("family_group")["jumbo"].agg(n="size", nj="sum")
    left_out = sorted(set(g[g["nj"] > 0].index) | set(g.sort_values("n", ascending=False).head(10).index))
    print(f"leave-one-family-out over {len(left_out)} families, two models, two outcomes ...", flush=True)
    lofo = []
    for k, fam in enumerate(left_out):
        sub = d[d["family_group"] != fam].reset_index(drop=True)
        for y, c in OUTCOMES.items():
            for model, term in (("M2", "jumbo"), ("M1", "log10_length")):
                o = m06.fit_with_rule(model, y, c, sub)[-1]
                lofo.append({"left_out": fam, "n_left_out": int(g.loc[fam, "n"]), "jumbo_left_out": int(g.loc[fam, "nj"]), "model": model, "outcome": y,
                             "scale": o["scale"], "coef": float(o["res"].params[term])})
        if (k + 1) % 20 == 0:
            print(f"  {k + 1} of {len(left_out)} done", flush=True)
    lo = pd.DataFrame(lofo)
    lo.round(4).to_csv(RES / "lofo.csv", index=False)

    # ---- the 10 largest distances ----
    big = []
    for y in OUTCOMES:
        t = d.sort_values(y, ascending=False).head(10)
        big.append(t.assign(ranked_by=y))
    big = pd.concat(big)[["ranked_by", "accession", "phage_genus", "host_unit", "host_rank", "length", "jumbo", "gc_phage", "gc_host_mean",
                          "gc_dist_pp", "js4_dist"]]
    big.round(3).to_csv(RES / "largest_distances.csv", index=False)

    # ---- print ----
    pd.set_option("display.width", 200)
    print("\n===== B7 RESULTS =====")
    print("\nHow to read: the jumbo coefficient in each check (GC in percentage points, 4-mer on its 0-to-1 scale). Positive = jumbo phages")
    print("farther from their host. 'reading' compares with the sign of the registered M2: holds = same sign and the interval excludes zero,")
    print("weaker = same sign, interval includes zero, fails = the sign flips. The registered M2 itself is the reference.")
    show = rob[["check", "outcome", "scale", "n", "n_jumbo", "coef", "ci_low", "ci_high", "p", "flags", "reading"]].copy()
    for c in ("coef", "ci_low", "ci_high"):
        show[c] = show[c].map(lambda v: f"{v:.3f}")
    show["p"] = show["p"].map(lambda v: f"{v:.2g}")
    print(show.to_string(index=False))

    print("\nSize bins: coefficient of each size class against phages under 50 kb (same covariates, family intercept)")
    show = sb.copy()
    for c in ("coef", "ci_low", "ci_high"):
        show[c] = show[c].map(lambda v: f"{v:.3f}")
    print(show.to_string(index=False))

    print("\nLeave one family out: spread of the estimate when each family is removed in turn")
    summ = lo.groupby(["model", "outcome"])["coef"].agg(["min", "median", "max"]).reset_index()
    base = {("M2", y): rob[(rob["check"] == "registered M2 (reference)") & (rob["outcome"] == y)]["coef"].iloc[0] for y in OUTCOMES}
    for y in OUTCOMES:
        base[("M1", y)] = m06.fit_with_rule("M1", y, OUTCOMES[y], d)[-1]["res"].params["log10_length"]
    summ["all_families"] = [base[(m, y)] for m, y in zip(summ["model"], summ["outcome"])]
    summ["n_sign_flips"] = [int((np.sign(lo[(lo["model"] == m) & (lo["outcome"] == y)]["coef"]) != np.sign(b)).sum()) for m, y, b in zip(summ["model"], summ["outcome"], summ["all_families"])]
    print(summ.round(4).to_string(index=False))
    for (model, y), sub in lo.groupby(["model", "outcome"]):
        b = base[(model, y)]
        worst = sub.iloc[(sub["coef"] - b).abs().argmax()]
        print(f"  {model} {y}: removing {worst['left_out']} moves the estimate most (to {worst['coef']:.3f}; {int(worst['n_left_out'])} phages, {int(worst['jumbo_left_out'])} jumbo)")

    print("\nThe 10 phages with the largest distances, by each outcome (read their NCBI records by hand: is the host right?)")
    print(big.round(2).to_string(index=False))
    print("\nNOT RUN IN THIS SCRIPT (listed in the pre-registration; each needs an earlier step to be re-run):")
    print("  near-duplicate removal at Jaccard 0.6 and 0.95   (change the threshold in 02, then re-run 03 to 06)")
    print("  genus-level host composition, and the one-recorded-host subset")
    print("  matching threshold and 3 vs 5 controls          (they only change H2, which is descriptive because Gate 2 failed)")
    print("  negative control (shuffled hosts)                (src/07b_negative_control.py)")
    print("\nfiles: results/robustness_summary.csv, sizebin_model.csv, lofo.csv, largest_distances.csv")


if __name__ == "__main__":
    main()