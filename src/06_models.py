#!/usr/bin/env python3
"""06_models.py
The pre-registered models M1, M2, M2b and M3 (mixed models with a random intercept for the family group),
the Holm correction, the skew rule, a descriptive look at the matched lineage units (H2), and the H4 bootstrap.
This is the first script that compares jumbo and non-jumbo phages on the two outcomes.
Reads:  data/processed/phage_features.csv, lineage_units.csv, unit_controls.csv, unit_summary.csv
Writes: results/models_summary.csv   every fitted model term (coefficient, interval, p, Holm p)
        results/h2_units.csv         per-unit effects of the units that pass the matching rule (descriptive)
        results/h4_bootstrap.csv     the bootstrap of the tRNA effect (only when BOOT is set)
Run from the project folder:
  python src/06_models.py                  all models, no bootstrap (about 1 minute)
  BOOT=2000 python src/06_models.py        also the 2,000-resample bootstrap for H4 (takes a while)
"""
import os
import warnings
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import skew
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
RES = ROOT / "results"
RES.mkdir(exist_ok=True)

# ---- settings (the pre-registration fixes these) ----
PRIMARY = {"gc_dist_pp": 0.1, "js4_dist": 0.001}      # the two outcomes, with the constant c for log(outcome + c)
SECOND_VERSION = {"gc_dist_z": 0.1}                    # second version of outcome 1 (not in the Holm correction)
SKEW_LIMIT = 1.0                                       # residual skewness above this -> refit on the log scale
ALPHA = 0.05
SEED = 1
BOOT = int(os.environ.get("BOOT", "0"))
COV = "gc_host_mean + C(gram) + integrase_flag + C(source)"
FORMULAS = {
    "M1": f"{{y}} ~ log10_length + {COV}",             # H3
    "M2": f"{{y}} ~ jumbo + {COV}",                    # H1 (fallback form, because Gate 2 failed)
    "M2b": f"{{y}} ~ jumbo + log10_length + {COV}",    # H1 check: jumbo-ness vs just size
    "M3": f"{{y}} ~ jumbo + n_trna + {COV}",           # H4 (exploratory)
}


def fit(formula, data):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        res = smf.mixedlm(formula, data, groups=data["family_group"]).fit(reml=True)
    flags = []
    if not res.converged:
        flags.append("not converged")
    if any("singular" in str(x.message).lower() or "boundary" in str(x.message).lower() for x in w):
        flags.append("variance at boundary")
    return res, flags


def fit_with_rule(model, y, c, data, formula=None):
    """Fits on the raw scale; if the residuals are skewed (|skewness| > 1) also on log(y + c). Returns both fits."""
    formula = formula or FORMULAS[model]
    out = []
    res, flags = fit(formula.format(y=y), data)
    sk = float(skew(res.resid))
    out.append({"scale": "raw", "res": res, "flags": flags, "skew": sk})
    if abs(sk) > SKEW_LIMIT:
        d2 = data.assign(**{f"log_{y}": np.log(data[y] + c)})
        res2, flags2 = fit(formula.format(y=f"log_{y}"), d2)
        out.append({"scale": "log", "res": res2, "flags": flags2, "skew": float(skew(res2.resid))})
    for o in out:
        o["raw_skew"] = sk
    for o in out:
        o["main"] = False
    out[-1]["main"] = True                              # the log fit is the main one only when the rule triggered
    return out


def rows_for(hyp, model, y, term, fits, n, n_groups, sd_nonjumbo):
    rows = []
    for o in fits:
        r = o["res"]
        ci = r.conf_int().loc[term]
        rows.append({"hypothesis": hyp, "model": model, "outcome": y, "scale": o["scale"], "main": o["main"],
                     "term": term, "coef": float(r.params[term]), "ci_low": float(ci[0]), "ci_high": float(ci[1]),
                     "p": float(r.pvalues[term]), "n": n, "n_groups": n_groups, "resid_skew": o["skew"], "raw_skew": o["raw_skew"],
                     "flags": ";".join(o["flags"]),
                     "std_effect": float(r.params[term]) / sd_nonjumbo if o["scale"] == "raw" else np.nan,
                     "pct_diff": 100 * (np.exp(float(r.params[term])) - 1) if o["scale"] == "log" else np.nan})
    return rows


def holm(df, hyp, term):
    """Holm correction across the two primary outcomes, using the main fit of each."""
    m = (df["hypothesis"] == hyp) & (df["term"] == term) & df["main"] & df["outcome"].isin(PRIMARY)
    idx = df.index[m]
    if len(idx) == 2:
        df.loc[idx, "p_holm"] = multipletests(df.loc[idx, "p"].values, method="holm")[1]


def read_h1(row):
    lo, hi, p = row["ci_low"], row["ci_high"], row["p_holm"]
    if p < ALPHA and row["coef"] > 0:
        return "SUPPORTED: jumbo phages are farther from their host (Holm p below 0.05, effect positive)"
    if p < ALPHA and row["coef"] < 0:
        return "OPPOSITE: jumbo phages are closer to their host (Holm p below 0.05, effect negative)"
    return "NOT SUPPORTED: no measurable difference in this dataset (Holm p at or above 0.05)"


def boot_one(args):
    seed, tasks = args
    rng = np.random.default_rng(seed)
    groups = list(G.keys())
    pick = rng.choice(len(groups), size=len(groups), replace=True)
    parts = []
    for k, gi in enumerate(pick):
        part = DATA.loc[G[groups[gi]]].copy()
        part["family_group"] = f"b{k}"
        parts.append(part)
    bd = pd.concat(parts, ignore_index=True)
    out = {}
    for y, scale, c in tasks:
        d = bd if scale == "raw" else bd.assign(**{f"log_{y}": np.log(bd[y] + c)})
        yy = y if scale == "raw" else f"log_{y}"
        try:
            r2, _ = fit(FORMULAS["M2"].format(y=yy), d)
            r3, _ = fit(FORMULAS["M3"].format(y=yy), d)
            out[y] = float(r2.params["jumbo"] - r3.params["jumbo"])
        except Exception:
            out[y] = np.nan
    return out


def init_boot(data):
    global DATA, G
    DATA = data.reset_index(drop=True)
    G = DATA.groupby("family_group").indices


def main():
    d = pd.read_csv(PROC / "phage_features.csv")
    d = d[d["host_tier"] == 1].reset_index(drop=True)                # primary analysis: Tier 1 hosts only
    d["jumbo"] = d["jumbo"].astype(int)
    d["integrase_flag"] = d["integrase_flag"].astype(int)
    d["annotated"] = d["annotated"].astype(bool)
    need = ["gc_dist_pp", "gc_dist_z", "js4_dist", "log10_length", "gc_host_mean", "gram", "integrase_flag", "source",
            "family_group", "n_trna", "jumbo"]
    assert d[need].notna().all().all(), "missing value in a model column"
    assert (d[["gc_dist_pp", "gc_dist_z", "js4_dist"]] >= 0).all().all(), "a distance is negative"
    print(f"phages in the models (Tier 1 hosts): {len(d)}   jumbo: {int(d['jumbo'].sum())}   family groups: {d['family_group'].nunique()}")
    sd_nj = {y: float(d.loc[d["jumbo"] == 0, y].std()) for y in list(PRIMARY) + list(SECOND_VERSION)}
    allout = {**PRIMARY, **SECOND_VERSION}

    # ---- sanity check of the code: with the jumbo label shuffled, the jumbo coefficient should be about zero ----
    sh = d.copy()
    sh["jumbo"] = np.random.default_rng(SEED).permutation(sh["jumbo"].values)
    r, _ = fit(FORMULAS["M2"].format(y="js4_dist"), sh)
    z = abs(r.params["jumbo"] / r.bse["jumbo"])
    assert z < 4, f"code check failed: shuffled jumbo label gives |z| = {z:.1f}"
    print(f"CODE CHECK PASSED (shuffled jumbo label: |z| = {z:.1f}, expected below 4)")

    rows = []
    # ---- M1 (H3), M2 (H1), M2b ----
    for y, c in allout.items():
        rows += rows_for("H3", "M1", y, "log10_length", fit_with_rule("M1", y, c, d), len(d), d["family_group"].nunique(), sd_nj[y])
        rows += rows_for("H1", "M2", y, "jumbo", fit_with_rule("M2", y, c, d), len(d), d["family_group"].nunique(), sd_nj[y])
        f = fit_with_rule("M2b", y, c, d)
        rows += rows_for("H1 check", "M2b", y, "jumbo", f, len(d), d["family_group"].nunique(), sd_nj[y])
        rows += rows_for("H1 check", "M2b", y, "log10_length", f, len(d), d["family_group"].nunique(), sd_nj[y])
    # ---- M3 (H4), compared with M2 on the same phages (those with 10 or more annotated genes) ----
    da = d[d["annotated"]].reset_index(drop=True)
    for y, c in allout.items():
        f2 = fit_with_rule("M2", y, c, da)
        f3 = fit_with_rule("M3", y, c, da)
        rows += rows_for("H4", "M2 (annotated only)", y, "jumbo", f2, len(da), da["family_group"].nunique(), sd_nj[y])
        rows += rows_for("H4", "M3", y, "jumbo", f3, len(da), da["family_group"].nunique(), sd_nj[y])
        rows += rows_for("H4", "M3", y, "n_trna", f3, len(da), da["family_group"].nunique(), sd_nj[y])
    tab = pd.DataFrame(rows)
    tab["p_holm"] = np.nan
    holm(tab, "H1", "jumbo")
    holm(tab, "H3", "log10_length")
    tab.round(5).to_csv(RES / "models_summary.csv", index=False)

    # ---- descriptive H2: per-unit effects for the units that pass the matching rule ----
    lu = pd.read_csv(PROC / "lineage_units.csv")
    uc = pd.read_csv(PROC / "unit_controls.csv")
    us = pd.read_csv(PROC / "unit_summary.csv")
    ok = us[us["passes"]]["unit"].tolist()
    byacc = d.set_index("accession")
    h2 = []
    for u in ok:
        jj = [a for a in lu.loc[lu["unit"] == u, "accession"] if a in byacc.index]
        cc = [a for a in uc.loc[uc["unit"] == u, "control"] if a in byacc.index]
        row = {"unit": u, "n_jumbo": len(jj), "n_controls": len(cc)}
        for y in list(PRIMARY) + list(SECOND_VERSION):
            row[f"effect_{y}"] = (byacc.loc[jj, y].mean() - byacc.loc[cc, y].mean()) / sd_nj[y]
        h2.append(row)
    h2 = pd.DataFrame(h2)
    h2.round(4).to_csv(RES / "h2_units.csv", index=False)

    # ---- print ----
    def fmt(df, cols):
        out = df[cols].copy()
        for c in ("coef", "ci_low", "ci_high", "std_effect", "pct_diff"):
            if c in out:
                out[c] = out[c].map(lambda v: "" if pd.isna(v) else f"{v:.3f}")
        for c in ("p", "p_holm"):
            if c in out:
                out[c] = out[c].map(lambda v: "" if pd.isna(v) else f"{v:.2g}")
        return out.to_string(index=False)

    print("\n===== B6 RESULTS =====")
    print("\nHow to read: a coefficient is the difference in the outcome. 'raw' = in the outcome's own units (percentage points for GC,")
    print("0-to-1 distance for 4-mer). 'log' = the skew rule triggered, so the outcome was log(distance + c); pct_diff then says")
    print("roughly how many percent larger (distance + c) is. std_effect = coefficient divided by the SD among non-jumbo phages.")
    main = tab[tab["main"]]
    print("\nSkew rule: raw_skew is the skewness of the residuals on the raw scale; above 1 (in absolute value) triggers the log scale.")
    print("resid_skew is the skewness of the residuals of the fit that is used.")
    sk = main[(main["model"].isin(["M1", "M2", "M2b"])) & (main["term"].isin(["jumbo", "log10_length"])) &
              ~((main["model"] == "M2b") & (main["term"] == "log10_length")) &
              ~((main["model"] == "M2b") & (main["term"] == "jumbo"))]
    sk = pd.concat([sk, main[(main["model"] == "M2b") & (main["term"] == "jumbo")]])
    print(fmt(sk.sort_values(["outcome", "model"]), ["model", "outcome", "raw_skew", "scale", "resid_skew", "flags"]).replace("nan", ""))

    cols = ["outcome", "scale", "coef", "ci_low", "ci_high", "p", "p_holm", "std_effect", "pct_diff"]
    h1 = main[(main["hypothesis"] == "H1") & (main["term"] == "jumbo")]
    print("\nH1, model M2: jumbo coefficient (main fit)")
    print(fmt(h1, cols))
    print("\nReading by the registered decision rule (the two primary outcomes, Holm-corrected).")
    print("Gate 2 failed, so this is the fallback test, to be labelled 'taxonomic matching, not protein-based':")
    for _, r in h1[h1["outcome"].isin(PRIMARY)].iterrows():
        print(f"  {r['outcome']:11s} {read_h1(r)}")
    print("  (gc_dist_z is the second version of outcome 1; it is shown but is not part of the Holm correction.)")
    print("\nH1 check, model M2b: with log10 length added (main fit). Does the jumbo coefficient survive?")
    print(fmt(main[(main["model"] == "M2b") & (main["term"] == "jumbo")], cols))
    print("\n  and the log10 length coefficient in that same model:")
    print(fmt(main[(main["model"] == "M2b") & (main["term"] == "log10_length")], cols))
    print("\nH3, model M1: log10 length coefficient (main fit)")
    print(fmt(main[(main["hypothesis"] == "H3")], cols))
    print("\nH2 (descriptive only, because Gate 2 failed): per-unit effect = (jumbo mean - control mean) / SD of non-jumbo phages")
    print(h2.round(2).to_string(index=False))
    for y in list(PRIMARY) + list(SECOND_VERSION):
        print(f"  units with a positive effect on {y}: {int((h2[f'effect_{y}'] > 0).sum())} of {len(h2)}")
    print("\nH4 (exploratory): jumbo coefficient without (M2) and with (M3) tRNA count, on phages with 10+ annotated genes")
    h4 = main[main["hypothesis"] == "H4"]
    m2 = h4[h4["model"] == "M2 (annotated only)"].set_index("outcome")
    m3 = h4[(h4["model"] == "M3") & (h4["term"] == "jumbo")].set_index("outcome")
    tr = h4[(h4["model"] == "M3") & (h4["term"] == "n_trna")].set_index("outcome")
    t4 = pd.DataFrame({"scale": m2["scale"], "jumbo_M2": m2["coef"], "jumbo_M3": m3["coef"], "drop": m2["coef"] - m3["coef"],
                       "tRNA_coef": tr["coef"], "tRNA_p": tr["p"]}).reset_index()
    t4["drop_pct"] = 100 * t4["drop"] / t4["jumbo_M2"]
    for c in ("jumbo_M2", "jumbo_M3", "drop", "tRNA_coef", "drop_pct"):
        t4[c] = t4[c].map(lambda v: f"{v:.3f}")
    t4["tRNA_p"] = t4["tRNA_p"].map(lambda v: f"{v:.2g}")
    print(t4.to_string(index=False))
    print("\nall coefficients: results/models_summary.csv    per-unit effects: results/h2_units.csv")

    # ---- H4 bootstrap (optional) ----
    if BOOT > 0:
        tasks = []
        for y, c in PRIMARY.items():
            sc = tab[(tab["hypothesis"] == "H4") & (tab["model"] == "M2 (annotated only)") & tab["main"] &
                     (tab["outcome"] == y)].iloc[0]["scale"]
            tasks.append((y, sc, c))
        print(f"\nH4 bootstrap: {BOOT} resamples of family groups, {os.cpu_count()} workers ...", flush=True)
        seeds = [(SEED * 100000 + i, tasks) for i in range(BOOT)]
        with ProcessPoolExecutor(max_workers=os.cpu_count(), mp_context=mp.get_context("spawn"),
                                 initializer=init_boot, initargs=(da,)) as ex:
            res = list(ex.map(boot_one, seeds, chunksize=4))
        bt = pd.DataFrame(res)
        bt.to_csv(RES / "h4_bootstrap.csv", index=False)
        out = []
        for y, sc, c in tasks:
            f2 = tab[(tab["hypothesis"] == "H4") & (tab["model"] == "M2 (annotated only)") & tab["main"] & (tab["outcome"] == y)].iloc[0]
            f3 = tab[(tab["hypothesis"] == "H4") & (tab["model"] == "M3") & tab["main"] & (tab["outcome"] == y) & (tab["term"] == "jumbo")].iloc[0]
            v = bt[y].dropna()
            out.append({"outcome": y, "scale": sc, "jumbo_M2": f2["coef"], "jumbo_M3": f3["coef"], "drop": f2["coef"] - f3["coef"],
                        "boot_ci_low": v.quantile(0.025), "boot_ci_high": v.quantile(0.975), "resamples_ok": len(v)})
        print(pd.DataFrame(out).round(4).to_string(index=False))
        print("If the interval of the drop excludes zero, adding tRNA count statistically accounts for part of the jumbo effect.")
        print("That is an overlap, not a mechanism.")
    else:
        print("\nH4 bootstrap not run (set BOOT=2000 to run it).")


if __name__ == "__main__":
    main()