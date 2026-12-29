#!/usr/bin/env python3
"""07b_negative_control.py
The negative control of the pre-registration. Each phage is given a random host from the phages of the same Gram type, the two
distances are worked out again against that wrong host, and the models are refitted. If the size trend (M1) and the jumbo
coefficient (M2) came from real phage-host links, they should disappear with wrong hosts. Done many times, this gives the
spread of results that chance (and host composition alone) produces, to compare with the real estimates.
Reads:  data/processed/phage_features.csv, phage_kmers.csv, host_composition.csv
Writes: results/negative_control.csv   one row per shuffle: the four coefficients
Run from the project folder:
  NPERM=20 python src/07b_negative_control.py     a quick test
  python src/07b_negative_control.py              1,000 shuffles (the pre-registration asks for at least 1,000), on all cores
"""
import os
import sys
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import jensenshannon

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib
m06 = importlib.import_module("06_models")

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
RES = ROOT / "results"
RES.mkdir(exist_ok=True)
NPERM = int(os.environ.get("NPERM", "1000"))
SEED = 1
S = {}                                                      # data shared with the workers


def init(state):
    S.update(state)


def one(seed):
    rng = np.random.default_rng(seed)
    d, P, Q, gc_host, host_idx, groups = S["d"], S["P"], S["Q"], S["gc_host"], S["host_idx"], S["groups"]
    new_idx = host_idx.copy()
    for idx in groups:                                      # shuffle the hosts inside each Gram type
        new_idx[idx] = host_idx[rng.permutation(idx)]
    x = d.copy()
    x["gc_host_mean"] = gc_host[new_idx]
    x["gc_dist_pp"] = (x["gc_phage"] - x["gc_host_mean"]).abs()
    x["js4_dist"] = jensenshannon(P, Q[new_idx], base=2, axis=1)
    out = {}
    for y in ("gc_dist_pp", "js4_dist"):
        for model, term in (("M1", "log10_length"), ("M2", "jumbo")):
            try:
                res, _ = m06.fit(m06.FORMULAS[model].format(y=y), x)      # raw scale, so it is comparable with the real raw fit
                out[f"{model}_{y}"] = float(res.params[term])
            except Exception:
                out[f"{model}_{y}"] = np.nan
    return out


def main():
    d = pd.read_csv(PROC / "phage_features.csv")
    d = d[d["host_tier"] == 1].reset_index(drop=True)
    d["jumbo"] = d["jumbo"].astype(int)
    d["integrase_flag"] = d["integrase_flag"].astype(int)
    km = pd.read_csv(PROC / "phage_kmers.csv").set_index("accession")
    hc = pd.read_csv(PROC / "host_composition.csv").set_index("host_unit")
    kcols = [c for c in km.columns if c in hc.columns]
    assert len(kcols) == 136, f"expected 136 word columns, found {len(kcols)}"
    P = km.loc[d["accession"], kcols].values
    units = sorted(d["host_unit"].unique())
    pos = {u: i for i, u in enumerate(units)}
    Q = hc.loc[units, kcols].values
    gc_host = hc.loc[units, "gc_host_mean"].values
    host_idx = d["host_unit"].map(pos).values
    # self-check: working the real distances out again from these files gives the numbers already in phage_features.csv
    again = jensenshannon(P, Q[host_idx], base=2, axis=1)
    assert np.abs(again - d["js4_dist"].values).max() < 1e-6, "the 4-mer distance cannot be reproduced from phage_kmers.csv and host_composition.csv"
    assert np.abs((d["gc_phage"] - gc_host[host_idx]).abs() - d["gc_dist_pp"]).max() < 1e-6, "the GC distance cannot be reproduced"
    print("SELF-CHECK PASSED: the real distances are reproduced from the files")
    groups = [np.where(d["gram"].values == g)[0] for g in d["gram"].unique()]
    print(f"{len(d)} phages, {len(units)} hosts, Gram groups: {', '.join(f'{g} ({len(i)})' for g, i in zip(d['gram'].unique(), groups))}")

    real = {}
    for y in ("gc_dist_pp", "js4_dist"):
        for model, term in (("M1", "log10_length"), ("M2", "jumbo")):
            real[f"{model}_{y}"] = float(m06.fit(m06.FORMULAS[model].format(y=y), d)[0].params[term])
    print(f"{NPERM} shuffles on {os.cpu_count()} cores ...", flush=True)
    state = {"d": d, "P": P, "Q": Q, "gc_host": gc_host, "host_idx": host_idx, "groups": groups}
    seeds = [SEED * 100000 + i for i in range(NPERM)]
    with ProcessPoolExecutor(max_workers=os.cpu_count(), mp_context=mp.get_context("spawn"), initializer=init, initargs=(state,)) as ex:
        res = list(ex.map(one, seeds, chunksize=2))
    nc = pd.DataFrame(res)
    nc.round(5).to_csv(RES / "negative_control.csv", index=False)

    rows = []
    for col in nc.columns:
        v = nc[col].dropna()
        rows.append({"model_outcome": col, "real": real[col], "shuffled_mean": v.mean(), "shuffled_2.5%": v.quantile(0.025),
                     "shuffled_97.5%": v.quantile(0.975), "share_shuffles_as_large": float((v.abs() >= abs(real[col])).mean()), "n_ok": len(v)})
    print("\n===== B7 NEGATIVE CONTROL =====")
    print("Coefficient with the real hosts, and with wrong hosts (same Gram type). M1 = size trend (per tenfold length), M2 = jumbo coefficient.")
    print("share_shuffles_as_large = share of shuffles whose coefficient is at least as large (in size, either sign) as the real one.")
    print(pd.DataFrame(rows).round(4).to_string(index=False))


if __name__ == "__main__":
    main()