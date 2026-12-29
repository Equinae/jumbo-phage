#!/usr/bin/env python3
"""05_lineage_units.py
Groups the jumbo phages into lineage units (by shared protein families) and picks non-jumbo control
phages for each unit. It never reads an outcome (GC or 4-mer distance).
Reads:  data/processed/phage_features.csv (only the label columns, never the distances), data/processed/proteins.faa
Writes: data/processed/lineage_units.csv     one row per jumbo phage: its unit
        data/processed/unit_controls.csv     one row per (unit, control phage)
        data/processed/unit_summary.csv      one row per unit
        data/processed/mmseqs/               protein clusters (not committed)
Two runs:
  python src/05_lineage_units.py                      1) clusters proteins, prints the histogram, stops
  THRESHOLD=0.30 python src/05_lineage_units.py       2) builds units and controls with that threshold
Optional: TIERS=12 uses Tier 1 and Tier 2 hosts (sensitivity check; default is Tier 1 only).
"""
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from scipy import sparse
from scipy.sparse.csgraph import connected_components

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
WORK = PROC / "mmseqs"

# ---- settings (the pre-registration fixes these) ----
MIN_SEQ_ID = 0.3        # proteins at 30% identity or more ...
MIN_COV = 0.5           # ... over at least 50% of their length go in the same cluster
MIN_PROTEINS = 10       # a phage with fewer protein clusters cannot be judged (same idea as "annotated")
MAX_CONTROLS = 5        # at most 5 controls per unit
MIN_JUMBO_PER_UNIT = 2  # a unit needs at least 2 jumbo phages ...
MIN_CONTROLS = 3        # ... and at least 3 controls to enter the matched analysis
GATE2_UNITS = 8         # fewer passing units than this = fall back to taxonomic matching

TIERS = os.environ.get("TIERS", "1")
TIER_MAX = 2 if TIERS == "12" else 1
SUFFIX = "_tier12" if TIER_MAX == 2 else ""
THRESHOLD = float(os.environ["THRESHOLD"]) if os.environ.get("THRESHOLD") else None

# only these columns are read from phage_features.csv; the outcome columns are never loaded
LABEL_COLS = ["accession", "jumbo", "host_tier", "phage_family", "phage_genus", "host_genus", "host_unit"]


def run_mmseqs(faa):
    exe = shutil.which("mmseqs")
    if exe is None:
        sys.exit("mmseqs not found. Run:  conda install -c conda-forge -c bioconda mmseqs2   then try again.")
    out = WORK / "clu"
    tsv = WORK / "clu_cluster.tsv"
    if tsv.exists() and tsv.stat().st_mtime >= faa.stat().st_mtime:
        print(f"using the existing clusters in {tsv.relative_to(ROOT)}")
        return tsv
    shutil.rmtree(WORK / "tmp", ignore_errors=True)
    cmd = [exe, "easy-cluster", str(faa), str(out), str(WORK / "tmp"),
           "--min-seq-id", str(MIN_SEQ_ID), "-c", str(MIN_COV), "--threads", str(os.cpu_count() or 1), "-v", "1"]
    print("running MMseqs2 (this can take 10 to 40 minutes):\n  " + " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)
    shutil.rmtree(WORK / "tmp", ignore_errors=True)
    return tsv


def containment_matrix(tsv, accs):
    """cont[i, j] = (protein clusters shared by phages i and j) / (clusters of the smaller phage)."""
    cl = pd.read_csv(tsv, sep="\t", header=None, names=["rep", "member"])
    cl["acc"] = cl["member"].str.rsplit("__", n=1).str[0]
    pos = {a: i for i, a in enumerate(accs)}
    cl = cl[cl["acc"].isin(pos)]
    cl["row"] = cl["acc"].map(pos)
    cl["col"] = pd.factorize(cl["rep"])[0]
    cl = cl[["row", "col"]].drop_duplicates()                      # a cluster counts once per phage
    A = sparse.csr_matrix((np.ones(len(cl), dtype=np.float32), (cl["row"], cl["col"])),
                          shape=(len(accs), int(cl["col"].max()) + 1))
    n = np.asarray(A.sum(axis=1)).ravel()
    inter = (A @ A.T).toarray()
    small = np.minimum.outer(n, n)
    cont = np.where(small >= MIN_PROTEINS, inter / np.maximum(small, 1), 0.0).astype(np.float32)
    np.fill_diagonal(cont, 0.0)
    return cont, n


def units_at(cont_jj, t):
    adj = sparse.csr_matrix(cont_jj >= t)
    return connected_components(adj, directed=False)[1]


def main():
    allf = pd.read_csv(PROC / "phage_features.csv", usecols=LABEL_COLS)
    assert not {"gc_dist_pp", "gc_dist_z", "js4_dist"} & set(allf.columns), "outcome column loaded by mistake"
    feats = allf[allf["host_tier"] <= TIER_MAX].reset_index(drop=True)      # the phages of this analysis
    accs = feats["accession"].tolist()
    print(f"phages used: {len(feats)} (jumbo {int(feats['jumbo'].sum())}), hosts of tier 1{' and 2' if TIER_MAX == 2 else ''} only")

    # ---- 1. protein clusters ----
    WORK.mkdir(parents=True, exist_ok=True)
    faa = WORK / "proteins_used.faa"
    if not faa.exists() or faa.stat().st_mtime < (PROC / "proteins.faa").stat().st_mtime:
        want = set(allf["accession"])                                   # cluster all measured phages once
        n_prot = 0
        with open(faa, "w") as out:
            for rec in SeqIO.parse(PROC / "proteins.faa", "fasta"):
                if rec.id.rsplit("__", 1)[0] in want:
                    out.write(f">{rec.id}\n{rec.seq}\n")
                    n_prot += 1
        print(f"wrote {n_prot} proteins of the {len(want)} measured phages")
    tsv = run_mmseqs(faa)

    # ---- 2. containment between phages ----
    cont, n_clu = containment_matrix(tsv, accs)
    isj = feats["jumbo"].values.astype(bool)
    J = np.where(isj)[0]
    N = np.where(~isj)[0]
    cjj = cont[np.ix_(J, J)]
    n_low = int((n_clu[J] < MIN_PROTEINS).sum())
    print(f"jumbo phages with fewer than {MIN_PROTEINS} protein clusters (cannot be linked): {n_low}")

    # ---- 3. the histogram (no outcomes are loaded anywhere in this script) ----
    iu = np.triu_indices(len(J), k=1)
    v = cjj[iu]
    print("\n===== CONTAINMENT AMONG JUMBO PHAGES (share of the smaller phage's protein clusters found in the other) =====")
    print(f"jumbo pairs: {len(v)}   with no shared clusters at all: {int((v == 0).sum())}")
    edges = np.round(np.arange(0, 1.0001, 0.05), 2)
    h, _ = np.histogram(v[v > 0], bins=edges)
    top = max(h.max(), 1)
    for lo, hi, c in zip(edges[:-1], edges[1:], h):
        print(f"  {lo:.2f} to {hi:.2f}  {c:7d}  {'#' * int(round(50 * c / top))}")
    best = cjj.max(axis=1)
    print("\nfor each jumbo phage, its best match among the other jumbo phages:")
    print("  " + "   ".join(f"{b:.1f}: {int((best >= b).sum())}" for b in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)))
    print("\ncandidate thresholds (jumbo phages only; nothing about outcomes or controls):")
    print("  threshold  units  units_with_2plus_jumbo  singletons  largest_unit")
    for t in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8):
        lab = units_at(cjj, t)
        sizes = np.bincount(lab)
        print(f"  {t:9.1f}  {len(sizes):5d}  {int((sizes >= 2).sum()):22d}  {int((sizes == 1).sum()):10d}  {sizes.max():12d}")
    if THRESHOLD is None:
        print("\nNo THRESHOLD given, so I stop here. Look for a gap (a valley) in the histogram, write the value and the date in LOG.md,")
        print("then run:  THRESHOLD=0.xx python src/05_lineage_units.py")
        return

    # ---- 4. lineage units: jumbo phages linked at or above the threshold form one unit ----
    t = THRESHOLD
    lab = units_at(cjj, t)
    order = pd.Series(lab).value_counts().index.tolist()                # biggest unit first
    rank = {c: i + 1 for i, c in enumerate(order)}
    unit_of = np.array([f"U{rank[c]:02d}" for c in lab])
    members = {u: J[np.where(unit_of == u)[0]] for u in sorted(set(unit_of))}

    # ---- 5. controls: nearest non-jumbo phages by containment, at most 5, all at or above the threshold ----
    ctrl_rows, summ = [], []
    for u, idx in members.items():
        score = cont[np.ix_(N, idx)].max(axis=1)
        cand = pd.DataFrame({"control": [accs[i] for i in N], "containment": score})
        cand = cand[cand["containment"] >= t].sort_values(["containment", "control"], ascending=[False, True])
        cand = cand.head(MAX_CONTROLS)
        for r in cand.itertuples(index=False):
            ctrl_rows.append({"unit": u, "control": r.control, "containment": round(float(r.containment), 3)})
        sub = feats.iloc[idx]
        cg = feats.set_index("accession").loc[cand["control"], "host_genus"] if len(cand) else pd.Series(dtype=str)
        gen = sub["phage_genus"].where(sub["phage_genus"] != "unclassified")
        summ.append({"unit": u, "threshold": t, "n_jumbo": len(idx), "n_controls": len(cand),
                     "passes": bool(len(idx) >= MIN_JUMBO_PER_UNIT and len(cand) >= MIN_CONTROLS),
                     "jumbo_genera": ";".join(f"{g}({c})" for g, c in gen.value_counts().head(3).items()) or "unclassified",
                     "jumbo_families": ";".join(sub["phage_family"].where(sub["phage_family"] != "unclassified").dropna().unique()),
                     "best_nonjumbo_containment": round(float(score.max()), 3) if len(score) else np.nan,
                     "n_host_genera": sub["host_genus"].nunique(),
                     "controls_same_host_genus": float(np.mean([g in set(sub["host_genus"]) for g in cg])) if len(cand) else np.nan})
    summary = pd.DataFrame(summ)
    controls = pd.DataFrame(ctrl_rows, columns=["unit", "control", "containment"])
    ju = pd.DataFrame({"accession": [accs[i] for i in J], "unit": unit_of})
    ju["unit_n_jumbo"] = ju["unit"].map(summary.set_index("unit")["n_jumbo"])
    ju.to_csv(PROC / f"lineage_units{SUFFIX}.csv", index=False)
    controls.to_csv(PROC / f"unit_controls{SUFFIX}.csv", index=False)
    summary.to_csv(PROC / f"unit_summary{SUFFIX}.csv", index=False)

    # ---- 6. self-checks ----
    assert ju["accession"].is_unique and len(ju) == len(J), "every jumbo phage must be in exactly one unit"
    assert not feats.set_index("accession").loc[controls["control"], "jumbo"].any(), "a control is a jumbo phage"
    assert (controls["containment"] >= t - 1e-9).all(), "a control is below the threshold"
    assert len(controls) == 0 or controls.groupby("unit").size().max() <= MAX_CONTROLS
    assert summary["unit"].is_unique and summary["n_jumbo"].sum() == len(J)
    print("\nSELF-CHECKS PASSED")

    # ---- 7. Gate 2 and sanity numbers ----
    ok = summary[summary["passes"]]
    print(f"\n===== GATE 2 (threshold {t}) =====")
    print(f"units: {len(summary)}   with 2+ jumbo: {int((summary['n_jumbo'] >= 2).sum())}   singletons: {int((summary['n_jumbo'] == 1).sum())}")
    print(f"units that pass the matching rule (2+ jumbo and 3+ controls): {len(ok)}   covering {int(ok['n_jumbo'].sum())} of {len(J)} jumbo phages")
    print(f"largest unit has {int(summary['n_jumbo'].max())} jumbo phages ({100 * summary['n_jumbo'].max() / len(J):.0f}% of all jumbo)")
    if len(ok) >= GATE2_UNITS:
        print(f"GATE 2: PASS ({len(ok)} >= {GATE2_UNITS}). The primary H1 test is the matched permutation test.")
    else:
        print(f"GATE 2: FAIL ({len(ok)} < {GATE2_UNITS}). Fall back to taxonomic matching and the M2 model, as pre-registered.")
    print("\nunits, biggest first (check that the names inside a unit make sense):")
    show = summary.head(20)[["unit", "n_jumbo", "n_controls", "passes", "best_nonjumbo_containment", "n_host_genera",
                             "controls_same_host_genus", "jumbo_genera"]]
    print(show.round(2).to_string(index=False))
    multi = summary[summary["n_jumbo"] >= MIN_JUMBO_PER_UNIT]["best_nonjumbo_containment"]
    print(f"\nunits with 2+ jumbo phages: {len(multi)}. Their closest non-jumbo relative has containment:")
    print("  " + "   ".join(f"{lo:.2f} to {hi:.2f}: {int(((multi >= lo) & (multi < hi)).sum())}"
                           for lo, hi in ((0, 0.05), (0.05, 0.1), (0.1, 0.15), (0.15, 0.2), (0.2, 0.25), (0.25, 1.01))))
    if len(ok):
        print(f"\nshare of controls that live in the same host genus as the unit's jumbo phages: "
              f"{np.nanmean(ok['controls_same_host_genus']):.2f} (average over passing units)")

if __name__ == "__main__":
    main()