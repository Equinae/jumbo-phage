#!/usr/bin/env python3
"""04_features.py
Measures the "style" of every phage and every host genome (GC content and the 136 canonical
4-mer frequencies), builds each host's reference style, and computes the two outcome distances.
Reads:  data/processed/phage_meta.csv, data/processed/phage_host_units.csv, data/processed/genomes.fasta
        data/reference/host_manifest.csv, data/reference/host_units.csv, data/reference/<host>/*.fna.gz
Writes: data/processed/phage_features.csv        one row per phage: covariates and both distances (commit)
        data/processed/host_composition.csv      one row per host: mean GC, GC spread, mean 4-mer vector (commit)
        data/reference/host_genome_composition.csv  one row per host genome (136 columns, not committed)
        data/processed/phage_kmers.csv           the 136 frequencies of each phage (not committed)
Run from the project folder:
  LIMIT_GENOMES=20 python src/04_features.py     (small trial: only the first 20 host genomes)
  python src/04_features.py                      (everything; takes a while, no downloads)
"""
import gzip
import os
import random
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction
from scipy.spatial.distance import jensenshannon

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
REF = ROOT / "data" / "reference"

# ---- settings (the pre-registration fixes these) ----
K = 4                       # word length
GC_SD_FLOOR_PP = 0.5        # smallest host GC spread used for the z-version, in percentage points
SEED = 1                    # for the random genomes used in the Biopython cross-check

# letter -> number: A=0, C=1, G=2, T=3, anything else (N, R, Y ...) = 255 ("do not count")
LUT = np.full(256, 255, dtype=np.uint8)
for i, b in enumerate("ACGT"):
    LUT[ord(b)] = i
    LUT[ord(b.lower())] = i


def build_canonical():
    """Maps each of the 256 four-letter words to one of 136 groups (a word and its reverse complement together)."""
    comp = [3, 2, 1, 0]                                   # A<->T, C<->G
    canon = np.zeros(4 ** K, dtype=np.int64)
    seen = {}
    for idx in range(4 ** K):
        digits = [(idx >> (2 * (K - 1 - j))) & 3 for j in range(K)]
        rc = 0
        for d in reversed(digits):                        # reverse complement of the word
            rc = rc * 4 + comp[d]
        rep = min(idx, rc)
        if rep not in seen:
            seen[rep] = len(seen)
        canon[idx] = seen[rep]
    names = ["".join("ACGT"[(rep >> (2 * (K - 1 - j))) & 3] for j in range(K)) for rep in seen]
    return canon, names


CANON, KMER_NAMES = build_canonical()
N_FEATURES = len(KMER_NAMES)                              # 136 for K = 4
KCOLS = [f"k_{w}" for w in KMER_NAMES]


def composition(seqs):
    """seqs = one or more DNA strings (the records of one genome).
    Returns (number of A/C/G/T letters, GC percent, 136 canonical 4-mer frequencies that sum to 1)."""
    gc = 0
    acgt = 0
    counts = np.zeros(4 ** K, dtype=np.int64)
    for s in seqs:
        a = LUT[np.frombuffer(str(s).encode("ascii", "ignore"), dtype=np.uint8)]
        valid = a != 255
        acgt += int(valid.sum())
        gc += int(((a == 1) | (a == 2)).sum())
        n = len(a) - K + 1
        if n <= 0:
            continue
        idx = np.zeros(n, dtype=np.uint16)
        ok = np.ones(n, dtype=bool)
        for j in range(K):                                # word number = first*64 + second*16 + third*4 + fourth
            idx = idx * 4 + a[j:j + n]
            ok &= valid[j:j + n]                          # skip words that contain N or another odd letter
        counts += np.bincount(idx[ok], minlength=4 ** K)
    canon_counts = np.bincount(CANON, weights=counts, minlength=N_FEATURES)
    total = canon_counts.sum()
    freq = canon_counts / total if total > 0 else canon_counts
    gc_pct = 100.0 * gc / acgt if acgt else np.nan
    return acgt, gc_pct, freq


def read_host_genomes(manifest, limit=None):
    rows = []
    todo = manifest.head(limit) if limit else manifest
    for i, r in enumerate(todo.itertuples(index=False), 1):
        try:
            with gzip.open(REF / r.file, "rt") as fh:
                acgt, gc, freq = composition(str(rec.seq) for rec in SeqIO.parse(fh, "fasta"))
        except Exception as e:                            # one bad file should not stop the run
            print(f"WARNING: could not read {r.file}: {e}", flush=True)
            continue
        if acgt == 0:
            print(f"WARNING: no A/C/G/T letters in {r.file}", flush=True)
            continue
        rows.append({"host_unit": r.host_unit, "assembly": r.assembly, "n_acgt": acgt, "gc_pct": gc,
                     **dict(zip(KCOLS, freq))})
        if i % 50 == 0 or i == len(todo):
            print(f"  host genomes read: {i}/{len(todo)}", flush=True)
    return pd.DataFrame(rows)


def main():
    meta = pd.read_csv(PROC / "phage_meta.csv")
    pu = pd.read_csv(PROC / "phage_host_units.csv")
    hu = pd.read_csv(REF / "host_units.csv")
    manifest = pd.read_csv(REF / "host_manifest.csv")
    limit = int(os.environ["LIMIT_GENOMES"]) if os.environ.get("LIMIT_GENOMES") else None
    if limit:
        print(f"TRIAL RUN: only the first {limit} host genomes")

    # ---- 1. the host reference: one row per host genome, then mean and spread per host ----
    print("reading host genomes ...")
    hg = read_host_genomes(manifest, limit)
    hg.to_csv(REF / "host_genome_composition.csv", index=False)
    grp = hg.groupby("host_unit")
    host = grp.agg(n_genomes_read=("assembly", "size"), gc_host_mean=("gc_pct", "mean"),
                   gc_host_sd=("gc_pct", "std")).reset_index()      # std is empty (NaN) for a host with 1 genome
    kmean = grp[KCOLS].mean().reset_index()
    host = host.merge(hu[["host_unit", "host_rank", "fallback_to_genus"]], on="host_unit", how="left")
    host = host.merge(kmean, on="host_unit")
    host.to_csv(PROC / "host_composition.csv", index=False)
    print(f"{len(host)} hosts with a reference style")

    # ---- 2. which phages can be measured ----
    m = meta.merge(pu[["accession", "host_unit", "host_rank"]], on="accession", how="left")
    has_ref = m["host_unit"].isin(host["host_unit"])
    n_drop = int((~has_ref).sum())
    print(f"phages without a host reference (host not needed or no genome): {n_drop} (dropped)")
    m = m[has_ref].reset_index(drop=True)

    # ---- 3. the style of every phage ----
    print("reading phage genomes ...")
    want = set(m["accession"])
    acc_list, rows = [], []
    for rec in SeqIO.parse(PROC / "genomes.fasta", "fasta"):
        if rec.id in want:
            acgt, gc, freq = composition([str(rec.seq)])
            acc_list.append(rec.id)
            rows.append(np.concatenate([[acgt, gc], freq]))
    comp = pd.DataFrame(rows, columns=["n_acgt", "gc_phage"] + KCOLS)
    comp.insert(0, "accession", acc_list)
    comp.drop(columns=["n_acgt", "gc_phage"]).to_csv(PROC / "phage_kmers.csv", index=False)
    m = m.merge(comp[["accession", "n_acgt", "gc_phage"]], on="accession", how="inner")
    assert len(m) == len(want), "some phages are missing from genomes.fasta"
    P = comp.set_index("accession").loc[m["accession"], KCOLS].values

    # ---- 4. the two distances ----
    m = m.merge(host[["host_unit", "n_genomes_read", "gc_host_mean", "gc_host_sd", "fallback_to_genus"]],
                on="host_unit", how="left")
    Q = host.set_index("host_unit").loc[m["host_unit"], KCOLS].values
    m["gc_dist_pp"] = (m["gc_phage"] - m["gc_host_mean"]).abs()
    sd = m["gc_host_sd"].fillna(0.0).clip(lower=GC_SD_FLOOR_PP)      # one genome or tiny spread -> use the floor
    m["gc_dist_z"] = m["gc_dist_pp"] / sd
    m["js4_dist"] = jensenshannon(P, Q, base=2, axis=1)
    m["log10_length"] = np.log10(m["length"])
    fam = m["phage_family"].where(m["phage_family"] != "unclassified")
    gen = m["phage_genus"].where(m["phage_genus"] != "unclassified")
    m["family_group"] = fam.fillna(gen).fillna(m["accession"])        # family, else genus, else its own group

    keep = ["accession", "length", "log10_length", "jumbo", "jumbo_180", "source", "phage_family", "phage_genus",
            "family_group", "host_unit", "host_rank", "host_tier", "host_source", "host_genus", "host_species",
            "host_phylum", "gram", "host_conflict", "n_genomes_read", "fallback_to_genus", "n_cds", "n_trna",
            "integrase_flag", "annotated", "n_frac", "gc_phage", "gc_host_mean", "gc_host_sd",
            "gc_dist_pp", "gc_dist_z", "js4_dist"]
    out = m[keep].rename(columns={"n_genomes_read": "host_n_genomes"})
    out.to_csv(PROC / "phage_features.csv", index=False)

    # ---- 5. self-checks (they stop the script if something is wrong) ----
    assert N_FEATURES == 136, f"expected 136 canonical 4-mers, got {N_FEATURES}"
    assert np.allclose(P.sum(axis=1), 1.0), "a phage's 4-mer frequencies do not sum to 1"
    assert np.allclose(Q.sum(axis=1), 1.0), "a host's mean 4-mer frequencies do not sum to 1"
    assert out["accession"].is_unique
    assert out[["gc_phage", "gc_host_mean", "gc_dist_pp", "gc_dist_z", "js4_dist"]].notna().all().all(), \
        "missing value in a feature or distance"
    assert out["js4_dist"].between(0, 1).all(), "JS distance outside 0 to 1"
    clean = m[m["n_frac"] < 0.001]["accession"].tolist()
    random.Random(SEED).shuffle(clean)
    seqs = {}
    pick = set(clean[:10])
    for rec in SeqIO.parse(PROC / "genomes.fasta", "fasta"):
        if rec.id in pick:
            seqs[rec.id] = str(rec.seq)
    for acc, s in seqs.items():
        mine = float(m.loc[m["accession"] == acc, "gc_phage"].iloc[0])
        ref = 100.0 * gc_fraction(s)
        assert abs(mine - ref) < 0.05, f"GC differs from Biopython for {acc}: {mine} vs {ref}"
    print(f"\nSELF-CHECKS PASSED (GC matches Biopython on {len(seqs)} random phage genomes)")

    # ---- 6. sanity numbers (all phages together; no jumbo vs non-jumbo comparison here) ----
    print("\n===== B4 CHECKS =====")
    print(f"phages with both distances: {len(out)}  (dropped for no host reference: {n_drop})")
    print(f"phage GC %: min {out.gc_phage.min():.1f}  median {out.gc_phage.median():.1f}  max {out.gc_phage.max():.1f}")
    print(f"host mean GC %: min {out.gc_host_mean.min():.1f}  max {out.gc_host_mean.max():.1f}")
    print(f"correlation of phage GC with host GC: {out.gc_phage.corr(out.gc_host_mean):.2f}")
    q = out.gc_dist_pp.quantile([0.5, 0.9, 1.0]).round(2).tolist()
    print(f"GC distance (percentage points): median {q[0]}  90th percentile {q[1]}  max {q[2]}")
    q = out.js4_dist.quantile([0.5, 0.9, 1.0]).round(3).tolist()
    print(f"4-mer distance: median {q[0]}  90th percentile {q[1]}  max {q[2]}")
    print(f"hosts with only 1 genome read: {int((host.n_genomes_read == 1).sum())}   "
          f"hosts with GC spread above 3 points: {int((host.gc_host_sd > 3).sum())}")
    odd = host[host.gc_host_sd > 3].sort_values("gc_host_sd", ascending=False).head(10)
    if len(odd):
        print("hosts with the biggest GC spread (check these; genus-level hosts can mix species):")
        print(odd[["host_unit", "host_rank", "n_genomes_read", "gc_host_mean", "gc_host_sd"]].round(2).to_string(index=False))
    low = out[(out.gc_phage < 20) | (out.gc_phage > 80)]
    print(f"phages with GC below 20% or above 80%: {len(low)}")
    print(f"phages with more than 1% unknown letters (N): {int((out.n_frac > 0.01).sum())}")


if __name__ == "__main__":
    main()