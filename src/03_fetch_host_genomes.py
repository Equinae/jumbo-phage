#!/usr/bin/env python3
"""03_fetch_host_genomes.py
For every host that the phages need, download up to 5 complete RefSeq genomes from NCBI.
Reads:  data/processed/phage_meta.csv   (made by step B2)
Writes: data/reference/<host>/<assembly>.fna.gz   one file per genome (not committed)
        data/reference/host_manifest.csv          one row per genome
        data/reference/host_units.csv             one row per host (how many genomes it got)
        data/processed/phage_host_units.csv       which host each phage is compared with
Run from the project folder:
  LIMIT_UNITS=3 python src/03_fetch_host_genomes.py     (small trial)
  COUNT_ONLY=1 python src/03_fetch_host_genomes.py      (list hosts, download nothing)
  python src/03_fetch_host_genomes.py                   (everything; safe to re-run)
"""
import gzip
import json
import os
import random
import re
import shutil
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd
from Bio import Entrez

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
REF = ROOT / "data" / "reference"

MAX_PER_UNIT = 5            # genomes kept per host
MIN_PHAGES_NO_JUMBO = 3     # a host with no jumbo phage needs at least this many phages
SEED = 1                    # makes the random pick reproducible
PAUSE = 0.4                 # seconds between NCBI requests


def slug(text):
    return re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_")


def build_units(meta):
    """One row per host unit: the species if known, otherwise the genus."""
    m = meta.copy()
    m["host_species"] = m["host_species"].fillna("")
    m["host_unit"] = m["host_species"].where(m["host_species"] != "", m["host_genus"])
    m["host_rank"] = ["species" if s else "genus" for s in m["host_species"]]
    units = (m.groupby(["host_unit", "host_rank"])
             .agg(host_genus=("host_genus", "first"), n_phages=("accession", "size"), n_jumbo=("jumbo", "sum"))
             .reset_index())
    units["needed"] = (units["n_jumbo"] >= 1) | (units["n_phages"] >= MIN_PHAGES_NO_JUMBO)
    units = units.sort_values(["n_jumbo", "n_phages", "host_unit"], ascending=[False, False, True])
    return m[["accession", "host_unit", "host_rank"]], units.reset_index(drop=True)


# ---------- NCBI calls (these need the internet) ----------
def search_ids(term, retmax):
    h = Entrez.esearch(db="assembly", term=term, retmax=retmax)
    r = Entrez.read(h)
    h.close()
    time.sleep(PAUSE)
    return r["IdList"]


def summaries(ids):
    h = Entrez.esummary(db="assembly", id=",".join(ids), report="full")
    r = Entrez.read(h, validate=False)
    h.close()
    time.sleep(PAUSE)
    return r["DocumentSummarySet"]["DocumentSummary"]


def pick_ids(name):
    """Reference genomes first, then representative genomes, then a reproducible random pick."""
    base = f'"{name}"[Organism] AND "latest refseq"[filter] AND "complete genome"[filter]'
    picked = []
    for extra in ('"reference genome"[filter]', '"representative genome"[filter]'):
        for i in search_ids(f"{base} AND {extra}", 20):
            if i not in picked:
                picked.append(i)
    picked = picked[:MAX_PER_UNIT]
    if len(picked) < MAX_PER_UNIT:
        pool = [i for i in search_ids(base, 200) if i not in picked]
        rng = random.Random(f"{SEED}-{name}")
        picked += rng.sample(pool, min(MAX_PER_UNIT - len(picked), len(pool)))
    return picked


def download(url, dest):
    tmp = dest.with_name(dest.name + ".part")
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as f:
                shutil.copyfileobj(r, f)
            with gzip.open(tmp, "rt") as g:      # check that it is a complete gzip FASTA
                if not g.readline().startswith(">"):
                    raise ValueError("file does not start with >")
                while g.read(1 << 20):
                    pass
            tmp.rename(dest)
            return True
        except Exception as e:
            print(f"    retry {attempt + 1}/3 for {url}: {e}", flush=True)
            time.sleep(5)
    if tmp.exists():
        tmp.unlink()
    return False


def fetch_unit(unit, rank, genus):
    """Returns (list of genome dicts, fallback_used). Re-uses earlier work if the folder is complete."""
    folder = REF / slug(unit)
    sel_file = folder / "_selection.json"
    if sel_file.exists():
        sel = json.loads(sel_file.read_text())
        if all((folder / g["file"]).exists() for g in sel["genomes"]):
            return sel["genomes"], sel["fallback"]
    folder.mkdir(parents=True, exist_ok=True)
    fallback = False
    ids = pick_ids(unit)
    if not ids and rank == "species":
        ids = pick_ids(genus)                    # no genome for the species: use its genus instead
        fallback = bool(ids)
    genomes = []
    for doc in (summaries(ids) if ids else []):
        ftp = str(doc.get("FtpPath_RefSeq", ""))
        if not ftp:
            continue
        url_dir = ftp.replace("ftp://", "https://")
        acc = str(doc["AssemblyAccession"])
        fname = f"{acc}.fna.gz"
        url = f"{url_dir}/{url_dir.rsplit('/', 1)[-1]}_genomic.fna.gz"
        if not (folder / fname).exists() and not download(url, folder / fname):
            print(f"  FAILED download {acc}", flush=True)
            continue
        genomes.append({"assembly": acc, "file": fname, "organism": str(doc.get("Organism", "")),
                        "category": str(doc.get("RefSeq_category", "")), "name": str(doc.get("AssemblyName", ""))})
    sel_file.write_text(json.dumps({"genomes": genomes, "fallback": fallback}))
    return genomes, fallback


def main():
    Entrez.email = os.environ["ENTREZ_EMAIL"]
    if os.environ.get("NCBI_API_KEY"):
        Entrez.api_key = os.environ["NCBI_API_KEY"]
    meta = pd.read_csv(PROC / "phage_meta.csv")
    phage_units, units = build_units(meta)
    phage_units.to_csv(PROC / "phage_host_units.csv", index=False)
    todo = units[units["needed"]]
    print(f"{len(units)} hosts in total; {len(todo)} needed "
          f"(has a jumbo phage, or at least {MIN_PHAGES_NO_JUMBO} phages)")
    print(f"phages whose host is NOT needed (they will be dropped in step B4): "
          f"{int(units.loc[~units['needed'], 'n_phages'].sum())}")
    if os.environ.get("COUNT_ONLY"):
        print(todo.head(20).to_string(index=False))
        return
    if os.environ.get("LIMIT_UNITS"):
        todo = todo.head(int(os.environ["LIMIT_UNITS"]))
        print(f"TRIAL RUN: only the first {len(todo)} hosts")
    REF.mkdir(parents=True, exist_ok=True)
    rows, summary = [], []
    for k, u in enumerate(todo.itertuples(index=False), 1):
        try:
            genomes, fallback = fetch_unit(u.host_unit, u.host_rank, u.host_genus)
        except Exception as e:
            print(f"  ERROR for {u.host_unit}: {e}", flush=True)
            genomes, fallback = [], False
        for g in genomes:
            rows.append({"host_unit": u.host_unit, "assembly": g["assembly"], "file": f"{slug(u.host_unit)}/{g['file']}",
                         "organism": g["organism"], "category": g["category"], "fallback_to_genus": fallback})
        summary.append({"host_unit": u.host_unit, "host_rank": u.host_rank, "n_phages": u.n_phages,
                        "n_jumbo": u.n_jumbo, "n_genomes": len(genomes), "fallback_to_genus": fallback})
        print(f"[{k}/{len(todo)}] {u.host_unit}: {len(genomes)} genomes" + (" (genus fallback)" if fallback else ""), flush=True)
    pd.DataFrame(rows).to_csv(REF / "host_manifest.csv", index=False)
    hs = pd.DataFrame(summary)
    hs.to_csv(REF / "host_units.csv", index=False)

    print("\n===== HOST GENOME CHECK =====")
    print(f"hosts with 0 genomes: {int((hs.n_genomes == 0).sum())}   with 1 genome: {int((hs.n_genomes == 1).sum())}"
          f"   with 2 or more: {int((hs.n_genomes >= 2).sum())}")
    print(f"hosts that used the genus fallback: {int(hs.fallback_to_genus.sum())}")
    miss = hs[hs.n_genomes == 0]
    print(f"jumbo phages whose host has no genome: {int(miss.n_jumbo.sum())}")
    miss.to_csv(REF / "missing_hosts.csv", index=False)
    if len(miss):
        print("hosts with no genome (first 20):")
        print(miss.head(20).to_string(index=False))


if __name__ == "__main__":
    main()