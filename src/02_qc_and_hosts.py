import glob
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import sourmash
from Bio import SeqIO
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"
OUT.mkdir(parents=True, exist_ok=True)


JUMBO_BP = 200_000          # primary jumbo cutoff
JUMBO_SENS_BP = 180_000     # sensitivity cutoff
SKETCH_K = 21               # k-mer size for the duplicate check
SKETCH_SCALED = 100         # keep about 1 in 100 k-mers
DEREP_JACCARD = 0.8         # at or above this = "same phage", keep one
MIN_CDS_ANNOTATED = 10      # fewer CDS than this = record is basically unannotated

PHYLUM = {}
for phylum, genera in {
    "Pseudomonadota": """Pseudomonas Escherichia Salmonella Klebsiella Vibrio Acinetobacter Shigella Yersinia
        Proteus Serratia Cronobacter Citrobacter Enterobacter Erwinia Pectobacterium Dickeya Pantoea Ralstonia
        Xanthomonas Burkholderia Stenotrophomonas Achromobacter Bordetella Aeromonas Agrobacterium Rhizobium
        Sinorhizobium Brucella Caulobacter Legionella Shewanella Alteromonas Pseudoalteromonas Halomonas
        Roseobacter Ruegeria Sulfitobacter Celeribacter Dinoroseobacter Rhodobacter Paracoccus Methylobacterium
        Azospirillum Edwardsiella Hafnia Morganella Providencia Raoultella Plesiomonas Xylella Photobacterium
        Aliivibrio Moraxella Haemophilus Neisseria Francisella Bdellovibrio Cupriavidus Variovorax Delftia
        Comamonas Acidovorax Ochrobactrum Brevundimonas Sphingomonas Novosphingobium Bradyrhizobium
        Mesorhizobium Gluconobacter Acetobacter Lelliottia Kluyvera Marinomonas Idiomarina Thalassomonas Mannheimia Rheinheimera Pasteurella Kosakonia""",
    "Bacillota": """Bacillus Staphylococcus Streptococcus Lactococcus Enterococcus Listeria Clostridium
        Clostridioides Lactobacillus Lacticaseibacillus Lactiplantibacillus Limosilactobacillus Levilactobacillus
        Leuconostoc Oenococcus Pediococcus Paenibacillus Brevibacillus Geobacillus Lysinibacillus Weissella
        Priestia Anoxybacillus Exiguobacterium Faecalibacterium Ruminococcus Peptoclostridium Streptococcus Brochothrix""",
    "Actinomycetota": """Mycobacterium Mycolicibacterium Gordonia Streptomyces Arthrobacter Rhodococcus
        Microbacterium Corynebacterium Cutibacterium Propionibacterium Nocardia Tsukamurella Brevibacterium
        Micrococcus Actinomyces Bifidobacterium Rothia Janibacter Kitasatospora Nocardioides Dietzia
        Paenarthrobacter Glutamicibacter Pseudarthrobacter Gardnerella Cellulosimicrobacter Curtobacterium
        Clavibacter Leifsonia Agromyces Frankia Salinispora Mycolicibacter""",
    "Bacteroidota": """Bacteroides Flavobacterium Cellulophaga Prevotella Porphyromonas Capnocytophaga
        Polaribacter Formosa Zobellia Croceibacter Tenacibaculum Chryseobacterium Elizabethkingia Riemerella
        Myroides Parabacteroides Cytophaga Dokdonia""",
    "Cyanobacteriota": "Synechococcus Prochlorococcus Synechocystis Anabaena Nostoc Microcystis Cyanobium Planktothrix Leptolyngbya Nodularia",
    "Campylobacterota": "Campylobacter Helicobacter Arcobacter",
    "Deinococcota": "Thermus Deinococcus",
    "Fusobacteriota": "Fusobacterium",
    "Spirochaetota": "Leptospira Borrelia Treponema",
    "Mycoplasmatota": "Mycoplasma Spiroplasma Acholeplasma",
}.items():
    for g in genera.split():
        PHYLUM[g] = phylum
GRAM_POSITIVE_PHYLA = {"Bacillota", "Actinomycetota"}  # approximate, by phylum (state this in the README)

BAD_GENERA = {"Enterobacteria", "Bacteria", "Bacterium", "Uncultured", "Unknown", "Unidentified",
              "Environmental", "Gamma", "Alpha", "Candidatus", "Marine", "Cyanophage", "Phage", "Virus",
              "Synthetic"}
NOT_SPECIES = {"sp", "spp", "cf", "aff", "subsp", "bacterium", "phage"}
NAME_RE = re.compile(r"^([A-Z][a-z]+)\s+(?:sp\.?\s+)?(?:phage|virus|bacteriophage)\b")
INTEGRASE_RE = re.compile(r"integrase|excisionase|site-specific recombinase|(tyrosine|serine) recombinase", re.I)


def norm_host(text):
    """'Pseudomonas aeruginosa PAO1' -> ('Pseudomonas', 'Pseudomonas aeruginosa'). (None, None) if unusable."""
    if not text:
        return None, None
    text = re.sub(r"\(.*?\)", " ", text).replace(",", " ")
    toks = text.split()
    if not toks or not re.fullmatch(r"[A-Z][a-z]+", toks[0]) or toks[0] in BAD_GENERA:
        return None, None
    genus = toks[0]
    species = None
    if len(toks) > 1 and re.fullmatch(r"[a-z]+", toks[1]) and toks[1] not in NOT_SPECIES:
        species = f"{genus} {toks[1]}"
    return genus, species


def host_from_name(organism, definition):
    """'Bacillus phage G' -> 'Bacillus' (genus only; this is the low-confidence Tier 2)."""
    for text in (organism, definition):
        m = NAME_RE.match(text or "")
        if m and m.group(1) not in BAD_GENERA:
            return m.group(1)
    return None


def parse_record(rec, source_file):
    quals = {}
    for f in rec.features:
        if f.type == "source":
            quals = f.qualifiers
            break
    organism = rec.annotations.get("organism", "")
    tax = rec.annotations.get("taxonomy", [])
    family = next((t for t in tax if t.endswith("viridae")), None)
    genus = next((t for t in reversed(tax) if t.endswith("virus")), None)
    cds = [f for f in rec.features if f.type == "CDS"]
    n_trna = sum(1 for f in rec.features if f.type == "tRNA")
    products = " ".join(" ".join(f.qualifiers.get("product", [])) for f in cds)
    prots = []
    for i, f in enumerate(cds):
        tr = f.qualifiers.get("translation", [""])[0]
        if tr:
            prots.append((f"{rec.id}__{i:04d}", tr))
    seq = str(rec.seq).upper()
    meta = {
        "accession": rec.id,
        "definition": rec.description,
        "organism": organism,
        "phage_family": family or "unclassified",
        "phage_genus": genus or "unclassified",
        "length": len(seq),
        "source": "RefSeq" if rec.id.startswith(("NC_", "NZ_")) else "GenBank",
        "host_qual": quals.get("host", [""])[0],
        "lab_host_qual": quals.get("lab_host", [""])[0],
        "isolation_source": quals.get("isolation_source", [""])[0],
        "collection_date": quals.get("collection_date", [""])[0],
        "environmental_flag": ("environmental_sample" in quals) or ("metagenome_source" in quals),
        "n_cds": len(cds),
        "n_trna": n_trna,
        "integrase_flag": bool(INTEGRASE_RE.search(products)),
        "annotated": len(cds) >= MIN_CDS_ANNOTATED,
        "n_frac": round(1 - sum(seq.count(b) for b in "ACGT") / max(len(seq), 1), 6),
        "raw_file": source_file,
    }
    return meta, seq, prots


def assign_host(row):
    """Tier 1 = /host or /lab_host qualifier. Tier 2 = genus read from the phage's name."""
    cands = []
    g, s = norm_host(row["host_qual"])
    if g:
        cands.append((1, "host", g, s))
    g, s = norm_host(row["lab_host_qual"])
    if g:
        cands.append((1, "lab_host", g, s))
    g = host_from_name(row["organism"], row["definition"])
    if g:
        cands.append((2, "name", g, None))
    for tier, src, genus, species in cands:
        if genus in PHYLUM:
            name_genus = host_from_name(row["organism"], row["definition"])
            return pd.Series({
                "host_tier": tier, "host_source": src, "host_genus": genus, "host_species": species,
                "host_phylum": PHYLUM[genus],
                "gram": "positive" if PHYLUM[genus] in GRAM_POSITIVE_PHYLA else "negative",
                "host_conflict": bool(name_genus and name_genus != genus),
                "host_unresolved_text": ""})
    text = row["host_qual"] or row["lab_host_qual"] or (cands[0][2] if cands else row["organism"])
    return pd.Series({"host_tier": np.nan, "host_source": "", "host_genus": "", "host_species": "",
                      "host_phylum": "", "gram": "", "host_conflict": False, "host_unresolved_text": text})


def sketch_hashes(seq):
    mh = sourmash.MinHash(n=0, ksize=SKETCH_K, scaled=SKETCH_SCALED)
    mh.add_sequence(seq, force=True)
    return np.array(sorted(mh.hashes), dtype=np.uint64)


def dereplicate(df, seqs):
    """Greedy: go through phages in priority order (RefSeq first, then longest). Keep a phage unless it is
    at or above DEREP_JACCARD to one already kept."""
    df = df.sort_values(["source", "length", "accession"], ascending=[False, False, True]).reset_index(drop=True)
    # 'RefSeq' sorts before 'GenBank' only when descending, which is why source is sorted descending above
    hashes = [sketch_hashes(seqs[a]) for a in df["accession"]]
    n = np.array([len(h) for h in hashes])
    allh = np.concatenate(hashes)
    uniq, inv = np.unique(allh, return_inverse=True)
    cols = np.repeat(np.arange(len(hashes)), n)
    A = sparse.csr_matrix((np.ones(len(inv), dtype=np.int32), (inv, cols)), shape=(len(uniq), len(hashes)))
    S = (A.T @ A).tocsr()
    kept = np.zeros(len(df), dtype=bool)
    rep, jac_to_rep = [""] * len(df), [np.nan] * len(df)
    for i in range(len(df)):
        row = S.getrow(i)
        idx, inter = row.indices, row.data.astype(float)
        m = kept[idx]
        idx, inter = idx[m], inter[m]
        if len(idx):
            jac = inter / np.maximum(n[i] + n[idx] - inter, 1)
            j = int(jac.argmax())
            if jac[j] >= DEREP_JACCARD:
                rep[i], jac_to_rep[i] = df.loc[idx[j], "accession"], round(float(jac[j]), 3)
                continue
        kept[i] = True
    df["dedup_kept"] = kept
    df["dedup_rep"] = rep
    df["dedup_jaccard"] = jac_to_rep
    return df


def main():
    files = sorted(glob.glob(str(RAW / "*.gb")))
    if not files:
        sys.exit("No .gb files in data/raw/. Run B1 first.")
    flow = []

    def log(step, df):
        flow.append({"step": step, "n_records": len(df), "n_jumbo": int((df["length"] >= JUMBO_BP).sum())})
        print(f"{step:55s} {len(df):7d}   jumbo: {flow[-1]['n_jumbo']}")

    # ---- 1. parse everything (a record can appear in both downloads) ----
    rows, seqs, prots = [], {}, {}
    n_parsed = 0
    for fi, fn in enumerate(files, 1):
        try:
            for rec in SeqIO.parse(fn, "genbank"):
                n_parsed += 1
                if rec.id in seqs:
                    continue  # exact accession repeat: keep the first copy only
                meta, seq, pr = parse_record(rec, Path(fn).name)
                rows.append(meta)
                seqs[rec.id], prots[rec.id] = seq, pr
        except Exception as e:  # a broken file should not kill the whole run
            print(f"WARNING: could not read {fn}: {e}")
        if fi % 10 == 0 or fi == len(files):
            print(f"  read {fi}/{len(files)} files, {n_parsed} records so far")
    allrec = pd.DataFrame(rows)
    flow.append({"step": "records parsed (with repeats)", "n_records": n_parsed,
                 "n_jumbo": np.nan})
    log("unique accessions (repeats removed)", allrec)

    allrec["removed_reason"] = ""
    allrec["jumbo"] = allrec["length"] >= JUMBO_BP
    allrec["jumbo_180"] = allrec["length"] >= JUMBO_SENS_BP

    def apply(mask_bad, reason, step):
        """mask_bad = True for rows to remove (only among rows still alive)."""
        alive = allrec["removed_reason"] == ""
        allrec.loc[alive & mask_bad, "removed_reason"] = reason
        log(step, allrec[allrec["removed_reason"] == ""])

    # ---- 2. filters, in the order of the plan ----
    d = allrec["definition"]
    complete = d.str.contains(r"complete (?:genome|sequence)", case=False, regex=True) & \
        ~d.str.contains(r"partial|unverified|incomplete", case=False, regex=True)
    apply(~complete, "not_complete", "filter 1: complete genome only")

    meta_bad = d.str.contains(r"uncultured|metagenom|environmental sample", case=False, regex=True) | \
        allrec["organism"].str.contains(r"uncultured|metagenom", case=False, regex=True) | allrec["environmental_flag"]
    apply(meta_bad, "metagenome", "filter 2: not metagenome-derived")

    hostcols = allrec.apply(assign_host, axis=1)
    allrec = pd.concat([allrec, hostcols], axis=1)
    apply(allrec["host_genus"] == "", "no_host", "filter 3: host resolved (tier 1 or 2)")

    # ---- 3. near-duplicate removal ----
    alive = allrec[allrec["removed_reason"] == ""].copy()
    print("sketching genomes for duplicate removal (a few minutes for thousands of phages) ...")
    dd = dereplicate(alive, seqs)
    dropped = dd.loc[~dd["dedup_kept"], "accession"]
    allrec = allrec.merge(dd[["accession", "dedup_rep", "dedup_jaccard"]], on="accession", how="left")
    allrec.loc[allrec["accession"].isin(dropped), "removed_reason"] = "near_duplicate"
    log(f"filter 4: near-duplicates removed (Jaccard >= {DEREP_JACCARD})", allrec[allrec["removed_reason"] == ""])

    final = allrec[allrec["removed_reason"] == ""].drop(columns=["removed_reason"]).reset_index(drop=True)
    final["host_tier"] = final["host_tier"].astype(int)

    # ---- 4. write everything ----
    allrec.to_csv(OUT / "phage_meta_all.csv", index=False)
    final.to_csv(OUT / "phage_meta.csv", index=False)
    pd.DataFrame(flow).to_csv(OUT / "flow_table.csv", index=False)
    (OUT / "accessions_frozen.txt").write_text("\n".join(sorted(final["accession"])) + "\n")
    unres = allrec[allrec["removed_reason"] == "no_host"].copy()
    unres["first_word"] = unres["host_unresolved_text"].fillna("").str.split().str[0].fillna("(none)")
    (unres.groupby("first_word").agg(n_phages=("accession", "size"), example=("host_unresolved_text", "first"))
     .sort_values("n_phages", ascending=False).reset_index().to_csv(OUT / "unresolved_hosts.csv", index=False))
    with open(OUT / "genomes.fasta", "w") as g, open(OUT / "proteins.faa", "w") as p:
        for a in final["accession"]:
            g.write(f">{a}\n{seqs[a]}\n")
            for pid, tr in prots[a]:
                p.write(f">{pid}\n{tr}\n")

    # ---- 5. self-checks ----
    assert final["accession"].is_unique, "duplicate accessions in final table"
    assert (final["host_genus"] != "").all() and (final["host_phylum"] != "").all(), "row without host"
    assert (final["jumbo"] == (final["length"] >= JUMBO_BP)).all()
    print("\nSELF-CHECKS PASSED")

    # ---- 6. Gate 1 numbers ----
    j = final[final["jumbo"]]
    j1 = j[j["host_tier"] == 1]
    print("\n===== GATE 1 =====")
    print(f"final phages: {len(final)}  (jumbo: {len(j)}, non-jumbo: {len(final) - len(j)})")
    print(f"jumbo with tier-1 host: {len(j1)}   (tier 1 + 2: {len(j)})")
    print(f"jumbo families (tier 1, known family only): {j1.loc[j1['phage_family'] != 'unclassified', 'phage_family'].nunique()}")
    print(f"jumbo with unclassified family: {(j['phage_family'] == 'unclassified').sum()}")
    print(f"jumbo genera: {j['phage_genus'].nunique()}   jumbo host genera: {j['host_genus'].nunique()}")
    print(f"180-200 kb phages (sensitivity set): {int(((final['length'] >= JUMBO_SENS_BP) & (~final['jumbo'])).sum())}")
    print(f"phages with host conflict flag: {int(final['host_conflict'].sum())}")
    print(f"phages with almost no annotation (< {MIN_CDS_ANNOTATED} CDS): {int((~final['annotated']).sum())}")
    print(f"unresolved host names written to data/processed/unresolved_hosts.csv ({len(unres)} phages)")


if __name__ == "__main__":
    main()