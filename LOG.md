Log book

# 2026/12/27

Created github repository



refseq: 5239 records found

jumbo: 669 records found


jumbo records on disk: 669

refseq records on disk: 5239


The closest related work, tests tRNA number and lifestyle versus host composition in 154 phages, no jumbo and no matched design

# 2026/12/28

src/02_qc_and_hosts.py 

Flow table (records / jumbo):
- records parsed (with repeats): 5908
- unique accessions: 5776 / 669
- filter 1, complete genome only: 5745 / 642
- filter 2, not metagenome-derived: 5620 / 622
- filter 3, host resolved: 5458 / 617
- filter 4, near-duplicates removed (Jaccard >= 0.8): 5038 / 389

Gate 1:
- final phages: 5038 (jumbo: 389, non-jumbo: 4649)
- jumbo with tier-1 host: 368 (tier 1 + 2: 389)
- jumbo families (tier 1, known family only): 6
- jumbo with unclassified family: 154
- jumbo genera: 82, jumbo host genera: 40
- 180-200 kb phages (sensitivity set): 34
- phages with host conflict flag: 32
- phages with almost no annotation (< 10 CDS): 1
- unresolved host names: 162 phages
- Result: PASS (about 40+ jumbo with host, 6 families, 82 genera).

Notes:
- 154 of 389 jumbo phages (40%) have no family, so protein matching matters more.
- Duplicate filter removed 228 of 617 jumbo phages (37%). The ones I looked at were mostly 0.998 to 1.000 similar (same phage sequenced more than once).
- Unresolved hosts: leaving out archaea (Halorubrum, Haloarcula, Natrialba, Halobacterium), Enterobacteria, Phage, Bacteriophage, Candidatus. Archaeal phages are excluded.


## rerun

Changes made after seeing counts only (no GC or composition values looked at):
- NAME_RE now allows "sp." between genus and "phage", so names like "Shewanella sp. phage 1/40" give a Tier 2 host. Found because 5 Shewanella phages had no host field and were dropped.
- Added 7 host genera to PHYLUM (each phylum checked on NCBI Taxonomy):
  - Pseudomonadota: Mannheimia, Rheinheimera, Pasteurella, Kosakonia
  - Cyanobacteriota: Leptolyngbya, Nodularia
  - Bacillota: Brochothrix

Flow table after rerun (records / jumbo):
- unique accessions: 5776 / 669
- filter 1, complete genome only: 5745 / 642
- filter 2, not metagenome-derived: 5620 / 622
- filter 3, host resolved: 5493 / 619
- filter 4, near-duplicates removed: 5068 / 390

Gate 1 after rerun:
- final phages: 5068 (jumbo: 390, non-jumbo: 4678)
- jumbo with tier-1 host: 369 (tier 1 + 2: 390)
- jumbo families (known family only): 6
- jumbo with unclassified family: 154
- jumbo genera: 83, jumbo host genera: 41
- 180-200 kb phages: 34
- host conflict flag: 33
- almost no annotation: 1
- unresolved host names: 127 phages
- Result: PASS (same as first run).


Spot check (5 random jumbo + 5 random non-jumbo, seed 1): 10 of 10 correct for length and host.
Checked: NC_019410.1, PP496441.1, NC_070882.1 (tier 2, no host field, genus taken from name), OQ992562.1, NC_042098.1, NC_070954.1, NC_047738.1, NC_030698.1, NC_048063.1, NC_016654.1.

src/03...


- 403 hosts, 214 needed, 241 phages dropped.
- HOST GENOME CHECK: 0 hosts with 0 genomes, 10 with 1 genome, 204 with 2 or more, 9 genus fallback.
- Gate 1b: 390 jumbo with host genome, 369 Tier 1, 6 families, 83 genera. PASS.


## 2026-12-28 23:03 Preregistration frozen
- Commit: https://github.com/Equinae/jumbo-phage/commit/2ddcd83 
- Seen before freezing: flow table, Gate 1 and Gate 1b numbers, 37% jumbo removed by the duplicate step, unresolved host list, host genome counts.
- AI assistance (Claude) was used for the design and the draft. I reviewed it before committing.

## 2026-12-29
- Ran 04_features.py on the full data. 214 hosts with a reference style, 4,827 phages with both distances, 241 dropped (host not needed, none jumbo). Self-checks passed (GC matches Biopython).
- Overall checks, all phages together: phage GC vs host GC correlation 0.85. GC distance median 3.9 pp (90th percentile 14.0, max 36.6). 4-mer distance median 0.147 (90th percentile 0.287, max 0.612).
- 9 hosts with GC spread above 3 points, all genus-level or genus-fallback.
- Far tail of GC distance is mostly Pseudomonas aeruginosa low-GC phages (Wroclawvirus, Phikzvirus). No bug found, nothing removed.
- Genus-level and Tier 2 host references are about equally common among jumbo (13% / 5.4%) and non-jumbo (14% / 6.0%) phages.
- Implementation choices made before any jumbo vs non-jumbo comparison: plasmids included in a host genome; plain mean over genomes; words counted inside each record, words with N skipped; phages without a host reference left out.
