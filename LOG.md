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


### threshold chosen
- Ran 05_lineage_units.py step 1 (MMseqs2, 30% identity, 50% coverage, 585,133 proteins of 4,827 phages). No outcome was loaded.
- Containment histogram among 369 Tier 1 jumbo phages: lowest point is the 0.20 to 0.25 bin (317 pairs); real-relative humps start at 0.25. At 0.1 the largest unit is 162 jumbo phages (chaining); from 0.2 to 0.3 it is stable at 49.
- Chosen linking threshold: 0.25 (right edge of the valley). Chosen before seeing any units, controls or outcomes at 0.25.
- 0 jumbo phages with fewer than 10 protein clusters.

### Gate 2 FAIL

- Threshold 0.25, chosen from the containment histogram before any controls or outcomes were seen. The first run also printed jumbo-only unit counts for thresholds 0.1 to 0.8, with no controls or outcomes shown.
- 51 units, 26 with 2 or more jumbo phages and 25 singletons. The largest unit has 49 jumbo phages (13%). Unit names are biologically coherent (for example *Phikzvirus*, T4-like).
- Only 4 units have 3 or more controls at containment 0.25 or higher, covering 50 of 369 jumbo phages. Gate 2 FAIL (4 < 8).
- For the other 22 multi-phage units, the closest non-jumbo relative has containment under 0.25 (20 of them under 0.15, the background level). Lowering the control threshold would compare jumbo phages with unrelated phages, so I did not.
- Pre-registered consequence: the H1 primary test is the jumbo coefficient in M2, labelled "taxonomic matching, not protein-based". H2 is descriptive only.

H4 bootstrap (2000 resamples of family groups, exploratory). Adding tRNA count changed the jumbo coefficient by 0.14 pp (95% interval -0.02 to 0.36) for GC distance and by 0.0025 (-0.0003 to 0.0059) for 4-mer distance. Both intervals include zero, so H4 is not supported. No mechanism claim.


## 2026-12-29 robustness checks, negative control, figure

Ran 07_robustness.py, 07_negative_control.py and 07_figure.py as planned. The scripts were not changed after seeing the results.

Jumbo coefficient in M2 (GC distance, registered value -1.73 pp). Same sign with the 180 kb cutoff (-1.49), Tier 1 plus Tier 2 (-1.76), without integrase-carrying phages (-2.22) and species-level hosts only (-1.63). The sign flips with RefSeq records only (+1.31, interval 0.46 to 2.15). Removing Straboviridae (41 jumbo phages) also flips it (+1.46); no other single family does. By section 7 of the pre-registration the M2 result is tentative.

Size. The M1 size coefficient never changes sign when one family is removed (GC 4.07 to 4.59). Size bins among non-jumbo phages, GC against under 50 kb: 50 to 100 kb +0.19 (-0.15 to 0.52), 100 to 180 kb +3.03 (2.14 to 3.91), 180 to 200 kb +2.60 (1.34 to 3.86). This is a step at about 100 kb and then a plateau, not a smooth climb. Exploratory, all phages: the jumbo bin is +1.83 (0.80 to 2.86), below the 100 to 180 kb bin (+4.72).

Negative control, 1000 shuffles of hosts within Gram type. Size trend: real 4.21, shuffled mean 2.24 (0.57 to 3.95), 0.5% of shuffles as large. Jumbo coefficient: real -1.73, shuffled range -0.89 to 2.28, 8.4% of shuffles as large in absolute value. About half of the size trend also appears with wrong hosts.

Pre-registered checks not done, and why. Near-duplicate removal at Jaccard 0.6 and 0.95, genus-level host composition, the one-recorded-host subset, and matching threshold and 3 vs 5 controls. Each needs an earlier step to be re-run and there was no time. They are listed as limitations in the README.

## 2026-12-31

Hand review of largest distances
NC_015937.1: NCBI host field is Thermus thermophilus HB27, matches the table.
NC_019521.1: NCBI lab_host field is Sphingomonas paucimobilis, matches the table.
LC727698.1: NCBI host field is Pseudomonas aeruginosa, matches the table.
The large distances are therefore not caused by wrong host names. The other 7 Wroclawvirus records in the top ten were not opened one by one.s
## 2027-01-02 B8 README, licence, environment
README written from the B4 to B7 printouts. LICENSE, environment.yml and requirements.txt added. Privacy check done, no email address in the files or in the git history. Hand review of 3 of the 10 largest distances done, all three hosts match the table. Fresh-clone test still to do.

## 2027-01-02 fresh-clone test
Cloned the repository into a clean folder and ran 06_models.py. Code check passed and all main numbers match the README. README run list now says BOOT=2000 is needed for the H4 bootstrap.
