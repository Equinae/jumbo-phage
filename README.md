# Do giant phages decouple from their host's sequence composition?

A pre-registered, fully computational study of tailed-phage genomes (Caudoviricetes) from NCBI, comparing how far each phage's base composition sits from the composition of its recorded host.

Author: Nikoloz Vekua. Status: analysis complete, December 2026. Not peer reviewed.
Pre-registration: `PREREGISTRATION.md` (commit 2ddcd83, 28 December 2026), committed before any phage-to-host distance was computed. Every decision made after that is in `LOG.md`.

## Question

Jumbo phages have genomes of 200 kb or more. Many phage genomes resemble their host in GC content and in short-word usage. Do jumbo phages stay as close to their host's composition as smaller phages, and does the answer differ from their non-jumbo relatives?

Two outcomes, both measured per phage against the average of up to 5 complete genomes of its host:

- GC difference, in percentage points.
- Distance in 4-letter word usage: Jensen-Shannon distance (base 2) between canonical 4-mer frequencies (136 words), from 0 to 1.

Related work: the closest study I found is Ross and Doore, bioRxiv 2026, doi:10.64898/2026.03.19.712862. I did not find a prior study testing this exact question, but I may have missed one.

## Key result

Phages with genomes of 100 to 200 kb sit about 3 percentage points of GC farther from their host than phages under 100 kb, and the 4-mer distance shows the same step. The size trend keeps its sign when any one family is left out, and it is larger than what random hosts of the same Gram type give (0.5% of 1,000 shuffles are as large), although about half of the trend also appears against wrong hosts.

Whether jumbo phages differ from their non-jumbo relatives could not be settled. The registered test says jumbo phages are closer to their host for GC (-1.7 points), but the sign flips with RefSeq records only or when one family (Straboviridae) is left out, and most jumbo lineages have no non-jumbo relative in RefSeq to compare with. I report this as tentative.

![Composition distance against genome size](results/fig_size_vs_distance.png)

Figure. Distance between a phage and its recorded host against genome size (4,542 phages with a Tier 1 host). Each point is one phage; diamonds are the median and the middle half of each size class. Distance rises from small to mid-sized genomes. Jumbo phages (blue) spread widely, from close to far, and their class medians do not continue the climb smoothly.

## Data

Complete genomes downloaded from NCBI (RefSeq for non-jumbo phages; RefSeq and GenBank for jumbo phages, to get enough lineages). Download date: 27 December 2026. Accession lists frozen on: 28 December 2026 (dates from the commit history). 
| Step | Script | Count |
| --- | --- | --- |
| Records downloaded | 01 | 5,239 RefSeq records and 669 jumbo records |
| Records parsed | 02 | 5,908 records, 5,776 unique accessions |
| After quality filters and near-duplicate removal | 02 | 5,068 phages (390 jumbo) |
| Host reference genomes found | 03 | 214 host units needed; 241 phages of other hosts left out (none jumbo) |
| Phages with both distances | 04 | 4,827 (390 jumbo) |
| Main analysis set (Tier 1 hosts) | 04 | 4,542 phages (369 jumbo) in 933 family groups |
| Lineage units (jumbo) | 05 | 51 units, 4 pass the matching rule (Gate 2 needed 8, so it failed) |

## Methods, short

- Host reference: up to 5 complete RefSeq genomes per host species (genus when the species has none); 9 host units use genus-level genomes. Gram type is assigned from the host phylum.
- Lineage units: all protein sequences clustered with MMseqs2 (30% identity, 50% coverage); phages linked when the smaller one shares at least 0.25 of its protein clusters with the other; connected groups are units. The 0.25 threshold was chosen from the valley in the histogram of these shares before any unit or control was looked at.
- Because fewer than 8 units passed the matching rule, the registered fallback applies: the jumbo test is the jumbo coefficient in a mixed model, labelled "taxonomic matching, not protein-based", and H2 (the same direction across lineages) is descriptive only.
- Models (statsmodels MixedLM, random intercept for the family group, Tier 1 hosts only): M1 size (log10 length), M2 jumbo yes/no, M2b both, M3 jumbo plus tRNA count. Covariates: host GC, Gram type, an integrase flag, record source. Skew rule: refit on log(outcome + c) if residual skewness exceeds 1 (it never did). Holm correction across the two outcomes.

## Results

Coefficients with 95% intervals. GC in percentage points, 4-mer on its 0-to-1 scale. Positive means farther from the host.

| Hypothesis | GC distance | 4-mer distance | Reading |
| --- | --- | --- | --- |
| H3, size (M1, per tenfold increase in length) | +4.21 (2.97 to 5.45) | +0.058 (0.040 to 0.077) | Supported. Holm p 5.6e-11 and 3.6e-10. |
| H1, jumbo (M2) | -1.73 (-2.52 to -0.94) | -0.008 (-0.020 to 0.003) | GC: opposite to my prediction. 4-mer: no measurable difference. Tentative, see below. |
| H1 check, jumbo with size added (M2b) | -3.61 (-4.48 to -2.74) | -0.031 (-0.044 to -0.018) | Size enters as a straight line, so this is not a clean test of jumbo-ness. |
| H2, same direction across lineages | 2 of 4 units positive | 2 of 4 units positive | Descriptive only (4 units pass). One unit (T4-like) dominates. |
| H4, tRNA count (exploratory) | drop in jumbo coefficient 0.14 (-0.02 to 0.36) | 0.0025 (-0.0003 to 0.0059) | Intervals include zero. Not supported. No mechanism claim. |

### Robustness of the jumbo coefficient (M2)

| Check | GC distance | 4-mer distance |
| --- | --- | --- |
| Registered M2 | -1.73 (-2.52 to -0.94) | -0.008 (-0.020 to 0.003) |
| Jumbo cutoff 180 kb | -1.49 (-2.20 to -0.77), holds | -0.006 (-0.016 to 0.004), weaker |
| Tier 1 plus Tier 2 hosts | -1.76 (-2.50 to -1.01), holds | -0.007 (-0.018 to 0.004), weaker |
| RefSeq records only | +1.31 (0.46 to 2.15), fails | +0.032 (0.019 to 0.044), fails |
| Without integrase-carrying phages | -2.22 (-3.09 to -1.34), holds | -0.015 (-0.028 to -0.003), holds |
| Species-level host references only | -1.63 (-2.42 to -0.84), holds | -0.007 (-0.019 to 0.004), weaker |
| Leave out Straboviridae (41 jumbo phages) | +1.46, fails | +0.025, fails |

holds = same sign, interval excludes zero; weaker = same sign, interval includes zero; fails = the sign flips. Leaving out any other single family never flipped the sign of the GC estimate (112 families tried). By the decision rules of the pre-registration, a result that changes sign with RefSeq records only is tentative.

### Size classes

Among non-jumbo phages, against genomes under 50 kb (same covariates and family intercept):

| Size class | GC distance | 4-mer distance |
| --- | --- | --- |
| 50 to 100 kb | +0.19 (-0.15 to 0.52) | +0.003 (-0.002 to 0.008) |
| 100 to 180 kb | +3.03 (2.14 to 3.91) | +0.048 (0.034 to 0.061) |
| 180 to 200 kb | +2.60 (1.34 to 3.86) | +0.047 (0.027 to 0.066) |
| 200 kb and above (exploratory, fitted on all phages) | +1.83 (0.80 to 2.86) | +0.042 (0.027 to 0.057) |

The rise is a step at about 100 kb followed by a plateau, not a smooth climb. In the same fit the jumbo class is below the 100 to 180 kb class.

### Negative control

Each phage was given a random host of the same Gram type, distances were recomputed and the models refitted, 1,000 times.

| Coefficient | Real hosts | Wrong hosts, mean (2.5% to 97.5%) | Share of shuffles as large |
| --- | --- | --- | --- |
| Size, GC distance | +4.21 | +2.24 (0.57 to 3.95) | 0.5% |
| Size, 4-mer distance | +0.058 | +0.027 (0.004 to 0.051) | 0.2% |
| Jumbo, GC distance | -1.73 | +0.72 (-0.89 to 2.28) | 8.4% |

The size trend clearly exceeds chance, but about half of it also appears with wrong hosts, so only the excess is tied to the real phage-host link. The jumbo coefficient is within the noise that wrong hosts produce.

### What I may and may not say

- May say: distance from the host rises with genome size up to about 100 to 200 kb; the size trend does not depend on any single family; whether jumbo phages are special beyond their size is unresolved in these data.
- May not say: that jumbo phages are closer to or farther from their hosts than their relatives; that gigantism or tRNA content causes any of this.

## Limitations

- Record source is tangled with jumbo status. All 4,173 non-jumbo phages are RefSeq records, while 247 of the 369 jumbo phages are GenBank. This was my design choice, and adding record source as a covariate removes part of the jumbo difference. The RefSeq-only check is the like-for-like comparison.
- 101 of the 104 family groups that contain a jumbo phage contain no non-jumbo phage, so the mixed model can compare within families for only 3 families, and two of those disagree. This is also why Gate 2 failed: most jumbo lineages have no close non-jumbo relative in RefSeq (for 20 of 26 lineages with several jumbo phages the closest relative shares under 0.15 of its protein clusters).
- Hosts come from record annotations, not experiments. A jumbo phage may infect several hosts. Gram type is assigned by phylum. Strain differences are ignored; archaeal hosts are excluded.
- RefSeq and GenBank annotate differently, which can change tRNA counts.
- Lifestyle is inferred only from an integrase flag.
- Lineage units are proxies, not proven independent origins. The 390 jumbo phages are not 390 independent lineages.
- Many jumbo phages share a few hosts (for example Erwinia amylovora and Pseudomonas aeruginosa), so host-specific effects could be mistaken for jumbo effects.
- Near-duplicate removal discarded about 37% of the jumbo records.
- A composition distance does not measure host range or fitness. All results are correlations.

## Deviations from the pre-registration

1. Gate 2 failed (4 passing units, 8 needed), so the registered fallback was used. This is in the plan, not a deviation.
2. Order of work: lineage units (script 05) were made before the models (06), so the units threshold was chosen with no outcome loaded. The threshold 0.25 was chosen from the histogram before the units and controls were seen.
3. Details the registration left open, decided before the model results were seen: residual skewness is measured on observed minus fixed-effects prediction; the z-version of GC distance is shown but is not in the Holm correction; Holm is applied across the two outcomes for H1 and H3; H2 is a per-unit description; the H4 bootstrap refits M2 and M3 on the same phages (10 or more annotated genes); a shuffled-label check of the model code.
4. After seeing the results (post hoc, exploratory): `src/06_diagnose_m2.py` and the size-class fit on all phages. They do not replace any registered result.
5. Registered checks not done, for lack of time: near-duplicate removal at Jaccard 0.6 and 0.95; genus-level host composition; the one-recorded-host subset; matching threshold and 3 versus 5 controls; residual plots; leave-one-lineage-out. The permutation test and random-effects meta-analysis were not run because Gate 2 failed, as registered.
6. Hand review of the largest distances: I opened 3 of the 10 largest-distance records on NCBI (one per host group). The host field of each matches the host in my table, so those distances reflect real composition differences, not a wrong host record. The other 7 records (all Wroclawvirus on Pseudomonas aeruginosa) were not opened individually.

## How to reproduce

Needs conda, about 15 GB of disk space and an internet connection. The raw downloads are not in the repository.

    conda env create -f environment.yml
    conda activate jumbo
    export ENTREZ_EMAIL=your_email_address      # NCBI asks for it; never put it in a file
    python src/01_fetch_phages.py
    python src/02_qc_and_hosts.py
    python src/03_fetch_host_genomes.py
    python src/04_features.py
    python src/05_lineage_units.py             # first run prints the histogram
    THRESHOLD=0.25 python src/05_lineage_units.py
    BOOT=2000 python src/06_models.py          # BOOT=2000 runs the H4 bootstrap, about 10 minutes
    python src/06_diagnose_m2.py               # exploratory
    python src/07_robustness.py
    python src/07b_negative_control.py
    python src/07c_figure.py

Scripts 06, 06_diagnose_m2, 07 and 07c can be run straight from the committed tables in `data/processed/` without downloading anything. Script 07b also needs `phage_kmers.csv`, which script 04 writes and which is not committed because of its size. MMseqs2 (for script 05) is installed from conda.

## Repository layout

    PREREGISTRATION.md   the frozen plan
    LOG.md               dated record of every step and decision
    src/                 scripts 01 to 07c, run in order
    data/processed/      tables (phage_features.csv, lineage units, host composition)
    results/             model results, robustness tables, figure
    tests/               checks of the helper code

## References

- Ross and Doore. bioRxiv 2026. doi:10.64898/2026.03.19.712862
- Bailly-Bechet M, Vergassola M, Rocha E. Causes for the intriguing presence of tRNAs in phages. Genome Research 2007.

## Licence

MIT, see `LICENSE`.