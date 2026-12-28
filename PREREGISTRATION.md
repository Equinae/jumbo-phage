# Preregistration: jumbo phage and host composition

## 1. Title, author and status of the data

**Title:** Does genome gigantism decouple phages from their host’s sequence composition? A matched-lineage analysis across jumbo phages.

**Author:** Nikoloz Vekua.

**Date of this registration:** the date of the git commit that adds this file to the repository (see `git log`). It was written before any outcome analysis.

**What I have looked at so far.** Only the steps that collect and clean data: downloading records, removing incomplete, metagenome-derived and duplicate records, assigning hosts, and counting how many jumbo phages and families I have (Gate 1). I have not computed the GC or 4-mer distance of any phage from its host. I have not compared jumbo and non-jumbo phages on any outcome, and I have not run any model.

**What the cleaning steps showed me (all seen before this registration, 28 December 2026).**

- Download (B1): 5,239 RefSeq records and 669 jumbo records. Parsing (B2) gave 5,908 records, 5,776 unique.
- After all filters, the dataset has 5,068 phages, of which 390 are jumbo (4,678 non-jumbo). The near-duplicate step removed about 37% of the jumbo records (229 of 619), mostly re-sequenced copies of the same phage with Jaccard 0.998 to 1.000.
- Gate 1 passed: 390 jumbo phages with a host (369 with a Tier 1 host), 6 known jumbo families, 83 jumbo genera. 154 of the 390 jumbo phages have no family recorded, so the lineage units will depend on protein clustering, not on family names.
- Host genomes (B3): 403 host units, of which 214 are needed (a jumbo phage, or at least 3 phages). The phages of the other 189 hosts (241 phages, none of them jumbo) are left out. All 390 jumbo phages have a host genome. 9 host units used genus-level genomes because their species has no complete RefSeq genome; three of these are misspelled host names in the source records.
- A 10-record spot check of the host assignment found 10 of 10 correct.
- Two changes were made to the host assignment after I saw the list of unresolved host names, and before any outcome: seven bacterial genera were added to the genus-to-phylum table (Mannheimia, Rheinheimera, Pasteurella, Kosakonia, Leptolyngbya, Nodularia, Brochothrix), and the name rule now accepts names such as “Shewanella sp. phage 1/40”. I checked the genera on NCBI Taxonomy. Archaeal hosts were left out on purpose.

I have still not computed the GC or 4-mer distance of any phage from its host, compared jumbo and non-jumbo phages on any outcome, or run any model.

**What I already believed before starting.** Published case reports of single jumbo phages often describe a GC content well below the host’s, and some papers link phage tRNA genes to differences from the host. So I expect H1 to point in the predicted direction. I have not tested it. I did not find a published study that tests it across separate jumbo lineages with matched non-jumbo relatives (literature check on 27 December 2026, notes in LOG.md).

If I look at any outcome before freezing, I will say so here in one sentence. The registration is then weaker but still useful.

## 2. Question and why it matters

**Question:** are jumbo phages (genomes of 200 kb or more) more different from their host’s sequence composition than their nearest non-jumbo relatives, beyond what lifestyle, host and tRNA content already predict?

**Background in plain words.** A phage is a virus of bacteria. Most phages copy the sequence style of their host: similar GC content and similar short-word (k-mer) frequencies. That lets them use the host’s translation machinery. Jumbo phages carry many of their own genes, including tRNAs and parts of their own transcription machinery, so they may depend on the host’s style less. I call a phage “decoupled” when its composition is far from its host’s.

Published work points this way, but only in pieces. Bailly-Bechet and colleagues (2007) showed that phages with tRNAs match codons the host uses rarely. Case reports of single jumbo phages describe GC well below the host’s. Larger phages tend to carry more tRNAs, and a 2026 preprint links more tRNAs to larger differences from the host. But in mycobacteriophages, genome size explained little of the variation in tRNA number (Delesalle and colleagues, 2016). Two other points make a simple comparison unsafe: virulent phages are larger and also differ more from their hosts, and jumbo genomes arose in several separate lineages (estimates range from about 6 to 19). So a fair test needs matched relatives within each lineage, and a lifestyle control.

The closest published work I found is Ross and Doore (2026, bioRxiv preprint, doi 10.64898/2026.03.19.712862). It compared 154 phages on 7 host genera, grouped by tRNA content and lifestyle, and found that virulent phages with many tRNAs differ most from their hosts. In the parts I read and a text search of the whole file, it has no analysis of jumbo phages or genome size and no matched relatives. This project asks a different question, but its result for tRNA-rich virulent phages is one reason I expect H1 to hold.

**What this project adds:** a test of jumbo vs matched non-jumbo relatives, with each jumbo lineage as a replicate, on two measures of composition, with lifestyle and host checks written down in advance.

## 3. Hypotheses

Three hypotheses are confirmatory (H1 is the primary one). H4 is exploratory. “Distance” means either of the two outcomes in section 5.

| ID | What I predict | Direction | Status |
| --- | --- | --- | --- |
| H1 | Within matched sets, jumbo phages are farther from their host than non-jumbo relatives | Jumbo minus control is positive | Confirmatory, primary |
| H2 | The H1 direction repeats across most lineage units | Most units positive | Confirmatory |
| H3 | Across all phages, distance rises with log genome size | Positive slope | Confirmatory |
| H4 | Adding tRNA count to the model shrinks the jumbo effect | Smaller jumbo coefficient | Exploratory |

H4 can only show that tRNA count and the jumbo effect overlap statistically. tRNAs in phages have several possible explanations: matching codons the host uses rarely, replacing host tRNAs that are destroyed during infection, evading the host’s anti-phage defences, and recoding stop codons. This project cannot tell them apart, so H4 will never be reported as a mechanism.

## 4. Data and inclusion rules

**Sources.** Complete genomes of Caudoviricetes (tailed phages) from NCBI nucleotide records, downloaded by `src/01_fetch_phages.py`. Non-jumbo phages: RefSeq records only, for consistent annotation. Jumbo phages: RefSeq and GenBank, to get enough lineages. I will record the download date and the accession list (`accessions_frozen.txt`) and commit both.

**Jumbo definition.** A genome of 200,000 bp or more (primary). A genome of 180,000 bp or more is a sensitivity check only.

**Filters, in this order, each logged with counts** (`src/02_qc_and_hosts.py`):

1. Remove repeated accessions.
2. Remove records that are not complete genomes (title says partial, unverified or incomplete).
3. Remove metagenome-derived or environmental records.
4. Remove records whose host cannot be resolved to a bacterial genus. Archaeal hosts, “Enterobacteria” and non-bacterial hosts fall here. A host genus must be in a fixed genus-to-phylum table in the script; genera with one or two phages that are not in the table were left out.
5. Remove near-duplicates: sourmash sketches (k = 21, scaled = 100), Jaccard of 0.8 or more counts as the same phage. I keep one per cluster, preferring RefSeq and then the longest genome.

**Hosts.** Tier 1: the `/host` or `/lab_host` field resolves to a species or genus. Tier 2: the host is inferred from the phage name (for example “Pseudomonas phage ...”). The primary analysis uses Tier 1 only. Tier 1 plus 2 is a sensitivity check. Gram type is assigned by host phylum and is approximate.

**Host reference genomes.** For each host species I use up to 5 complete RefSeq genomes: reference genomes first, then representative genomes, then a random pick with a fixed seed. If a species has none, I use its genus. Hosts with fewer than 2 genomes are kept and flagged, because their spread is unreliable. A host unit is the host species when the record names one, otherwise the host genus. A unit is downloaded when at least one jumbo phage, or at least 3 phages, have it; phages of other hosts are left out. Units that used genus-level genomes are flagged and are dropped in one robustness check.

**Thin annotation.** Records with fewer than 10 annotated genes are kept in composition analyses and left out of tRNA analyses (H4) only.

**Minimum-sample gate (Gate 1).** After cleaning, I count jumbo genomes with a resolved host and the number of phage families they cover. If there are fewer than about 40 jumbo genomes or fewer than about 6 families, I will not run the outcome analyses. I will write the numbers in LOG.md and change the design before looking at any outcome, and I will list that change as a deviation.

## 5. Variables and matching

There are exactly two outcomes. Every other measure is exploratory.

| Variable | Definition | Role |
| --- | --- | --- |
| GC distance | Absolute value of (phage GC minus mean GC of the host species), in percentage points. A second version divides by the host’s GC spread across its reference genomes, with a floor of 0.5 percentage points | Outcome 1 |
| 4-mer distance | Jensen-Shannon distance (base 2, so it runs from 0 to 1) between the phage’s canonical 4-mer frequencies and the host’s mean. Canonical 4-mers give 136 values per genome | Outcome 2 |
| Jumbo | Genome of 200 kb or more. A 180 kb version is a sensitivity check | Main predictor |
| log10 length | log10 of genome length in bp | Predictor for H3 |
| Host GC | Mean GC of the host species | Covariate |
| Gram type | Gram-positive or negative, from host phylum | Covariate |
| Integrase flag | The product names mention integrase, excisionase, site-specific recombinase, or tyrosine or serine recombinase. A rough sign of a temperate lifestyle | Covariate |
| Source | RefSeq or GenBank | Covariate |
| tRNA count | Number of tRNA features in the record | Covariate for H4 only |
| Family group | Phage family; if unknown, genus; if unknown, the phage is its own group | Random intercept |

**Lineage units (for H1 and H2).** I extract all protein sequences and cluster them with MMseqs2 at 30% identity and 50% coverage. Two phages are compared by containment: the fraction of the smaller phage’s protein clusters that also occur in the other. Jumbo phages that share enough clusters are linked, and each connected group is one lineage unit. I call these lineage proxies, not proven independent origins.

The linking threshold is chosen by looking only at the histogram of containment values among jumbo phages, with no outcome data loaded. I will write the value and the date in LOG.md before computing any lineage effect.

**Matched controls.** For each unit, the controls are the nearest non-jumbo phages by containment, at most 5, all above the same threshold. A unit needs at least 2 jumbo phages and 3 controls to enter the matched analysis. Units that fail this still count in the models M1 and M2 below.

**Per-unit effect.** The mean outcome of the jumbo phages minus the mean outcome of the controls, divided by the standard deviation of that outcome among all non-jumbo phages in the dataset.

## 6. Analysis plan

**Unit of analysis.** One phage genome. Never one gene, because genes from the same genome are not independent. For H2 the unit is the lineage unit.

**Models** (Python, statsmodels MixedLM, random intercept for the family group, only phages with a Tier 1 host):

- **M1 (for H3):** outcome \~ log10 length + host GC + Gram type + integrase flag + source.
- **M2 (for H1, fallback form):** outcome \~ jumbo + host GC + Gram type + integrase flag + source. It leaves out log10 length so that the jumbo coefficient answers “jumbo or not”. M2b adds log10 length back, as a check on “jumbo-ness vs just size”.
- **M3 (for H4, exploratory):** M2 plus tRNA count, using only phages with 10 or more annotated genes.

**Tests that decide each hypothesis**

1. **H1, primary test.** If at least 8 lineage units pass the matching rule, the test is a permutation test of the pooled matched effect. The pooled effect is the unweighted mean of the per-unit effects, so each lineage counts once. I shuffle the jumbo label within each unit’s pool of jumbo and control phages at least 10,000 times and recompute the pooled effect. The p-value is the share of shuffles at least as large as the observed value. A random-effects meta-analysis (DerSimonian-Laird) is reported next to it, with its 95% interval and between-unit spread. If fewer than 8 units pass, the test is the jumbo coefficient in M2, and I label the result “taxonomic matching, not protein-based”.
2. **H2.** The number of units with a positive effect, and a one-sided exact sign test at 0.05. With fewer than 8 units H2 is descriptive only.
3. **H3.** The log10 length coefficient in M1, with its 95% interval.
4. **H4.** The drop in the jumbo coefficient from M2 to M3, with a 95% interval from 2,000 bootstrap resamples of families.

**Error rate.** The significance level is 0.05 (two-sided, except the H2 sign test). With two outcomes, I apply the Holm correction across the two outcomes within each hypothesis. H4 is not corrected because it is exploratory.

**Skewed outcomes.** If the residuals of a model have absolute skewness above 1, I refit on log(outcome + c), with c = 0.1 for GC distance and c = 0.001 for 4-mer distance. I report both fits. The transformed fit becomes the main one only when this rule triggers.

**Outliers.** No point is removed because of its outcome value. A point is removed only if its GenBank record shows a data error (for example a wrong host), and each removal is logged.

**Diagnostics.** Residual plots, leave-one-family-out for the models, and leave-one-lineage-out for the matched analysis.

**Planned robustness checks.** All are reported in one table with the estimate, its interval, and one of three words: holds (same sign, interval excludes zero), weaker (same sign, interval includes zero) or fails (sign flips).

- Jumbo cutoff of 180 kb instead of 200 kb.
- Tier 1 plus Tier 2 hosts instead of Tier 1 only.
- RefSeq records only.
- Matching threshold varied, and 3 vs 5 controls per unit.
- Without integrase-carrying phages (a virulent-like subset).
- Host breadth: genus-level host composition, and a subset where a phage has one recorded host.
- Size bins among non-jumbo phages (under 50 kb, 50 to 100 kb, 100 to 180 kb). If distance rises smoothly, the right reading is “size”, not “jumbo-ness”.
- Negative control: shuffle host assignments within the same Gram type, at least 1,000 times. The effect should disappear.
- Near-duplicate removal at Jaccard 0.6 and 0.95 instead of 0.8.
- M2b (size added to the jumbo model).
- Hand review of the 10 phages with the largest distances, reading their records.

**Exploratory.** Anything else, such as a codon-usage distance, is labelled exploratory in the README and is not used to support a confirmatory claim.

## 7. Decision rules

H1 counts as supported for an outcome when its primary test gives a Holm-adjusted p below 0.05 and the pooled effect is positive. I make the claim for each outcome separately. If the 95% interval of the pooled effect includes zero, I report “no measurable difference in this dataset”. If the effect is negative with p below 0.05, I report that jumbo phages are closer to their hosts than their relatives. I report all three hypotheses and the exploratory H4 whatever the result.

| If I find | I may say | I may not say |
| --- | --- | --- |
| Jumbo phages are farther from their hosts than matched relatives, in most lineage units | Decoupling is associated with gigantism in these data, and it repeats across lineages | That gigantism caused it |
| The same rise appears among non-jumbo phages as size grows | Decoupling scales with genome size in general | That jumbo phages are special |
| No difference | No measurable difference in this dataset | That jumbo phages never differ |
| The jumbo effect shrinks when tRNA count is added | tRNA content statistically accounts for part of the association | That tRNAs are the mechanism |
| The result disappears with Tier 1 hosts only, RefSeq only, or without integrase-carrying phages | The result is sensitive to data choices, so it is tentative | Anything strong |
| Jumbo phages are closer to their hosts than relatives | The opposite of my prediction, reported as found | Anything beyond the data |

## 8. Known limitations and changes to the plan

**Limitations I know about now:**

- Hosts come from annotations, not from experiments. A jumbo phage may infect several hosts, so its one recorded host may not be the host that matters.
- Gram type is assigned by phylum and is approximate.
- RefSeq and GenBank annotate differently, which can change tRNA counts. The RefSeq-only check is there for this reason.
- Lifestyle is inferred only from an integrase flag, which is a rough proxy.
- Lineage units are proxies. They are not proven independent origins, and there may be few of them.
- Family and genome-size class are tangled in many groups, which is why I match within lineages.
- A composition distance does not measure host range or fitness.
- The results will be correlations. They cannot show that gigantism caused a change in composition.
- 154 of the 390 jumbo phages have no family recorded, so lineage units rest on protein clustering. The 390 are not 390 independent lineages, and the number of units may turn out small.
- Many jumbo phages share a few hosts (for example 63 on *Erwinia amylovora* and 58 on *Pseudomonas aeruginosa*), so host-specific effects could be mistaken for jumbo effects.
- Near-duplicate removal discarded about 37% of the jumbo records. The 0.6 and 0.95 checks show whether the result depends on this.
- Hosts are recorded at species level only; strain differences are ignored. Archaeal hosts are excluded.
- 9 host units use genus-level reference genomes, and three of these come from misspelled host names in the source records.

**Changes after freezing.** If I change anything after this page is committed, I write it in LOG.md with the date, what changed, why, and whether I had already seen any outcome. The README lists every change under “Deviations from the pre-registration”. Fixing a bug in code is not a deviation. Changing a hypothesis, outcome, threshold or test after seeing outcomes is, and it is labelled “post hoc”.