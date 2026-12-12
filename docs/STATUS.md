# Foli-seq panel redundancy — project status

Current as of 6 December 2026. This is the single consolidated view; the other documents are
history. `DECISIONS_2026-12-04.md` records the 4 Dec meeting and everything since.
`METHODS_v3.md` holds the technical detail. `SCRIPT_for_meeting.md` is superseded.

---

## 1. What the project is for

Some spatial transcriptomics instruments photograph individual mRNA molecules inside intact tissue.
Each gene needs its own probe and its own optical barcode, and the instrument has a fixed number of
distinguishable barcodes. **Genes left off the panel are never measured and cannot be recovered**,
which makes panel design one of the few irreversible decisions in genomics.

Foli-seq is the Wang Lab's method for reading cells the gut lining sheds into stool — a gut readout
without a biopsy. The exfoliome is **epithelium**. If Foli-seq becomes a targeted assay, someone
picks its gene list, and this project asks what the commercial panels can teach that choice: where
vendors converge, and what nobody targets.

---

## 2. What exists now

### Panels — 31 targeted spatial RNA, 42 columns total

| Platform | n |
| --- | --- |
| 10x Xenium | 14 |
| NanoString CosMx | 5 |
| Vizgen MERSCOPE | 5 |
| NanoString GeoMx | 3 |
| MERFISH (consortium) | 2 |
| **Foli-seq (Wang Lab)** | **2** |

Species: Human 16, Mouse 11, Marmoset 2, Dog 1, Macaque 1. Gene universe 21,337 human symbols.

Also held but **excluded by default**: 5 whole-transcriptome panels (the ceilings), 3 nCounter bulk
panels, 2 DNA mutation panels, 1 protein panel. `common.panel_sets()` is the single source of truth;
membership comes from `panel_meta.csv`.

### References — 7

| Tag | Tissue | Species | Compartment | Cell types |
| --- | --- | --- | --- | --- |
| `MM_SLN` | spleen + lymph node | Mouse | immune | 26 |
| `HUMAN_IMMUNE` | blood | Human | immune | 37 |
| `GUT_HEALTHY` | gut, healthy | Human | whole tissue | 72 |
| `GUT_IBD` | gut, inflamed | Human | whole tissue | 54 |
| `GUT_CRC` | gut, cancer | Human | whole tissue | 45 |
| `GUT_HEALTHY_EPI` | gut epithelium | Human | epithelium | 12 |
| `HABER_GUT` | small intestine | Mouse | epithelium | 15 |

### Metrics

**Reference-free** (gene counting only — nothing can undo these):
`q1` vendor consensus · `q2a/b` signature coverage · `q11` interface coverage ·
`q16` GO:BP / Reactome / KEGG / C8 cell-type signatures / Hallmark

**Expression, no annotations** (immune to the annotation-granularity confound):
`q17` detectability, including by disease state · kNN overlap with the full transcriptome

**Reference-based** (deprioritised 4 Dec, kept for the record):
`q3` redundancy · `q4` XGBoost identifiability · `q12` ceiling fraction ·
`q7` cross-reference robustness · `q14` species × compartment · `q9` cell-type-count control

---

## 3. Findings, by how much they can be trusted

### Essentially certain — gene counting, no reference, no model

**Foli-seq spends far more of its budget on host-microbiome interface biology than anything else
does.** hPS2 7.73% of its 543 genes, mPS3 5.42% of 535 — **first and second of thirty-one**. Next
best is CosMx Mouse UCC at 2.94%. The dedicated **Xenium Human Colon** panel is at 2.80% and
carries **zero** tight junction genes and **zero** pattern-recognition receptors.

**53 of 154 interface genes are on no targeted panel at all**, including the brush-border mucins
MUC3A, MUC13, MUC17.

**hPS2 carries 1 of 34 tight junction genes** (mPS3: 4; Xenium Mouse 5K: 20). This is a gap in
Foli-seq, not a strength — flag it.

**The two colon panels barely overlap.** hPS2 and Xenium Human Colon share 62 genes; 481 unique to
hPS2, 260 to the colon panel. 88% disjoint, and the fingerprints say why: the commercial panel's top
GO terms are T cell differentiation and humoral immune response, Foli-seq's are cytokine-mediated
signalling and chemotaxis. One resolves **immune cell identity** in colon tissue; the other reads
**epithelial and cytokine signalling state**.

**Both Foli-seq panels are inflammation panels.** hPS2 covers 72.4% of Hallmark IL6/JAK/STAT3
(63 of 87 genes, q = 2.5e-81). Top five Hallmark sets for both panels are inflammatory signalling.
Their worst coverage is metabolic and proliferative: oxidative phosphorylation 1%, MYC targets 1.7%,
DNA repair 2%.

### Strong — large effects, survive every check applied

**Foli-seq's genes reliably become more detectable in inflamed gut.** Relative to the
whole-transcriptome shift, hPS2 is **+4.6 to +6.3** and mPS3 **+4.0 to +8.0** across four detection
thresholds (1%, 5%, 10%, 20% of cells) — positive at every one. `v3_fig14`.

Thirteen of thirty-one panels are sign-stable positive, and **CosMx IO is higher than Foli-seq**
(+5.4 to +16.6), as are Xenium Human IO and both CosMx UCC panels. So the honest reading is that
immune- and inflammation-oriented panels switch on in inflamed gut and Foli-seq is squarely among
them — **not** that Foli-seq is distinctive here. Brain and pan-tissue panels are not sign-stable.

**hPS2 is the best panel per gene by a wide margin.** Against a random gene set *of its own size* on
human gut epithelium: hPS2 **+22.0** points, mPS3 +15.0, CosMx Mouse UCC +12.2 — and CosMx 6K only
+5.0, Xenium Mouse 5K +2.5, Xenium Human 5K **+1.9**. At five thousand genes, curation adds almost
nothing over drawing five thousand genes at random. Every panel above +7 sits between 124 and 1,863
genes, which is the regime Foli-seq is designed in.

**hPS2 reaches ~90% of the whole-transcriptome ceiling with ~500 genes.** It is
**statistically indistinguishable from the 5K and 6K panels in raw accuracy** — see §7 — which with
a tenth to a twelfth of the gene count is the substantive claim. It does **not** "beat" them; that
earlier wording was not supported.

**Panel ranking is reproducible within a tissue compartment and degrades across compartments.**
Same-compartment reference pairs mean ρ 0.903, across-compartment 0.784 (Mann-Whitney one-sided
p = 0.008). The lowest cell is human gut **epithelium** vs human **blood**, ρ 0.48. At n = 9 panels
a single cell is weak — 0.48 has a 95% CI of [−0.27, +0.87] — so the claim rests on the pattern
across 21 pairs. **This is the justification for having built an epithelial reference at all.**

**Curation beats random.** 330 random genes score 43–47% on gut; mPS3 scores 70–78%.

### Real with a stated caveat

**Panels built for other tissues lose power on gut epithelium; the Foli-seq panels do not.**
Survives the cell-type-count control, but 23% of the original magnitude was artifact and both
Foli-seq panels now sit at or above zero rather than clearly positive.

**The Foli-seq species swing is real for those two panels and does not generalise.** mPS3 does
better on mouse epithelium, hPS2 on human, and the ceiling figure shows it on an absolute scale. But
across nine panels the two independent species estimates correlate **r = −0.29** (sign agreeing 5 of
9, which is chance). Tissue replicates at r = +0.97, sign agreeing 7 of 9.

### Not a Foli-seq result — present it as a sanity check

**Breadth vs focus.** The size-normalised focus residual on GO:BP ranks mPS3 5th and hPS2 12th of
30. The top is brain: Zhuang MERFISH +0.084, MERSCOPE PanNeuro +0.070, ABC mouse whole-brain +0.057.
The metric detects **how tissue-specialised a panel is**, and brain panels are the most specialised
of all. It separates specialised from pan-tissue panels; it says nothing particular about Foli-seq.

### Retracted

- "The 5K and 6K panels are no better than random." The null was drawn from the union of commercial
  panel genes, and CosMx 6K is 64% of that pool — it was competing against itself.
- "Panel ordering is robust across references, ρ 0.92–0.97." Computed on four references, three of
  which were the same tissue and compartment. With all seven it is 0.48–0.97.
- "CosMx IO and MERSCOPE Brain score below random on gut epithelium." They score below *random-535*.
  Against a null of their own size CosMx IO is +3.0.

---

## 4. Every error found, and where it came from

Six of the seven were in the **comparison baseline**, never in the measurement. That is the pattern
worth stating out loud.

| # | Error | How it was caught |
| --- | --- | --- |
| 1 | Random baseline drawn from the union of panel genes, so large panels competed against themselves | self-caught before it was acted on |
| 2 | fig4 ranked panels by raw redundant-pair count, which grows as n² | Yiming asked for the histogram |
| 3 | Robustness computed on four references, three of them near-replicates | figure audit |
| 4 | Lift never size-matched — RANDOM_535 subtracted from every panel regardless of size | checking quoted numbers against figures |
| 5 | fig5h drew one pooled grey null behind every panel while calling it size-matched | **Davud spotted it in the picture** |
| 6 | Gini reported as size-normalised when ρ = −0.97 against log size | checked before publishing |
| 7 | GEOMX_TCR scored Gini 1.000 on 4 of 7,392 GO sets — degenerate, not focused | sanity-reading the output |

Plus bookkeeping: two whole-transcriptome panels had no metadata rows; one panel had a metadata row
and no data; `modality` and `assay_type` were conflated; one Allen file was transcript-level and
gave a panel a false 55% mapping rate; gene counts parsed from logs picked up other references'
lines. All fixed, all recorded.

Two pre-existing bugs in the repo as inherited: `12_spapros_eval.py` cached without the reference in
the key, so a second reference would silently reload the first's results; and it discarded the
Spapros standard-deviation matrix, which is why nothing had error bars.

---

## 5. What is left

**Needs a decision from Yiming:**
- **Panel count.** 31 targeted spatial RNA panels. Reaching 40–50 needs a Vizgen account (their
  pre-designed list is behind a registration form), or widening to bulk/protein panels, or more
  consortium mining. Each changes what is being compared. 31 plus a documented census may answer
  "you missed modern panels" better than padding.
- **The 154-gene interface set is mine.** Every interface number depends on it. This is the highest-
  value question to ask.
- **Gene budget.** Everything changes depending on whether the target is 300, 1,000 or 5,000.

**Known gaps:**
- Only 3 of 7 references carry error bars. The whole-transcriptome ceiling is a single run and the
  ceiling fraction divides by it.
- The Allen consortium panels are all brain, and macaque/marmoset symbols are passed through rather
  than orthology-mapped.
- The new 14 Xenium and 7 Allen panels have not been run through the classifier — deliberate, since
  reference-based metrics are deprioritised.
- A panel separating cell types in a clean single-cell reference may not behave the same on stool,
  where cells are shed, partly degraded and mixed. No way to check this without Foli-seq data.

**Dropped:** CellGemma. Its premise was that cell state needs a metric of its own; Yiming's answer
is that state is cell type at finer granularity.

---

## 6. The gene budget question, answered from the data

Asked what budget Foli-seq should design against, the honest answer was "I don't know". It is
answerable rather than guessable: `scripts/36_budget_curve.py`, `v3_fig13`.

Random gene sets at eight sizes give the floor as a function of budget. Fourteen real panels
spanning 101 to 6,032 measured genes give what curation actually achieved. The whole transcriptome
gives the ceiling, 87.8%.

### What a budget buys, on human gut epithelium

| budget | random genes | best real panel at that size | its accuracy | % of ceiling reached |
| --- | --- | --- | --- | --- |
| 150 | 43.7% | MERSCOPE Brain (124) | 51.0% | 16.6 |
| 500 | 62.0% | **Foli-seq mPS3 (492)** | 78.2% | 62.8 |
| 750 | 65.6% | **Foli-seq hPS2 (503)** | 85.2% | **88.1** |
| 1,000 | 68.3% | Foli-seq hPS2 (503) | 85.2% | 86.4 |
| 2,000 | 72.6% | Foli-seq hPS2 (503) | 85.2% | 82.5 |
| 5,000 | 81.0% | Foli-seq hPS2 (503) | 85.2% | 61.3 |

**hPS2 holds the frontier from 500 genes all the way to 5,000.** Nothing between 503 and 6,032
genes beats it, and CosMx 6K at 6,032 beats it by 0.8 points. Only five of fourteen panels are on
the frontier at all: CosMx IO (101), MERSCOPE Brain (124), mPS3 (492), hPS2 (503), CosMx 6K (6,032).

**The single most useful line for a panel designer: 5,000 random genes score 81.0%; 503 curated
genes score 85.2%.** Curation is worth roughly a tenfold budget.

### Marginal return on the next hundred random genes

| size | points gained per +100 genes |
| --- | --- |
| 70 → 110 | 16.1 |
| 130 → 330 | 6.9 |
| 330 → 535 | 3.5 |
| 535 → 1,000 | 1.1 |
| 1,000 → 3,200 | 0.4 |
| 3,200 → 4,700 | 0.2 |

Returns collapse by about a thousand genes. Past that the budget is buying coverage, not
discrimination.

### Two honest limits on this

**It is one reference and one metric** — human gut epithelium, 12 cell types, cell-type
identifiability. A budget chosen for state detection or another compartment could differ. The
*shape* is the useful part, not the exact crossover.

**The panel collection has gaps.** The frontier jumps 124 → 492 genes and 503 → 6,032, because no
panels exist in between. That is why `v3_fig13b` plots the marginal return for random selection
only: the frontier's finite differences across a 5,529-gene gap reflect where panels happen to
exist, not anything about panel size. The 150-to-300 row in the table above shows the same gap —
the "best panel at 300 genes" is still the 124-gene one, which is why its curation gain reads
negative.

### What this supports saying

If the budget question is open, the data says **a few hundred to about a thousand genes is where
curation pays**, and that a well-chosen panel of ~500 genes reaches ~88% of what measuring
everything would achieve on this task. Going to 5,000 buys very little unless those genes are
chosen as carefully as the first 500 — and the evidence from the 5K panels is that they were not.

---

## 7. Audit, 6 December — three claims corrected

A systematic re-check of the load-bearing claims against the raw caches. Two survived a deliberate
attempt to break them; three did not hold as stated.

### Survived: the interface result is not an artifact of my gene list

The 154-gene interface set is hand-built, which makes it the most obvious place for circularity —
if I picked genes because Foli-seq carries them, the result is meaningless. Split the set in two and
score both halves separately:

| | set size | Foli-seq rank |
| --- | --- | --- |
| **prefix-only** (`DEFA*`, `DEFB*`, `MUC*`, `TLR*`, `NLR*`, `NOD*`, `CLDN*`, `TJP*`, `TFF*`) — mechanical, cannot be cherry-picked | 121 | **1st and 2nd of 31** |
| **hand-listed only** (the 33 genes I named individually) | 33 | **1st and 2nd of 31** |

Both halves give the same answer, and the margin is *wider* in the mechanical half (hPS2 5.16% vs
1.92% for the next panel) than in the hand-picked one (2.58% vs 2.17%). The finding does not depend
on my curation. Two dead entries found and noted: `ANG4` and `LYZ1` are mouse symbols in a
human-symbol universe and can never match.

### Corrected 1: hPS2 does not beat the 5K and 6K panels in raw accuracy

The large panels are single-seed and their per-cell-type accuracies vary a lot. With 12 cell types
the standard error of the mean is 2.1–2.9 points per panel, so pooled SEs are 3.1–3.7:

| comparison | difference | pooled SE | resolvable? |
| --- | --- | --- | --- |
| hPS2 vs CosMx 6K | −0.6 | 3.1 | **no** |
| hPS2 vs Xenium Mouse 5K | −2.0 | 3.7 | **no** |
| hPS2 vs Xenium Human 5K | −2.5 | 3.3 | **no** |

**"hPS2 beats both Xenium 5K panels outright" is retracted** — but see §12, which shows this
retraction was itself over-conservative. The test above is unpaired, and the correct test is
paired, because the same cell types are scored by both panels. Under the paired test hPS2 **does**
beat Xenium Human 5K (+2.27 ± 0.98); it still does not beat CosMx 6K or Xenium Mouse 5K.

Adding seeds would not fix this. hPS2 at 1 seed is 85.20% and at 5 seeds 85.45% — seed-to-seed
variation is negligible. The uncertainty is **across cell types**, and with 12 of them it is
irreducible without a reference that has more.

### Corrected 2: the colon panel does not "switch off" in inflammation

The striking claim that Xenium Human Colon is the worst panel in inflamed gut came from scoring a
gene as detected at **≥5% of cells**. That threshold was a default, not an argued choice. Across
four thresholds the panel runs **−3.2 to +5.3** and is negative at only one of them.

**Retracted.** No panel in the set is negative at every threshold, so "panel X switches off in
inflamed gut" is not supported for anything. What survives is the positive half, above.

### Corrected 3: the budget frontier is "not distinguishably worse", not "unbeaten"

Because hPS2 vs CosMx 6K is not resolvable, the budget-curve statement that hPS2 "holds the
frontier from 500 to 5,000 genes" should read: **no panel between 503 and 6,032 genes is
distinguishably better than hPS2, and the 6,032-gene panel is not either.** The large size-matched
lift gaps (+22.0 vs +1.9) are far outside the noise and are unaffected.

### What this leaves standing, unchanged

- Interface budget: gene counting, no model, no uncertainty — and robust to splitting the gene set
- Size-matched lift: a 20-point gap, an order of magnitude beyond the SE
- CosMx IO and MERSCOPE Brain far below everything on gut epithelium: 43.8% and 51.0% vs 85.5%
- Marginal return on random genes collapsing past ~1,000: eight evenly spaced sizes, monotone
- The compartment-transfer result, which already carried its own n = 9 caveat

---

## 8. Yiming's 4 Dec advice, item by item

| # | Advice | Status |
| --- | --- | --- |
| 1 | Redundancy metric = % of genes with an \|r\| ≥ 0.8 partner, replacing raw pair count | **done** — `v3_fig4c` |
| 2 | Keep 0.8, cite the literature, no sensitivity analysis | **done** — settled, not revisited |
| 3 | Histogram of per-cell-type accuracy, not a single mean | **done** — `v3_fig5h` |
| 4 | Grey baseline = random set of the same size | **done** — the bug he predicted was real, fixed in `0ef5d0e` |
| 5 | Report the shift of the panel distribution against grey | **done** |
| 6 | Add single-cell references; healthy-only is insufficient | **done** — 7 references |
| 7 | Heatmap restructure with unrelated tissues to expose block structure | **deliberately not done** — he said deprioritise unless it shows something non-obvious |
| 8 | Treat cell state as cell type at finer granularity, not a separate metric family | **done** — recorded; CellGemma dropped on this basis |
| 9 | Deprioritise single-cell reference-based metrics | **done** |
| 10 | Pathway coverage — GO and Hallmark | **done** — `q16`, GO:BP 7,392 sets + Reactome, KEGG, WikiPathways, BioCarta, PID, Hallmark |
| 11 | Cell-type marker coverage without a single-cell dataset | **done** — MSigDB C8, 659 curated signatures |
| 12 | Detectability and global variation capture, from Spapros | **done 6 Dec** — see below |
| 13 | Where a dataset is unavoidable, use a broad reference, not a tissue-specific one | **done 6 Dec** — see below |
| 14 | Expand to 40–50 panels | **partial** — 31 targeted spatial RNA |

Items 12 and 13 were only half-done until this audit, and both are now closed.

### 12 — `cluster_similarity` was named but never computed

`31_unsupervised_metrics.py` described both halves of Spapros' global variation capture in its
docstring and computed only `knn_overlap`. `39_global_variation_broad.py` computes both:
kNN neighbourhood overlap (local structure) and Leiden/NMI partition similarity (global structure).
Neither reads a cell-type label.

### 13 — and running them on a gut reference was the wrong choice

`31_` ran on `GUT_HEALTHY`, the Gut Cell Atlas, which is exactly the tissue-specific reference the
advice warned against. These metrics ask whether a panel preserves *global* expression structure;
measured on one tissue, "global" means "global within the gut", which flatters a gut panel by
construction.

`38_build_broad_ref.py` builds `broad_human.h5ad` from Tabula Sapiens across the Census —
**14,941 cells, 30 tissues, 169 cell types**, capped per tissue × cell type so no organ dominates.

**The reference choice changes the answer, which is the point.** On the broad reference, with panel
size regressed out (raw ρ vs log size is +0.91 for kNN and +0.80 for NMI, so the residual is the
only comparable number):

| Panel | genes | kNN AUC | residual rank | NMI AUC | residual rank |
| --- | --- | --- | --- | --- | --- |
| Foli-seq hPS2 | 494 | 0.324 | **15 / 30** | 0.679 | **24 / 30** |
| Foli-seq mPS3 | 474 | 0.299 | **18 / 30** | 0.684 | **23 / 30** |

**Both Foli-seq panels are middling to poor at preserving pan-tissue structure**, and that is the
correct result rather than a problem. A panel optimised for gut epithelium and inflammation should
*not* preserve the global structure of thirty tissues well; the universal-cell-characterisation
panels (CosMx Mouse and Human UCC) top the NMI residual, which is what they are built for.

The honest summary is a trade-off, stated in both directions: Foli-seq buys interface coverage and
gut-epithelium discrimination, and pays for it in general-purpose structure capture. Had this been
run on the gut reference it would have read as a Foli-seq strength. That is exactly the failure
mode the advice was aimed at.

---

## 9. Redundancy, finally computed for every panel

The redundancy metric — % of a panel's genes with at least one partner at |r| ≥ 0.8 — is one of the
two Yiming explicitly kept on 4 Dec. It had only ever been computed for the fourteen panels that
went through the classifier, leaving **17 of 31 missing, including `XEN_H_COLON`**, the most
important comparison panel in the project. It needs no classifier and no annotations, so there was
no reason for it to inherit the classifier's panel list. `40_redundancy_all_panels.py` closes that.

On human gut epithelium, 30 panels (GeoMx TCR excluded, see below):

| | panel | genes tested | % redundant |
| --- | --- | --- | --- |
| least | CosMx Mouse Neuro | 944 | 1.06 |
| | CosMx Human 6K | 5,890 | 1.43 |
| | Xenium Human 5K | 4,491 | 1.45 |
| | **Foli-seq hPS2** | **471** | **1.91** (rank 14/30) |
| | **Foli-seq mPS3** | **456** | **2.63** (rank 22/30) |
| | **Xenium Human Colon** | **310** | **3.55** (rank 26/30) |
| | Xenium Human IO | 346 | 4.91 |
| most | Xenium Human Lung | 264 | 5.30 |

**Foli-seq is unremarkable here, and the dedicated colon panel is worse.** hPS2 sits mid-pack and
mPS3 below the middle; `XEN_H_COLON` is among the most redundant panels in the set. This is not a
Foli-seq strength and should not be presented as one — the useful statement is that neither
Foli-seq panel has a redundancy problem worth fixing, and that redundancy does not distinguish
these panels much in either direction.

**Two cautions recorded with it.**

`GEOMX_TCR` is excluded. It has 139 genes on paper but only **13 vary on gut epithelium** — the
rest are TCR/BCR variable-region genes that are flat in epithelium. Those 13 gave it 23.08%
redundant off two pairs. A guard now requires 50 varying genes. The first version of the guard
tested the pre-filter count and let it through; fixed.

**The metric is not perfectly size-free.** % redundant runs ρ = −0.336 (p = 0.069) against
log panel size. The raw pair count that this replaced ran at roughly +0.9, so the normalisation
does most of the work — but a large panel is still mildly favoured, and that should be said rather
than claiming the correction is complete.

---

## 10. Inference on the headline result (for publication)

The interface claim had been a ranking with no null, no interval and no multiplicity correction.
`41_interface_inference.py` supplies all three.

**The null is exact, not simulated.** Drawing n genes without replacement from a universe of
18,692 measurable genes of which 154 are interface genes is a hypergeometric experiment, so the
null needs no Monte Carlo. Simulation would only add sampling error and impose a p-value floor of
1/(N+1) — at N = 4,000 that floored every BH q-value at 0.00125, hiding the actual effect size.
A permutation check is retained and agrees to three decimals (0.829% vs 0.824%, sd 0.389% vs
0.384%).

### Interface enrichment, size-matched null, BH-corrected across 30 panels

| Panel | genes | observed | 95% CI | null | z | q |
| --- | --- | --- | --- | --- | --- | --- |
| **Foli-seq hPS2** | 537 | **7.82%** | 5.59–10.06 | 0.82% | **+18.2** | **6×10⁻²⁸** |
| **Foli-seq mPS3** | 521 | **5.57%** | 3.65–7.68 | 0.82% | **+12.2** | **4×10⁻¹⁵** |
| CosMx Mouse UCC | 971 | 2.99% | 1.96–4.12 | 0.82% | +7.7 | 1×10⁻⁸ |
| CosMx Human UCC | 1,018 | 2.75% | 1.77–3.83 | 0.82% | +7.0 | 1×10⁻⁷ |
| GeoMx Canine | 1,925 | 1.92% | 1.35–2.55 | 0.82% | +5.6 | 4×10⁻⁶ |
| GeoMx CTA | 1,816 | 1.87% | 1.27–2.53 | 0.82% | +5.2 | 2×10⁻⁵ |
| **Xenium Human Colon** | 317 | **2.84%** | 1.26–4.73 | 0.82% | +4.0 | 5×10⁻³ |

**Ten of thirty panels are significantly enriched**, so interface targeting is not unique to
Foli-seq — but the magnitude is. hPS2's z is 2.4× the next panel's.

### What the intervals do and do not establish

Bootstrap 95% CIs on the observed share, so these are statements about overlap, not z-scores:

- **hPS2 > CosMx Mouse UCC** — intervals disjoint (5.59–10.06 vs 1.96–4.12). Established.
- **hPS2 > Xenium Human Colon** — disjoint (5.59–10.06 vs 1.26–4.73). Established.
- **hPS2 > mPS3** — intervals overlap (5.59–10.06 vs 3.65–7.68). **Not established.** The two
  Foli-seq panels should be reported together, not ranked against each other.
- **mPS3 > Xenium Human Colon** — intervals overlap. **Not established.**

### Robustness to how the gene set was built

The set splits into 121 prefix-matched genes (mechanical: `DEFA*`, `DEFB*`, `MUC*`, `TLR*`, `NLR*`,
`NOD*`, `CLDN*`, `TJP*`, `TFF*`) and 33 hand-listed genes. Both halves are independently
significant for both panels:

| Panel | prefix-only z | q | hand-listed z | q |
| --- | --- | --- | --- | --- |
| Foli-seq hPS2 | +13.4 | 2×10⁻¹⁶ | +13.6 | 3×10⁻¹² |
| Foli-seq mPS3 | +7.0 | 4×10⁻⁶ | +12.8 | 3×10⁻¹¹ |

The mechanical half — which cannot have been cherry-picked — carries the effect on its own.

### Still needed before submission

- **The interface set needs external provenance.** It is defensible and robust to splitting, but it
  is still a set I defined. A published gut-barrier signature would turn this from "robust to my
  choices" into "independent of my choices".
- **Accuracy comparisons remain underpowered**, as §7 records: 12 cell types gives pooled SEs of
  3.1–3.7 points, and more seeds do not help. Any accuracy claim in a paper needs either a
  reference with more cell types or an explicitly interval-based framing.
- **Selective reporting.** Many metrics were computed across many panels. The interface result is
  now corrected across panels, but not across *metrics*. A paper should state which analyses were
  planned and which were exploratory — on the record, the interface and redundancy analyses were
  planned, and the detectability, budget-curve and focus analyses were exploratory.

---

## 11. External validation of the interface set — and a boundary on the claim

`42_external_interface_set.py` rebuilds the interface set from named GO:BP and Reactome terms. The
only judgement left is which terms to name; gene membership comes from the Gene Ontology and
Reactome. A reviewer can disagree with a term and check what changes, which is not true of a gene
list.

Two versions, because breadth is itself a judgement:

- **NARROW** — 13 terms, 366 measurable genes. Specific processes: antimicrobial peptide production,
  mucus secretion, O-linked glycosylation of mucins, tight junction organisation, apical junction
  assembly, PRR and MyD88 signalling, transcytosis, symbiont adhesion, gastrointestinal epithelium
  maintenance.
- **BROAD** — adds 4 umbrella terms (defense response to bacterium, defense response to symbiont,
  biological process involved in symbiotic interaction, antimicrobial humoral response), 984 genes.
  These are large and full of generic innate-immune genes, so BROAD is the **conservative** test.

### A methodological correction first: do not rank panels by z

z correlates with log panel size at **ρ = +0.47 (p ≈ 0.01)** under both sets. Observed percentage
does not (ρ = +0.08 and −0.00, p > 0.66). z answers "how surprising is this count given this panel's
size", which legitimately scales with size; the quantity that answers "how much of its budget does
this panel spend" is the percentage. **Effect sizes and CIs rank panels; z and q say only whether a
panel is enriched at all.** This is the eighth size artifact caught in this project and the second
one I introduced myself while fixing another.

### Narrow external set — the claim holds, strongly

| Panel | genes | observed | 95% CI | null | q |
| --- | --- | --- | --- | --- | --- |
| **Foli-seq hPS2** | 537 | **13.59%** | 10.80–16.57 | 1.96% | 5×10⁻³⁹ |
| **Foli-seq mPS3** | 521 | **9.98%** | 7.49–12.67 | 1.96% | 1×10⁻²¹ |
| Xenium Human Lung | 288 | 7.29% | 4.51–10.42 | 1.96% | <10⁻³ |
| CosMx Human UCC | 1,018 | 7.27% | 5.70–8.84 | 1.96% | 3×10⁻²² |
| Xenium Human Colon | 317 | 4.73% | — | 1.96% | <0.05 (rank 13/30) |

hPS2 and mPS3 are first and second of thirty, with 18 of 30 panels enriched. **The result does not
depend on my gene list.**

### Broad external set — Foli-seq ties with the immuno-oncology panels

| Panel | genes | observed | 95% CI |
| --- | --- | --- | --- |
| CosMx IO | 98 | 30.61% | 21.43–39.80 |
| **Foli-seq hPS2** | 537 | **29.24%** | 25.51–33.15 |
| **Foli-seq mPS3** | 521 | **25.72%** | 22.07–29.56 |
| Xenium Human IO | 372 | 25.54% | 21.24–29.84 |

Under the broad definition hPS2 is **second, and indistinguishable from first** — the CIs overlap
heavily. This is not a failure of the analysis; it is the boundary of the claim, and it makes
mechanistic sense. The umbrella terms are dominated by generic innate-immune genes, which
immuno-oncology panels carry by design.

### The honest statement for a paper

> Foli-seq's panels devote an exceptional share of their gene budget to **gut-barrier-specific**
> interface biology — antimicrobial peptides, mucins, tight junctions, IgA transport — leading all
> 30 commercial and consortium panels under both a hand-curated set and an independent
> GO/Reactome-derived set. Under a broader definition that includes general antibacterial defence,
> Foli-seq is statistically indistinguishable from dedicated immuno-oncology panels, which carry
> those genes for unrelated reasons.

That is a narrower claim than "Foli-seq targets interface biology more than anything else", and it
is the one the data supports across all three definitions of the gene set.

---

## 12. Power analysis — and an over-retraction corrected

`43_power_analysis.py`. §7 retracted an accuracy claim on the grounds that the differences were
smaller than the uncertainty. That was right in direction and wrong in method.

### The test in §7 was unpaired; it should be paired

Both panels are scored on **the same cell types**, so the difference is a paired quantity and its
standard error is the SD of the per-cell-type differences — not the pooled SE of two independent
means. Pairing removes the variance that comes from some cell types simply being harder, which is
shared between the panels and should cancel.

On human gut epithelium:

| comparison | difference | §7 unpaired SE | **paired SE** | resolvable? |
| --- | --- | --- | --- | --- |
| hPS2 vs Xenium Human 5K | +2.27 | 3.3 | **0.98** | **yes** |
| hPS2 vs Xenium Mouse 5K | +1.71 | 3.7 | 1.04 | no |
| hPS2 vs CosMx 6K | −0.82 | 3.1 | 0.91 | no |
| hPS2 vs CosMx Human UCC | +5.24 | — | 1.60 | yes |

**So the retraction is partially reversed.** hPS2 does beat Xenium Human 5K, with ~500 genes against
~4,600 — that claim stands under the correct test. It does **not** beat CosMx 6K or Xenium Mouse 5K;
those remain indistinguishable. §7's conclusion was over-conservative because the test was wrong,
not because the data were weak.

### How much power more cell types buy

| reference | cell types | median SE | 1/√n prediction from the 12-type SE | pairs resolvable |
| --- | --- | --- | --- | --- |
| GUT_HEALTHY_EPI | 12 | 3.09 | 3.09 | 72.5% |
| HABER_GUT | 15 | 4.59 | 2.76 | 75.0% |
| GUT_CRC | 45 | 1.93 | 1.60 | 80.6% |
| GUT_IBD | 54 | 2.22 | 1.46 | 86.1% |
| GUT_HEALTHY | 72 | **1.65** | 1.26 | **88.9%** |

The SE falls with cell-type count roughly as predicted but not exactly — Haber is well above its
prediction, so reference difficulty contributes too and cell-type count is not the whole story.
Still, a 72-type reference roughly halves the SE and takes the share of resolvable panel pairs from
73% to 89%.

### A negative result that has to be reported

On `GUT_HEALTHY` — 72 cell types, whole tissue, the best-powered reference available — hPS2 is
**resolvably worse** than the two CosMx universal-cell-characterisation panels:

| hPS2 vs | difference | paired SE | resolvable |
| --- | --- | --- | --- |
| MERSCOPE Brain | **+18.28** | 1.75 | yes |
| CosMx IO | **+12.79** | 2.24 | yes |
| MERSCOPE PanNeuro | +4.67 | 1.56 | yes |
| Foli-seq mPS3 | +1.32 | 0.92 | no |
| CosMx Mouse Neuro | −2.17 | 1.37 | no |
| MERSCOPE Pan-Mouse | **−6.02** | 1.22 | yes |
| CosMx Mouse UCC | **−8.32** | 1.06 | yes |
| CosMx Human UCC | **−8.63** | 1.10 | yes |

On whole-tissue gut with 72 annotated cell types, the ~1,000-gene universal panels beat hPS2 by
8–9 points. That is consistent with everything else here — hPS2 was built for epithelium, and §3
already records that panel ranking does not transfer across compartments — but it is a real
limitation and a paper must state it. **The Foli-seq advantage is compartment-specific: it holds on
gut epithelium, which is what Foli-seq reads, and reverses on whole tissue.**

It also means the 5K/6K comparison cannot be settled on the best-powered reference, because those
panels have never been run on it. That is the single most valuable piece of remaining compute.

**It does not fit this environment, and that was tested rather than assumed.** Two runs were killed
at 560s and 575s with the correlation step disabled (`CORR_MAX_GENES=0`) and the per-type cell cap
already cut to 60. The machine has 2 CPUs and 7 GB, `n_jobs` is already at the core count, and a
72-class XGBoost over 6,032 genes with 5-fold CV is simply larger than a ~9-minute ceiling allows.

`scripts/RUN_REMAINING.sh` packages it: 23 runs (5 large panels + 6 random sizes × 3 draws),
roughly 8–16 CPU-hours, comfortable on 8 cores and 32 GB. It caches per panel so it is safe to
interrupt and resume, runs the two analyses that consume the output, and ends by naming the three
questions the results answer. Two enabling changes were made for it: `CORR_MAX_GENES` is now
settable to 0 to skip redundancy (which `40_redundancy_all_panels.py` already computes for every
panel), and `PER_TYPE` is in the cache key so a reduced-cap run cannot be mistaken for a full one.

### A bug introduced and caught while doing this

Making the per-type cell cap configurable (`PER_TYPE`) without putting it in the cache key would
have reproduced exactly the bug found in the inherited `12_spapros_eval.py` — which cached without
the reference in the key, so a second reference silently reloaded the first one's numbers. A
`PER_TYPE=60` run would have reloaded 200-cell caches and reported them as 60-cell results. Fixed
before any such run completed.

## 13. The 72-type negative result, decomposed — composition, not panel quality

`33_size_matched_null.py` (extended to the 72-type reference), `44_compartment_control.py`.

§12 ended on a negative result: on `GUT_HEALTHY` — 72 cell types, the best-powered reference —
hPS2 is resolvably **worse** than the CosMx universal panels by 8–9 points. That result stands. This
section explains where it comes from, and the explanation changes which number matters for Foli-seq.

### Enabling step: a size-matched null now exists on the 72-type reference

Random baselines were only ever complete on `GUT_HEALTHY_EPI`. Sizes 70, 110, 130 and 1000 have now
been added on `GUT_HEALTHY`, giving 70 / 110 / 130 / 330 / 535 / 1000 — which covers every panel
that has been scored on it, so no panel is compared against a mismatched null.

| random null | 12 types (EPI) | 72 types (FULL) |
| --- | --- | --- |
| n=70 | 34.3% | 16.5% |
| n=110 | 40.7% | 25.3% |
| n=130 | 42.3% | 30.6% |
| n=330 | 56.1% | 43.2% |
| n=535 | 63.2% | 48.2% |
| n=1000 | 68.3% | 63.0% |

**Two honest limits.** The n=1000 entry on the 72-type reference rests on **one draw, not three**.
Draw-to-draw SD at that size is 3.4 points, so rows matched to it carry about ±3.4 rather than the
±2.0 a three-draw mean would; `null_draws` and `null_sd` are columns in
`q15_size_matched_GUT_HEALTHY.csv` so the uncertainty travels with the number. And the 3200/4700
draws needed by the 5K/6K panels still do not finish — a single 1000-gene draw took **541 s**, and
three further attempts at the next draw were killed at 575–590 s, restarting from zero each time
because there is no within-run checkpoint. Those five panels are therefore **absent** from the
72-type table rather than compared against a mismatched null.

### The thing that looked like a headline result and was not

On the 72-type reference, CosMx IO — 101 measured genes, immuno-oncology — clears its size-matched
null by **+32.9 points**. On the epithelial reference the same panel clears its null by **+3.0**.
Read carelessly that says a tiny panel beats curation-free gene sets by thirty points once the
problem gets hard. It does not.

All 12 epithelial cell types are a **strict subset** of the 72, so the two references can be
separated exactly rather than argued about. The aggregate can move for two reasons that mean
opposite things:

- **(A) the average's denominator changed** — 60 immune and stromal classes were added, and a panel
  that resolves those well gets pulled up without any epithelial cell being called better;
- **(B) the epithelial cells themselves got harder** — more classes to be confused with.

| panel | 12 types on EPI | same 12 on FULL | added 60 on FULL | all 72 | **(B) harder** | **(A) composition** |
| --- | --- | --- | --- | --- | --- | --- |
| CosMx IO | 43.7% | 36.4% | 62.6% | 58.2% | −7.3 | **+21.8** |
| MERSCOPE BrainTrain | 51.0% | 43.2% | 54.7% | 52.8% | −7.8 | +9.6 |
| MERSCOPE Pan-Mouse | 76.1% | 71.8% | 78.1% | 77.1% | −4.3 | +5.3 |
| CosMx Human UCC | 80.0% | 75.7% | 80.5% | 79.7% | −4.2 | +3.9 |
| CosMx Mouse UCC | 80.6% | 76.0% | 80.0% | 79.4% | −4.5 | +3.3 |
| CosMx Mouse Neuro | 76.4% | 70.5% | 73.7% | 73.2% | −5.8 | +2.7 |
| MERSCOPE PanNeuro | 72.2% | 65.8% | 66.5% | 66.4% | −6.4 | +0.6 |
| Foli-seq mPS3 | 78.2% | 70.6% | 69.6% | 69.7% | −7.7 | −0.9 |
| **Foli-seq hPS2** | **85.2%** | **81.6%** | 68.9% | 71.0% | −3.6 | **−10.5** |

**(B) is a uniform tax.** Every panel loses 3.6–7.8 points (median −5.8) on the same 12 epithelial
types when 60 competing classes are added. No panel is exempt, and the spread is narrow — this is
the problem getting harder, not panels differing.

**(A) is where panels diverge, and it is pure composition** — −10.5 to +21.8. CosMx IO gains because
the added cells are immune: it calls mast cell 94%, interstitial cell of Cajal 88%, lymphatic
endothelium 87%, NK cell 86%, macrophage 83%. Its four worst calls are the *same* epithelial types
it failed on the epithelial reference, at the same rates (goblet 22%, type I EEC 20%, EEC 19%,
M cell 18%). **The panel did not improve; the question changed.**

And hPS2 is the only panel with a large negative composition term. The added classes drag it down by
10.5 points because it is **the most epithelium-specialised panel in the comparison set** — which is
exactly the property Foli-seq needs, and it now shows up as a measured quantity rather than an
assertion.

### The sign flip, under the correct paired test

Rank the panels on the 72-type reference but score only the 12 epithelial types — same reference,
same classifier, same cell types for every panel, so differences are paired:

| hPS2 vs | all 72 types | **12 epithelial types** | paired SE | types won |
| --- | --- | --- | --- | --- |
| CosMx Human UCC | **−8.63** (resolved) | **+5.9** (resolved) | 1.71 | 9/12 |
| CosMx Mouse UCC | **−8.32** (resolved) | **+5.6** (resolved) | 1.72 | 8/12 |
| MERSCOPE Pan-Mouse | −6.02 (resolved) | +9.8 (resolved) | 2.74 | 11/12 |
| CosMx Mouse Neuro | −2.17 (not resolved) | +11.0 (resolved) | 2.92 | 10/12 |
| Foli-seq mPS3 | +1.32 (not resolved) | +11.0 (resolved) | 2.58 | 12/12 |
| CosMx IO | +12.79 (resolved) | +45.1 (resolved) | 4.11 | 12/12 |

hPS2 beats **all eight** other panels on the epithelial subset, every comparison resolved at 2
paired SE — including its own sibling mPS3 by 11.0 points on 12 of 12 cell types.

**Both columns are true.** Averaged over all 72 cell types, hPS2 is worse than the ~1,000-gene
universal panels, and a paper should say so: it is not a general-purpose panel. Restricted to
epithelium — which is what the fecal exfoliome sheds — hPS2 out-recalls CosMx Human UCC by 5.9 ± 1.71
points using **503 measured genes against 1,022**. The §12 negative result is explained, not erased:
it is a statement about what the 72-type average contains, not about how well hPS2 reads epithelium.

### Why the 72-type reference was worth building

Share of panel pairs separable at 2 paired SE rises monotonically with cell-type count — 72.5% at 12
types, 88.9% at 72 — so the harder reference is also the more discriminating one. The decomposition
above is what makes its ranking interpretable rather than misleading.

### The figure

`45_fig_compartment.py` -> **`v3_fig15_compartment_decomposition.png`**, three panels:
**(a)** the exact split of the 12-type to 72-type shift into the uniform difficulty tax and the
composition term, per panel; **(b)** hPS2 minus each other panel over all 72 types and over the 12
epithelial types, with 2-paired-SE bars, showing four comparisons change sign; **(c)** CosMx IO's
per-cell-type recall on the 72-type reference, with its best five (all immune or stromal) and worst
four (all epithelial) named. Every value cited in this section is printed on the figure.

### Checks

`99_verify_claims.py` is now **71 assertions, all passing**, including: the difficulty tax is
negative for all 9 panels; hPS2 has the most negative and CosMx IO the most positive composition
term; hPS2 beats all 8 panels on epithelium with every comparison resolved; hPS2 nonetheless loses
to CosMx Human UCC over all 72 types; every size-matched row carries a null draw count; and the 5K/6K
panels are absent from the 72-type table rather than mismatched.
