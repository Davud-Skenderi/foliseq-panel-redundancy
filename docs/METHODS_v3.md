# What this analysis is, in plain terms (v3)

This file explains the *why* behind every step, for someone picking the project up cold.
It documents the v3 additions: gut references, the accuracy histogram, the corrected redundancy
figure, and the robustness test. For the v2 methods see the README table.

---

## 1. The problem the project exists to solve

Imaging-based spatial transcriptomics (10x Xenium, Vizgen MERSCOPE, NanoString/Bruker CosMx) measures
mRNA *in situ* by binding probes to chosen transcripts and reading them out optically. The number of
transcripts that can be distinguished is bounded by the optical encoding, so the genes must be chosen
in advance. **Genes left off a panel are never measured and cannot be recovered after the fact.**

Foli-seq (Huang et al., *Nat Biotechnol* 2025) sequences the fecal exfoliome — host cells shed into
stool — as a non-invasive readout of gut state. Deciding which genes a future Foli-seq panel should
target is the question this repo serves. Commercial panels are used as evidence: where vendors agree,
that is weak evidence of informativeness; where none of them look, that is a candidate gap.

## 2. The three ingredients, and why they are kept separate

Every number in this repo is produced by combining exactly three things:

1. **Panels** — the gene lists being compared (`data/gene_by_panel.csv`, a gene x panel 0/1 matrix).
2. **Metrics** — the definitions of "redundant" and "identifiable" (Spapros, Kuemmerle et al. 2024).
3. **Reference** — annotated single-cell data the metrics are computed *on*.

Holding (1) and (2) fixed while varying (3) is what turns a result into a **robustness test**. This
matters because a metric computed on one reference is not a property of the panel alone — it is a
property of the panel *as seen through that reference*.

## 3. Why a different reference shifts the whole distribution

A reference with more cell types, or with finer distinctions between them, is a harder classification
problem. Chance accuracy for `k` balanced classes is `1/k`, so moving from 26 immune cell types to 72
intestinal ones lowers every panel's score. **The entire distribution shifts left.** That shift is
expected and is not evidence that any panel got worse.

The question that matters is whether the **ordering** of panels survives the shift:

- **Ordering preserved** -> the comparison reflects the panels. The result is portable.
- **Ordering changes** -> the metric was partly measuring the reference. Any claim about which panel
  is "better" is only valid for the reference it was computed on.

A panel that moves *against* the general shift is the interesting case: it indicates content specific
to one tissue rather than general-purpose cell-typing power. For a gut assay that is exactly what you
want to detect.

**Correction, 4 Dec 2026.** This test was first run on MM_SLN plus the three whole-tissue human gut
references (healthy, IBD, CRC) and gave rho 0.92-0.97, reported as "the ordering is robust". That
set was too narrow: three of the four share species, tissue and compartment, so they are near
replicates and high agreement between them is close to guaranteed. Re-running over all seven
references gives **rho 0.48 to 0.97, median 0.83**, with clear structure: agreement is high within a
compartment (0.92-0.97 among the whole-tissue gut references, 0.90 between the two epithelium-only
references) and low across compartments (0.48 between human gut epithelium and human blood). The
claim is therefore narrowed to: panel ordering is a stable property within a tissue compartment and
does not transfer across compartments. Because Foli-seq reads shed epithelium, panels must be ranked
on an epithelial reference.

This is quantified in `results/v2/q7_reference_rank_correlation.csv` (Spearman rank correlation of
per-panel mean accuracy between each pair of references) and drawn in
`figures/v3/v3_fig7_reference_robustness.png`.

## 4. The references

| Tag | Source | Tissue / state | Cell types |
| --- | --- | --- | --- |
| `MM_SLN` | Gayoso et al. 2021 CITE-seq | mouse spleen + lymph node | 26 immune |
| `HS_PBMC` | 10x Genomics PBMC 10k | human blood (unannotated) | redundancy only |
| `GUT_HEALTHY` | Gut Cell Atlas, Elmentaite et al. 2021 | human intestine, healthy | 72 |
| `GUT_IBD` | metaplasia in inflammatory gut disease | human intestine, inflamed | 54 |
| `GUT_CRC` | colorectal cancer immune hubs | human intestine, malignant | 45 |

The three gut references are built by `scripts/16_build_gut_refs.py` from the CELLxGENE Census
(release 2025-11-08), restricted to `tissue_general in {large intestine, small intestine}` and to
primary data (`is_primary_data == True`) so the same cells are not counted twice across datasets.
Cells are subsampled to 250 per annotated cell type; types with fewer than 40 cells are dropped
(matching Spapros `n_cells_min`). Raw counts are kept — normalisation happens downstream.

**The full measured transcriptome is retained, not just panel genes.** This matters for the random
baselines: a random gene set drawn from the union of commercial panels is not a null, because the
large panels *are* most of that union. Drawing from the transcriptome makes the baseline meaningful.

Census `var.feature_name` already carries HGNC symbols, so no ortholog mapping is applied to these
references and `common.py` is not imported by `16_`/`17_`. Mouse panels continue to be compared in
human-ortholog space via `data/gene_by_panel.csv`, which was harmonised upstream by `01_`.

## 5. The metrics, and what each one actually asks

### Q4 — cell-type identification (`spapros.evaluation.metrics.xgboost_forest_classification`)

*Question:* using only this panel's genes, can a classifier tell the reference's cell types apart?

Gradient-boosted trees, 5-fold cross-validation, confusion matrix normalised per true cell type so
that common and rare types count equally. **Per-cell-type accuracy is the diagonal of that matrix.**
A panel yields one accuracy per cell type — 72 numbers on `GUT_HEALTHY`.

*Why a histogram and not a bar of the mean.* v2's fig5 reduced those numbers to their mean. Two panels
with the same mean can behave completely differently: uniformly mediocre, versus excellent on most
types and failing on a few. The second is actionable — you can name the cell types that fail and add
markers for them. The first is not. `figures/v3/v3_fig5h_accuracy_distribution_*.png` plots the
distribution, with the mean drawn as a dashed line so the v2 quantity is still visible.

On `MM_SLN` this immediately shows **Foli-seq hPS2 is bimodal** — one group of cell types near 55%,
another near 85% — which its 70% mean concealed entirely.

### Q3 — redundancy (`spapros.evaluation.metrics.correlation_matrix`)

*Question:* how much of the panel is spent on genes that carry information another panel gene already
carries? Pairwise Pearson correlation on log-normalised counts; a pair is redundant at |r| >= 0.8.

*The bug this version fixes.* v2's fig4 plotted `n_pairs_r_ge_0_8`, the **raw count** of redundant
pairs. The number of *possible* pairs is `n(n-1)/2`, so a 4,686-gene panel has roughly 340x more
opportunities to produce a redundant pair than a 330-gene panel. The raw count therefore ranks panels
mostly by size. The code comment above that figure already said it was plotting "% genes without a
|r| >= 0.8 partner" — the Spapros definition, which `q3_redundancy_summary.csv` stores as
`pct_genes_nonredundant`. The figure did not plot it.

**Correcting this inverts the conclusion.** On mouse spleen/lymph node, CosMx Human 6K has the *most*
redundant pairs by raw count (31) and nearly the *fewest* per gene (0.47% of its genes have a
redundant partner). On human PBMC the CosMx IO 100-plex add-on has 18 pairs — unremarkable by count —
but 18.2% of its genes have a redundant partner, far the highest of any panel. That is the sensible
result: a small focused immuno-oncology panel is dense in co-regulated genes, while a discovery panel
spreads across the transcriptome.

`figures/v3/v3_fig4c_redundancy_normalised.png` plots both size-normalised forms: % of genes with a
redundant partner, and redundant pairs per 1,000 possible pairs.

## 6. Baselines

Random gene sets of matched size are the control: they say what a panel of that size achieves with no
curation at all. v2 used 535 genes x 3 draws. v3 adds 330 x 3 (the measured size of Foli-seq mPS3), so
each Foli-seq panel has a size-matched null rather than one borrowed from a different size.


## 9. A confound in the current reference set, and how to remove it

`MM_SLN` is **mouse** tissue. All three gut references are **human**. So the contrast currently
labelled "immune vs gut" is also "mouse vs human", and the two cannot be separated with these four
references alone.

The data shows why this matters. Across the 9 shared panels the mean shift from immune to gut is
small (-4.5 to +4.2 points), but the two Foli-seq panels move in **opposite directions**:

| Panel | MM_SLN (mouse immune) | mean of 3 human gut refs | shift |
| --- | --- | --- | --- |
| Foli-seq mPS3 (mouse panel) | 76.9% | 72.8% | **-4.1** |
| Foli-seq hPS2 (human panel) | 69.5% | 73.7% | **+4.2** |

Each panel does better on the reference matching its own species. That is exactly the signature of a
species effect rather than a tissue effect, and it is the single most likely alternative explanation
for any tissue-specific claim made from these four references.

**Adding Haber et al. 2017 (GSE92332, mouse small intestinal epithelium) resolves it.** With a mouse
gut reference the design becomes 2x2 — mouse/human x immune/gut — and the tissue effect can be
estimated with species held fixed. The repo README already named Haber as planned work; this analysis
turns that from a nice-to-have into the next necessary step.

## 9b. Resolving the confound: the Haber reference and the 2x2

`scripts/19_build_haber_ref.py` adds Haber et al. 2017 (GEO GSE92332), mouse small-intestinal
epithelium, 7,216 cells across 15 finely annotated epithelial types. Gene symbols are mapped to human
with `common.to_human` — the same mapping `12_spapros_eval.py` applied to MM_SLN — so the two mouse
references are directly comparable rather than differing by mapping method.

Haber is epithelium-only, while the human gut references are whole tissue (epithelial + immune +
stromal). So `HABER_GUT -> human gut` is not species alone; it is also epithelium -> mixed tissue.
`scripts/21_build_epi_matched_ref.py` therefore derives `GUT_HEALTHY_EPI`, the Gut Cell Atlas
restricted to its 12 epithelial cell types, giving a human reference matched to Haber on compartment.

### Lift, not raw accuracy

Raw accuracy is not comparable across references: each poses a different problem (26 immune types, 15
epithelial, 12 epithelial, 72/54/45 whole-tissue), and chance alone moves with the number of classes.
Every panel is therefore scored as **lift over the size-matched random baseline measured on the same
reference** (RANDOM_535, common to every run):

    lift(panel, ref) = mean_accuracy(panel, ref) - mean_accuracy(RANDOM_535, ref)

The baselines confirm the problems differ: RANDOM_535 scores 57.9% on mouse immune, 52.2% on mouse
gut epithelium, 63.2% on human gut epithelium, and 48.2% on the 72-type human gut.

### What the decomposition shows

| Effect | Contrast | Range across 9 panels |
| --- | --- | --- |
| Tissue (species fixed) | mouse immune -> mouse gut epithelium | **-2 to -21 pp**, negative for every panel |
| Species (compartment fixed) | mouse -> human gut epithelium | -4.7 to +12.3 pp, mostly small |
| Compartment (species fixed) | human gut epithelium -> whole tissue | -0.6 to +30 pp |

Three things follow.

**The apparent "species effect" was mostly compartment.** Before matching, mouse gut -> human whole
gut looked like +6.7 to +25.3 pp. Once compartment is held fixed, the species term collapses for most
panels while the compartment term carries the difference.

**Every panel loses lift moving from immune to gut epithelium.** This is the finding that matters for
Foli-seq: commercial panels are immune-weighted, and that weighting costs them on epithelium — the
compartment the exfoliome is made of. The CosMx IO 100-plex add-on is the clearest case, falling to
**-14.8 pp on mouse and -19.5 pp on human gut epithelium**, meaning it performs *worse than a random
gene set of the same size* there. An immuno-oncology panel is not merely unhelpful on epithelium, it
is actively worse than chance-equivalent selection.

**The two Foli-seq panels each favour their own species**, and matching compartment makes the effect
larger, not smaller:

| | mouse gut epithelium | human gut epithelium |
| --- | --- | --- |
| mPS3 (mouse panel) minus hPS2 (human panel) | **+4.1 pp** | **-7.0 pp** |

An 11.0 pp swing. This is real ortholog-mapping and species-biology signal, and it means a panel
validated on one species should not be assumed to transfer to the other.

## 9c. Lift does not fully normalise for the number of cell types — and what that costs

Lift subtracts a size-matched random baseline measured on the same reference, which should cancel out
how hard that reference's problem is. It does not fully succeed. Across the six references:

    corr(number of cell types, mean lift) = +0.78

More cell types means systematically higher lift, because a harder problem leaves more headroom for
curation to fill. A headroom-normalised alternative, `(panel - random) / (100 - random)`, still
correlates +0.63. Neither metric removes the dependence.

**This threatened the tissue result specifically.** The tissue effect is measured MM_SLN (26 cell
types) -> HABER_GUT (15). The count drops, and the artifact predicts lift should drop with it, which
is exactly the direction observed. "Panels are immune-weighted" and "Haber has fewer cell types"
could not be told apart.

(The species step was never threatened: HABER_GUT 15 types -> GUT_HEALTHY_EPI 12 types *decreases*
the count while lift *rises*, against the artifact's direction.)

### The control

`scripts/22_celltype_count_control.py` re-runs MM_SLN restricted to a random 15 of its 26 cell types,
over 3 independent draws, so the immune reference poses a 15-class problem exactly like Haber.
Everything else is identical: same panels, same classifier settings, same RANDOM_535 baselines, same
preparation code as `12_spapros_eval.py`.

| Panel | tissue effect, unmatched | tissue effect, **matched** | sd across draws |
| --- | --- | --- | --- |
| CosMx IO (100) | -21.0 | **-21.2** | 2.98 |
| MERSCOPE Brain (128) | -12.6 | **-12.3** | 0.58 |
| MERSCOPE Pan-Mouse (815) | -12.8 | **-10.1** | 1.80 |
| CosMx Human UCC (1K) | -10.6 | **-6.9** | 1.86 |
| CosMx Mouse UCC (1K) | -10.5 | **-6.6** | 2.10 |
| MERSCOPE PanNeuro (815) | -5.5 | **-3.0** | 0.18 |
| Foli-seq mPS3 | -5.3 | **-2.5** | 1.54 |
| CosMx Mouse Neuro (1K) | -3.1 | **-1.7** | 1.38 |
| Foli-seq hPS2 | -2.0 | **-0.3** | 2.30 |

**The direction survives for every panel**, so the tissue effect is not purely an artifact. But
23% of the total magnitude was the class-count artifact (the figure prints this) for mid-sized panels, and the
conclusion needs restating:

- **Commercial panels built for other tissues lose substantial lift on gut epithelium** — CosMx IO
  -21.2, MERSCOPE Brain -12.3, MERSCOPE Pan-Mouse -10.1. These are large and well outside the
  draw-to-draw spread.
- **The Foli-seq panels do not.** mPS3 is -2.5 (sd 1.54) and hPS2 is -0.3 (sd 2.30) — hPS2's interval
  comfortably includes zero. The panels designed for gut do not pay the epithelium penalty.

That is a better result for Foli-seq than the uncorrected version suggested, and a more defensible
one. The claim to make is not "all panels are immune-weighted" but "panels curated for other tissues
lose power on gut epithelium, and the Foli-seq panels do not."

One further observation from the control: RANDOM_535 scores about 66.6% on the 15-type immune problem
against 52.2% on Haber's 15-type problem. **Same class count, very different difficulty.** Cell-type
count is therefore not the only driver of reference difficulty, which is why an empirical baseline is
needed rather than a correction formula.

## 9d. A ceiling, and what a targeted panel gives up

The CosMx Whole Transcriptome (WTx) lists were supplied directly, having been sales-gated.
`scripts/23_add_cosmx_wtx.py` adds them: 18,934 human source genes -> 18,692 human symbols, and
21,190 mouse -> 17,491. They matter as a **ceiling**, not as competitors: whole-transcriptome imaging
measures essentially everything the platform can, so its accuracy bounds what any targeted panel on
that platform could reach.

With a floor (size-matched random) and a ceiling (whole transcriptome), panel scores become
interpretable on an absolute scale (`scripts/26_ceiling_analysis.py`):

    ceiling fraction = (panel - random) / (whole transcriptome - random)

| Reference | floor (random 535) | ceiling (WTx) | usable range |
| --- | --- | --- | --- |
| Mouse gut epithelium (Haber) | 52.2% | 72.5% | 20.3 pp |
| Human gut epithelium (GCA) | 63.2% | 87.5% | 24.3 pp |

**Foli-seq hPS2 reaches 90.3% of the ceiling on human gut epithelium with 543 genes** — 85.2%
accuracy against the whole transcriptome's 87.5%, a 2.3 point gap for roughly a 26-fold reduction in
genes measured. On mouse gut epithelium, mPS3 reaches 67.4% of the ceiling and the 5K/6K panels reach
83-84%.

The species-match pattern persists on this scale: hPS2 captures 90.3% of the ceiling on human
epithelium but only 47.5% on mouse; mPS3 captures 67.4% on mouse and 61.7% on human.

Note the negative values are meaningful rather than clipped: CosMx IO at -80.2% and MERSCOPE Brain at
-50.3% on human epithelium are below the random floor, consistent with section 9b.

Each WTx workbook also carries a **Known Missing Targets** sheet, a vendor-stated gap list saved to
`data/known_missing_COSMX_{H,M}_WTX.csv`. Human lists 88 exclusions (61 with no RefSeq transcript, 13
mitochondrially encoded, 10 intentionally dropped for high expression such as ACTB and EEF1A1); mouse
lists 1,205. So even the whole transcriptome has holes, and some are deliberate.

### A bug this exposed

The Q3 redundancy step builds an n x n correlation matrix. At whole-transcriptome size that is tens
of millions of float64 entries plus copies, which exhausted memory and killed the process **after**
the classification result had been cached — silently, with no error in the log. `17_multiref_eval.py`
now skips the correlation step above `CORR_MAX_GENES = 8000`. Redundancy has no design
interpretation for a whole-transcriptome panel anyway, since it is not a curated selection.

## 9e. Where the ortholog mapping actually distorts

`scripts/24_ortholog_collapse_audit.py` quantifies the many-to-one collapses. On Haber, 194 human
symbols receive two or more mouse genes, absorbing 383 extra genes — 3.1% of mapped genes. Modest in
aggregate, but **highly concentrated**, and concentrated on exactly the biology this project cares
about:

| Human symbol | mouse genes absorbed | |
| --- | --- | --- |
| ZNF117 | 38 | zinc fingers |
| **DEFA1** | **19** | **alpha-defensins (Paneth cell antimicrobial peptides)** |
| HLA-A | 15 | MHC class I |
| H3C1 / H4C1 / H2BC10 | 12 / 10 / 10 | histones |

Mouse has a greatly expanded alpha-defensin (cryptdin) family; human has far fewer. After mapping,
only two defensin symbols are present at all in Haber's gene space, one of which absorbs 19 mouse
genes. REG3A absorbs 4.

**The practical rule:** cross-species claims about mucins, pattern-recognition receptors, tight
junctions and IgA transport are safe — those categories show zero collapses. Cross-species claims
about **antimicrobial peptides are not**, and neither are claims touching MHC class I, which matters
because the immune reference sits on one side of the tissue comparison.

## 9f. What the panels actually carry at the host-microbiome interface

`scripts/25_interface_coverage.py` scores every panel against a 154-gene interface set — antimicrobial
peptides, mucins, pattern-recognition receptors, tight junction and barrier genes, IgA transport, the
trefoil/goblet programme, and Paneth markers — using the CosMx Human WTx panel as the denominator, so
"missing" means missing relative to what the platform could have included.

| Panel | size | interface genes | % of set | **% of its own budget** |
| --- | --- | --- | --- | --- |
| Xenium Mouse 5K | 4,949 | 57 | 37.0 | 1.15 |
| CosMx Human 6K | 6,338 | 57 | 37.0 | 0.90 |
| Xenium Human 5K | 5,000 | 52 | 33.8 | 1.04 |
| **Foli-seq hPS2** | **543** | **42** | **27.3** | **7.73** |
| GeoMx CTA | 1,890 | 34 | 22.1 | 1.80 |
| **Foli-seq mPS3** | **535** | **29** | **18.8** | **5.42** |
| MERSCOPE PanNeuro | 812 | 3 | 1.9 | 0.37 |
| MERSCOPE Brain | 128 | 0 | 0.0 | 0.00 |

The Foli-seq panels spend **5-8% of their gene budget** on interface biology against 0.4-2.9% for
every commercial panel. hPS2 carries 42 interface genes in 543 slots; Xenium Human 5K carries 52 in
5,000. That is roughly a sevenfold difference in density, and it is the clearest quantitative
evidence that the Foli-seq panels are doing something the commercial ones are not.

### The gap list

**55 of the 154 interface genes are carried by no targeted panel at all:**

- **30 of 45 antimicrobial peptides** — almost the entire beta-defensin family (DEFB103A through
  DEFB110 and beyond).
- **13 of 21 mucins** — including **MUC3A, MUC12, MUC13, MUC17**, the membrane-tethered mucins of the
  intestinal brush border. This is core barrier biology and no commercial or Foli-seq panel has it.
- 8 of 34 tight junction genes, 4 of 36 pattern-recognition receptors.

`results/v2/q11_interface_orphans.csv` lists them. This is the concrete target list the project has
been working toward.

### A gap in the Foli-seq panels themselves

hPS2 carries **1 of 34 tight junction / barrier genes**, and mPS3 carries 4. Xenium Mouse 5K carries
20. For an assay reading cells shed from an epithelial barrier, barrier-integrity genes are an odd
thing to be thin on, and this is the most actionable single finding for the next panel revision.

## 10. Curation beats size-matched random, cleanly

With random baselines drawn from the **transcriptome** (not from the union of commercial panels),
a 330-gene random set is far behind the curated panels of comparable size:

| Reference | random 330 (mean of 3) | Foli-seq mPS3 | gap |
| --- | --- | --- | --- |
| Gut Cell Atlas, healthy | 43.2% | 69.7% | +26.5 |
| Inflamed gut | 45.2% | 70.9% | +25.7 |
| Colorectal cancer | 46.7% | 77.9% | +31.1 |

This is worth stating carefully. A null drawn from the union of commercial panel genes would be a far
weaker test, because the large panels make up most of that union — a random draw from it is mostly
panel genes. Drawing from the transcriptome is what makes the comparison meaningful.

## 7. Known limitations

- **Subsampling.** 250 cells per type (Spapros then uses up to 200). Adequate for per-type accuracy,
  but rare types rest on fewer cells and their accuracies are noisier.
- **One seed.** v2 set `n_seeds=1` instead of the Spapros default of 5, for compute. Per-cell-type
  accuracies therefore carry run-to-run variance that is not quantified here.
- **Cross-species comparison.** Mouse panels are mapped to human orthologs. Orthology is imperfect and
  one-to-many mappings are resolved by priority (MGI, then AGR, then babelgene support count).
- **Cell-type labels are the references' own.** "72 cell types" reflects the Gut Cell Atlas authors'
  annotation granularity, not a biological constant. A reference annotated more coarsely would raise
  every score.
- **The |r| >= 0.8 threshold is a convention**, taken from Spapros. `q3_correlated_pairs_*.csv` stores
  only pairs above it, so the distribution of r below 0.8 cannot be recovered from those files without
  recomputing the correlation matrices.
- **Lift does not fully normalise for cell-type count** (r = +0.78); section 9c runs the control and
  restates the tissue result accordingly.
- **Species was confounded with tissue** in the four-reference set; resolved in section 9b by adding
  Haber (mouse gut) and a compartment-matched human epithelial reference.
- **Haber carries a batch column but batch is not modelled.** Cell types and mice are not fully
  crossed in that dataset, so some of the mouse-gut signal may be donor rather than cell type.
- **`GUT_HEALTHY_EPI` is a subset of `GUT_HEALTHY`**, so the two are not independent; the compartment
  effect is a within-dataset contrast, which is a strength for that comparison and a limit on reading
  it as a general property of gut tissue.
- **Cache keys.** `12_spapros_eval.py` caches confusion matrices as `q4_confusion_{panel}.csv` with no
  reference in the filename. Running a second reference through that script would silently reuse the
  first reference's results. `17_multiref_eval.py` keys its cache `q4_confusion_{REF}__{panel}.csv`.

## 8. What this does not yet answer

The gut references make epithelial conclusions possible for the first time, but nothing here yet
tests the host-microbiome interface specifically — mucins, antimicrobial peptides, pattern-recognition
receptors, tight junctions, IgA transport. That gene set is the natural next analysis: quantify how
little of it the commercial panels carry, which is the strongest available argument for Foli-seq
targeting content no vendor panel provides.


## Correction, 4 Dec 2026 — lift was never size-matched

`scripts/17_multiref_eval.py` generated random baselines at 330 and 535 genes only, and every
downstream lift subtracted **RANDOM_535** from every panel regardless of the panel's own size. The
docstring in `20_species_tissue.py` and the y-axis of fig8 both said "size-matched random". They
were wrong.

It is exact for Foli-seq mPS3 (535) and hPS2 (543), which is why it went unnoticed. It is too harsh
below that size and too generous above it.

What changes (`results/v2/q15_size_matched_null.txt`, human gut epithelium):

| Panel | genes | accuracy | vs random-535 | vs size-matched null |
| --- | --- | --- | --- | --- |
| CosMx Human 6K | 5,339 | 86.0% | +22.8 | **+17.7** (random-1000) |
| Xenium Mouse 5K | 3,801 | 83.5% | +20.2 | **+15.2** (random-1000) |
| MERSCOPE Brain | 110 | 51.0% | −12.2 | **+10.3** (random-110) |
| CosMx IO | 68 | 43.7% | −19.5 | **+9.5** (random-70) |

**Retracted:** "CosMx IO and MERSCOPE Brain score below random on gut epithelium." They score below
*random-535*. Against a null of their own size they are both about ten points above it. The honest
statement is that they carry far less information than a large panel, as you would expect from 68
and 110 genes, and still beat random selection at that size.

**Unaffected:** anything stated as raw accuracy, including hPS2 reaching 85.2% and beating both
Xenium 5K panels. hPS2's ceiling fraction (90.3%) is also sound, since 543 genes against a 535-gene
null is size-matched by accident. The large panels' ceiling fractions are **overstated** — their
floor should be higher — which means hPS2's margin over them is, if anything, understated.

**Still open:** random sets at 3,200 and 4,700 genes have not finished, so the 5K/6K rows above use
random-1000 as the nearest available null and remain upper bounds.
