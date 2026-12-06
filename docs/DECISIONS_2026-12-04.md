# Meeting with Yiming — 4 December 2026

Decisions and redirects, recorded so later work does not relitigate them.

## Settled

**Redundancy metric.** Keep "% of panel genes with at least one partner at |r| >= 0.8". It replaces
the raw pair count, which conflates panel size with redundancy. The 0.8 threshold is from the
Spapros paper and that is sufficient justification — **no sensitivity analysis.** Pick one metric,
settle on it, cite the literature. (This closes the open question the meeting script raised.)

**Histogram over mean.** Per-panel distributions of per-cell-type accuracy, not a single mean. The
mean hides bimodality — hPS2 splits into roughly 55% and 85% clusters. The grey size-matched random
set is the right null, and the readable quantity is how far the panel's distribution sits to the
right of it.

**Cell state is not a separate metric category.** Yiming: cell state is cell type at higher
granularity. There is no need for a second family of metrics aimed at state.

## Redirects — these change the plan

**Single-cell reference-based metrics are deprioritised.** They are useful but a rabbit hole: no
ground truth, and species/tissue choice is easily confounded (the immune-references-are-mouse,
gut-references-are-human problem found in this work is the example). Focus moves to
**reference-agnostic** metrics.

**Higher priority, in his order:**
1. Pathway coverage — GO and Hallmark
2. Cell-type marker coverage — canonical markers (B cell, T cell, ...), no single-cell dataset needed
3. Detectability and global variation capture — from the Spapros framework

**If a metric does need a dataset,** use a broad high-quality reference such as the Human Cell
Atlas, not a tissue-specific one.

**Panel collection must grow to 40-50** across all platforms. The current set of ~10 analysed panels
is too narrow to defend; reviewers will flag missing modern panels.

## Raised and deprioritised

**Heatmap restructure.** Adding unrelated tissues (brain, spleen) to expose block structure —
expected gradient colon/colon tight, colon/intestine moderate, colon/blood partial through shared
immune content, colon/brain near zero. Practical value would be that correlated intestine data
retains predictive power when colon data is unavailable. Yiming's view: the gradient is largely
expected, so deprioritise unless it turns up structure that is not obvious.

## Bug he independently identified

**The grey baseline looked identical across panels regardless of size.** Correct — and already
fixed in `0ef5d0e`, pushed about half an hour before the meeting. `rand_all` was computed once
outside the panel loop and drawn behind every subplot. Each subplot now selects the random set
nearest its own measured gene count, and flags MISMATCHED where the nearest available size is more
than 2x off.

His expected behaviour — larger random sets should score better — is now what the data shows on
human gut epithelium:

| null | accuracy |
| --- | --- |
| random-70 | 34.3% |
| random-110 | 40.7% |
| random-130 | 42.3% |
| random-330 | 56.1% |
| random-535 | 63.2% |
| random-1000 | 68.3% |

Monotonic, as it should be. Related: lift itself was never size-matched either — see the 4 Dec
correction in `METHODS_v3.md` and `results/v2/q15_size_matched_null.txt`.

## What this means for existing work

Still live, and now the centre of the project:
- `q1` vendor consensus / UpSet
- `q2a` epithelial signature coverage, `q2b` immune marker coverage, `q2c` Hallmark coverage
- `q11` host-microbiome interface coverage
- `q3` redundancy (reference-dependent, but cheap and already settled)

Deprioritised, not deleted — these answered questions that are no longer the priority:
- `q14` species x compartment decomposition (fig8)
- `q9` cell-type-count control (fig9)
- `q12` ceiling fraction (fig10)
- `q7` reference robustness (fig7) — the finding stands and justified building the epithelial
  reference, but with reference-based metrics deprioritised it is no longer load-bearing

**CellGemma is dropped.** The case for it rested on cell state being a different target from cell
type and needing its own metric. Yiming has answered that: state is type at higher granularity.
The premise is gone, so the proposal goes with it.

## Next steps

1. Expand the panel collection to 40-50 panels across all platforms
2. ~~Fix the grey baseline~~ — done, `0ef5d0e`
3. Build out reference-agnostic metrics: GO alongside Hallmark, canonical marker coverage,
   Spapros detectability and global variation capture

---

## Progress after the meeting — 4 Dec, same day

### Panel collection: 22 -> 31

Added all nine Xenium v1 pre-designed (<500-gene) panels, pulled from the gene-list links on
10xgenomics.com and verified against the gene counts printed there:

| id | panel | targets |
| --- | --- | --- |
| `XEN_H_IO` | Human Immuno-Oncology | 380 |
| `XEN_H_MULTI` | Human Multi-Tissue and Cancer | 377 |
| `XEN_M_MULTI` | Mouse Tissue Atlassing | 379 |
| **`XEN_H_COLON`** | **Human Colon** | **322** |
| `XEN_H_LUNG` | Human Lung | 289 |
| `XEN_H_BREAST` | Human Breast | 280 |
| `XEN_H_BRAIN` | Human Brain | 266 |
| `XEN_H_SKIN` | Human Skin | 260 |
| `XEN_M_BRAIN` | Mouse Brain | 247 |

### The colon panel changes the interface argument, and strengthens it

`XEN_H_COLON` is the closest commercial analogue to Foli-seq that exists: 322 genes designed for
colon epithelium — absorptive enterocytes, enteroendocrine, goblet, Paneth. The project had been
arguing that commercial panels miss gut interface biology *because they are built for other
tissues*. That argument can now be tested against a panel built for this tissue.

**It survives.** Interface content, as % of each panel's own gene budget:

| Panel | genes | interface genes | % of budget | tight junction | pattern-recognition |
| --- | --- | --- | --- | --- | --- |
| **Foli-seq hPS2** | 543 | 42 | **7.73%** | 1 | 22 |
| **Foli-seq mPS3** | 535 | 29 | **5.42%** | 4 | 5 |
| CosMx Human UCC | 1,108 | 28 | 2.53% | 1 | 13 |
| **Xenium Human Colon** | 322 | 9 | **2.80%** | **0** | **0** |
| Xenium Human IO | 380 | 7 | 1.84% | 0 | 2 |
| Xenium Human 5K | 5,000 | 52 | 1.04% | 8 | 26 |
| CosMx Human 6K | 6,338 | 57 | 0.90% | 8 | 23 |

The dedicated colon panel spends 2.8% of its budget on host-microbiome interface biology against
Foli-seq's 7.7%, and carries **zero** tight junction genes and **zero** pattern-recognition
receptors. So this is not an artifact of comparing against pan-tissue panels.

**Overlap is also very low.** hPS2 and XEN_H_COLON share 62 genes; 481 are unique to hPS2 and 260
to the colon panel. Two panels aimed at the same tissue, 88% disjoint.

### One number to correct

"55 of 154 interface genes on no targeted panel" is now **53 of 154** — the colon panel picked up
MUC12. MUC3A, MUC13 and MUC17 are still on no panel. Anywhere the old number appears it should be
updated, and the claim should name the colon panel explicitly, since "no panel carries this" is a
much stronger statement once a dedicated colon panel is in the comparison.

### Still to collect

Vizgen's pre-designed panel list sits behind a lead-capture form, so it was not taken. CosMx and
the remaining vendors are not yet pulled. 31 of the 40-50 target.

### Reference-agnostic metrics across all 31 panels

**Pathway and cell-type-signature coverage (q16).** Re-run over the expanded set. The breadth-vs-
focus residual — how concentrated a panel is relative to panels of its own size — puts the
tissue-specific panels at the top, as it should: MERSCOPE PanNeuro +0.078, Xenium Mouse Atlassing
+0.064, **Foli-seq mPS3 +0.059**, Xenium Mouse Brain +0.045, **Xenium Human Colon +0.034**,
**Foli-seq hPS2 +0.028**. The pan-tissue 5K and 6K panels are at or below zero.

**The two colon panels are doing different jobs.** Both are aimed at colon and they share only 62
genes, and their fingerprints say why:

| | top GO:BP terms | top C8 signature |
| --- | --- | --- |
| **Xenium Human Colon** | T cell differentiation, mononuclear cell differentiation, humoral immune response | lymphoid cells (lung, adrenal, intestine), CD8 T cells |
| **Foli-seq hPS2** | cytokine-mediated signalling (38.6% covered), leukocyte migration, cell chemotaxis | `GAO_LARGE_INTESTINE_PANETH_LIKE_CELL`, fetal intestine myeloid, mucous cell |

The commercial colon panel is built to resolve **immune cell identity** in colon tissue. Foli-seq is
built to read **epithelial and cytokine-signalling state**. That is a design difference, not a
quality difference, and it explains the 88% disjointness mechanically — derived with no single-cell
data.

**Detectability by disease state (q17, fig12).** The strongest new result. Every panel loses 7.5 pp
of detectability moving from the healthy to the IBD dataset; that is the dataset, so the
whole-transcriptome shift is subtracted as baseline. What remains is panel-specific:

| Panel | inflamed gut | colorectal cancer |
| --- | --- | --- |
| CosMx IO | **+16.6** | +8.9 |
| Xenium Human IO | +8.1 | +5.4 |
| **Foli-seq mPS3** | **+6.3** | **+8.9** |
| **Foli-seq hPS2** | **+5.7** | **+7.0** |
| CosMx 6K / Xenium 5K | +0.4 / 0.0 | −0.2 / +0.5 |
| **Xenium Human Colon** | **−3.2** | +5.9 |

The dedicated commercial colon panel is the **worst** panel in the set for inflamed gut: its genes
become *less* detectable there than genes in general do. That is consistent with its fingerprint —
it is built on cell-identity markers, and inflammation disrupts the identity programme. Foli-seq,
built on cytokine signalling, moves the other way.

Both rise in cancer, so this is specific to inflammation rather than to disease generally.

If Foli-seq's purpose is to read inflamed gut from stool, this is the most direct evidence in the
project that its gene choice is right and that the nearest commercial alternative would be wrong
for the job. It uses expression but no annotations, no classifier and no cell-type labels, so none
of the meeting's objections to reference-based metrics apply.

---

## 5 Dec — the size-matched null is complete, and it reorders everything

Random baselines on `GUT_HEALTHY_EPI` now span **70, 110, 130, 330, 535, 1000, 3200, 4700** genes.
Every panel finally has a null within 2x of its own measured size. `scripts/33_size_matched_null.py`
computes the comparison, and takes the measured gene count from the expression matrix rather than
parsing it out of run logs — an earlier version parsed the logs and picked up lines belonging to
other references, which assigned several panels the wrong null.

| Panel | genes | accuracy | vs random-535 | **vs size-matched null** |
| --- | --- | --- | --- | --- |
| **Foli-seq hPS2** | 503 | 85.2% | +22.0 | **+22.0** |
| **Foli-seq mPS3** | 492 | 78.2% | +15.0 | **+15.0** |
| CosMx Mouse UCC | 959 | 80.6% | +17.3 | +12.2 |
| CosMx Human UCC | 1,022 | 80.0% | +16.7 | +11.6 |
| MERSCOPE PanNeuro | 708 | 72.2% | +8.9 | +8.9 |
| GeoMx Canine | 1,863 | 77.1% | +13.9 | +8.8 |
| MERSCOPE Brain | 124 | 51.0% | −12.2 | +8.7 |
| CosMx Mouse Neuro | 969 | 76.4% | +13.1 | +8.0 |
| MERSCOPE Pan-Mouse | 779 | 76.1% | +12.8 | +7.8 |
| GeoMx CTA | 1,737 | 74.2% | +10.9 | +5.8 |
| CosMx Human 6K | 6,032 | 86.0% | +22.8 | **+5.0** |
| CosMx IO | 101 | 43.7% | −19.5 | +3.0 |
| Xenium Mouse 5K | 4,511 | 83.5% | +20.2 | **+2.5** |
| Xenium Human 5K | 4,639 | 82.9% | +19.7 | **+1.9** |

**Foli-seq hPS2 is first of fourteen.** Its 503 measured genes sit almost exactly at the 535-gene
null, so this is the one panel whose old number was already right — everything else moved around it.

**The large panels nearly vanish.** Xenium Human 5K beats a random set of its own size by **1.9
points**; Xenium Mouse 5K by 2.5; CosMx 6K by 5.0. At five thousand genes, curation adds almost
nothing over drawing five thousand genes at random from the transcriptome. The apparent advantage
of the large panels in every earlier version of this analysis was the fixed 535-gene null.

**Curation pays in the 500–1,000 gene range.** Every panel with a size-matched lift above 7 points
sits between 124 and 1,863 genes. That is a direct argument for the regime Foli-seq is designed in,
and it is the opposite of what the uncorrected numbers implied.

Two earlier statements are superseded:
- "CosMx IO is nine points above a fair null" — it is **+3.0**. The earlier figure used a measured
  count of 68 genes taken from the wrong reference's log lines; the true count here is 101.
- The 5K/6K rows previously marked "upper bounds using random-1000" are now final.

`v3_fig5h` regenerates with the MISMATCHED flags cleared on `GUT_HEALTHY_EPI`.

---

## 5 Dec — panel census: what 40-50 actually requires

Four more panels pulled from brukerspatialbiology.com, which is reachable from the workspace where
www.bruker.com is not:

| id | panel | targets | assay |
| --- | --- | --- | --- |
| `GEOMX_TCR` | GeoMx TCR Profiling Add-On | 155 | spatial |
| `NCOUNTER_H_CVD` | nCounter CVD Pathophysiology | 802 | bulk multiplexed |
| `NCOUNTER_M_CVD` | nCounter Mouse CVD Pathophysiology | 802 | bulk multiplexed |
| `NCOUNTER_M_AD` | nCounter Mouse AD Consortium | 773 | bulk multiplexed |

**Only one of the four is spatial.** The other three are nCounter — a bulk multiplexed assay, not
in-situ imaging. They share the constraint this project is about (genes chosen in advance, anything
left off never measured) but they are not spatial, so they are tagged and excluded by default
rather than quietly folded into the imaging comparison.

`panel_meta.csv` now carries two separate axes: `modality` (RNA / DNA / Protein — the analyte,
which is what that column already meant) and `assay_type` (spatial / bulk multiplexed / sequencing
panel). An earlier pass wrote spatial-vs-bulk into `modality` and collided the two concepts; fixed.

**Current state: 35 panels, of which 27 are spatial RNA — the actual comparison set.**

### The 40-50 target may not be reachable without changing what is being compared

Having now worked through the public catalogues, the supply of imaging-based spatial RNA panels is
genuinely small:

- **10x Xenium** — 9 pre-designed <500-gene panels plus 2 Prime 5K panels. All 11 are in.
- **NanoString / Bruker** — the CosMx and GeoMx RNA panel gene lists are public and essentially all
  in: IO, Human and Mouse UCC, Mouse Neuro, Human 6K, both WTx, CTA, Canine Cancer Atlas, the two
  WTAs, TCR add-on.
- **Vizgen MERSCOPE** — the pre-designed panel list sits behind a registration form
  (`info.vizgen.com/pre-design_panels_info`) and the design portal needs an account. The three
  MERSCOPE panels in the repo came from elsewhere. **This is the one remaining vendor with public
  panels not yet collected, and it needs an account.**

So reaching 40-50 means one of:

1. **Register for the Vizgen portal** — likely the largest single gain, and the only one that stays
   strictly within imaging-based spatial RNA. Needs Davud's details, so it is his call.
2. **Include nCounter and other bulk targeted panels** — easy, dozens available, but it changes the
   comparison from "spatial panel design" to "targeted panel design". Defensible if stated.
3. **Include protein panels** — GeoMx and CosMx both have several. Different analyte entirely.
4. **Mine published custom panels from papers** — slow, inconsistent formats, but they are real
   design decisions by real labs and arguably the most interesting comparison set.

**Worth putting to Yiming directly:** 27 spatial RNA panels may be the whole public universe. If
the 40-50 figure is about defending against "you missed modern panels", 27 with a documented census
of what exists answers that better than padding to 45 with bulk assays. If it is about statistical
power, then option 2 or 4 is needed and the scope change should be explicit.

---

## 6 Dec — one source of truth for which panels are in the comparison

Six scripts each carried their own hardcoded list of panels to exclude, and the lists had drifted.
`26_ceiling_analysis.py` named only the two CosMx whole-transcriptome panels and omitted the two
GeoMx WTAs and the AmpliSeq transcriptome, so three whole-transcriptome panels could have been
ranked as ordinary competitors. They were not — only because those three had never been run through
the classifier. That was luck, not correctness.

`common.panel_sets()` and `common.targeted_panels()` now derive membership from `panel_meta.csv`:

| set | n | what it is |
| --- | --- | --- |
| `targeted_spatial_rna` | **24** | the comparison set |
| `whole_transcriptome` | 5 | ceilings and denominators |
| `non_spatial` | 7 | nCounter, AmpliSeq |
| `non_rna` | 3 | DNA and protein panels |

Centralising it immediately exposed three bookkeeping errors that had been invisible:

1. **`COSMX_H_WTX` and `COSMX_M_WTX` had no metadata rows at all.** `23_add_cosmx_wtx.py` added the
   matrix columns and never added the meta rows, so every selector reading `panel_meta.csv` was
   blind to the two panels that define the ceiling. Added.
2. **`MER_H_IO` had a metadata row but no matrix column** — the vendor's gene-list file shipped
   empty. The row is kept, because it documents a panel that was sought and could not be obtained,
   but `assay_type` is now `unavailable` so it cannot be mistaken for an analysed panel.
3. `modality` and `assay_type` were conflated, as recorded above.

### The interface result across all 24 targeted panels

| Panel | genes | interface genes | % of budget |
| --- | --- | --- | --- |
| **Foli-seq hPS2** | 543 | 42 | **7.73** |
| **Foli-seq mPS3** | 535 | 29 | **5.42** |
| CosMx Mouse UCC | 985 | 29 | 2.94 |
| Xenium Human Colon | 322 | 9 | 2.80 |
| CosMx Human UCC | 1,108 | 28 | 2.53 |
| Xenium Mouse Atlassing | 368 | 9 | 2.45 |

**The Foli-seq panels rank first and second of twenty-four, at roughly double the next panel.**
With nine more panels in the comparison than when this was first computed — including the
dedicated colon panel — the conclusion is unchanged. 53 of 154 interface genes are still carried by
no targeted panel, including MUC3A, MUC13 and MUC17.

This is the strongest statement in the project that does not depend on a reference, a classifier or
a normalisation choice: it is gene counting.

### The expanded panel set weakened one claim and left the other intact

Both reference-agnostic metrics re-run over the 24 targeted spatial RNA panels. They moved in
opposite directions, which is what a larger comparison set is for.

**Interface budget — unchanged, and now much better supported.** Foli-seq hPS2 at 7.73% of its gene
budget and mPS3 at 5.42% are first and second of twenty-four, against 2.94% for the next panel.
Nine more panels than when this was first computed, including the dedicated Xenium Human Colon
panel at 2.80%, and the gap did not close.

**Breadth-vs-focus — weakened.** With 14 panels, the size-normalised focus residual on GO:BP put
mPS3 at +0.059 and hPS2 at +0.028 and looked like a Foli-seq signature. With 24 panels:

| Panel | size | focus residual |
| --- | --- | --- |
| MERSCOPE PanNeuro | 812 | +0.081 |
| **Foli-seq mPS3** | 535 | **+0.057** |
| Xenium Mouse Atlassing | 368 | +0.057 |
| Xenium Mouse Brain | 246 | +0.034 |
| Xenium Human Colon | 322 | +0.026 |
| **Foli-seq hPS2** | 543 | **+0.026** |

mPS3 is second and hPS2 is sixth. Tissue-specific panels are focused for their size **as a class** —
that is what "tissue-specific" means — so this metric separates specialised from pan-tissue panels
rather than saying anything particular about Foli-seq. It should be presented that way, not as a
Foli-seq result.

**A guard was needed.** `GEOMX_TCR` came out with a Gini of exactly 1.000, reading as maximally
focused. It is a 139-gene TCR/BCR add-on that reaches **4 of 7,392** GO:BP sets, because
variable-region genes (TRBV*, IGHV*) are barely annotated in GO. With 7,388 zeros and four small
values the Gini is degenerate, not informative. `30_pathway_coverage.py` now requires a panel to
cover at least 25 sets before a focus residual is reported.

---

## 6 Dec — panel expansion continued: Allen Brain Cell Atlas consortium panels

Option 4 from the census — panels designed by labs and consortia rather than sold by a vendor.
The Allen Brain Cell Atlas S3 bucket is reachable from the workspace and publishes a `gene.csv`
for each spatial dataset.

| id | panel | targets | mapped | species |
| --- | --- | --- | --- | --- |
| `ABC_ZHUANG_MERFISH_1` | Zhuang-ABCA-1 mouse brain MERFISH | 1,122 | 1,087 (97%) | Mouse |
| `ABC_MERFISH_MOUSE_WB` | ABC mouse whole-brain MERFISH | 550 | 488 (89%) | Mouse |
| `ABC_XENIUM_SEAAD_CAH` | SEA-AD human caudate Xenium | 464 | 464 (100%) | Human |
| `ABC_MERSCOPE_MACAQUE_BG` | HMBA macaque basal ganglia MERSCOPE | 300 | 299 (100%) | Macaque |
| `ABC_XENIUM_MARMOSET_BG` | HMBA marmoset basal ganglia Xenium | 300 | 297 (99%) | Marmoset |
| `ABC_XENIUM_MARMOSET_SUBCTX` | HMBA marmoset subcortex Xenium | 300 | 297 (99%) | Marmoset |
| `ABC_MERSCOPE_HUMAN_BG` | HMBA human basal ganglia MERSCOPE | 299 | 299 (100%) | Human |

**31 targeted spatial RNA panels**, and the species axis goes from three to five — macaque and
marmoset are new.

Three things recorded alongside them, because they limit what the panels can be used for:

1. **Every one is a brain panel.** They are useful as out-of-tissue contrast, which is what the
   tissue-effect analysis needs, but they cannot speak to gut content. A low interface score for a
   basal-ganglia panel is not a design criticism — it has no reason to carry mucins.
2. **Macaque and marmoset symbols are passed through, not orthology-mapped.** `common.to_human`
   handles human and mouse only. Primate orthologs are largely 1:1 with human HGNC symbols, so
   passthrough beats dropping the panels, but it is not real orthology. Flagged
   `symbol_mapping: passthrough` in `panel_meta.csv`.
3. **One file was transcript-level.** `ABC_XENIUM_MARMOSET_BG` has 541 rows for ~300 genes, the
   extra rows carrying no `molecular_type`. Counting rows as targets gave that panel a 55%
   "mapping rate" that was a wrong denominator rather than a mapping failure. Rows without a
   `molecular_type` are now dropped; it maps at 99%.

### Interface coverage across all 31

Unchanged at the top, and the new panels land exactly where they should:

| Panel | genes | interface genes | % of budget |
| --- | --- | --- | --- |
| **Foli-seq hPS2** | 543 | 42 | **7.73** |
| **Foli-seq mPS3** | 535 | 29 | **5.42** |
| CosMx Mouse UCC | 985 | 29 | 2.94 |
| Xenium Human Colon | 322 | 9 | 2.80 |
| ... | | | |
| Zhuang mouse brain MERFISH | 1,087 | 3 | 0.28 |
| ABC mouse whole-brain MERFISH | 488 | 1 | 0.20 |
| MERSCOPE Brain | 128 | 0 | 0.00 |

First and second of thirty-one. The brain panels at the bottom are a sanity check, not a finding.
53 of 154 interface genes remain on no targeted panel.
