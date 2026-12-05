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
