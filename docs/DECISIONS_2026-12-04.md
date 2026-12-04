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
