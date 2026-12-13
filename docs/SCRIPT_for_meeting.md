> **Superseded, 4 December 2026.** This meeting happened. Decisions, redirects and what they mean
> for the existing analysis are in `DECISIONS_2026-12-04.md`. Headline: single-cell
> reference-based metrics are deprioritised in favour of reference-agnostic ones, the 0.8
> redundancy threshold is settled with no sensitivity analysis needed, cell state is treated as
> cell type at finer granularity, and the panel collection grows to 40-50. Kept as a record of what
> was presented.

# Meeting script — final

**How to use this.** Lines in **bold** are meant to be said roughly as written. `[Square brackets]`
are stage directions. The tone throughout is a student showing work and asking to be corrected, not
a presenter defending results — so every section ends with something handed back to him. Let him
interrupt; the interruptions are the point.

**Running time** if nothing is cut: about 25 minutes. **If he only has 10**, do sections 1, 2, 3
and 5 — the two figures he actually asked for, the robustness correction, and the ceiling result.
Sections 10 and 11 (what was wrong, what you're confused about) are worth 2 minutes even in the
short version; cut 4, 6, 7, 8 before cutting those.

### Have open, in this order

Open them as tabs in this sequence so you are never hunting mid-sentence. Every figure now prints
its own numbers, so you can point rather than recite.

| # | Section | File |
| --- | --- | --- |
| 1 | §1 redundancy fix | `figures/v3/v3_fig4c_redundancy_normalised.png` |
| 2 | §2 the histogram | `figures/v3/v3_fig5h_accuracy_distribution_MM_SLN.png` |
| 3 | §3 robustness + the correction | `figures/v3/v3_fig7_reference_robustness.png` |
| 4 | §5 the ceiling — strongest result | `figures/v3/v3_fig10_ceiling_fraction.png` |
| 5 | §6 species vs tissue | `figures/v3/v3_fig8_species_vs_tissue.png` |
| 6 | §6 the control | `figures/v3/v3_fig9_celltype_count_control.png` |
| 7 | §8 the interface gap — the big ask | `results/v2/q11_interface_coverage.csv` |

**Second tier — open only if he asks.** `v3_fig11_complete_grid.png` (§7, the bookkeeping),
`v2_fig1_upset_vendors_foliseq.png` and `v2_fig2_epithelial_signature_coverage.png` (§8),
`v2_fig4_redundant_pairs.png` (the *old* redundancy figure — useful to show side by side with 4c if
he wants to see the inversion), `v2_fig6_celltype_identification.png` (what he saw last time).

**Also have ready, not open:** the repo itself (branch `v3-gut-references-and-distributions`),
`docs/BRIEF_for_Yiming.md` if he wants to read rather than listen, and
`results/v2/q7_reference_rank_correlation.csv` if he wants the robustness matrix as numbers.

**Second screen or printed:** this script, plus §11 (your confusions) and §12 (next steps) —
those two are the ones you will forget under pressure, and they are the ones that get you
direction.

---

## 0. Opening — 1 minute

**"Before I show anything — the way you framed this last time really helped, so I want to check I
got it right. You said there are three ingredients: the set of panels, the metrics, and the
single-cell reference. And the way I've been thinking about it since is that any one result is only
meaningful if you hold two of those fixed and vary the third. If you change two at once you can't
attribute anything."**

**"So that's how I organised everything. Most of what I did was varying the reference, because that
was the ingredient we only had one of — everything was running on mouse spleen and lymph node, which
is immune tissue, while every conclusion we were drawing was about gut epithelium."**

**"I've got seven references now and I went through all the figures. Two of them I think were
measuring the wrong thing, and I want to show you those first because if I'm wrong about them the
rest doesn't follow. Can I go in that order?"**

[Stop. Let him steer. If he wants a different order, take it — the sections are independent.]

---

## 1. fig4 → `v3_fig4c` — the one I think was broken — 3 minutes

[Put up `v3_fig4c_redundancy_normalised.png`]

**"This is the redundancy figure. The old fig4 plotted the raw number of gene pairs with correlation
above 0.8. I think that number can't be compared across panels, and here's my reasoning — tell me if
it's wrong."**

**"We don't pick the pairs. We test every possible pair inside a panel. So for n genes that's
n times n-minus-one over two. For mPS3 at 330 genes that's 54,285 pairs tested. For CosMx 6K at
4,686 genes it's 10.9 million — two hundred times more chances to turn up a correlated pair."**

**"So even if redundancy were equally common in both panels, the big one would show far more flagged
pairs just from having more opportunities. The count grows as n squared. I think the old figure was
ranking panels by length."**

**"What I plotted instead is the top row — the percentage of a panel's genes that have a redundant
partner at all. Lower is better. That's actually Spapros' own definition, and it turned out it was
already being computed and saved in `q3_redundancy_summary.csv`; it just wasn't the thing being
drawn. The bottom row is pairs per thousand possible pairs, as a second normalisation."**

**"And the ordering inverts. CosMx 6K has 31 flagged pairs, the most of any panel — but only 0.47
percent of its genes are redundant, which makes it one of the cleanest. Foli-seq hPS2 is 0.57
percent, also clean. mPS3 is 2.12 percent, which is the worst of the large panels."**

**"So the conclusion flips: if the question is whether a panel wastes probe slots on duplicated
information, the old figure was answering it backwards."**

[Hand it back:]

**"The thing I'm not sure about is the 0.8 threshold. It's Spapros' default and I kept it, but I
don't know whether it's right for our purpose. Two genes at r = 0.75 aren't carrying independent
information either. Is 0.8 the number you'd want, or should that be a sensitivity analysis?"**

[If he asks why the human PBMC column looks so different:]

**"CosMx IO is the outlier there — 18 percent of its genes have a redundant partner on PBMC. It's
104 immuno-oncology genes tested on blood immune cells, so a lot of them are co-expressed markers of
the same thing. I read that as the panel being tightly focused rather than badly designed."**

---

## 2. fig5 → `v3_fig5h` — the histogram you asked for — 3 minutes

[Put up `v3_fig5h_accuracy_distribution_MM_SLN.png`]

**"This is the histogram. Each small panel is one gene panel. X-axis is per-cell-type accuracy,
y-axis is how many cell types land in each bin. Grey behind is random gene sets of the same size,
for scale. The dashed line is the mean — that single number is all the old fig5 showed."**

**"My reason for thinking a distribution is better: a mean can't distinguish two completely
different panels. One that's a flat 70 percent on every cell type, and one that's 85 percent on most
and 50 on the rest, give you the same mean and mean totally different things for design."**

**"And the second case is what we actually have. hPS2 on mouse immune is bimodal — one cluster of
cell types around 55 percent, another around 85. The 70 percent was averaging two different
behaviours. I think that's more useful because it's actionable: you can name the cell types in the
left cluster and add markers for them. You can't do anything with a mean."**

**"I also think this is what you meant about shifts left and right. The grey distribution is the
null — what you'd get from the same number of genes picked at random. The panel's distribution sits
to the right of it by however much the curation bought. So the shift is the result, and the grey is
what makes it readable."**

[If he asks whether it's bimodal everywhere — it isn't, and this is worth volunteering:]

**"No, and the exception is informative. hPS2 has 38 percent of cell types below 60 on mouse immune,
but 0 percent on human gut epithelium — the figure prints that number on every subplot. So
a lot of that bimodality was a human panel being run on mouse immune tissue, not a property of the
panel. Which is sort of the whole argument for adding references."**


---

## 3. The references, and `v3_fig7` — 4 minutes

**"So the references. I added five. Three human gut from the CELLxGENE Census — the Gut Cell Atlas
for healthy, a metaplasia and inflammatory disease dataset, and a colorectal cancer one. 72, 54 and
45 annotated cell types."**

**"Three rather than one because I didn't want a result that only holds in healthy tissue, and
because you said panel designers prioritise different things — some design for cell typing, some for
disease state — so having healthy, inflamed and malignant seemed like the minimum."**

**"Then two more for a reason I'll come to: Haber 2017, mouse small intestinal epithelium, and a
version of the Gut Cell Atlas cut down to just its epithelial compartment so it matches Haber."**

[Put up `v3_fig7_reference_robustness.png`]

**"This is the test of whether any of the comparison survives changing the reference. Panels and
metrics held fixed, reference varied — your three ingredients, the third one moving."**

**"Panel (a) is the spread of per-cell-type accuracies on each reference. Everything shifts left as
references get harder, which is expected — more cell types is a harder classification problem.
Panel (b) is each panel's mean, one line per reference. Panel (c) is the rank correlation between
every pair of references."**

**"I need to flag something here, because I got this wrong the first time and I'd rather say it than
have you find it."**

**"When I first made this figure I only had four references — mouse immune, plus healthy, inflamed
and cancer human gut. The correlations came out 0.92 to 0.97 and I wrote down 'panel ordering is
robust to the choice of reference.'"**

**"But three of those four are whole-tissue human gut. They share species, tissue and compartment.
They're basically replicates of each other, so them agreeing was never a test of anything. I'd built
a robustness check out of four things that were nearly the same thing."**

**"With all seven references in, the range is 0.48 to 0.97, median 0.83. And it's structured — look
at the matrix. The three whole-tissue gut references agree at 0.92 to 0.97. The two epithelium-only
references agree at 0.90. But human gut epithelium against human blood is 0.48, which is the lowest
cell in there."**

**"So the honest claim is narrower than what I had: panel ranking is stable within a tissue
compartment and does not transfer across compartments."**

**"Which I actually think is the more useful result, because it's the argument for the whole design.
Foli-seq reads shed epithelium. If ranking doesn't transfer across compartments, then ranking panels
on blood or on whole tissue wouldn't tell us anything about how they'd behave on exfoliome. That's
the reason the epithelium-only reference had to exist."**

[Hand it back:]

**"Is that the right reading? I'm treating the 0.48 as meaningful signal — that gut epithelium and
blood genuinely order panels differently — but it could also just be that nine panels is too few
points for a rank correlation to be stable. I don't know how to tell those apart."**

---

## 4. Panel-size normalisation and lift — 2 minutes

**"On normalising for size, since that was the other thing you asked for."**

**"I need to correct something here, because I found it this morning while checking the figures
against the numbers I was quoting, and it changes one of my conclusions."**

**"What I intended was: score every panel against a random gene set of the same size — drawn
without replacement from the genes that reference actually measured, three draws averaged — on the
same reference, and report the difference. Same reference controls for difficulty, same gene count
controls for budget, and what's left is what the curation bought. That's what I've been calling
lift."**

**"What the code actually does is subtract a fixed 535-gene random baseline from every panel,
whatever its size. My own comment in the file says 'size-matched random' and the figure axis says
it too. It isn't. Foli-seq mPS3 and hPS2 are 535 and 543 genes, so for them it happens to be exactly
right — and those were the panels I was focused on, which is how I missed it."**

**"For everything else it's wrong in a direction that depends on size. A 68-gene panel was being
asked to beat 535 random genes, which is too hard. A 5,000-gene panel only had to beat the same 535,
which is too easy."**

**"And the baselines confirm the references really do differ in difficulty — random 535 genes get
58 percent on mouse immune, 52 on mouse gut epithelium, 48 on the 72-type human gut. So the floor
moves a lot, which is exactly why raw accuracy couldn't be compared."**

**"One thing I should say about where the random genes come from. The first time I ran this I drew
them from the union of all the commercial panel genes, and I got a result saying the 5K and 6K
panels were no better than random. Then I realised CosMx 6K is 64 percent of that union — it was
competing against itself. I threw that result out. Everything now draws randoms from the full set of
genes the reference measured."**

[If he asks whether lift is enough:]

**"I don't think it fully is, and I measured why. Lift correlates +0.78 with the number of cell
types in the reference — a harder problem leaves more headroom for curation to fill, so lift partly
tracks difficulty rather than panel quality. That's why there's a control, and it's also why I'd
rather use the ceiling measure where a ceiling exists. I'll come to both."**

---

## 5. `v3_fig10` — the ceiling — 4 minutes

[Put up `v3_fig10_ceiling_fraction.png`. This is the strongest result. Go slowly.]

### The question the figure answers

**"The question here is simple: how much of what a panel could possibly measure does it actually
measure?"**

**"You gave me the CosMx whole-transcriptome lists — 18,692 genes human, 17,491 mouse. Those aren't
competitors, because every other panel is a subset of them. They're the ceiling. They measure
everything the platform can, so whatever accuracy they get is the best any panel on that platform
could ever reach."**

### The three numbers

**"So on human gut epithelium I have three numbers, and they're printed at the top of the figure."**

**"543 random genes get 63.2 percent. That's the floor — what you get with no thought at all."**

**"The whole transcriptome gets 87.5 percent. That's the ceiling."**

**"So the entire value of choosing genes carefully, on this reference, is 24 points. Everything a
panel designer can do lives in that gap."**

### The result

**"Foli-seq hPS2 gets 85.2 percent. That's 90 percent of the gap, closed with 543 genes."**

**"And here's the comparison I didn't expect. Xenium Human 5K gets 82.9. Xenium Mouse 5K gets 83.5.
hPS2 beats both of them — in raw accuracy, not per gene — with about a seventh of the content."**

**"Only CosMx 6K is ahead, at 86.0, and that's 0.8 points for twelve times the genes."**

**"I've checked that twice because it surprised me."**

### The negative bars

**"Two panels go negative. CosMx IO at minus 80, MERSCOPE Brain at minus 50. I need to correct what
I'd said about those."**

**"I had been saying they score below random. That's wrong. They score below the 535-gene random
set, which is the only null the code had."**

**"CosMx IO only contributes 68 genes on this reference. So it was being asked to beat 535 random
genes. I ran the proper comparison this morning: 70 random genes get 34.3 percent, CosMx IO gets
43.7. It's nine points above a fair null, not twenty below. MERSCOPE Brain is the same story — 110
genes, random-110 gets 40.7, the panel gets 51.0."**

**"So the retraction is: they aren't worse than random. They're small panels aimed at other tissues,
and they carry much less information than a big panel does, which is exactly what 68 and 110 genes
should give you."**

### What still holds

**"The tissue effect is still there, just stated differently. CosMx IO gets 71.5 percent on human
immune tissue and 43.7 on gut epithelium. Same panel, same classifier, different tissue. That's a
real 28-point drop."**

**"And one more thing on the figure. Compare the green bars to the blue ones. Green is human
epithelium, blue is mouse. hPS2 is at 90 percent of ceiling on human and 48 on mouse. mPS3 goes the
other way, 62 on human and 67 on mouse. Each Foli-seq panel does better on the species it was built
for."**

[Hand it back:]

**"The thing that worries me about this measure: the ceiling is a single run with no error bar, and
every number on this figure is divided by it. If the ceiling moved two points, everything moves. Is
that worth running seeds on, or am I over-thinking it?"**

---

## 6. `v3_fig8` and `v3_fig9` — the decomposition, and the control that nearly killed it — 4 minutes

[Put up `v3_fig8_species_vs_tissue.png`]

**"This one started as a mistake I made and then had to repair three times, so let me go through it
in that order, because I think the repairs are the interesting part."**

**"The original finding was: panels built for other tissues lose power on gut epithelium, and the
Foli-seq panels don't. That seemed clean until I noticed that all my immune references were mouse
and all my gut references were human. So 'tissue effect' and 'species effect' were completely
confounded — any difference could be either."**

**"That's why I added Haber: mouse gut. It fills the empty cell and makes a two-by-two grid, species
by compartment. With the grid full, each effect gets estimated twice — once with species held fixed,
once with compartment held fixed."**

**"Then I noticed the second problem. Haber is epithelium only, and the human gut references are
whole tissue. So now compartment was confounded with species. That's why I built the
epithelium-only version of the Gut Cell Atlas — so both sides of the species comparison are the
same compartment."**

**"Panel (b) is the payoff. Each point is one panel, with its two independent estimates of the same
effect on the two axes. If an effect is real, the two estimates should agree and the points should
sit on the diagonal."**

**"Tissue: r = +0.97, sign agrees for 7 of 9 panels. That replicates."**

**"Species: r = minus 0.29, sign agrees 5 of 9 — which is chance. So I can say the Foli-seq panels
are species-matched, because they clearly are, but I can't say species-matching is a general
property of panels. The data doesn't support that and I want to be careful not to claim it."**

[Put up `v3_fig9_celltype_count_control.png`]

**"And then the third problem, which I think is the one most likely to be a real hole."**

**"Lift correlates +0.78 with the number of cell types in a reference. My tissue comparison goes
from a 26-type reference to a 15-type reference. So the comparison also reduces cell-type count —
and the artifact would push in the same direction as the effect I was claiming. I couldn't tell them
apart."**

**"So I ran the control: took the mouse immune reference, cut it to a random 15 of its 26 cell types
to match Haber's count, three independent draws, re-ran everything."**

**"Direction survived for all nine panels. Total magnitude shrank 23 percent. And both Foli-seq
panels moved to at or above zero rather than clearly positive."**

**"So the effect is real but smaller than I first reported, and I've been quoting the controlled
number since. I wanted to flag that the first version of this was overstated."**

---

## 7. `v3_fig11` — the completed grid — 1 minute

[Put up `v3_fig11_complete_grid.png`]

**"This is just the bookkeeping figure — every panel against all four cells of the grid, with error
bars where I ran multiple seeds. The only thing to point at is that there are no empty cells any
more. Mouse immune, human immune, mouse gut epithelium, human gut epithelium, all populated, so
every comparison has its control."**

**"Error bars are five seeds on three of the references. The other four are single runs and I've
marked them as such — that's an honest gap, not a finished state."**

---

## 8. The gene-counting figures — v2 fig1, 2, 3 and the interface analysis — 4 minutes

**"These are the oldest figures and I want to come back to them, because I think they're actually
the most certain things in the repo. No classifier, no reference, no normalisation — just counting
which genes are on which lists. Nothing in them can be undone by a modelling choice."**

[Put up `v2_fig1_upset_vendors_foliseq.png`]

**"Fig1 is vendor agreement. The bars are exclusive intersections — genes on exactly that
combination of panels and nothing else. The two to look at are the 147, which is Foli-seq genes that
are also on all four vendors, and the 83, which is Foli-seq genes on no vendor panel at all."**

**"I should say: the headline numbers I've quoted elsewhere — 10,311 genes on at least one vendor
panel, 333 on all four — aren't readable off this plot. They're in `q1_summary.json`. The plot shows
exclusive intersections, so 333 is actually two bars added together. I had been quoting them as if
they were on the figure and they aren't."**

**"Fig2 and fig3 are the same idea against published cell-type signatures — how many genes from the
Busslinger duodenum signatures and the Gao colon signatures each panel carries. The thing that
stands out is Paneth cells: hPS2 has 10 of 15 including DEFA5 and DEFA6, CosMx IO has zero. It's a
clean demonstration that the Foli-seq panels are genuinely epithelium-shaped."**

[Open `results/v2/q11_interface_coverage.csv`]

**"And this is the analysis I'd most like you to push back on, because I made up the gene set
myself."**

**"The reasoning: every other result says what commercial panels are bad at. None of them say what's
missing by name, and 'missing by name' is the only form a panel designer can act on. So I defined a
set of 154 genes as host-microbiome interface biology — the machinery that makes the gut lining a
barrier. Seven categories: antimicrobial peptides, mucins, pattern-recognition receptors, tight
junctions, IgA transport, trefoil and goblet, Paneth and secretory."**

**"I scored coverage against the CosMx whole-transcriptome panel as the denominator, not against an
abstract genome. The reason is that if a gene is absent from every panel, I wanted that to mean the
vendors chose not to include it — not that no imaging platform can measure it. Using WTx means every
gene in the comparison is one they could have included."**

**"Three results. Foli-seq spends 5.4 to 7.7 percent of its gene budget on interface biology;
commercial panels spend 0.4 to 2.9. Fifty-five of the 154 are on no targeted panel at all, including
MUC3A, MUC12, MUC13 and MUC17, which are the brush-border mucins. And hPS2 carries one of 34 tight
junction genes — mPS3 has four, Xenium Mouse 5K has twenty."**

**"That last one surprised me enough that I checked it three times. If barrier integrity is
something Foli-seq would want to report on, one tight junction gene seems like a gap."**

[Hand it back — this is the single most important ask of the meeting:]

**"But the 154-gene list is mine. I built it from gene-family prefixes and what I could read about
barrier biology, and I don't have the background to know whether it's the right set. Is there a
curated set you'd rather I used, or categories I've got wrong or missed? Because every number in
this analysis depends on that list being sensible."**


---

## 9. What the classifier is actually doing — 2 minutes

[Only if he asks, or if you sense he wants the mechanics. But be ready — this is the thing you were
least sure of, and he may test it.]

**"Just so I'm not hand-waving about the metric. For each panel and each reference, we take the
reference — say the epithelial Gut Cell Atlas, 2,470 cells by 16,128 genes — and delete every gene
column except the ones on that panel. For hPS2 that keeps 543 and drops 15,585. Then XGBoost tries
to recover the cell-type labels from what's left, five-fold cross-validated, and we normalise the
confusion matrix per true cell type so the diagonal is per-cell-type accuracy."**

**"The genes being deleted are everything that reference measured — not the union of the panels. I
had that wrong at one point and it mattered, because it was what made the random baselines
meaningless."**

**"And I want to be clear this isn't proposing Foli-seq do cell typing. We already know the labels.
It's a way of asking whether the information that distinguishes those cell types is present in the
panel's genes at all — because if it isn't measured, nothing downstream recovers it."**

**"The labels are always the original study's annotations. We never generate them."**

[If he asks whether the classifier is new since last time:]

**"It isn't — the XGBoost evaluation was already in what I showed you before, as fig5 and fig6, on
mouse immune. What's new is that it now runs across all seven references, keeps the standard
deviation, and has random and whole-transcriptome baselines to compare against."**

---

## 9b. The mechanics, if he asks — 2 minutes

[Have these ready. He is a methods person and these are the questions that decide whether he
believes the rest. Say only the ones he asks for.]

**How the random panels are drawn.** *"For each reference, I take the gene names that reference
actually measured — after ortholog mapping, so for Haber that's 12,090 human symbols — and draw
without replacement with a fixed seed. Three independent draws at each size, and I average the three.
The sizes now run 70, 110, 130, 330, 535, 1,000, 3,200, 4,700, so every panel has a null within
reach of its own gene count. Critically the draw is from the full measured transcriptome, not from
the union of commercial panel genes — that was my first mistake, because CosMx 6K is 64 percent of
that union and was effectively competing against itself."*

**Which cells go into the classifier.** *"Up to 200 cells per annotated cell type, and any cell type
with fewer than 40 cells is dropped. So on the epithelial Gut Cell Atlas it's 2,070 of the 2,470
cells, across 12 types. The cap is there so a type with 8,000 cells doesn't drown one with 60 —
without it the classifier would score well by learning to always guess the common type."*

**The classifier itself.** *"XGBoost, gradient-boosted trees, through Spapros' wrapper. Five-fold
cross-validation: train on four fifths, predict the held-out fifth, rotate. The confusion matrix is
normalised per true cell type, so the diagonal is recall per cell type — what fraction of the real B
cells were called B cells. I average the diagonal across cell types, which weights a rare type the
same as a common one. The spread across folds and seeds is the error bar."*

**Normalisation.** *"Counts per cell scaled to 10,000 then log-transformed, which is the standard
single-cell normalisation. The correlations for the redundancy metric are Pearson on those
log-normalised values, and the threshold for calling a pair redundant is absolute r of 0.8 —
Spapros' default, which I kept and am not sure about."*

**Ortholog mapping.** *"Mouse references and mouse panels get mapped to human symbols through the
repo's existing `to_human`, which goes through msigdbr and babelgene. Haber measures 13,487 mouse
genes and 12,090 survive the mapping. I audited the many-to-one collapses separately — that's
`24_ortholog_collapse_audit.py` — because a collapse silently merges two genes into one column."*

**Seeds.** *"Five seeds on mouse immune, mouse gut epithelium and human gut epithelium. The other
four references are single runs and I've labelled them as such on the figures. The whole-
transcriptome ceiling is also a single run, which bothers me because the ceiling fraction divides
by it."*

---

## 10. Things I got wrong — 2 minutes

[Do not skip this. Say it as a list, briskly, without apologising.]

**"Five things I got wrong and caught, so you know what's been through revision:"**

**"One. I reported the 5K and 6K panels were no better than random. The random sets were drawn from
the union of commercial panel genes, and CosMx 6K is 64 percent of that pool — it was competing
against itself. Retracted, and all baselines now come from the reference's full transcriptome."**

**"Two. I said panel ordering was robust across references at 0.92 to 0.97. That was computed on
four references, three of which were the same tissue and compartment. With all seven it's 0.48 to
0.97 and the claim is narrower."**

**"Three. The tissue effect was overstated by 23 percent before I controlled for cell-type count."**

**"Four, and this is the one I'd most want you to check me on. Lift is not size-matched. The code
subtracts a fixed 535-gene random baseline from every panel regardless of its size, even though the
comment and the axis label both say size-matched. It's exact for the two Foli-seq panels at 535 and
543 genes, too harsh on anything smaller, too generous on anything larger. The practical
consequence is that 'CosMx IO and MERSCOPE Brain score below random' is retracted — against a
size-matched null they're both about ten points above it."**

**"It's the same mistake I made with the first random baseline, which I'd drawn from the union of
panel genes. Both times the null was wrong rather than the measurement. I'm now suspicious of every
baseline in here on principle."**

**"Five. I found two bugs in the existing code that I should mention. `12_spapros_eval.py` caches
results under a filename with no reference in it, so running a second reference through it would
silently reload the first one's numbers. And it takes the first element of the Spapros classifier
output and discards the second, which is the standard deviation matrix — that's why nothing in the
repo had error bars. Both are fixed in the new script, but anything from the old one should be
treated as single-reference and un-errored."**

---

## 11. What I'm confused about — 2 minutes

[Say these as actual questions. They are, and he'll be more use to you if he can see where the
floor is.]

**"A few things I don't understand and would rather ask than guess at:"**

**"First, and this is the big one — what does Foli-seq actually need to report? I've built
everything around cell-type identification because that's what the Spapros framework measures and
it was the metric that already existed. But if what matters clinically is cell state — inflamed
versus not, treatment response — then cell-type accuracy might be the wrong target entirely and a
lot of this would need rethinking. I don't know which it is."**

**"Second, what gene budget are we designing against? Everything changes depending on whether the
answer is 300, 1,000 or 5,000. Right now I'm comparing panels at whatever size they happen to be."**

**"Third, is mouse or human the primary target? The species result says the panels behave
differently, so which one we optimise for isn't a detail."**

**"Fourth — and this is more of a methods worry — I can show that a panel carries the information to
separate cell types in a well-behaved single-cell reference. I don't know how much that tells us
about stool, where the cells are shed, partly degraded, and mixed with everything else. Is there a
way to check that, or is it just a limitation we state?"**

**"Fifth, you mentioned something about distributions shifting left or right. I think what I built
in fig5h is what you meant — the panel's distribution against the random null — but I'd rather check
than assume."**

---

## 12. What I'd do next — 1 minute

**"Three things I could do next, and I'd rather you pick than me guess:"**

**"One, finish the runs. Five of the larger panels still haven't run against the three whole-tissue
gut references, and four of the seven references have no error bars. That's filling in, not new
work."**

**"Two, the Foli-seq design lineage. The paper reports five panels — mPS1, mPS2, mPS3, hPS1, hPS2 —
and I've only analysed the two current ones. Running mPS1 through mPS3 would measure whether each
revision actually bought accuracy and on which cell types. That seems like it might be directly
useful for designing the next one, and it's one command."**

**"Three, expanding toward the forty panels you mentioned. I've got sixteen. I don't have lists for
most of the rest — do you have them, or should I be pulling them from vendor sites?"**

### The CellGemma question — ask this only if there is time and he seems open

[This is yours, not his. Raise it as a question, not a proposal, and lead with the condition that
makes it relevant. If he has already said Foli-seq reports cell TYPE, drop it entirely — it only
matters if the answer was state.]

**"One thing I wanted to ask about, and it depends entirely on your answer to the cell-type versus
cell-state question."**

**"Google DeepMind put out a model called CellGemma on Monday. It's open weights, Apache 2.0, built
on Gemma 4, about four billion parameters, trained on 564 million cell states. What it does is
predict how a cell's gene expression changes after a perturbation — a drug, a cytokine, a CRISPR
knockout. It runs on one workstation GPU."**

**"The reason I'm raising it: every metric I've built measures whether a panel can tell cell types
apart. If what Foli-seq actually needs to report is state — inflamed versus not, responding to
treatment versus not — then cell-type accuracy is the wrong target, and I don't currently have a
metric for the right one."**

**"CellGemma could in principle give me one. Simulate a perturbation response, then ask which
panel's genes capture that response. That would be a panel metric aimed at state rather than
identity."**

[Then give the objections yourself, before he does:]

**"Three reasons I haven't started. First, it's trained mostly on cell lines and tumour data, not
gut epithelium, and definitely not on cells shed into stool — so I don't know that its predictions
transfer to our setting. Second, scoring panels against a model's predictions measures agreement
with the model, not with biology, which feels circular in a way I can't fully talk myself out of.
Third, it came out three days ago and nobody outside Google has checked it."**

**"So I'm not proposing it. I'm asking whether it's worth a week to find out, or whether that week
should go into finishing the runs that are already half done."**

---

**"And honestly, I think I've gone further than you asked in some places — the species decomposition
and the cell-type control weren't in the brief, they came out of trying to not be wrong about the
tissue result. If that's past what's useful, tell me and I'll stop there."**

---

## Why there is a v2 and a v3

[Worth knowing in case he asks, and worth saying in the opening if the repo layout comes up.]

**v2 is what you showed him last time.** It is everything on `main` at commit `cc69e10`, dated
8 November: the UpSet plot, signature coverage, the raw redundancy counts, and the XGBoost
evaluation on mouse spleen and lymph node. One reference, no error bars, no random baselines beyond
RANDOM_535.

**v3 is this iteration.** It lives on the branch `v3-gut-references-and-distributions`, starting
21 November, and it is what came out of his three asks — different single-cell references, fig5 as a
histogram, normalise for panel size.

The split is kept rather than overwritten for two reasons. First, v2 is the published state of the
analysis and he has seen it, so replacing those files in place would make it impossible to say what
changed. Second, three v3 figures exist specifically to correct a v2 figure — fig4c corrects fig4,
fig5h corrects fig5 — and the correction only means something if the original is still there to put
beside it.

**Say it as:** *"v2 is what I showed you in November, unchanged. v3 is everything since. I kept them
separate so you can see what moved rather than having to take my word for it."*

---

## Quick-reference: every figure in one line each

| Figure | What it shows | Status |
| --- | --- | --- |
| `v2_fig1` UpSet | Vendor agreement; 147 Foli-seq genes on all four vendors, 83 on none | Current |
| `v2_fig2` | Epithelial signature coverage per panel (Busslinger, Gao) | Current |
| `v2_fig3` | Immune marker coverage per panel | Current |
| `v2_fig4` | Raw count of redundant pairs | **Superseded — ranks by size** |
| `v2_fig5` | Mean accuracy per panel, mouse immune | Superseded by fig5h |
| `v2_fig6` | Per-cell-type accuracy heatmap, mouse immune | Current, single reference |
| `v3_fig4c` | % of genes with a redundant partner + pairs per 1,000 | Replaces fig4 |
| `v3_fig5h` | Distribution of per-cell-type accuracy vs random null | Replaces fig5 |
| `v3_fig7` | Rank correlation across 7 references; 0.48–0.97 | Corrected 4 Dec |
| `v3_fig8` | Species × compartment grid, each effect estimated twice | Current |
| `v3_fig9` | Cell-type-count control on the tissue effect | Current |
| `v3_fig10` | Ceiling fraction against CosMx WTx | Strongest result |
| `v3_fig11` | Completed grid, all four cells, error bars where available | Current |
