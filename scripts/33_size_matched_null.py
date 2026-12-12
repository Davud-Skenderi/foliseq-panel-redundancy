"""Score every panel against a random gene set of its OWN size, not a fixed one.

Until 4 Dec every lift in this project subtracted RANDOM_535 from every panel regardless of size,
while the code comments and figure axes called it "size-matched". It is size-matched only near 535
genes, which is where the two Foli-seq panels happen to sit. That is why the error survived so long.

Random baselines now span 70 to 4700 genes on GUT_HEALTHY_EPI, so a genuine size-matched null
exists for every panel there.

GUT_HEALTHY (72 cell types) is the better-powered reference -- six times the classes, so the same
accuracy difference carries a much smaller standard error. Its nulls run 70 to 1000, which covers
every panel that has been scored on it; the 3200 and 4700 draws needed for the 5K/6K panels do not
finish inside this environment's process ceiling, so those five panels are absent from this table
on this reference rather than being compared against a mismatched null. The random-1000 entry
rests on one draw, not three. Draw-to-draw SD at that size is 3.4 points on GUT_HEALTHY_EPI, so a
one-draw null carries about +/-3.4 rather than the +/-2.0 a three-draw mean would; null_sd and
null_draws are columns in the output so that uncertainty travels with the number.

The gene count that matters is the MEASURED one -- how many of a panel's genes the reference
actually quantified -- not the nominal panel size. An earlier version of this table read those
counts out of the run logs and picked up lines belonging to other references, which assigned
several panels the wrong null. They are computed here from the expression matrix instead, which
cannot drift.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import glob, re
import numpy as np, pandas as pd, scanpy as sc

O, E, D = PROJ + "results/v2/", PROJ + "external/expr/", PROJ + "data/"
REFS = {"GUT_HEALTHY_EPI": "gut_healthy_epi.h5ad",   # full size spread, 70-4700, 12 cell types
        "GUT_HEALTHY": "gut_healthy.h5ad"}           # 72 cell types; nulls 70-1000 only (see note)
WTX = ("COSMX_H_WTX", "COSMX_M_WTX", "GEOMX_H_WTA", "GEOMX_M_WTA", "AMPLI_H_TX")


def _borrow_sd(sd_by_size, ref, size):
    """SD of the random null at `size`, taken from another reference when this one has one draw.

    A single draw gives a mean but no spread. Rather than printing a lift with no uncertainty, use
    the SD measured at the same gene count on whichever other reference has repeat draws. The two
    references differ in difficulty, so this is an approximation -- null_sd_source records when it
    was used.
    """
    for other, sds in sd_by_size.items():
        if other != ref and size in sds and sds[size] == sds[size]:
            return sds[size]
    return float("nan")


def main():
    sd_by_size = {}
    M = pd.read_csv(D + "gene_by_panel.csv", index_col=0)
    out_lines = []
    for ref, fn in REFS.items():
        a = sc.read_h5ad(E + fn)
        measured = set(a.var_names.astype(str))

        acc, rand = {}, {}
        for f in glob.glob(O + f"q4_confusion_{ref}__*.csv"):
            if "_sd" in f:
                continue
            p = re.search(r"__(.+)\.csv", os.path.basename(f)).group(1)
            v = float(np.mean(np.diag(pd.read_csv(f, index_col=0).values)) * 100)
            m = re.match(r"RANDOM_(\d+)_\d+", p)
            if m:
                rand.setdefault(int(m.group(1)), []).append(v)
            else:
                acc[p] = v
        rand_n = {k: len(v) for k, v in rand.items()}
        # SD across draws; with a single draw there is no estimate from this reference, so fall
        # back to the SD measured at the same size on the sister reference (set below).
        rand_sd = {k: (float(np.std(v, ddof=1)) if len(v) > 1 else float("nan"))
                   for k, v in rand.items()}
        rand = {k: float(np.mean(v)) for k, v in sorted(rand.items())}
        if not rand:
            continue
        sd_by_size[ref] = rand_sd

        rows = []
        for p, v in acc.items():
            if p.startswith(WTX):
                continue
            n = len(set(M.index[M[p] == 1]) & measured)
            if n < 10:
                continue
            k = min(rand, key=lambda x: abs(x - n))
            rows.append(dict(panel_id=p, reference=ref, genes_measured=n, accuracy=round(v, 1),
                             lift_vs_random535=round(v - rand[535], 1),
                             matched_null_size=k, matched_null_acc=round(rand[k], 1),
                             lift_vs_matched=round(v - rand[k], 1),
                             null_draws=rand_n[k],
                             null_sd=(round(rand_sd[k], 2) if rand_n[k] > 1 else
                                      round(_borrow_sd(sd_by_size, ref, k), 2)),
                             null_sd_source=("own" if rand_n[k] > 1 else "sister_reference"),
                             null_within_2x=bool(k >= n / 2 and k <= n * 2)))
        R = pd.DataFrame(rows).sort_values("lift_vs_matched", ascending=False)
        R.to_csv(O + f"q15_size_matched_{ref}.csv", index=False)

        out_lines.append(f"=== {ref} ({a.n_vars:,} genes measured) ===")
        out_lines.append("  random null by size: " + "  ".join(f"n={k}:{v:.1f}%" for k, v in rand.items()))
        out_lines.append(f"  {'panel':18s} {'genes':>6s} {'acc':>7s} {'vs r535':>9s} "
                         f"{'matched null':>20s} {'vs matched':>11s}")
        for _, r in R.iterrows():
            flag = "" if r.null_within_2x else "   [nearest available]"
            if r.null_draws == 1:
                flag += f"   [null = 1 draw, +/-{r.null_sd:.1f}]"
            out_lines.append(f"  {r.panel_id:18s} {r.genes_measured:6d} {r.accuracy:6.1f}% "
                             f"{r.lift_vs_random535:+8.1f} "
                             f"{f'random-{r.matched_null_size} ({r.matched_null_acc:.1f}%)':>20s} "
                             f"{r.lift_vs_matched:+10.1f}{flag}")
        out_lines.append("")

    txt = ("Lift against a FIXED random-535 null vs a SIZE-MATCHED null\n"
           "Generated by scripts/33_size_matched_null.py. Gene counts are computed from the\n"
           "expression matrix, not parsed from run logs.\n\n" + "\n".join(out_lines))
    open(O + "q15_size_matched_null.txt", "w").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
