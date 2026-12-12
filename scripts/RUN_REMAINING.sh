#!/usr/bin/env bash
# The one piece of compute this project still needs, and cannot do in its own environment.
#
# WHY THIS EXISTS
# docs/STATUS.md section 12 shows that panel comparisons become resolvable as the reference's
# cell-type count rises: the standard error of the mean per-cell-type accuracy falls from 3.09 on
# GUT_HEALTHY_EPI (12 types) to 1.65 on GUT_HEALTHY (72 types), and the share of panel pairs that
# can be told apart rises from 73% to 89%.
#
# The headline accuracy question -- can ~500 curated genes match 5,000-6,000 -- is currently settled
# only on the 12-type reference, where hPS2 vs CosMx 6K is -0.82 +/- 0.91 and therefore undecided.
# The five large panels have never been run on the 72-type reference, so the best-powered version of
# that comparison does not exist.
#
# WHY IT WAS NOT RUN HERE
# The analysis environment has 2 CPUs and 7 GB RAM. A 72-class XGBoost over 6,032 genes with 5-fold
# cross-validation does not finish inside the ~9 minute per-command ceiling; two attempts were
# killed at 560s and 575s with the correlation step already disabled and the per-type cell cap
# already reduced to 60. n_jobs is already at the core count. The limit is the problem size, not
# the configuration.
#
# WHAT IT NEEDS -- updated 12 Dec, after four more foreground attempts
# 11 runs remain, down from 23. Landed since: random 70, 110, 130 (3 draws each) and random-1000
# draw 0. Still missing: 5 large panels, random-1000 draws 1-2, random-3200 and random-4700
# (3 draws each) -- so 5 panels + 8 random draws.
#
# MEASURED, not estimated: a single 1000-gene draw on the 72-type reference took 541 s, and three
# attempts at the next draw were killed at 575-590 s, each restarting from zero because there is no
# within-run checkpoint. Scaling that by gene count puts a 3200-gene draw near 30 min and a
# 6000-gene panel near an hour. Budget 6-12 CPU-hours; 8+ cores and 32 GB makes it comfortable.
# Everything caches per panel, so it is safe to interrupt and resume -- rerunning skips what exists.
#
# USAGE
#   bash scripts/RUN_REMAINING.sh            # full 72-type reference, PER_TYPE=200
#   PER_TYPE=60 bash scripts/RUN_REMAINING.sh   # ~3x faster, slightly noisier per cell type
#
# PER_TYPE is in the cache key, so a 60-cell run cannot be confused with a 200-cell one.

set -euo pipefail
cd "$(dirname "$0")/.."

REF=GUT_HEALTHY
BIG=COSMX_H6K,XEN_H5K,XEN_M5K,GEOMX_H_CTA,GEOMX_DOG_CCA
export CORR_MAX_GENES="${CORR_MAX_GENES:-0}"   # redundancy comes from 40_redundancy_all_panels.py
export N_SEEDS="${N_SEEDS:-1}"                 # section 12: seeds do not help, cell types do
export PER_TYPE="${PER_TYPE:-200}"

echo "== random baselines at the sizes the large panels need =="
python3 scripts/17_multiref_eval.py "$REF" --panels NONE

echo "== the five large panels, one at a time so a kill loses at most one =="
for p in ${BIG//,/ }; do
  echo "-- $p"
  python3 scripts/17_multiref_eval.py "$REF" --panels "$p"
done

echo "== re-run the analyses that consume these results =="
python3 scripts/33_size_matched_null.py
python3 scripts/43_power_analysis.py
python3 scripts/44_compartment_control.py
python3 scripts/99_verify_claims.py || echo "NOTE: verifier failures are expected until STATUS.md
is updated with the new 72-type numbers -- read them, do not just re-baseline them."

cat <<'EOF'

Done. The questions these runs answer:

  1. Is hPS2 distinguishable from CosMx 6K and the Xenium 5K panels on a 72-cell-type reference?
     On 12 types it is not (-0.82 +/- 0.91). The paired SE should fall to ~0.4-0.5 here, so a
     real difference of 1 point becomes detectable.

  2. Does the size-matched lift ordering hold on whole tissue? On gut epithelium hPS2 leads at
     +22.0 against +1.9 for Xenium Human 5K. Section 12 shows hPS2 LOSES to the ~1000-gene CosMx
     universal panels by 8-9 points on whole tissue, so the lift ordering may well reorder too.
     If it does, that is the compartment-specificity result and not a contradiction.

  3. Whether the budget curve's conclusion -- that returns collapse past ~1000 genes -- is a
     property of the epithelial reference or holds on whole tissue as well.

Update docs/STATUS.md sections 3, 7 and 12 from the output, then extend scripts/99_verify_claims.py
with assertions for the new numbers.
EOF
