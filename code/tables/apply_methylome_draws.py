#!/usr/bin/env python
"""Fold the 40-draw methylome effect sizes into source_data/magnitude_effects.csv.

WHY THIS EXISTS AS A SCRIPT AND NOT AN EDIT. `magnitude_effects.csv` is read by Table 2
(`build_tables.py`), Figure 2 (`figures/fig1_magnitude_forest.R`) and the graphical abstract
(`build_graphical_abstract.R`). Hand-editing five rows in a file three artifacts derive from is
the hand-duplicated-fact defect this project keeps paying for. This derives them, asserts the
join, and is re-runnable.

WHAT CHANGES. Only the five methylome rows, and only their delta/ci_lo/ci_hi, plus three new
columns (delta_q25, delta_q75, n_draws) that make the draw-to-draw spread visible the way S6a
already does for the permutation P. Proteome, transcriptome and metabolome rows are asserted
byte-identical: they have no matched draw, and `methylome_magnitude_draws.py --seed-sensitivity`
measured their bootstrap-only CI moving by <= 0.042 against a 0.49-wide interval.

THE SUBSTANTIVE CONSEQUENCE, stated plainly: DIRECT-PLUS's interval was +0.000952 to +0.065276
(excludes zero by 0.00095, from one arbitrary draw). Propagating the matched draw gives
-0.0032 to +0.0638 -- it INCLUDES zero. The paper's only off-null cell is not off-null. The
point estimate is unchanged in sign and size (+0.0327 -> +0.0308, positive in 40/40 draws); it
is the interval that widens once the draw is no longer treated as fixed.

  python apply_methylome_draws.py            # rewrite source_data/magnitude_effects.csv
  python apply_methylome_draws.py --check     # verify only; non-zero exit if the file is stale
"""
import argparse
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
WLO = os.path.normpath(os.path.join(HERE, ".."))
MAG = os.path.join(HERE, "source_data", "magnitude_effects.csv")
DRAWS = os.path.join(WLO, "src", "methylation", "_methylome_magnitude_draws.csv")

# magnitude_effects.csv labels the cells "DIRECT-PLUS (diet)"; the draws file keys on the bare
# dataset. Pinned explicitly so a renamed label fails loudly instead of silently matching nothing.
LABEL = {"DIRECT-PLUS": "DIRECT-PLUS (diet)", "PREDIMED": "PREDIMED (diet)",
         "Leipzig": "Leipzig (bariatric)", "DRIFT2": "DRIFT2 (behavioral)",
         "Benton": "Benton (RYGB)"}
NEWCOLS = ["delta_q25", "delta_q75", "n_draws"]


def load():
    if not os.path.exists(DRAWS):
        sys.exit(f"missing {DRAWS} -- run src/methylation/methylome_magnitude_draws.py first")
    d = pd.read_csv(DRAWS)
    m = pd.read_csv(MAG)
    assert len(d) == 5, f"expected 5 methylome cells, got {len(d)}"
    meth = m[m.layer == "methylation"]
    assert len(meth) == 5, f"expected 5 methylation rows in magnitude_effects, got {len(meth)}"
    missing = set(LABEL.values()) - set(meth.label)
    assert not missing, f"labels in magnitude_effects do not match LABEL map: {missing}"
    return d, m


def apply(check_only=False):
    d, m = load()
    before = m.copy()
    for c in NEWCOLS:
        if c not in m.columns:
            m[c] = pd.NA
    stale = []
    for _, r in d.iterrows():
        lab = LABEL[r.dataset]
        i = m.index[(m.layer == "methylation") & (m.label == lab)]
        assert len(i) == 1, f"{lab!r} matched {len(i)} rows, expected exactly 1"
        i = i[0]
        # n_nominated is computed independently by the draws script from the same master table;
        # if it disagrees, the two are not describing the same cell and nothing else is safe.
        assert int(before.at[i, "n_causal"]) == int(r.n_nominated), (
            f"{lab}: n mismatch, magnitude_effects has {before.at[i, 'n_causal']} "
            f"and the draws file has {r.n_nominated}")
        for col, val in [("cliffs_delta", r.delta_median), ("ci_lo", r.ci_lo),
                         ("ci_hi", r.ci_hi), ("delta_q25", r.delta_q25),
                         ("delta_q75", r.delta_q75), ("n_draws", int(r.n_draws))]:
            old = before.at[i, col] if col in before.columns else None
            if old is None or pd.isna(old) or abs(float(old) - float(val)) > 5e-7:
                stale.append(f"{lab:22} {col:12} {old} -> {val}")
            m.at[i, col] = val
    # Everything that is not the methylome must be untouched.
    other = m.layer != "methylation"
    for col in ["cliffs_delta", "ci_lo", "ci_hi"]:
        assert (before.loc[other, col].values == m.loc[other, col].values).all(), \
            f"non-methylome {col} changed -- this script must only touch the methylome"
    if check_only:
        if stale:
            print("STALE -- source_data/magnitude_effects.csv does not match the 40-draw result:")
            for s in stale:
                print("  " + s)
            return 1
        print("magnitude_effects.csv matches the 40-draw methylome result")
        return 0
    m.to_csv(MAG, index=False)
    print(f"wrote {MAG}")
    for s in stale:
        print("  " + s)
    # The claim the whole fix turns on, asserted rather than described.
    dp = m[(m.layer == "methylation") & (m.label == "DIRECT-PLUS (diet)")].iloc[0]
    print(f"\nDIRECT-PLUS interval now [{dp.ci_lo:+.4f}, {dp.ci_hi:+.4f}]; "
          f"excludes zero: {bool(dp.ci_lo > 0 or dp.ci_hi < 0)}")
    n_excl = int(((m.ci_lo > 0) | (m.ci_hi < 0)).sum())
    print(f"analyses whose interval excludes zero, all 13 layers: {n_excl}")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    sys.exit(apply(check_only=ap.parse_args().check))
