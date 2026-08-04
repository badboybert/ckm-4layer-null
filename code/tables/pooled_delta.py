#!/usr/bin/env python
"""The random-effects pool of the 13 Cliff's δ — DERIVED, not typed.

WHY. The pooled estimate is the Abstract's headline number and it was a HARDCODED LITERAL in
three unconnected places with no generator anywhere:
  * `build_graphical_abstract.R:37`  POOLED <- -0.003; POOLED_LO <- -0.016; POOLED_HI <- 0.010
  * `build_reporting_tables.py`      row S1, "pooled δ=−0.003 [−0.016,+0.010]; I²=0%; τ²≈0"
  * the Abstract and Results prose
Nothing tied them to `source_data/magnitude_effects.csv`, so when five of the thirteen δ moved
(the methylome's 40-draw re-derivation) all three copies stayed at a value that no longer
described the data. That is the hand-duplicated-fact defect in its purest form.

VALIDATION. This implementation was checked by re-deriving the SHIPPED literal from the
pre-fix effect sizes still on disk at `results/magnitude_effects.csv`: it returns
δ = −0.0028, 95% CI −0.0160 to +0.0105, I² = 0.0%, which is exactly the published
"−0.003, 95% CI −0.016 to +0.010; I² = 0%". A pooling routine that could not reproduce the
number it replaces would not be trustworthy for the number that replaces it.

METHOD. DerSimonian–Laird random-effects pool. Each analysis's SE is recovered from its
bootstrap interval as (hi − lo) / (2 × 1.96), which is what "inverse-sq-bootstrap-SE weight" in
the Master Analysis Spec (row S1) means.

  python pooled_delta.py            # print, and write source_data/pooled_delta.tsv
  python pooled_delta.py --check    # non-zero exit if the written file is stale
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MAG = os.path.join(HERE, "source_data", "magnitude_effects.csv")
OUT = os.path.join(HERE, "source_data", "pooled_delta.tsv")
Z = 1.959963985


def compute(mag_path=MAG):
    d = pd.read_csv(mag_path)
    assert len(d) == 13, f"expected 13 analyses, got {len(d)}"
    y = d.cliffs_delta.values
    se = (d.ci_hi.values - d.ci_lo.values) / (2 * Z)
    assert (se > 0).all(), "a bootstrap interval has zero or negative width"
    w = 1 / se ** 2
    fe = (w * y).sum() / w.sum()
    Q = (w * (y - fe) ** 2).sum()
    k = len(y)
    C = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (Q - (k - 1)) / C)
    ws = 1 / (se ** 2 + tau2)
    mu = (ws * y).sum() / ws.sum()
    se_mu = np.sqrt(1 / ws.sum())
    I2 = max(0.0, (Q - (k - 1)) / Q) * 100 if Q > 0 else 0.0
    a = np.abs(y)
    return {"k": k, "pooled_delta": mu, "ci_lo": mu - Z * se_mu, "ci_hi": mu + Z * se_mu,
            "I2_pct": I2, "tau2": tau2, "Q": Q,
            "max_abs_delta": a.max(), "median_abs_delta": float(np.median(a)),
            "n_intervals_excluding_zero": int(((d.ci_lo > 0) | (d.ci_hi < 0)).sum())}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    r = compute()
    row = pd.DataFrame([r])
    txt = (f"pooled δ = {r['pooled_delta']:+.3f} "
           f"[{r['ci_lo']:+.3f}, {r['ci_hi']:+.3f}]; I² = {r['I2_pct']:.0f}%; "
           f"k = {r['k']}; max|δ| = {r['max_abs_delta']:.4f}; "
           f"median|δ| = {r['median_abs_delta']:.4f}; "
           f"intervals excluding zero = {r['n_intervals_excluding_zero']}")
    if a.check:
        if not os.path.exists(OUT):
            print(f"MISSING {OUT}")
            return 1
        prev = pd.read_csv(OUT, sep="\t")
        same = all(abs(float(prev.iloc[0][c]) - float(r[c])) < 5e-7 for c in r)
        print(("matches" if same else "STALE") + ": " + txt)
        return 0 if same else 1
    row.to_csv(OUT, sep="\t", index=False)
    print(txt)
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
