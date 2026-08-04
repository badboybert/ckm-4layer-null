#!/usr/bin/env python
"""Re-derive the METHYLOME Cliff's delta and its interval over 40 matched draws.

WHY. The 2026-08-03 recompute converted the methylome permutation *P* to a MEDIAN OVER 40
independent 5:1 variance-matched draws, with per-test seeding, because
`methylation_contrast_adj.py`'s own docstring establishes that one draw is not a property of
the data (40 draws of one cell span P = 0.001 to 0.196). It did NOT touch the effect size
sitting beside it. `compute_magnitude_effects.py:13,53` still draws ONE matched comparison set
from a single module-level `default_rng(42)` consumed sequentially, so both delta and its
bootstrap CI depend on how many draws happened earlier in the run.

That matters here more than anywhere else in the paper: the DIRECT-PLUS methylome cell is the
ONLY off-null cell, and its shipped interval clears zero by 0.00095
(delta +0.032695, CI +0.000952 to +0.065276). Table 2's `off-null (descriptive)` verdict, the
Results sentence "the single cross-layer cell whose confidence interval excluded zero" and two
figure legends all rest on that margin.

WHAT THIS DOES. For each of the five methylome cells: 40 independent matched draws, each seeded
from (dataset, draw index) so the result does not depend on execution order; Cliff's delta per
draw; and a pooled bootstrap interval over all draws, so the reported interval carries BOTH the
draw uncertainty and the resampling uncertainty. Reports the median delta, the draw-to-draw IQR
(the statistic S6a already ships for P), and the pooled 95% interval.

WHY A SEPARATE SCRIPT rather than editing compute_magnitude_effects.py in place: that script
shares one RNG stream across all four layers, so adding draws to the methylome block would
silently move the proteome, transcriptome and metabolome numbers too. Those layers have no
matched draw -- only bootstrap resampling -- and `--seed-sensitivity` below measures how stable
they are, rather than assuming it. Keeping the change to the methylome makes the diff
attributable.

  python methylome_magnitude_draws.py                  # -> stdout + _methylome_magnitude_draws.csv
  python methylome_magnitude_draws.py --seed-sensitivity  # how much do OTHER layers move on reseed?

Checkpointing (global CLAUDE.md sec.7): writes one row per cell as it finishes and prints a
per-draw progress line, so a kill costs at most the cell in flight.
"""
import argparse
import hashlib
import os

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DM = os.path.join(ROOT, "data", "methylation")
DP = os.path.join(ROOT, "data", "proteome")
OUT = os.path.join(HERE, "_methylome_magnitude_draws.csv")

N_DRAWS = 40          # matches the permutation engine's draw count exactly
N_BOOT = 250          # x40 draws = 10,000 pooled replicates per cell
CAPB = 20000

CELLS = [("DIRECT-PLUS", "directplus", "diet", "blood"),
         ("PREDIMED", "predimed", "diet", "blood"),
         ("Leipzig", "leipzig", "bariatric", "blood"),
         ("DRIFT2", "drift2", "behavioral", "blood"),
         ("Benton", "benton_sat", "RYGB", "adipose")]


def _seed(*parts):
    """Deterministic per-test seed. Derived from the labels, so a cell's result cannot depend
    on how many draws were consumed before it -- the defect this script exists to remove."""
    h = hashlib.sha256("|".join(str(p) for p in parts).encode()).digest()
    return int.from_bytes(h[:8], "big")


def _delta(a, b, rng):
    """Cliff's delta, with the same >CAPB subsample the original engine used."""
    if len(b) > CAPB:
        b = b[rng.choice(len(b), CAPB, replace=False)]
    u = stats.mannwhitneyu(a, b, alternative="two-sided").statistic
    return 2 * (u / (len(a) * len(b))) - 1


def _load(dataset_file):
    """The nominated set and the stratified comparison pool, exactly as
    compute_magnitude_effects.py builds them (20 baseline-SD x 10 extremity strata)."""
    M = pd.read_csv(os.path.join(DM, "cpg_causal_master.tsv"), sep="\t")[["cpg", "smr_primary_any"]]
    r = pd.read_csv(os.path.join(DM, dataset_file + "_reversal.tsv"), sep="\t")
    D = M.merge(r, on="cpg").dropna(subset=["delta_beta", "base_sd", "base_mean"]).copy()
    D["v"] = D.delta_beta.abs()
    D["extremity"] = (D.base_mean - 0.5).abs()
    D["sdb"] = pd.qcut(D.base_sd.rank(method="first"), 20, labels=False)
    D["exb"] = pd.qcut(D.extremity.rank(method="first"), 10, labels=False)
    D["stratum"] = D.sdb * 10 + D.exb
    return D


def run():
    rows = []
    for ds, f, interv, tis in CELLS:
        D = _load(f)
        cau = D[D.smr_primary_any]
        byt = D[~D.smr_primary_any]
        bystr = {k: g.index.values for k, g in byt.groupby("stratum")}
        xc = cau.v.values
        deltas, boots = [], []
        for i in range(N_DRAWS):
            rng = np.random.default_rng(_seed(ds, "draw", i))
            matched = []
            for st, g in cau.groupby("stratum"):
                pool = bystr.get(st, [])
                if len(pool):
                    matched.extend(rng.choice(pool, size=min(len(g) * 5, len(pool)),
                                              replace=False))
            xb = D.loc[matched].v.values
            deltas.append(_delta(xc, xb, rng))
            for _ in range(N_BOOT):
                boots.append(_delta(rng.choice(xc, len(xc), replace=True),
                                    rng.choice(xb, min(len(xb), CAPB), replace=True), rng))
            if (i + 1) % 10 == 0:
                print(f"  {ds:12} draw {i + 1:2}/{N_DRAWS}  "
                      f"median delta so far {np.median(deltas):+.4f}", flush=True)
        d = np.asarray(deltas)
        lo, hi = np.percentile(boots, [2.5, 97.5])
        row = dict(dataset=ds, tissue=tis, intervention=interv, n_draws=N_DRAWS,
                   n_nominated=len(xc),
                   delta_median=float(np.median(d)), delta_q25=float(np.percentile(d, 25)),
                   delta_q75=float(np.percentile(d, 75)), delta_min=float(d.min()),
                   delta_max=float(d.max()), ci_lo=float(lo), ci_hi=float(hi),
                   excludes_zero=bool(lo > 0 or hi < 0),
                   n_draws_delta_gt0=int((d > 0).sum()))
        rows.append(row)
        pd.DataFrame(rows).to_csv(OUT, index=False)          # checkpoint per cell
        print(f"{ds:12} delta median {row['delta_median']:+.4f} "
              f"[IQR {row['delta_q25']:+.4f},{row['delta_q75']:+.4f}] "
              f"range [{row['delta_min']:+.4f},{row['delta_max']:+.4f}]  "
              f"pooled CI [{lo:+.4f},{hi:+.4f}]  "
              f"excludes 0: {row['excludes_zero']}  "
              f"draws with delta>0: {row['n_draws_delta_gt0']}/{N_DRAWS}", flush=True)
    print(f"\nwrote {OUT}")
    return pd.DataFrame(rows)


def seed_sensitivity():
    """Do the NON-methylome layers move when the RNG stream moves? They have no matched draw,
    only bootstrap resampling, so the answer should be 'barely' -- but assert it, do not assume
    it. Uses the proteome cell with the widest shipped interval (Olink/BBS), i.e. the one most
    likely to be unstable."""
    rev = pd.read_csv(os.path.join(DP, "reversal_olink_bbs.tsv"), sep="\t")
    inst = pd.read_csv(os.path.join(DP, "ukbppp_cis_instruments.tsv"), sep="\t")
    coc = pd.read_csv(os.path.join(DP, "coloc_results_primary.tsv"), sep="\t")
    causal = set(coc[coc.coloc_pass.astype(str).str.lower() == "true"].UniProt)
    uni = set(inst.UniProt) & set(rev.UniProt)
    rev = rev[rev.UniProt.isin(uni)].copy()
    rev["v"] = rev.rev_beta.abs()
    rev["c"] = rev.UniProt.isin(causal)
    xc, xb = rev[rev.c].v.values, rev[~rev.c].v.values
    print(f"Olink/BBS (bariatric): n_nom={len(xc)} n_cmp={len(xb)}  shipped delta +0.049397 "
          f"CI [-0.199272,+0.293043]")
    los, his = [], []
    for s in range(8):
        rng = np.random.default_rng(1000 + s)
        bs = [_delta(rng.choice(xc, len(xc), replace=True),
                     rng.choice(xb, min(len(xb), CAPB), replace=True), rng) for _ in range(1000)]
        lo, hi = np.percentile(bs, [2.5, 97.5])
        los.append(lo)
        his.append(hi)
        print(f"  seed {1000 + s}: CI [{lo:+.4f},{hi:+.4f}]")
    print(f"  ci_lo spread {max(los) - min(los):.4f}  ci_hi spread {max(his) - min(his):.4f}  "
          f"(the observed delta itself is deterministic -- no matched draw in this layer)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed-sensitivity", action="store_true")
    a = ap.parse_args()
    if a.seed_sensitivity:
        seed_sensitivity()
    else:
        run()
