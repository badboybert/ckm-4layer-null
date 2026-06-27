#!/usr/bin/env python
"""
Methylation-layer causal-vs-bystander reversibility contrast (weight-loss.omics, Layer 3).

Mirrors the VERIFIED proteome/transcriptome perm engine (proteome_contrast.py), but the
hypothesis is FLIPPED to the MEMORY / PERSISTENCE framing (Hinte 2024 PMID 39558077):
at the methylome we ask whether genetically-causal CKM CpGs PERSIST (reverse LESS) rather
than reverse MORE. So a significant causal-median |delta| < bystander = PERSISTENCE = the
positive finding (the one axis that could break the program-wide null).

Inputs
  - data/methylation/cpg_causal_master.tsv   (built by build_cpg_causal_master.py)
  - a REVERSAL table (TSV) with columns:
        cpg          Illumina cg probe id
        delta_beta   signed methylation change (post - pre); + = methylation increased w/ weight loss
        q            (optional) FDR q for the change; used for reversal-rate
    -> path + column names passed on the command line.

Endpoints
  1. MAGNITUDE / PERSISTENCE (primary): median|delta_beta| causal vs bystander, permutation p (20k).
     report direction: causal<bystander => persistence; causal>bystander => preferential reversal.
  2. REVERSAL-RATE: fraction with q<0.05 (if q provided).
  3. DIRECTIONAL / RESTORATIVE: does weight loss move methylation OPPOSITE to the disease-harmful
     direction? harmful_sign = sign(lead_b) [effect of HIGHER methylation on outcome], FLIPPED for
     eGFR (higher eGFR = protective). restorative if sign(delta_beta) == -harmful_sign.

Tiers (causal arm stringency; primary = smr_heidi, the coloc substitute since GoDMC is gated):
  mr_sig  <  smr_sig  <  smr_primary  <  smr_heidi
Sensitivity: MHC-excluded, LRLD-excluded.

Usage:
  python methylation_contrast.py <reversal.tsv> [--cpg cpg] [--delta delta_beta] [--q q] [--tissue blood]
"""
import argparse, sys, os
import numpy as np
import pandas as pd
from scipy import stats

np.random.seed(42)
HERE = os.path.dirname(__file__)
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MASTER = os.path.join(ROOT, "data", "methylation", "cpg_causal_master.tsv")

TIERS = {
    "mr_sig":      "mr_sig_any",
    "smr_sig":     "smr_sig_any",
    "smr_primary": "smr_primary_any",
    "smr_heidi":   "smr_heidi_any",   # PRIMARY causal tier (coloc substitute)
}

def perm_median_diff(x, y, n=20000):
    x = np.asarray(x, float); y = np.asarray(y, float)
    x = x[~np.isnan(x)]; y = y[~np.isnan(y)]
    if len(x) < 2 or len(y) < 2:
        return np.nan, len(x), len(y)
    obs = abs(np.median(x) - np.median(y))
    pool = np.concatenate([x, y]); nx = len(x); c = 0
    for _ in range(n):
        np.random.shuffle(pool)
        if abs(np.median(pool[:nx]) - np.median(pool[nx:])) >= obs - 1e-12:
            c += 1
    return (c + 1) / (n + 1), len(x), len(y)

def harmful_sign(row):
    """Sign of the disease-harmful methylation direction at the CpG's lead outcome."""
    b = row.lead_b
    if pd.isna(b) or b == 0:
        return np.nan
    s = np.sign(b)
    if row.lead_outcome == "eGFR":   # higher eGFR = protective -> flip
        s = -s
    return s

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("reversal")
    ap.add_argument("--cpg", default="cpg")
    ap.add_argument("--delta", default="delta_beta")
    ap.add_argument("--q", default="q")
    ap.add_argument("--tissue", default="blood")
    ap.add_argument("--exclude-mhc", action="store_true")
    ap.add_argument("--exclude-lrld", action="store_true")
    args = ap.parse_args()

    M = pd.read_csv(MASTER, sep="\t")
    rev = pd.read_csv(args.reversal, sep="\t")
    rev = rev.rename(columns={args.cpg: "cpg", args.delta: "delta_beta"})
    has_q = args.q in rev.columns
    if has_q:
        rev = rev.rename(columns={args.q: "q"})
    keep = ["cpg", "delta_beta"] + (["q"] if has_q else [])
    rev = rev[keep].dropna(subset=["cpg", "delta_beta"])
    rev["abs_delta"] = rev["delta_beta"].abs()

    D = M.merge(rev, on="cpg", how="inner")  # universe = instrumentable AND measured in reversal
    if args.exclude_mhc:
        D = D[~D.any_mhc]
    if args.exclude_lrld:
        D = D[~D.any_lrld]
    D["hsign"] = D.apply(harmful_sign, axis=1)
    D["restored"] = np.where(D.hsign.notna(), np.sign(D.delta_beta) == -D.hsign, np.nan)

    print(f"# reversal: {args.reversal}  tissue={args.tissue}")
    print(f"# reversal CpGs: {len(rev):,} | overlap with instrumentable universe: {len(D):,}")
    if args.exclude_mhc or args.exclude_lrld:
        print(f"# excluded MHC={args.exclude_mhc} LRLD={args.exclude_lrld}")
    print(f"# universe median|delta_beta| = {D.abs_delta.median():.4f}\n")
    print(f"{'tier':<12} {'n_caus':>6} {'n_byst':>7} {'med|d|caus':>10} {'med|d|byst':>10} {'perm_p':>8} {'dir':>10} {'rev%c':>6} {'rev%b':>6} {'rest%c':>7} {'rest%b':>7} {'fisher_p':>8}")
    for tier, col in TIERS.items():
        caus = D[D[col]]; byst = D[~D[col]]
        if len(caus) < 2:
            print(f"{tier:<12} {len(caus):>6}  (causal<2, skip)")
            continue
        p, ncx, nby = perm_median_diff(caus.abs_delta, byst.abs_delta)
        mc, mb = caus.abs_delta.median(), byst.abs_delta.median()
        direction = "PERSIST" if mc < mb else "reverse+"
        # reversal rate
        if has_q:
            rc = (caus.q < 0.05).mean(); rb = (byst.q < 0.05).mean()
            rcs, rbs = f"{rc:.0%}", f"{rb:.0%}"
        else:
            rcs = rbs = "NA"
        # restorative (directional)
        cc = caus.dropna(subset=["restored"]); bb = byst.dropna(subset=["restored"])
        if len(cc) >= 2 and len(bb) >= 2:
            rest_c = cc.restored.mean(); rest_b = bb.restored.mean()
            tab = [[int(cc.restored.sum()), int((~cc.restored.astype(bool)).sum())],
                   [int(bb.restored.sum()), int((~bb.restored.astype(bool)).sum())]]
            fp = stats.fisher_exact(tab)[1]
            restcs, restbs, fps = f"{rest_c:.0%}", f"{rest_b:.0%}", f"{fp:.3g}"
        else:
            restcs = restbs = fps = "NA"
        print(f"{tier:<12} {ncx:>6} {nby:>7} {mc:>10.4f} {mb:>10.4f} {p:>8.3g} {direction:>10} {rcs:>6} {rbs:>6} {restcs:>7} {restbs:>7} {fps:>8}")

if __name__ == "__main__":
    main()
