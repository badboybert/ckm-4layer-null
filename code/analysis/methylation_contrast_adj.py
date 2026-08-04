#!/usr/bin/env python
"""
DEFINITIVE methylation causal-vs-bystander reversibility contrast, VARIANCE-ADJUSTED.

Lesson from the Benton confound check: causal CKM CpGs sit in lower-dynamic-range (lower
baseline inter-individual SD) regions, so the RAW |delta-beta| contrast is intrinsically
confounded -> spurious "persistence". The PRIMARY endpoint here therefore adjusts/matches on
baseline variability. Requires the reversal table to carry per-CpG base_sd + base_mean
(emitted by the dataset builders).

Endpoints per causal tier:
  RAW           : median|delta| permutation (reported, but flagged CONFOUNDED)
  OLS-ADJ       : |delta| ~ causal + base_sd + extremity  -> causal coef + p  (PRIMARY)
  MATCHED       : base_sd x extremity stratum-matched median|delta| permutation (PRIMARY)
  RESTORATIVE   : weight loss moves CpG opposite to disease-harmful direction (directional)

Tiers: mr_sig, smr_sig, smr_primary, smr_heidi  (+ _nonEGFR leave-out variants).
Sensitivity flags: --exclude-mhc, --exclude-lrld, --nonEGFR.

Usage: python methylation_contrast_adj.py <reversal.tsv> [--tissue X] [--exclude-mhc] [--exclude-lrld] [--nonEGFR]
"""
import argparse, os
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm

HERE = os.path.dirname(__file__)
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MASTER = os.path.join(ROOT, "data", "methylation", "cpg_causal_master.tsv")
SEED = 42
RNG = np.random.default_rng(SEED)


def rng_for(*parts):
    """A generator seeded from SEED plus a label, so each test is reproducible ON ITS OWN.

    There used to be ONE module-level generator, consumed in sequence by the matched draw and
    by 10,000 shuffles for every tier. That makes each result depend on how many random draws
    happened BEFORE it -- i.e. on the tier order and on how many cohorts ran in the same
    process. The Benton rows in the shipped summary could not be reproduced by re-running the
    engine (matched P 0.628/0.436/0.431 came back 0.99/0.745/0.687) while every deterministic
    column matched exactly; DIRECT-PLUS reproduced because it happened to sit at the same
    point in the draw sequence. Seeding per test removes the dependence entirely.
    """
    lab = "|".join(str(p) for p in parts)
    return np.random.default_rng([SEED, *[b for b in lab.encode("utf-8")]])


def perm_median_diff(x, y, n=10000, max_y=25000, rng=None):
    """Median-difference permutation test. For speed, cap the bystander pool at max_y by
    random subsampling (median is stable; all p here are far from significance)."""
    rng = RNG if rng is None else rng
    x = np.asarray(x, float); y = np.asarray(y, float)
    x = x[~np.isnan(x)]; y = y[~np.isnan(y)]
    if len(x) < 2 or len(y) < 2: return np.nan
    if len(y) > max_y:
        y = y[rng.choice(len(y), max_y, replace=False)]
    obs = abs(np.median(x) - np.median(y)); pool = np.concatenate([x, y]); nx = len(x); c = 0
    for _ in range(n):
        rng.shuffle(pool)
        if abs(np.median(pool[:nx]) - np.median(pool[nx:])) >= obs - 1e-12: c += 1
    return (c + 1) / (n + 1)

def harmful_sign(row):
    b = row.lead_b
    if pd.isna(b) or b == 0: return np.nan
    s = np.sign(b)
    return -s if row.lead_outcome == "eGFR" else s

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("reversal")
    ap.add_argument("--tissue", default="?")
    ap.add_argument("--exclude-mhc", action="store_true")
    ap.add_argument("--exclude-lrld", action="store_true")
    ap.add_argument("--nonEGFR", action="store_true")
    ap.add_argument("--emit", default=None, help="append one TSV row per tier here")
    ap.add_argument("--dataset", default=None, help="dataset label for --emit")
    ap.add_argument("--intervention", default=None, help="intervention label for --emit")
    ap.add_argument("--npairs", default=None, help="paired n for --emit")
    ap.add_argument("--draws", type=int, default=40,
                    help="independent 5:1 matched draws; the reported matched P is "
                         "their median (see the module docstring)")
    ap.add_argument("--perms", type=int, default=2000,
                    help="permutations per draw. Total permutation work is draws x perms; "
                         "with the median taken over draws, spending the budget on MORE "
                         "DRAWS beats more shuffles per draw, because the draw is what the "
                         "statistic is unstable to. 40 x 2000 = 80,000 permutations per "
                         "cell, eight times the single-draw 10,000 this replaced.")
    a = ap.parse_args()

    M = pd.read_csv(MASTER, sep="\t")
    rev = pd.read_csv(a.reversal, sep="\t")
    need = {"cpg", "delta_beta", "base_sd", "base_mean"}
    if not need.issubset(rev.columns):
        raise SystemExit(f"reversal table missing {need - set(rev.columns)} (rebuild with updated builder)")
    rev["abs_delta"] = rev["delta_beta"].abs()
    rev["extremity"] = (rev["base_mean"] - 0.5).abs()

    D = M.merge(rev, on="cpg", how="inner")
    if a.exclude_mhc:  D = D[~D.any_mhc]
    if a.exclude_lrld: D = D[~D.any_lrld]
    D = D.dropna(subset=["abs_delta", "base_sd", "extremity"])
    D["hsign"] = D.apply(harmful_sign, axis=1)
    D["restored"] = np.where(D.hsign.notna(), np.sign(D.delta_beta) == -D.hsign, np.nan)

    sfx = "_nonEGFR_any" if a.nonEGFR else "_any"
    TIERS = [("mr_sig", "mr_sig" + sfx), ("smr_sig", "smr_sig" + sfx),
             ("smr_primary", "smr_primary" + sfx), ("smr_heidi", "smr_heidi" + sfx)]

    print(f"# {a.reversal}  tissue={a.tissue}  exclMHC={a.exclude_mhc} exclLRLD={a.exclude_lrld} nonEGFR={a.nonEGFR}")
    print(f"# universe (instrumentable & measured): {len(D):,} | median|delta|={D.abs_delta.median():.4f}")
    print(f"{'tier':<12}{'nC':>6}{'rawMedC':>9}{'rawMedB':>9}{'raw_p':>8} | {'baseSD_C':>9}{'baseSD_B':>9}{'SDp':>8} | {'OLSb':>9}{'OLSp':>8} | {'matchP':>8} | {'rest%C':>7}{'rest%B':>7}{'restP':>7}")
    for name, col in TIERS:
        if col not in D.columns:
            print(f"{name:<12} (col {col} missing)"); continue
        cau = D[D[col]]; byt = D[~D[col]]
        if len(cau) < 5:
            print(f"{name:<12}{len(cau):>6}  (causal<5, skip)"); continue
        # Every random draw in this tier is seeded from the dataset label and the tier name,
        # so the tier reproduces on its own -- independently of which tiers or cohorts ran
        # before it in the same process.
        tag = (os.path.basename(a.reversal), a.tissue, name)
        raw_p = perm_median_diff(cau.abs_delta, byt.abs_delta, rng=rng_for(*tag, "raw"), n=10000)
        sdp = stats.mannwhitneyu(cau.base_sd, byt.base_sd).pvalue
        # OLS adjust
        sub = D.copy(); sub["causal"] = sub[col].astype(int)
        X = sm.add_constant(sub[["causal", "base_sd", "extremity"]])
        ols = sm.OLS(sub["abs_delta"], X).fit()
        olsb, olsp = ols.params["causal"], ols.pvalues["causal"]
        # matched perm
        nb_sd, nb_ex = 20, 10
        sub["sd_bin"] = pd.qcut(sub.base_sd.rank(method="first"), nb_sd, labels=False)
        sub["ex_bin"] = pd.qcut(sub.extremity.rank(method="first"), nb_ex, labels=False)
        sub["stratum"] = sub.sd_bin * nb_ex + sub.ex_bin
        cc = sub[sub[col]]; bb = sub[~sub[col]]
        bystratum = {k: g.cpg.values for k, g in bb.groupby("stratum")}
        # MEDIAN OVER B INDEPENDENT MATCHED DRAWS, not one draw.
        # The 5:1 matched draw dominates the variability of this statistic: for the
        # DIRECT-PLUS MR-significant cell, 40 draws span P = 0.001 to 0.196 (IQR
        # 0.018-0.060) -- roughly 13 SEs of the 10,000-permutation count itself, so the
        # spread is the DRAW, not the shuffles. A single draw is therefore not a property of
        # the data, and the previously shipped 0.0675 sat at the 75th percentile of the draw
        # distribution. The reported value is the median over `--draws` draws, and the IQR is
        # emitted beside it so the instability is visible rather than hidden.
        _ps = []
        for _b in range(a.draws):
            _mrng = rng_for(*tag, "matcheddraw", _b)
            matched = []
            for st, g in cc.groupby("stratum"):
                pool = bystratum.get(st, [])
                if len(pool):
                    matched.extend(_mrng.choice(pool, size=min(len(g) * 5, len(pool)),
                                                replace=False))
            bv = sub[sub.cpg.isin(set(matched))].abs_delta.values
            _ps.append(perm_median_diff(cc.abs_delta.values, bv,
                                        rng=rng_for(*tag, "matchedperm", _b), n=a.perms))
        _ps = np.array(_ps, float)
        matchP = float(np.median(_ps))
        matchP_lo, matchP_hi = (float(np.percentile(_ps, 25)), float(np.percentile(_ps, 75)))
        n_matched = len(bv)
        # restorative
        cr = cau.dropna(subset=["restored"]); br = byt.dropna(subset=["restored"])
        if len(cr) >= 5 and len(br) >= 5:
            rc, rb = cr.restored.mean(), br.restored.mean()
            fp = stats.fisher_exact([[int(cr.restored.sum()), int((~cr.restored.astype(bool)).sum())],
                                     [int(br.restored.sum()), int((~br.restored.astype(bool)).sum())]])[1]
            rcs, rbs, fps = f"{rc:.0%}", f"{rb:.0%}", f"{fp:.2g}"
        else:
            rcs = rbs = fps = "NA"
        print(f"{name:<12}{len(cau):>6}{cau.abs_delta.median():>9.4f}{byt.abs_delta.median():>9.4f}{raw_p:>8.3g} | "
              f"{cau.base_sd.median():>9.4f}{byt.base_sd.median():>9.4f}{sdp:>8.2g} | "
              f"{olsb:>+9.5f}{olsp:>8.3g} | {matchP:>8.3g} [{matchP_lo:.3g},{matchP_hi:.3g}] | {rcs:>7}{rbs:>7}{fps:>7}", flush=True)
        if a.emit:
            _new = not os.path.exists(a.emit)
            with open(a.emit, "a", encoding="utf-8", newline="") as _fh:
                cols = ["dataset", "tissue", "intervention", "n_pairs", "tier", "n_nominated",
                        "n_matched", "raw_perm_p", "matched_perm_p", "matched_perm_p_q25",
                        "matched_perm_p_q75", "n_draws", "baseSD_causal", "baseSD_byst",
                        "baseSD_p", "ols_p"]
                if _new:
                    _fh.write("\t".join(cols) + "\n")
                _fh.write("\t".join([
                    a.dataset or "", a.tissue, a.intervention or "", str(a.npairs or ""), name,
                    str(len(cau)), str(n_matched),
                    # FULL PRECISION on the permutation P columns. These were `%.3g`, so every
                    # consumer rounded a DERIVATIVE: Table 2's "%.2f" ran on 0.565 rather than
                    # on the true value, and 0.565/0.805 as doubles sit just below/above the
                    # half, so the printed last digit was decided by the 3-s.f. intermediate
                    # rather than by the data. Display sites round ONCE, from here.
                    f"{raw_p:.6g}", f"{matchP:.6g}", f"{matchP_lo:.6g}", f"{matchP_hi:.6g}",
                    str(a.draws), f"{cau.base_sd.median():.4f}",
                    f"{byt.base_sd.median():.4f}", f"{sdp:.2g}", f"{olsp:.3g}"]) + "\n")

if __name__ == "__main__":
    main()
