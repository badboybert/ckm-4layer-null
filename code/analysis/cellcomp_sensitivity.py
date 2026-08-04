#!/usr/bin/env python
"""Cell-composition SENSITIVITY for the blood methylome contrast.

For a blood cohort with paired baseline/post EPIC betas + EpiDISH cell fractions, recompute the
per-CpG change two ways and emit two reversal tables (same schema as the deposited ones):
  - UNADJUSTED  delta_beta = mean_subj(beta_post - beta_pre)         [should match deposited table]
  - CELL-ADJ    delta_beta = intercept of  dBeta_subj ~ dFraction_subj  (the change expected at
                zero composition shift; vectorised OLS over all CpGs at once)
base_sd / base_mean are recomputed from baseline betas (unchanged by the adjustment).
Then run methylation_contrast_adj.py on BOTH tables to report the nominated-vs-comparison
permutation result before and after cell-composition adjustment.

Usage: python cellcomp_sensitivity.py <leipzig|drift2|directplus>
"""
import sys, os, gzip, re
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DM = os.path.abspath(os.path.join(HERE, "..", "..", "data", "methylation"))

# per-cohort adapter: how to read betas + map each sample column -> (subject, is_baseline)
CFG = {
    "leipzig": dict(
        beta=os.path.join(DM, "leipzig_e13564", "leipzig_blood_betas.tsv.gz"),
        frac=os.path.join(DM, "cellfrac_leipzig.tsv"),
        sheet=os.path.join(DM, "leipzig_e13564", "blood_samplesheet.tsv"),
        sheet_cols=("basename", "individual", "timepoint"), baseline_val="pre"),
    "directplus": dict(
        beta=os.path.join(DM, "directplus_e12527", "directplus_blood_betas.tsv.gz"),
        frac=os.path.join(DM, "cellfrac_directplus.tsv"),
        sheet=os.path.join(DM, "directplus_e12527", "blood_samplesheet.tsv"),
        sheet_cols=("basename", "individual", "time"), baseline_val="0"),
    "drift2": dict(
        beta=os.path.join(DM, "GSE240184_betasGEO.txt.gz"),
        frac=os.path.join(DM, "cellfrac_drift2.tsv"), sheet=None),  # subject+tp parsed from column name
}

def col_map_drift2(cols):
    """DRIFT2 columns like '139BL' (baseline) / '139T3M' (3-month)."""
    out = {}
    for c in cols:
        m = re.match(r"^(.*?)(BL|T3M)$", c.strip(), re.I)
        if m: out[c] = (m.group(1), m.group(2).upper() == "BL")
    return out

def col_map_sheet(cols, cfg):
    s = pd.read_csv(cfg["sheet"], sep="\t", dtype=str)
    bn, ind, tp = cfg["sheet_cols"]
    base = str(cfg["baseline_val"])
    m = {}
    for _, r in s.iterrows():
        if r[bn] in set(map(str, cols)):
            m[r[bn]] = (r[ind], str(r[tp]) == base)
    return m

def main():
    coh = sys.argv[1]
    cfg = CFG[coh]
    # ---- load betas (float32) ----
    op = gzip.open if cfg["beta"].endswith(".gz") else open
    betas = pd.read_csv(cfg["beta"], sep="\t", index_col=0, dtype={0: str})
    betas = betas.astype(np.float32)
    cols = list(betas.columns)
    cmap = col_map_drift2(cols) if coh == "drift2" else col_map_sheet(cols, cfg)
    cmap = {c: v for c, v in cmap.items() if c in betas.columns}
    # ---- pair subjects ----
    pre = {}; post = {}
    for c, (subj, isb) in cmap.items():
        (pre if isb else post)[subj] = c
    subjects = sorted(set(pre) & set(post))
    if not subjects:
        raise SystemExit(f"{coh}: no paired subjects (pre {len(pre)}, post {len(post)})")
    pre_cols = [pre[s] for s in subjects]; post_cols = [post[s] for s in subjects]
    B0 = betas[pre_cols].to_numpy(np.float32)   # cpg x subj
    B1 = betas[post_cols].to_numpy(np.float32)
    dB = (B1 - B0).astype(np.float64)           # cpg x subj
    # ---- cell fractions: dfrac per subject ----
    fr = pd.read_csv(cfg["frac"], sep="\t", index_col=0)
    ctypes = list(fr.columns)
    fr = fr[~fr.index.duplicated(keep="first")]
    f_pre = fr.reindex(pre_cols).to_numpy(float)    # subj x ct (one row per paired sample)
    f_post = fr.reindex(post_cols).to_numpy(float)
    dfrac = f_post - f_pre                       # subj x ct
    # ---- design: intercept + 6 cell types (drop 1 to avoid sum-to-zero collinearity) ----
    X = np.column_stack([np.ones(len(subjects)), dfrac[:, :len(ctypes) - 1]])  # subj x (1+ k-1)
    pinvX = np.linalg.pinv(X)                    # (1+k-1) x subj
    adj_intercept = (pinvX @ dB.T)[0]           # cpg  (composition-adjusted mean change)
    unadj = dB.mean(axis=1)                      # cpg
    base_mean = B0.mean(axis=1); base_sd = B0.std(axis=1, ddof=1)
    cpg = list(betas.index)
    out = pd.DataFrame(dict(cpg=cpg, base_sd=base_sd, base_mean=base_mean, n_pairs=len(subjects)))
    una = out.assign(delta_beta=unadj)[["cpg", "delta_beta", "base_sd", "base_mean", "n_pairs"]]
    adj = out.assign(delta_beta=adj_intercept)[["cpg", "delta_beta", "base_sd", "base_mean", "n_pairs"]]
    pu = os.path.join(DM, f"_cellsens_unadj_{coh}.tsv"); pa = os.path.join(DM, f"_cellsens_celladj_{coh}.tsv")
    una.to_csv(pu, sep="\t", index=False); adj.to_csv(pa, sep="\t", index=False)
    # ---- report ----
    print(f"# {coh}: {len(subjects)} paired subjects, {len(cpg):,} CpGs, cell types: {ctypes}")
    print("# mean d-fraction per cell type (post - pre):")
    for j, ct in enumerate(ctypes):
        print(f"#   {ct:<8} {dfrac[:, j].mean():+.4f}  (sd {dfrac[:, j].std():.4f})")
    print(f"# corr(unadj, cell-adj) dBeta = {np.corrcoef(unadj, adj_intercept)[0,1]:.4f}; "
          f"median|dBeta| unadj {np.median(np.abs(unadj)):.5f} vs adj {np.median(np.abs(adj_intercept)):.5f}")
    print(f"# wrote {os.path.basename(pu)} , {os.path.basename(pa)}")

if __name__ == "__main__":
    main()
