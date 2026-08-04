#!/usr/bin/env python
"""Assemble the cell-composition sensitivity result: re-run the nominated-vs-comparison
matched-permutation contrast for each blood cohort, UNADJUSTED vs CELL-COMP-ADJUSTED, under
the manuscript's reported (eGFR-inclusive) methylome configuration; tabulate matched-P before
and after; BH-FDR across the cell-adjusted family. Also summarise the mean within-person change
in estimated cell fractions per cohort. Reproducible (engine seed 42). Writes:
  4-layers null/supp/S_cellcomp_contrast.tsv   (cohort, tier, n_nominated, matchP_unadj, matchP_celladj, q_celladj)
  4-layers null/supp/S_cellcomp_fractions.tsv  (cohort, cell type, mean Δfraction, sd)
"""
import os, re, subprocess, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DM = os.path.join(ROOT, "data", "methylation")
SUPP = os.path.join(ROOT, "4-layers null", "supp")
ENGINE = os.path.join(HERE, "methylation_contrast_adj.py")
COHORTS = ["directplus", "leipzig", "drift2"]

def run_contrast(tsv, nonegfr=False):
    """Return {tier: matchP} from the engine. nonegfr=True -> leave-eGFR-out (--nonEGFR)."""
    cmd = [sys.executable, ENGINE, tsv, "--tissue", "blood"] + (["--nonEGFR"] if nonegfr else [])
    out = subprocess.run(cmd, capture_output=True, text=True).stdout
    res = {}
    for ln in out.splitlines():
        parts = ln.split("|")
        if len(parts) == 5 and parts[0].split() and parts[0].split()[0] in ("mr_sig", "smr_sig", "smr_primary", "smr_heidi"):
            tier = parts[0].split()[0]
            # `.split()[0]`, NOT `float(parts[3])`. The 2026-08-02 engine rewrite appended the
            # draw IQR to this field -- it now prints "0.0455 [0.0275,0.0747]" where it used to
            # print "0.0455". The bare float() began raising ValueError on EVERY tier, the bare
            # `except ValueError: pass` swallowed it, run_contrast returned {} twelve times, and
            # this script wrote an all-empty S_cellcomp_contrast.tsv AND EXITED 0. A parser
            # written against one version of a producer is a stale gate the moment the producer
            # changes its output; the `pass` is what made it silent.
            try:
                res[tier] = float(parts[3].split()[0])
            except (ValueError, IndexError) as e:
                raise SystemExit(f"cannot parse matched P from engine line: {ln!r} ({e})")
    # An empty parse must be fatal. Returning {} produced a table of blanks that looked like a
    # successful run, and the downstream nanmin() then reported "SOME significant after FDR"
    # from an all-NaN column.
    if not res:
        raise SystemExit(
            f"parsed NO tiers from the engine for {os.path.basename(tsv)} "
            f"(nonegfr={nonegfr}). The engine's output format has changed again -- fix this "
            f"parser rather than letting it return an empty result.\n--- engine stdout ---\n"
            + "\n".join(out.splitlines()[-25:]))
    return res

rows = []
for coh in COHORTS:
    pu = os.path.join(DM, f"_cellsens_unadj_{coh}.tsv"); pa = os.path.join(DM, f"_cellsens_celladj_{coh}.tsv")
    if not (os.path.exists(pu) and os.path.exists(pa)):
        print(f"!! {coh}: sensitivity tables missing — run cellcomp_sensitivity.py {coh}"); continue
    for cfg, nz in [("eGFR_inclusive", False), ("leave_eGFR_out", True)]:
        un = run_contrast(pu, nz); ad = run_contrast(pa, nz)
        for tier in ("mr_sig", "smr_sig", "smr_primary", "smr_heidi"):
            rows.append(dict(cohort=coh, config=cfg, tier=tier, matchP_unadj=un.get(tier), matchP_celladj=ad.get(tier)))
        print(f"{coh}/{cfg}: unadj {un}  celladj {ad}")

df = pd.DataFrame(rows)
# BH-FDR across the cell-adjusted family, WITHIN each config (eGFR-inclusive vs leave-eGFR-out)
df["q_celladj"] = np.nan
for cfg, idx in df.groupby("config").groups.items():
    p = df.loc[idx, "matchP_celladj"].to_numpy(float); m = int(np.isfinite(p).sum())
    order = np.argsort(np.where(np.isfinite(p), p, np.inf)); q = np.full(len(p), np.nan); run = 1.0
    for rank, j in enumerate(order[:m][::-1]):
        run = min(run, p[j] * m / (m - rank)); q[j] = run
    df.loc[idx, "q_celladj"] = q
os.makedirs(SUPP, exist_ok=True)
df.to_csv(os.path.join(SUPP, "S_cellcomp_contrast.tsv"), sep="\t", index=False)
# S10a is the SHIPPED name of this same table (Additional file 1 table 10, Additional file 2
# sheet S10a, and Figure 4 panel e all read S10a_cellcomp_contrast.tsv). It used to be a MANUAL
# copy, so when this script was re-run the shipped one did not move -- which is exactly how
# S10a came to ship 2026-06-25 values against a 2026-08-03 engine. Write both from one object.
df.to_csv(os.path.join(SUPP, "S10a_cellcomp_contrast.tsv"), sep="\t", index=False)

# fraction summary
fr_rows = []
import importlib.util
spec = importlib.util.spec_from_file_location("cs", os.path.join(HERE, "cellcomp_sensitivity.py"))
for coh in COHORTS:
    fp = os.path.join(DM, f"cellfrac_{coh}.tsv")
    if not os.path.exists(fp): continue
    fr = pd.read_csv(fp, sep="\t", index_col=0)
    fr = fr[~fr.index.duplicated(keep="first")]
    # pair via the same adapter logic
    cs = __import__("cellcomp_sensitivity") if False else None
    # reuse pairing by re-deriving from the sensitivity engine's CFG
    sys.path.insert(0, HERE)
    import cellcomp_sensitivity as CS
    cfg = CS.CFG[coh]
    cols = list(fr.index)
    cmap = CS.col_map_drift2(cols) if coh == "drift2" else CS.col_map_sheet(cols, cfg)
    pre = {}; post = {}
    for c, (s, isb) in cmap.items():
        (pre if isb else post)[s] = c
    subs = sorted(set(pre) & set(post))
    d = fr.reindex([post[s] for s in subs]).to_numpy(float) - fr.reindex([pre[s] for s in subs]).to_numpy(float)
    for j, ct in enumerate(fr.columns):
        fr_rows.append(dict(cohort=coh, cell_type=ct, mean_delta=round(float(np.nanmean(d[:, j])), 5),
                            sd_delta=round(float(np.nanstd(d[:, j])), 5), n_pairs=len(subs)))
pd.DataFrame(fr_rows).to_csv(os.path.join(SUPP, "S_cellcomp_fractions.tsv"), sep="\t", index=False)
print("\n# cell-adjusted matched-P, BH-FDR within the 12-test family:")
print(df.to_string(index=False))
# Refuse to summarise a table that is not fully populated. An all-NaN column made nanmin()
# return nan, and `nan >= 0.05` is False, so the line below printed "SOME significant after FDR"
# off a table of blanks -- a check whose failure mode is to report the ALARMING answer from no
# data at all. Assert the table is complete before saying anything about it.
_bad = int(df["q_celladj"].isna().sum() + df["matchP_unadj"].isna().sum()
           + df["matchP_celladj"].isna().sum())
if _bad or len(df) != len(COHORTS) * 2 * 4:
    raise SystemExit(f"refusing to summarise: {len(df)} rows (expected "
                     f"{len(COHORTS) * 2 * 4}) with {_bad} empty cell(s)")
_minq = float(np.nanmin(df["q_celladj"]))
print(f"\n# min q (cell-adjusted, overall across both config families) = {_minq:.3f}  -> {'NONE significant' if _minq >= 0.05 else 'SOME significant'} after FDR")
print("# wrote supp/S_cellcomp_contrast.tsv , supp/S_cellcomp_fractions.tsv")
