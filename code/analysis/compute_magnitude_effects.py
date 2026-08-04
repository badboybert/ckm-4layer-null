#!/usr/bin/env python
"""
Unified cross-layer MAGNITUDE effect for the null-data forest: Cliff's delta (delta=0 null;
>0 = causal reverse MORE, <0 = persist) + bootstrap 95% CI, for the causal-vs-bystander
|reversal| contrast in EVERY layer x intervention x tissue. Unit-free -> comparable across layers.
Sanity-checked against each layer's reported median causal vs bystander.
Output: results/magnitude_effects.csv
"""
import os, glob
import numpy as np, pandas as pd
from scipy import stats

RNG = np.random.default_rng(42)
HERE = os.path.dirname(__file__); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DM = os.path.join(ROOT, "data", "methylation"); DP = os.path.join(ROOT, "data", "proteome"); DT = os.path.join(ROOT, "data", "transcriptome")

def cliffs(xc, xb, nboot=1000, capb=20000):
    xc = np.asarray(xc, float); xc = xc[~np.isnan(xc)]
    xb = np.asarray(xb, float); xb = xb[~np.isnan(xb)]
    def d(a, b):
        if len(b) > capb: b = b[RNG.choice(len(b), capb, replace=False)]
        u = stats.mannwhitneyu(a, b, alternative="two-sided").statistic
        return 2 * (u / (len(a) * len(b))) - 1
    obs = d(xc, xb)
    bs = [d(RNG.choice(xc, len(xc), replace=True), RNG.choice(xb, min(len(xb), capb), replace=True)) for _ in range(nboot)]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return obs, lo, hi, np.median(xc), np.median(xb), len(xc), len(xb)

rows = []
def add(layer, label, tissue, interv, xc, xb):
    o, lo, hi, mc, mb, nc, nb = cliffs(xc, xb)
    rows.append(dict(layer=layer, label=label, tissue=tissue, intervention=interv,
                     n_causal=nc, n_byst=nb, median_c=mc, median_b=mb,
                     cliffs_delta=o, ci_lo=lo, ci_hi=hi))
    print(f"{layer:13} {label:26} n_c={nc:5} med_c={mc:.4f} med_b={mb:.4f} delta={o:+.3f} [{lo:+.3f},{hi:+.3f}]")

# ---------- METHYLATION (smr_primary; VARIANCE-MATCHED bystanders, per the confound) ----------
M = pd.read_csv(os.path.join(DM, "cpg_causal_master.tsv"), sep="\t")[["cpg", "smr_primary_any"]]
for ds, f, interv, tis in [("DIRECT-PLUS", "directplus", "diet", "blood"), ("PREDIMED", "predimed", "diet", "blood"),
                            ("Leipzig", "leipzig", "bariatric", "blood"), ("DRIFT2", "drift2", "behavioral", "blood"),
                            ("Benton", "benton_sat", "RYGB", "adipose")]:
    r = pd.read_csv(os.path.join(DM, f + "_reversal.tsv"), sep="\t")
    D = M.merge(r, on="cpg").dropna(subset=["delta_beta", "base_sd", "base_mean"]).copy()
    D["v"] = D.delta_beta.abs(); D["extremity"] = (D.base_mean - 0.5).abs()
    D["sdb"] = pd.qcut(D.base_sd.rank(method="first"), 20, labels=False)
    D["exb"] = pd.qcut(D.extremity.rank(method="first"), 10, labels=False)
    D["stratum"] = D.sdb * 10 + D.exb
    cau = D[D.smr_primary_any]; byt = D[~D.smr_primary_any]
    bystr = {k: g.index.values for k, g in byt.groupby("stratum")}
    matched = []
    for st, g in cau.groupby("stratum"):
        pool = bystr.get(st, [])
        if len(pool): matched.extend(RNG.choice(pool, size=min(len(g) * 5, len(pool)), replace=False))
    add("methylation", f"{ds} ({interv})", tis, interv, cau.v, D.loc[matched].v)

# ---------- PROTEOME ----------
def proteome(label, revfile, instfile, causal_uni, interv):
    rev = pd.read_csv(os.path.join(DP, revfile), sep="\t")
    inst = pd.read_csv(os.path.join(DP, instfile), sep="\t")
    uni = set(inst.UniProt) & set(rev.UniProt)
    rev = rev[rev.UniProt.isin(uni)].copy(); rev["v"] = rev.rev_beta.abs()
    rev["c"] = rev.UniProt.isin(causal_uni)
    add("proteome", label, "plasma", interv, rev[rev.c].v, rev[~rev.c].v)
# Track A Olink/BBS bariatric: coloc-pass causal
cocA = pd.read_csv(os.path.join(DP, "coloc_results_primary.tsv"), sep="\t")
colocA = set(cocA[cocA.coloc_pass.astype(str).str.lower() == "true"].UniProt)
proteome("Olink/BBS (bariatric)", "reversal_olink_bbs.tsv", "ukbppp_cis_instruments.tsv", colocA, "bariatric")
# Track B SomaScan/DiRECT diet: decode MR-causal, LEAVE-eGFR-OUT (matches Results 2 primary, n~78)
dec = pd.read_csv(os.path.join(DP, "decode_causal_master.tsv"), sep="\t")
ccols = [c for c in dec.columns if c.endswith("_causal") and not c.startswith("eGFR")]
decC = set(dec[dec[ccols].astype(str).eq("True").any(axis=1) | dec[ccols].eq(True).any(axis=1)].UniProt)
proteome("SomaScan/DiRECT (diet)", "reversal_somascan_direct.tsv", "decode_cis_instruments.tsv", decC, "diet")
# EMPEROR SGLT2i: trackA MR-causal (any)
trA = pd.read_csv(os.path.join(DP, "trackA_pqtl_causal_master.tsv"), sep="\t")
ccA = [c for c in trA.columns if c.endswith("_causal")]
trAC = set(trA[trA[ccA].astype(str).eq("True").any(axis=1) | trA[ccA].eq(True).any(axis=1)].UniProt)
proteome("Olink/EMPEROR (SGLT2i)", "reversal_emperor.tsv", "ukbppp_cis_instruments.tsv", trAC, "SGLT2i")

# ---------- TRANSCRIPTOME ----------
# liver: coloc-pass symbols causal; universe = reversal marks that were MR-instrumentable
lrev = pd.read_csv(os.path.join(DT, "liver_reversal_table.tsv"), sep="\t")
inst_liver = set()
for f in glob.glob(os.path.join(DT, "liver_causal_*_final.tsv")):
    inst_liver |= set(pd.read_csv(f, sep="\t").mark_id.astype(str))
lcoc = pd.read_csv(os.path.join(DT, "coloc_results.tsv"), sep="\t")
liver_causal = set(lcoc[lcoc.coloc_pass.astype(str).str.lower() == "true"].symbol.astype(str))
lu = lrev[lrev.mark_id.astype(str).isin(inst_liver)].copy(); lu["v"] = lu.rev_beta.abs()
lu["c"] = lu.mark_id.astype(str).isin(liver_causal)
add("transcriptome", "liver (diet+bariatric)", "liver", "diet+bariatric", lu[lu.c].v, lu[~lu.c].v)
# adipose: GTEx-SAT eQTL causal x GSE84046 CR
try:
    arev = pd.read_csv(os.path.join(DT, "adipose_reversal_table.tsv"), sep="\t")
    acm = pd.read_csv(os.path.join(DT, "adipose_causal_master.tsv"), sep="\t")
    ac_col = next((c for c in acm.columns if "causal" in c.lower()), None)
    idcol = "mark_id" if "mark_id" in acm.columns else acm.columns[0]
    if ac_col:
        causal_ad = set(acm[acm[ac_col].astype(str).str.lower().isin(["true", "1"])][idcol].astype(str))
        uni = set(acm[idcol].astype(str)) & set(arev.mark_id.astype(str))
        au = arev[arev.mark_id.astype(str).isin(uni)].copy(); au["v"] = au.rev_beta.abs()
        au["c"] = au.mark_id.astype(str).isin(causal_ad)
        add("transcriptome", "adipose (caloric restr.)", "adipose", "CR", au[au.c].v, au[~au.c].v)
except Exception as e:
    print("adipose skipped:", e)

out = pd.DataFrame(rows)
out.to_csv(os.path.join(ROOT, "results", "magnitude_effects.csv"), index=False)
print("\nwrote results/magnitude_effects.csv  (", len(out), "rows )")
