#!/usr/bin/env python
"""Build Table 1 (study characteristics) + Table 2 (13-analysis results) for the main paper.
Table 2 is fully data-grounded (magnitude_effects.csv + canonical permutation P per cell).
Table 1 is curated; cells not directly in our data files are flagged [confirm vs source].
Outputs: TABLES.md (+ table1.tsv, table2.tsv)."""
import os, csv
import pandas as pd, numpy as np

HERE = os.path.dirname(__file__); SD = os.path.join(HERE, "source_data")
mag = pd.read_csv(os.path.join(SD, "magnitude_effects.csv"))

# canonical permutation P per cell (sourced from frozen files; see provenance comments)
PERM = {  # (layer,label) -> (perm_p, source)
 # methylome P reported at the mr_sig tier to match the mr_sig matched Cliff's delta shown in Fig 2 / magnitude_effects.csv (same tier; all matched P > 0.05)
 ("methylation","DIRECT-PLUS (diet)"): (0.0675,"methylation_contrast_summary mr_sig matched (same tier as the Fig 2 delta)"),
 ("methylation","PREDIMED (diet)"):    (0.282,"methylation_contrast_summary mr_sig matched"),
 ("methylation","Leipzig (bariatric)"):(0.176,"methylation_contrast_summary mr_sig matched"),
 ("methylation","DRIFT2 (behavioral)"):(0.580,"methylation_contrast_summary mr_sig matched"),
 ("methylation","Benton (RYGB)"):      (0.628,"methylation_contrast_summary mr_sig matched"),
 ("proteome","Olink/BBS (bariatric)"): (0.588,"proteome_primary_contrast coloc leave-eGFR-out"),
 ("proteome","SomaScan/DiRECT (diet)"):(0.495,"proteome_trackB MR-tier non-eGFR (dedicated n=78)"),
 ("proteome","Olink/EMPEROR (SGLT2i)"):(0.718,"emperor_contrast magnitude"),
 ("transcriptome","liver (diet+bariatric)"):(0.810,"tier1_hardened raw coloc-gated"),
 ("transcriptome","adipose CR (GSE84046)"):(0.412,"adipose_contrast non-eGFR"),
 ("metabolite","Bagheri (bariatric)"): (0.559,"metabolome_contrast leave-eGFR-out"),
 ("metabolite","BBS (bariatric)"):     (0.978,"metabolome_contrast leave-eGFR-out"),
 ("metabolite","DiRECT (diet)"):       (0.074,"metabolome_contrast leave-eGFR-out"),
}
SENS = {
 "DIRECT-PLUS (diet)":"variance-matched (mr_sig) δ; feature-level CI excludes 0 but label-permutation P non-significant (0.068; anticonservative under co-methylation-block dependence); leave-eGFR-out signal explained by cell composition (Suppl. Table S10)",
 "PREDIMED (diet)":"null; underpowered (n=36)", "Leipzig (bariatric)":"null after matching (n=18)",
 "DRIFT2 (behavioral)":"null; underpowered, weak perturbation", "Benton (RYGB)":"raw persistence=confound; null after matching",
 "Olink/BBS (bariatric)":"null; robust to PAV removal", "SomaScan/DiRECT (diet)":"null; leave-eGFR-out primary (figure n=85; dedicated test n=78)",
 "Olink/EMPEROR (SGLT2i)":"null; kidney/HF subset P=0.99", "liver (diet+bariatric)":"null; raw and coloc-gated",
 "adipose CR (GSE84046)":"null; tissue-matched eQTL", "Bagheri (bariatric)":"null; robust to wmed/Egger",
 "BBS (bariatric)":"null", "DiRECT (diet)":"trend (respond-more); not in pleiotropy-filtered tier (P=0.20)",
}
LAYMAP = {"methylation":"Methylome","proteome":"Proteome","transcriptome":"Transcriptome","metabolite":"Metabolome"}

def equiv(lo, hi):
    upper = max(abs(lo), abs(hi))
    crosses0 = lo < 0 < hi
    if upper < 0.10 and crosses0:  return "feature-level interval inconsistent with a rank advantage ≥ 0.10 (dependence caveat applies)"
    if crosses0:                   return f"inconclusive (compatible with up to ±{upper:.2f})"
    return f"δ ≠ 0 at 95% (≤ {upper:.2f}); see sensitivity"

ORDER = ["proteome","transcriptome","metabolite","methylation"]
mag["ord"] = mag.layer.map({l:i for i,l in enumerate(ORDER)})
mag = mag.sort_values(["ord","label"])
def interp(layer, lo, hi, pp_str):
    # Condensed main-table verdict (v6.2); full definitions are in the table note.
    if layer == "methylation":
        if lo > 0 or hi < 0:   # CI excludes 0 — the DIRECT-PLUS feature-level cell
            return "off-null (descriptive)"
        return "null (bounded)"
    return "no preferential response"
t2 = []
for _, r in mag.iterrows():
    pp, _src = PERM[(r.layer, r.label)]
    pp_str = f"{pp:.2f}" if pp >= 0.1 else f"{pp:.3f}"
    d = f"{r.cliffs_delta:+.3f} [{r.ci_lo:+.3f}, {r.ci_hi:+.3f}]"
    t2.append({"Layer": LAYMAP[r.layer], "Analysis": r.label, "Tissue": r.tissue,
               "n (nom/comp)": f"{int(r.n_causal)}/{int(r.n_byst)}",
               "Cliff's δ (95% CI)": d, "perm P": pp_str,
               "Verdict": interp(r.layer, r.ci_lo, r.ci_hi, pp_str)})
t2 = pd.DataFrame(t2)
t2.to_csv(os.path.join(HERE, "table2.tsv"), sep="\t", index=False)

# ---------------- TABLE 1 (curated; [c] = confirm vs source publication) ----------------
T1COLS = ["Layer / platform","Cohort","Intervention (class)","Tissue","N paired","Estimand","Achieved weight/anthropometric change","Ancestry"]
c = "[confirm]"
t1 = [  # promoted from TABLE1_CANDIDATE.md (2026-06-26): cohort-paper values, sample types corrected, ancestry de-quoted; genuine unknowns keep [confirm]
 ["Proteome / SomaScan","DiRECT","Caloric restriction (diet)","Plasma","146 (intervention arm; 292 total)","Within-person Δ (RCT active arm)","−10.0 kg (SD 8.0); BMI −3.50 kg/m²","~98% White (overall ITT)"],
 ["Proteome / Olink","By-Band-Sleeve","Bariatric surgery","Plasma","118","Within-person Δ","~BMI −10 kg/m² expected","White (British/Irish) 93%, Other 7%"],
 ["Proteome / SomaScan","STEP","Semaglutide (GLP-1RA)","Serum","1,133 (STEP 1, post-QC)","Randomized treatment vs placebo","−14.9% vs −2.4% placebo (68 wk)","White 75.1%, Asian 12.4%, Black 5.0%, Other 7.6%"],
 ["Proteome / Olink","EMPEROR","Empagliflozin (SGLT2i)","Plasma","1,134 (pooled)","Randomized treatment vs placebo (heart failure)","~1.0–1.3 kg vs placebo","White ~85%"],
 ["Proteome","HERITAGE","Exercise training","Plasma","654","Within-person Δ","Small by design (no weight-loss target)","European ~65% (n=424), African ~35% (n=230)"],
 ["Transcriptome","GSE83452","Diet + bariatric","Liver","79 (38 diet + 41 bariatric)","Within-person Δ","Not reported per arm (gastric bypass substantial; lifestyle minimal; 1-yr)","Not reported (single-centre, Antwerp, Belgium)"],
 ["Transcriptome","GSE84046","Energy restriction (high- vs normal-protein)","Subcut. adipose","22 (10 HP + 12 NP)","Randomized arms","−8.9 kg (HP) / −9.1 kg (NP), 12 wk","Not reported (single-centre, Wageningen, Netherlands)"],
 ["Methylome / EPIC","DIRECT-PLUS","Mediterranean diet","Blood","256","Within-person Δ (RCT arm)","−3.9% Green-MED / −2.83% MED / −0.78% HDG, 18 mo","Not reported (single-centre, Israel); 228 M / 28 F"],
 ["Methylome","PREDIMED (Arpón subset)","Mediterranean diet","Blood","36","Within-person Δ","Not a weight-loss intervention (ad-libitum MedDiet; minimal/not reported)","Spanish (PREDIMED-Navarra, high-CV-risk)"],
 ["Methylome / EPIC","Leipzig","Bariatric surgery","Blood","18 (9 discovery + 9 validation)","Within-person Δ","BMI −15.2 (discovery) to −18.2 (validation) kg/m²; EBL 55.5–63.8%","Not reported (single-centre, Leipzig, Germany)"],
 ["Methylome / EPIC","DRIFT2","Behavioral","Blood","62 (GSE240184; analytic; GEO 64, paper 47)","Within-person Δ","−5.8 ± 3.8 kg at 3 mo","White 89.8%, Black 6.8%, Asian 3.4%"],
 ["Methylome / 450K","Benton","Roux-en-Y gastric bypass","Subcut. adipose","15 (women)","Within-person Δ","123.9→76.2 kg (~−48 kg); BMI 47.6→29.3","Not reported (single-centre, Wellington, New Zealand)"],
 ["Metabolome / Metabolon","Bagheri / Tanriverdi","Sleeve + RYGB (bariatric)","Plasma","104 baseline (98 at 3 mo, 78 at 12 mo); 77 SG + 27 RYGB","Within-person Δ","BMI 45.6→33.1 at 12 mo (ΔBMI −12.5; ≈27% reduction); ≈19% at 3 mo","White 82.7%, African American 9.6%, Hispanic 7.7%"],
 ["Metabolome / Metabolon","By-Band-Sleeve (Corbin)","Bariatric surgery","Serum","414 (paired metabolome; Smith)","Within-person Δ","130→103 kg (~−27 kg, ~−21%)","White 86%"],
 ["Metabolome / Metabolon","DiRECT (Corbin)","Caloric restriction (diet)","Serum","261 (117 intervention + 144 control)","Within-person Δ","−10.0 kg (SD 8.0) intervention","~98% White (overall ITT)"],
]
t1df = pd.DataFrame(t1, columns=T1COLS); t1df.to_csv(os.path.join(HERE,"table1.tsv"), sep="\t", index=False)

def md_table(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(c.replace("_"," ") for c in cols) + " |",
           "| " + " | ".join("---" for _ in cols) + " |"]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(out)

with open(os.path.join(HERE,"TABLES.md"),"w",encoding="utf-8") as f:
    f.write("# Main tables\n\n")
    f.write("## Table 1. Study characteristics — cohorts, interventions, and intervention data.\n\n")
    f.write(md_table(t1df) + "\n\n")
    f.write("*\"Not reported\" indicates the source publication does not state participant ancestry. "
            "Estimand distinguishes within-person paired change from randomized treatment-vs-control. "
            "Interventions are analysed as separate strata, not pooled as one \"weight loss\" effect.*\n\n")
    f.write("## Table 2. The 13 nominated-vs-comparison response-magnitude analyses.\n\n")
    f.write(md_table(t2) + "\n\n")
    f.write("*Cliff's δ (nominated vs comparison response magnitude; 0 under the null) with bootstrap 95% CI and the "
            "label-permutation P, per analysis. n (nom/comp) = nominated/comparison features entering each contrast; for the "
            "methylome these are CpG counts (participant pairs are in Table 1), and the permutation P is at the MR-significant "
            "tier to match the displayed variance-matched δ. Verdict codes: 'no preferential response' = inconclusive, with no "
            "label-permutation evidence of preferential response (the smaller proteome and transcriptome analyses remain "
            "compatible with modest differences); 'null (bounded)' = feature-level interval excludes a rank advantage ≥ 0.10 "
            "(small-effect threshold), dependence caveat applies; 'off-null (descriptive)' = feature-level CI excludes zero but "
            "the label-permutation P is non-significant (0.068), descriptive only. Verdicts are descriptive: feature-level intervals are "
            "anticonservative under feature dependence and are not formal equivalence/exclusion bounds. Per-analysis sensitivity "
            "analyses (leave-eGFR-out, per-outcome-balanced, pleiotropy filters, variance-matching tiers, cell-composition "
            "adjustment) are detailed in the Master Analysis Specification. Provenance: the proteome SomaScan contrast is at "
            "SomaScan assay granularity (n nominated = 85; UniProt-collapsed = 78 for the dedicated permutation test); the "
            "By-Band-Sleeve metabolome comparison is the robust-tested non-nominated set (n = 300).*\n")

print("wrote TABLES.md, table1.tsv, table2.tsv")
print(f"Table 1 rows: {len(t1df)} | Table 2 cells: {len(t2)} | "
      f"all perm P present: {all((l,lab) in PERM for l,lab in zip(mag.layer,mag.label))} | "
      f"no pipes in cells: {not t2.apply(lambda r: any('|' in str(v) for v in r), axis=1).any()}")
