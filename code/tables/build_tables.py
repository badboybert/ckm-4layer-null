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
 ("methylation","DIRECT-PLUS (diet)"): (0.216,"methylation_contrast_summary smr_primary matched"),
 ("methylation","PREDIMED (diet)"):    (0.735,"methylation_contrast_summary smr_primary matched"),
 ("methylation","Leipzig (bariatric)"):(0.930,"methylation_contrast_summary smr_primary matched"),
 ("methylation","DRIFT2 (behavioral)"):(0.911,"methylation_contrast_summary smr_primary matched"),
 ("methylation","Benton (RYGB)"):      (0.436,"methylation_contrast_summary smr_primary matched"),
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
 "DIRECT-PLUS (diet)":"raw δ excludes 0 (variance confound); null after variance-matching (P=0.22); leave-eGFR-out signal explained by cell composition (Suppl. Table S10)",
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
    if upper < 0.10 and crosses0:  return "excludes a rank advantage ≥ 0.10 (well-powered null)"
    if crosses0:                   return f"inconclusive (compatible with up to ±{upper:.2f})"
    return f"δ ≠ 0 at 95% (≤ {upper:.2f}); see sensitivity"

ORDER = ["proteome","transcriptome","metabolite","methylation"]
mag["ord"] = mag.layer.map({l:i for i,l in enumerate(ORDER)})
mag = mag.sort_values(["ord","label"])
t2 = []
for _, r in mag.iterrows():
    pp, _src = PERM[(r.layer, r.label)]
    d = f"{r.cliffs_delta:+.3f} [{r.ci_lo:+.3f}, {r.ci_hi:+.3f}]"
    t2.append(dict(Layer=LAYMAP[r.layer], Analysis=r.label, Tissue=r.tissue,
                   n_nominated=int(r.n_causal), n_comparison=int(r.n_byst),
                   cliffs_delta_CI=d, perm_P=f"{pp:.2f}" if pp>=0.1 else f"{pp:.3f}",
                   small_effect_verdict=equiv(r.ci_lo, r.ci_hi), sensitivity=SENS[r.label]))
t2 = pd.DataFrame(t2)
t2.to_csv(os.path.join(HERE, "table2.tsv"), sep="\t", index=False)

# ---------------- TABLE 1 (curated; [c] = confirm vs source publication) ----------------
T1COLS = ["Layer / platform","Cohort","Intervention (class)","Tissue","N paired","Estimand","Achieved weight loss","Ancestry"]
c = "[confirm]"
t1 = [  # promoted from TABLE1_CANDIDATE.md (2026-06-26): cohort-paper values, sample types corrected, ancestry de-quoted; genuine unknowns keep [confirm]
 ["Proteome / SomaScan","DiRECT","Caloric restriction (diet)","Plasma","146 (intervention arm; 292 total)","Within-person Δ (RCT active arm)","−10.0 kg (SD 8.0); BMI −3.50 kg/m²","~98% White (overall ITT)"],
 ["Proteome / Olink","By-Band-Sleeve","Bariatric surgery","Serum","118","Within-person Δ","~BMI −10 kg/m² expected","White (British/Irish) 93%, Other 7%"],
 ["Proteome / SomaScan","STEP","Semaglutide (GLP-1RA)","Serum","1,133 (STEP 1, post-QC)","Randomized treatment vs placebo","−14.9% vs −2.4% placebo (68 wk)","White 75.1%, Asian 12.4%, Black 5.0%, Other 7.6%"],
 ["Proteome / Olink","EMPEROR","Empagliflozin (SGLT2i)","Plasma","1,134 (pooled)","Randomized treatment vs placebo (heart failure)","~1.0–1.3 kg vs placebo","White ~85%"],
 ["Proteome","HERITAGE","Exercise training","Plasma","654","Within-person Δ","Small by design (no weight-loss target)","European ~65% (n=424), African ~35% (n=230)"],
 ["Transcriptome","GSE83452","Diet + bariatric","Liver","79 (38 diet + 41 bariatric)","Within-person Δ","Per-arm not stated; bariatric large",f"Not stated (Antwerp, BE) {c}"],
 ["Transcriptome","GSE84046","Energy restriction (high- vs normal-protein)","Subcut. adipose","22 (10 HP + 12 NP)","Randomized arms","−8.9 kg (HP) / −9.1 kg (NP), 12 wk",f"Not stated (Wageningen, NL) {c}"],
 ["Methylome / EPIC","DIRECT-PLUS","Mediterranean diet","Blood","256","Within-person Δ (RCT arm)","−3.9% Green-MED / −2.83% MED / −0.78% HDG, 18 mo",f"Not stated in methylation paper {c}; 228 M / 28 F"],
 ["Methylome","PREDIMED (Arpón subset)","Mediterranean diet","Blood","36","Within-person Δ",f"Not a weight-loss target {c}","Spanish (PREDIMED-Navarra, high-CV-risk)"],
 ["Methylome / EPIC","Leipzig","Bariatric surgery","Blood",f"9 discovery + 9 validation (n=18 derived) {c}","Within-person Δ","BMI −15.2 to −18.2 kg/m²; excess-BMI-loss ~56–64%",f"Not stated (Leipzig, DE) {c}"],
 ["Methylome / EPIC","DRIFT2","Behavioral","Blood",f"64 (GSE240184; paper analytic n=47) {c}","Within-person Δ","−5.8 ± 3.8 kg at 3 mo","White 89.8%, Black 6.8%, Asian 3.4%"],
 ["Methylome / 450K","Benton","Roux-en-Y gastric bypass","Subcut. adipose","15 (women)","Within-person Δ","123.9→76.2 kg (~−48 kg); BMI 47.6→29.3",f"Not stated (New Zealand) {c}"],
 ["Metabolome / Metabolon","Bagheri / Tanriverdi","Sleeve + RYGB (bariatric)","Plasma","104 baseline (98 at 3 mo, 78 at 12 mo); 77 SG + 27 RYGB","Within-person Δ",f"Baseline BMI 45.6; %TWL not stated {c}","White 82.7%, African American 9.6%, Hispanic 7.7%"],
 ["Metabolome / Metabolon","By-Band-Sleeve (Corbin)","Bariatric surgery","Serum",f"{c} (118 is the proteome N, not the metabolome N)","Within-person Δ","130→103 kg (~−27 kg, ~−21%)","White 86%"],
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
    f.write("*[confirm] = value to verify against the source publication before submission (cohort N, achieved weight loss, ancestry detail). "
            "Estimand distinguishes within-person paired change from randomized treatment-vs-control. "
            "Interventions are analysed as separate strata, not pooled as one \"weight loss\" effect.*\n\n")
    f.write("## Table 2. The 13 nominated-vs-comparison response-magnitude analyses.\n\n")
    f.write(md_table(t2) + "\n\n")
    f.write("*Cliff's δ (nominated vs comparison response magnitude; 0 under the null) with bootstrap 95% CI, and the "
            "label-permutation P, per analysis. The small-effect verdict is a descriptive interval interpretation against a reference effect of δ=0.10 (not a formal equivalence test). "
            "n nominated / n comparison are the features entering each contrast. Independent cis loci ≈ n nominated for "
            "proteome and transcriptome (one cis gene per feature); fewer than the feature count for metabolome (shared "
            "metaboQTL hubs) and methylome (co-methylation blocks), see Methods. Permutation-P sources: per-layer frozen "
            "contrast files (source_data/). Provenance: the proteome SomaScan contrast is computed at SomaScan assay "
            "granularity (n nominated = 85; UniProt-collapsed = 78, used for the dedicated permutation test); the BBS "
            "metabolome comparison group is the robust-tested non-nominated set (n = 300), not the full measured panel.*\n")

print("wrote TABLES.md, table1.tsv, table2.tsv")
print(f"Table 1 rows: {len(t1df)} | Table 2 cells: {len(t2)} | "
      f"all perm P present: {all((l,lab) in PERM for l,lab in zip(mag.layer,mag.label))} | "
      f"no pipes in cells: {not t2.apply(lambda r: any('|' in str(v) for v in r), axis=1).any()}")
