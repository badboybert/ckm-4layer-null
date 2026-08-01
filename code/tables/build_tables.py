#!/usr/bin/env python
"""Build Table 1 (study characteristics) + Table 2 (13-analysis results) for the main paper.
Table 2 is fully data-grounded (magnitude_effects.csv + canonical permutation P per cell).
Table 1 is curated; cells not directly in our data files are flagged [confirm vs source].
Outputs: TABLES.md (+ table1.tsv, table2.tsv)."""
import os, csv, re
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

# Typography + house style live HERE, in the generator. They used to live only in the
# hand-edited copy under "submission package/04_main_tables/", so `python build_tables.py`
# silently reverted them (headers, true minus, the HERITAGE platform) -- the same
# regenerate-reverts-a-fix trap that bit build_si.py. Confirmed 2026-07-27 by diffing the
# generator's output against the shipped merged .docx.
def MINUS(s: str) -> str:
    """ASCII hyphen-minus -> U+2212 MINUS SIGN, for numeric cells only."""
    return s.replace("-", "−")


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
               "N features (nom./comp.)": f"{int(r.n_causal)}/{int(r.n_byst)}",
               "Cliff's δ (95% CI)": MINUS(d), "Permutation P": pp_str,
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
 ["Proteome / SomaScan","HERITAGE","Exercise training","Plasma","654","Within-person Δ","Small by design (no weight-loss target)","European ~65% (n=424), African ~35% (n=230)"],
 ["Transcriptome","GSE83452","Diet + bariatric","Liver","79 (38 diet + 41 bariatric)","Within-person Δ","Not reported per arm (gastric bypass substantial; lifestyle minimal; 1-yr)","Not reported (single-center, Antwerp, Belgium)"],
 ["Transcriptome","GSE84046","Energy restriction (high- vs normal-protein)","Subcut. adipose","22 (10 HP + 12 NP)","Randomized arms","−8.9 kg (HP) / −9.1 kg (NP), 12 wk","Not reported (single-center, Wageningen, Netherlands)"],
 ["Methylome / EPIC","DIRECT-PLUS","Mediterranean diet","Blood","256","Within-person Δ (RCT arm)","−3.9% Green-MED / −2.83% MED / −0.78% HDG, 18 mo","Not reported (single-center, Israel); 228 M / 28 F"],
 ["Methylome","PREDIMED (Arpón subset)","Mediterranean diet","Blood","36","Within-person Δ","Not a weight-loss intervention (ad-libitum Mediterranean diet; minimal/not reported)","Spanish (PREDIMED-Navarra, high-CV-risk)"],
 ["Methylome / EPIC","Leipzig","Bariatric surgery","Blood","18 (9 discovery + 9 validation)","Within-person Δ","BMI −15.2 (discovery) to −18.2 (validation) kg/m²; EBL 55.5–63.8%","Not reported (single-center, Leipzig, Germany)"],
 ["Methylome / EPIC","DRIFT2","Behavioral","Blood","62 (GSE240184; analytic; GEO 64, paper 47)","Within-person Δ","−5.8 ± 3.8 kg at 3 mo","White 89.8%, Black 6.8%, Asian 3.4%"],
 ["Methylome / 450K","Benton","Roux-en-Y gastric bypass","Subcut. adipose","15 (women)","Within-person Δ","123.9→76.2 kg (~−48 kg); BMI 47.6→29.3","Not reported (single-center, Wellington, New Zealand)"],
 ["Metabolome / Metabolon","Bagheri / Tanriverdi","Sleeve + RYGB (bariatric)","Plasma","104 baseline (98 at 3 mo, 78 at 12 mo); 77 SG + 27 RYGB","Within-person Δ","BMI 45.6→33.1 at 12 mo (ΔBMI −12.5; ≈27% reduction); ≈19% at 3 mo","White 82.7%, African American 9.6%, Hispanic 7.7%"],
 ["Metabolome / Metabolon","By-Band-Sleeve (Smith)","Bariatric surgery","Serum","414 (paired metabolome; Smith)","Within-person Δ","130→103 kg (~−27 kg, ~−21%)","White 86%"],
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

# Shorthand that appears in the table CELLS and nowhere else, so the manuscript's List of
# abbreviations does not carry it. Defined in the table's own footnote, which is where a
# reader looks. Terms already in the manuscript list (RYGB, SD, CI, EPIC, 450K) are NOT
# repeated here -- a fact stated twice is a fact that can drift.
# EBL is the one that had to be looked up rather than guessed: Muller et al. EBioMedicine
# 2024 (doi:10.1016/j.ebiom.2024.105242) defines it as excess *BMI* loss, not the "excess
# body weight loss" the acronym is usually expanded to in bariatric papers.
T1_ABBREV = {
    "BMI": "body-mass index", "CV": "cardiovascular", "EBL": "excess BMI loss",
    "GLP-1RA": "glucagon-like peptide-1 receptor agonist",
    "HDG": "healthy dietary guidelines", "HP": "high protein",
    "ITT": "intention-to-treat", "MED": "Mediterranean diet", "NP": "normal protein",
    "QC": "quality control", "RCT": "randomized controlled trial",
    "SG": "sleeve gastrectomy", "SGLT2i": "sodium-glucose cotransporter-2 inhibitor",
}
# "caloric (energy) restriction" reconciles the analysis label carried in
# magnitude_effects.csv ("adipose CR") with how Table 1 describes the same trial
# ("Energy restriction, high- vs normal-protein"); they are the same intervention.
T2_ABBREV = {"BBS": "By-Band-Sleeve", "CR": "caloric (energy) restriction"}


def abbrev_note(d: dict) -> str:
    return "*Abbreviations:* " + "; ".join(f"{k}, {v}" for k, v in sorted(d.items())) + "."


T1_TITLE = "Table 1. Study characteristics — cohorts, interventions, and intervention data."
T2_TITLE = "Table 2. The 13 nominated-vs-comparison response-magnitude analyses."
T1_NOTE = ("*\"Not reported\" indicates the source publication does not state participant ancestry. "
           "Estimand distinguishes within-person paired change from randomized treatment-vs-control. "
           "Interventions are analyzed as separate strata, not pooled as one \"weight loss\" effect.*")
# Three labelled paragraphs, not one blob (B2 polish; lived only in the package copy).
T2_NOTE = (
    "**Effect estimates.** Cliff's δ (nominated vs comparison response magnitude; 0 under the null) with "
    "bootstrap 95% CI and the label-permutation P, per analysis. N features (nom./comp.) = "
    "nominated/comparison features entering each contrast; for the methylome these are CpG counts "
    "(participant pairs are in Table 1), and the permutation P is at the MR-significant tier to match the "
    "displayed variance-matched δ.\n\n"
    "**Verdict codes.** 'no preferential response' = inconclusive, with no label-permutation evidence of "
    "preferential response (the smaller proteome and transcriptome analyses remain compatible with modest "
    "differences); 'null (bounded)' = feature-level interval excludes a rank advantage ≥ 0.10 (small-effect "
    "threshold), dependence caveat applies; 'off-null (descriptive)' = feature-level CI excludes zero but the "
    "label-permutation P is non-significant (0.068), descriptive only. All verdicts are descriptive: "
    "feature-level intervals are anticonservative under feature dependence and are not formal "
    "equivalence/exclusion bounds.\n\n"
    "**Sensitivity and provenance.** Per-analysis sensitivity analyses (leave-eGFR-out, per-outcome-balanced, "
    "pleiotropy filters, variance-matching tiers, cell-composition adjustment) are detailed in the Master "
    "Analysis Specification; the proteome SomaScan contrast is at SomaScan assay granularity (n nominated = "
    "85; UniProt-collapsed = 78 for the dedicated permutation test), and the By-Band-Sleeve metabolome "
    "comparison is the robust-tested non-nominated set (n = 300). N and Cliff's δ are taken from the "
    "per-analysis magnitude file; the label-permutation P is taken from the frozen contrast file named for "
    "that analysis in the table-generating script. Where an analysis was permuted at a different tier or "
    "feature granularity from the displayed δ — the methylome rows are permuted at the MR-significant tier, "
    "and the SomaScan proteome P is the UniProt-collapsed test — the P should be read as the significance "
    "of that stated comparison rather than of the displayed effect size.")

TABLES_MD = ("# Main tables\n\n"
             f"## {T1_TITLE}\n\n{md_table(t1df)}\n\n{T1_NOTE}\n\n{abbrev_note(T1_ABBREV)}\n\n"
             f"## {T2_TITLE}\n\n{md_table(t2)}\n\n{T2_NOTE}\n\n{abbrev_note(T2_ABBREV)}\n")

# An abbreviation defined in a footnote but absent from the table it annotates is noise;
# one used in the cells but undefined is the defect. Both are asserted.
_t1_cells = " ".join(str(v) for r in t1 for v in r) + " " + T1_TITLE
_t2_cells = " ".join(str(v) for _, r in t2.iterrows() for v in r) + " " + T2_NOTE
for _d, _txt, _w in ((T1_ABBREV, _t1_cells, "Table 1"), (T2_ABBREV, _t2_cells, "Table 2")):
    # WORD-BOUNDARY, not substring: "SG" is inside "SGLT2i", so a plain `in` test passed
    # even when every standalone use of SG had gone -- the check could not fail for it.
    _unused = [k for k in _d if not re.search(rf"(?<![A-Za-z0-9]){re.escape(k)}(?![A-Za-z0-9])", _txt)]
    assert not _unused, f"{_w} footnote defines abbreviations it never uses: {_unused}"

# ONE source for every copy. The package folder used to hold a hand-edited fork that
# carried fixes this script did not; writing both from here is what stops it recurring.
DESTS = [HERE, os.path.join(HERE, "submission package", "04_main_tables")]
# The archived repo ships the frozen TSVs beside the code that is supposed to make them.
# It did NOT: repo/source_data/table2.tsv carried the polished headers while
# repo/code/tables/build_tables.py still emitted the unpolished ones, so the archived code
# could not reproduce the archived data. Writing here is what makes that claim true.
TSV_ONLY_DESTS = [os.path.join(HERE, "repo", "source_data")]
written = []
for d in DESTS:
    if not os.path.isdir(d):
        continue
    open(os.path.join(d, "TABLES.md"), "w", encoding="utf-8", newline="\n").write(TABLES_MD)
    t1df.to_csv(os.path.join(d, "table1.tsv"), sep="\t", index=False)
    t2.to_csv(os.path.join(d, "table2.tsv"), sep="\t", index=False)
    written.append(d)
for d in TSV_ONLY_DESTS:
    if not os.path.isdir(d):
        continue
    t1df.to_csv(os.path.join(d, "table1.tsv"), sep="\t", index=False)
    t2.to_csv(os.path.join(d, "table2.tsv"), sep="\t", index=False)

# House style is asserted, not hoped for: the shared checker (CLAUDE.md 9) is the same one
# the manuscript gate uses, so the tables cannot drift back to British spelling unnoticed.
import re as _re
import prosecheck as _pc
_brit = [b for b, _ in _pc.SPELLING if _re.search(b, TABLES_MD, _re.I)]
assert not _brit, f"British spelling in the generated tables: {_brit}"
# ASCII hyphen before ANY digit, in any cell of either table -- not just the "-0.xxx" form
# that MINUS() produces. Table 1's numeric literals are hand-typed (-10.0 kg, BMI -15.2,
# -5.8 +/- 3.8 kg) and nothing checked their minus sign at all.
_ascii_minus = [c for _r in t1 for c in _r if re.search(r"(?<![\w-])-\d", str(c))]
_ascii_minus += [str(v) for _, _r in t2.iterrows() for v in _r if re.search(r"(?<![\w-])-\d", str(v))]
assert not _ascii_minus, f"ASCII hyphen-minus in a numeric cell (use U+2212): {_ascii_minus[:3]}"
assert all(open(os.path.join(d, "TABLES.md"), encoding="utf-8").read() == TABLES_MD
           for d in written), "a destination copy does not match what was generated"

print(f"wrote TABLES.md + both .tsv to {len(written)} destination(s), "
      f"and the .tsv only to {sum(os.path.isdir(d) for d in TSV_ONLY_DESTS)} more")
print(f"Table 1 rows: {len(t1df)} | Table 2 cells: {len(t2)} | "
      f"all perm P present: {all((l,lab) in PERM for l,lab in zip(mag.layer,mag.label))} | "
      f"no pipes in cells: {not t2.apply(lambda r: any('|' in str(v) for v in r), axis=1).any()} | "
      f"British spellings: {len(_brit)}")
