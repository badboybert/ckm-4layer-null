#!/usr/bin/env python
"""Build the master analysis-specification table and the multiplicity table for the
4-layer-null manuscript (pre-submission checklist PART 3). Rows are transcribed from the
authoritative on-disk sources (table2.tsv, table1.tsv, supp/S7_directional.tsv,
source_data/stringency_robustness.csv, RE-ANALYSIS_RESULTS.md, MANUSCRIPT.md) and were. Verifier-mandated fixes are applied here:
 - master spec: n_nominated/n_comparison columns added from table2.tsv; DiRECT & HERITAGE
 estimand source-inconsistencies flagged; metaboQTL gene count reconciled to 454 (range 259-455).
 - multiplicity: B14/B15 re-cited to MANUSCRIPT.md (margin-preserving permutation), not RE-ANALYSIS B4;
 D1/D2 relabelled post-hoc (confound characterization); continuous-evidence Spearman added.
Outputs: MASTER_ANALYSIS_SPEC.{md,tsv}, MULTIPLICITY_TABLE.{md,tsv}."""
import os
H = os.path.dirname(os.path.abspath(__file__))

def write_md_tsv(stem, header, rows, preamble):
    with open(os.path.join(H, stem + ".tsv"), "w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(c) for c in r) + "\n")
    with open(os.path.join(H, stem + ".md"), "w", encoding="utf-8") as f:
        f.write(preamble)
        f.write("| " + " | ".join(header) + " |\n")
        f.write("|" + "|".join(["---"] * len(header)) + "|\n")
        for r in rows:
            f.write("| " + " | ".join(str(c).replace("|", "\\|") for c in r) + " |\n")

# ---------------------------------------------------------------------------
# 1. MASTER ANALYSIS-SPECIFICATION TABLE
# ---------------------------------------------------------------------------
spec_header = ["Analysis ID", "Layer", "Dataset/cohort", "Intervention (class)", "Tissue",
 "Participant N", "Features (nom/comp)", "Estimand", "Response metric",
 "Nomination tier", "Comparator rule", "Dependence/resampling unit",
 "Effect estimate (95% CI; perm P)", "Status"]
METAB_UNIT = "Locus/gene (~454 metaboQTL genes; range 259 first-gene to 455 union; SLCO1B1 hub=70)"
spec_rows = [
 ["M1","Proteome","By-Band-Sleeve (Olink)","Bariatric surgery","Plasma","118 (paired pre/post; Goudswaard)","20/1160","Within-person Δ","Olink NPX","Coloc-grade (PP.H4≥0.8)","nominated vs adequately-instrumented non-nominated","Feature-level (≈locus-level; 1 protein=1 cis gene)","δ=+0.049 [−0.199,+0.293]; P=0.59","primary"],
 ["M2","Proteome","EMPEROR (Olink)","SGLT2i (empagliflozin)","Plasma","1,134","183/926","Randomized treatment vs placebo (HF)","Olink NPX","Coloc-grade","nominated vs non-nominated; kidney/HF subset n=143 P=0.99","Feature-level (≈locus-level)","δ=−0.042 [−0.135,+0.051]; P=0.72","primary"],
 ["M3","Proteome","DiRECT (SomaScan/deCODE)","Caloric restriction (diet)","Plasma","292 (DiRECT; 146/146 analyzed)","85/1651","Within-person Δ (DiRECT intervention arm, post vs baseline)","SomaScan SD-units","MR-tier; leave-eGFR-out primary","nominated vs non-nominated, leave-eGFR-out (figure n=85; dedicated test n=78)","Feature-level (≈locus-level)","δ=−0.004 [−0.114,+0.111]; P=0.49","primary"],
 ["M4","Transcriptome","GSE84046","Energy restriction (high- vs normal-protein)","Subcut. adipose","22","109/3466","Within-person Δ (both randomized arms pooled)","log2 fold-change","MR-tier, tissue-matched adipose eQTL; leave-eGFR-out","nominated vs non-nominated, leave-eGFR-out","Feature-level (gene)","δ=−0.076 [−0.180,+0.031]; P=0.41","primary"],
 ["M5","Transcriptome","GSE83452","Diet + bariatric","Liver","79","25/1325","Within-person Δ","log2 fold-change","Coloc-gated","nominated vs non-nominated (raw and coloc-gated)","Feature-level (gene)","δ=−0.053 [−0.264,+0.153]; P=0.81","primary"],
 ["M6","Metabolome","By-Band-Sleeve (Smith, Metabolon)","Bariatric surgery","Serum","414 paired (+44 sub-study; Smith)","255/300","Within-person Δ","Metabolon SD","MR-tier; leave-eGFR-out","nominated vs non-nominated, leave-eGFR-out",METAB_UNIT,"δ=+0.009 [−0.085,+0.102]; P=0.98","primary"],
 ["M7","Metabolome","Bagheri/Tanriverdi (Metabolon)","Sleeve + RYGB (bariatric)","Plasma","104","164/165","Within-person Δ","Metabolon SD","MR-tier; leave-eGFR-out","nominated vs non-nominated, leave-eGFR-out (robust to wmed/Egger)",METAB_UNIT,"δ=−0.046 [−0.174,+0.083]; P=0.56","primary"],
 ["M8","Metabolome","DiRECT (Corbin, Metabolon)","Caloric restriction (diet)","Serum","261 (DiRECT; 117 intervention / 144 control)","207/232","Within-person Δ (DiRECT intervention arm, post vs baseline)","Metabolon SD","MR-tier; leave-eGFR-out","nominated vs non-nominated, leave-eGFR-out (not in pleiotropy-filtered tier, P=0.20)",METAB_UNIT,"δ=+0.070 [−0.032,+0.180]; P=0.074 (trend, respond-more)","primary"],  # M8 N reconciled to Table 1
 ["M9","Methylome","Benton","RYGB (bariatric)","Subcut. adipose","15","1518/7590","Within-person Δ","|Δβ|","SMR/HEIDI; baseline-variance-matched primary","nominated vs variance-matched non-nominated (raw persistence=confound)","Feature-level; co-methylation blocks NOT yet resampled","δ=−0.017 [−0.049,+0.015]; P=0.63 (mr_sig)","primary"],
 ["M10","Methylome","DIRECT-PLUS","Mediterranean diet","Blood","256","1531/7650","Within-person Δ (RCT arm)","|Δβ|","SMR/HEIDI; baseline-variance-matched primary","Nominated versus variance-matched non-nominated features; SMR-primary headline contrast; the pooled 40-draw interval includes zero","Feature-level; co-methylation blocks NOT yet resampled","δ=+0.033 [+0.001,+0.065]; P=0.068 (mr_sig)","primary"],
 ["M11","Methylome","DRIFT2","Behavioral","Blood","62","1503/7513","Within-person Δ","|Δβ|","SMR/HEIDI; variance-matched","nominated vs variance-matched non-nominated (underpowered, weak perturbation)","Feature-level; co-methylation blocks NOT yet resampled","δ=−0.008 [−0.039,+0.023]; P=0.58 (mr_sig)","primary"],
 ["M12","Methylome","Leipzig","Bariatric surgery","Blood","18","1530/7650","Within-person Δ","|Δβ|","SMR/HEIDI; variance-matched","nominated vs variance-matched non-nominated (null after matching, n=18)","Feature-level; co-methylation blocks NOT yet resampled","δ=−0.016 [−0.045,+0.016]; P=0.18 (mr_sig)","primary"],
 ["M13","Methylome","PREDIMED","Mediterranean diet","Blood","36","1639/8190","Within-person Δ","|Δβ|","SMR/HEIDI; variance-matched","nominated vs variance-matched non-nominated (underpowered, n=36)","Feature-level; co-methylation blocks NOT yet resampled","δ=+0.002 [−0.029,+0.032]; P=0.28 (mr_sig)","primary"],
 ["D1","All 4 layers","All response cohorts","Diet/bariatric/SGLT2i (pooled axis)","Plasma/serum/blood/adipose/liver","(see M1–M13)","(per stratum)","Direction-only harmonized","Restorative call (moves opposite MR disease direction)","Layer-specific nomination","restorative fraction + nominated-vs-comparison OR (Mantel–Haenszel)","Feature-level","Olink coloc 70% vs 49%; SomaScan 57% vs 47% (margin-preserving permutation P=0.12; see D3)","secondary (exploratory)"],
 ["D2","Proteome + all strata","per S7 strata","as above","Plasma + others","per stratum","(per stratum)","Direction-only","nominated restorative fraction vs null 0.5","Coloc-grade & MR-tier","one-group binomial vs 0.5 (B4 redesign)","Feature-level","Olink coloc 14/20=70% P=0.115; SomaScan 48/84=57% P=0.23; only PREDIMED P<0.05 (below 50%)","post-hoc"],
 ["D3","Proteome","SomaScan + Olink","as above","Plasma","n=84 / n=20","84 / 20","Direction-only","margin-preserving permutation (shuffles disease signs)","Coloc-grade & MR-tier","margin-preserving permutation null","Feature-level","SomaScan P=0.12; Olink one-group P=0.12","post-hoc"],
 ["N1","Cross-layer (node)","Genes nominated in ≥2 layers","n/a","n/a (gene nodes)","74 genes / 84 layer-pairs","—","Restorative-call concordance","Concordant restorative call across layer-pairs","≥2-layer nomination","within-node permutation preserving each layer's marginal restorative rate","Node/layer-pair","45/84=54% [43–64%]; P=0.29","secondary (exploratory)"],
 ["N2","Cross-layer (node)","Methylome-excluded layer-pairs","n/a","n/a","17 layer-pairs","—","Restorative-call concordance","as N1, methylome excluded","≥2-layer nomination","within-node permutation","Node/layer-pair","13/17=76%; P=0.05 (metabolite–protein 8/10); hypothesis-generating","exploratory"],
 ["S1","All 13 (synthesis)","Pooled M1–M13","all","all","n/a","—","n/a","DerSimonian–Laird RE pool of Cliff's δ","n/a","n/a","Per-analysis δ (inverse-sq-bootstrap-SE wt)","pooled δ=−0.003 [−0.016,+0.010]; I²=0%; τ²≈0","post-hoc"],
 ["S2","Proteome (synthesis)","Instrumented proteins","diet/bariatric","Plasma","n/a","—","n/a","Spearman: −log10(min q) vs response magnitude","MR-tier","continuous evidence vs response","Feature-level","ρ=−0.03, P=0.31","post-hoc"],
 ["S3","Methylome (sensitivity)","All 5 methylome cohorts","diet/bariatric/behavioral","Blood/adipose","(see M9–M13)","—","n/a","Baseline-SD Mann–Whitney + island/promoter enrichment","SMR/HEIDI","nominated vs comparison baseline variance & genomic context","Feature-level","island OR≈1.20; promoter OR≈1.31 P=2×10⁻⁸; baseline-SD MWU P=1.7×10⁻⁶–4×10⁻³; within-island P=0.24","post-hoc (confound characterization)"],
 ["S4","Metabolome (sensitivity)","M6–M8 metaboQTL genes","bariatric/diet","Serum","n/a","—","n/a","Gene-block clustering / effective-N","MR-tier","feature- vs gene-level resampling",METAB_UNIT,"CIs ~1.2–1.6× wider; every contrast stays null","post-hoc"],
 ["S5","Multi-intervention (sensitivity)","EMPEROR, STEP, HERITAGE (pharmacologic + exercise checks)","SGLT2i / GLP-1RA / exercise","Plasma","see M2/X1/X2","—","EMPEROR/STEP tx-vs-control; HERITAGE within-person Δ","per-feature Δ","layer-specific","Pharmacologic/exercise sensitivity strata (B2)","Feature-level","null across all (P=0.72, 0.99; exercise restorative 61% vs 49%, OR 1.64, P=0.18)","post-hoc"],
 ["S6","Proteome + Metabolome (sensitivity)","nominated vs comparison instruments","diet/bariatric","Plasma/serum","n/a","—","n/a","Baseline-property / instrument-strength balance","leave-eGFR-out & MR-tier","nominated vs comparison cis-F balance","Feature-level","Proteome F 800 vs 373 (leave-eGFR-out, P<0.001); eGFR-incl 454 vs 378 P=0.028; metabolome #inst 2 vs 2 P=0.053","post-hoc"],
 ["S7","Proteome + Metabolome (diagnostics)","deCODE / Chen-CLSA instruments","n/a","n/a","n/a","—","n/a","Instrument diagnostics (medF, %F>10, %multi)","n/a","n/a","Feature-level","Proteome medF 367 (min 36), 100% F>10, 71.9% multi; Metabolome medF 85 (min 38), 100% F>10, 39% single","post-hoc"],
 ["X1","Proteome","STEP (SomaScan)","Semaglutide (GLP-1RA)","Plasma","1,956 (STEP 1: 1,311 + STEP 2: 645)","—","Randomized treatment vs placebo","SomaScan SD-units","layer-specific","response-enrichment check (NOT a magnitude cell)","Feature-level","response-enrichment only; no preferential response","exploratory"],
 ["X2","Proteome","HERITAGE","Exercise training","Plasma","654","—","Within-person Δ (single-arm exercise training, post vs baseline)","SomaScan SD-units","layer-specific","response-enrichment check (NOT a magnitude cell)","Feature-level","nominated 61% vs comparison 49% restorative, OR 1.64 [0.79–3.40], P=0.18 (no significant preferential response)","exploratory"],
]
spec_preamble = """# Master analysis-specification table — 4-layer-null manuscript

One row per distinct analysis. Built by `build_reporting_tables.py` from the authoritative on-disk
sources (`table2.tsv` = M1–M13 verbatim; `table1.tsv` = participant N/estimand/tissue;
`supp/S7_directional.tsv` = D2; `RE-ANALYSIS_RESULTS.md` = B2/B4/B5/B6/B9 post-hoc analyses;
`MANUSCRIPT.md` = directional margin-preserving null, node concordance, syntheses). Feature
counts are from `table2.tsv`; the DiRECT (M3/M8) and HERITAGE (X2/S5) estimands are the
intervention-arm (single-arm) within-person Δ, with participant N from the source papers; the
metaboQTL gene count is ~454 (range 259–455).

**Status key.** *Primary (pre-specified):* the 13 magnitude Cliff's-δ contrasts (M1–M13), leave-eGFR-out,
per-outcome-balanced, methylome variance-matching. *Secondary (pre-specified as exploratory):* directional
axis (D1), node concordance (N1). *Post-hoc (added in revision):* D2/D3 directional redesigns, S1–S7 syntheses
and sensitivities. STEP (X1) and HERITAGE (X2) are response-enrichment checks, **not** among the 13 magnitude cells.

"""
write_md_tsv("MASTER_ANALYSIS_SPEC", spec_header, spec_rows, spec_preamble)

# ---------------------------------------------------------------------------
# 2. MULTIPLICITY TABLE (BH q within family; verifier reproduced all q exactly)
# ---------------------------------------------------------------------------
mult_header = ["Test ID", "Family", "Description", "Raw P", "BH q (within family)",
 "Pre-specified / post-hoc", "Significant after FDR? (q<0.05)"]
mult_rows = [
 ["A1","A — magnitude (13)","Olink/BBS bariatric, plasma proteome, Cliff's δ perm","0.59","0.98","Pre-specified (primary)","No"],
 ["A2","A — magnitude (13)","Olink/EMPEROR SGLT2i, plasma proteome","0.72","0.98","Pre-specified (primary)","No"],
 ["A3","A — magnitude (13)","SomaScan/DiRECT diet, plasma proteome (leave-eGFR-out)","0.49","0.98","Pre-specified (primary)","No"],
 ["A4","A — magnitude (13)","Adipose CR (GSE84046) transcriptome (leave-eGFR-out)","0.41","0.98","Pre-specified (primary)","No"],
 ["A5","A — magnitude (13)","Liver (diet+bariatric) transcriptome (coloc-gated)","0.81","0.98","Pre-specified (primary)","No"],
 ["A6","A — magnitude (13)","BBS bariatric, serum metabolome","0.98","0.98","Pre-specified (primary)","No"],
 ["A7","A — magnitude (13)","Bagheri bariatric, plasma metabolome (leave-eGFR-out)","0.56","0.98","Pre-specified (primary)","No"],
 ["A8","A — magnitude (13)","DiRECT diet, serum metabolome (leave-eGFR-out trend)","0.074","0.962","Pre-specified (primary)","No"],
 ["A9","A — magnitude (13)","Benton (RYGB) adipose methylome (variance-matched, mr_sig)","0.628","0.98","Pre-specified (primary)","No"],
 ["A10","A — magnitude (13)","DIRECT-PLUS diet, blood methylome (variance-matched, mr_sig)","0.0675","0.98","Pre-specified (primary)","No"],
 ["A11","A — magnitude (13)","DRIFT2 behavioral, blood methylome (mr_sig)","0.58","0.98","Pre-specified (primary)","No"],
 ["A12","A — magnitude (13)","Leipzig bariatric, blood methylome (mr_sig)","0.176","0.98","Pre-specified (primary)","No"],
 ["A13","A — magnitude (13)","PREDIMED diet, blood methylome (mr_sig)","0.282","0.98","Pre-specified (primary)","No"],
 ["B1","B — directional","Proteome Olink coloc-grade, restorative fraction vs 0.5 (binomial)","0.115","0.3125","Secondary, exploratory","No"],
 ["B2","B — directional","Proteome Olink MR-tier, binomial vs 0.5","0.908","1.0","Secondary, exploratory","No"],
 ["B3","B — directional","Proteome SomaScan MR-tier, binomial vs 0.5","0.23","0.4313","Secondary, exploratory","No"],
 ["B4","B — directional","Transcriptome liver MR, binomial vs 0.5","0.35","0.5833","Secondary, exploratory","No"],
 ["B5","B — directional","Transcriptome liver coloc, binomial vs 0.5","1.0","1.0","Secondary, exploratory","No"],
 ["B6","B — directional","Metabolome Bagheri bariatric, binomial vs 0.5","0.585","0.7388","Secondary, exploratory","No"],
 ["B7","B — directional","Metabolome BBS bariatric, binomial vs 0.5","1.0","1.0","Secondary, exploratory","No"],
 ["B8","B — directional","Metabolome DiRECT diet, binomial vs 0.5","0.164","0.3514","Secondary, exploratory","No"],
 ["B9","B — directional","Methylome DIRECT-PLUS, binomial vs 0.5","0.125","0.3125","Secondary, exploratory","No"],
 ["B10","B — directional","Methylome PREDIMED, binomial vs 0.5 (below 50%)","0.048","0.3125","Secondary, exploratory","No"],
 ["B11","B — directional","Methylome Leipzig, binomial vs 0.5","0.591","0.7388","Secondary, exploratory","No"],
 ["B12","B — directional","Methylome Benton (adipose), binomial vs 0.5","0.054","0.3125","Secondary, exploratory","No"],
 ["B13","B — directional","Methylome DRIFT2, binomial vs 0.5","0.57","0.7388","Secondary, exploratory","No"],
 ["B14","B — directional","Proteome SomaScan margin-preserving permutation null (MANUSCRIPT.md, directional analysis)","0.12","0.3125","Post-hoc (peer review)","No"],
 ["B15","B — directional","Proteome Olink one-group margin-preserving permutation null (MANUSCRIPT.md, directional analysis)","0.12","0.3125","Post-hoc (peer review)","No"],
 ["C1","C — stringency tiers","Proteome coloc-grade tier (n=20)","0.59","0.8678","Pre-specified (sensitivity)","No"],
 ["C2","C — stringency tiers","Proteome MR tier (n=78)","0.49","0.8678","Pre-specified (sensitivity)","No"],
 ["C3","C — stringency tiers","Transcriptome coloc-gated (n=25)","0.81","0.891","Pre-specified (sensitivity)","No"],
 ["C4","C — stringency tiers","Transcriptome 7-outcome balanced (n=56)","0.70","0.8678","Pre-specified (sensitivity)","No"],
 ["C5","C — stringency tiers","Transcriptome adipose leave-eGFR (n=109)","0.41","0.8678","Pre-specified (sensitivity)","No"],
 ["C6","C — stringency tiers","Methylome variance-matched SMR (n=256)","0.22","0.8678","Pre-specified (sensitivity)","No"],
 ["C7","C — stringency tiers","Methylome variance-matched MR-significant tier","0.07","0.77","Pre-specified (sensitivity)","No"],
 ["C8","C — stringency tiers","Metabolome leave-eGFR-out Bagheri","0.56","0.8678","Pre-specified (sensitivity)","No"],
 ["C9","C — stringency tiers","Metabolome leave-eGFR-out BBS","0.98","0.98","Pre-specified (sensitivity)","No"],
 ["C10","C — stringency tiers","Metabolome weighted-median-robust Bagheri","0.38","0.8678","Pre-specified (sensitivity)","No"],
 ["C11","C — stringency tiers","Metabolome eGFR-balanced Bagheri","0.71","0.8678","Pre-specified (sensitivity)","No"],
 ["D1","D — methylome variance/enrichment","Promoter enrichment of nominated CpGs (OR≈1.31)","2×10⁻⁸","6×10⁻⁸","Post-hoc (confound characterization)","Yes"],
 ["D2","D — methylome variance/enrichment","Baseline-SD lower in nominated CpGs, Mann–Whitney (smallest of P=1.7×10⁻⁶ to 4×10⁻³)","1.7×10⁻⁶","2.55×10⁻⁶","Post-hoc (confound characterization)","Yes"],
 ["D3","D — methylome variance/enrichment","Within-island baseline variance, nominated vs comparison, Mann–Whitney","0.24","0.24","Post-hoc (confound characterization)","No"],
 ["E1","E — node concordance","Overall cross-layer restorative concordance (45/84=54%), within-node permutation","0.29","0.29","Secondary","No"],
 ["E2","E — node concordance","Methylome-excluded stratum (13/17=76%), within-node permutation","0.05","0.10","Secondary","No"],
 # 0.323, from src/proteome/continuous_test.py, row "Track B deCODE/DiRECT (non-eGFR)":
 # "n=1173 | raw rho=-0.029 p=0.323". Was typed as 0.31.
 ["F1","F — continuous secondary","Genetic-evidence strength vs response magnitude, Spearman (proteome)","0.32","0.32","Post-hoc (continuous)","No"],
]
mult_preamble = """# Multiplicity table — 4-layer-null manuscript

One row per test, with raw P, Benjamini–Hochberg q computed **within** its family (FDR controlled
within, not across, families — Methods), and pre-specified/post-hoc status. Built by
`build_reporting_tables.py`. Notes: B14/B15 are the margin-preserving permutation nulls
(MANUSCRIPT.md, directional analysis), distinct from the B1/B3 binomial redesign; D1/D2 are
post-hoc confound-characterization tests (the Methods pre-specify only variance-*matching*, not the
enrichment tests); the continuous-evidence Spearman is F1.

**Headline (verified).** No reversibility test in families A (magnitude), B (directional, incl. the
post-hoc B4 redesign and margin-preserving null), C (stringency tiers), E (node concordance) or F
(continuous) is significant after within-family FDR (smallest q = 0.10, node-concordance E2). The
**only** tests that survive FDR are D1/D2 — the two methylome tests that *establish the baseline-variance
confound* (nominated CpGs are intrinsically lower-variance / promoter-enriched). These are confound-
detection, not reversibility-hypothesis tests, and they **support** the null (the apparent persistence
was a variance artifact; within-island equality D3 is non-significant as the compositional account predicts).

**Family notes.** A = 13 magnitude perm-P (`table2.tsv`). B = 13 binomial-vs-0.5 (`supp/S7_directional.tsv`)
+ 2 margin-preserving permutation nulls (`MANUSCRIPT.md`, directional analysis); the manuscript's adopted directional null is the
B4-only sub-family (2 tests, both P=0.12 → q=0.12, still NS). C = 11 stringency tiers
(`source_data/stringency_robustness.csv`); these re-run the same contrasts at different thresholds and are
not independent of A. D = 3 methylome variance/enrichment descriptive tests (`MANUSCRIPT.md`). E = 2 node-
concordance permutations. F = 1 continuous secondary. D2's raw P is the most extreme of a 5-dataset range;
the 'Yes' verdict is robust because the largest range value (4×10⁻³) also gives q<0.05.

"""
# ---------------------------------------------------------------------------------------
# DERIVE the values that were transcribed. This module imports only `os` and every row above
# is a string literal, so when the methylome was recomputed on 2026-08-03 the build RAN and
# faithfully reproduced the PRE-FIX numbers -- S11/S12 shipped one vintage while Table 2 and
# S6a shipped another, and S12's BH q was computed on top of the stale P. Same defect for the
# Spearman: the same statistic was typed twice, at the S2 row and at F1, and the v1.2.3 fix
# corrected only F1, so S11 shipped P=0.31 against the manuscript's 0.32.
# Everything below is read from the file that generates it, and asserted.
def _canon(*p):
    return os.path.join(H, *p)


def _methylome_perm(tier):
    """{dataset: matched_perm_p} at one tier, from the engine's own output."""
    rows = [l.split("\t") for l in
            open(_canon("source_data", "methylation_contrast_summary.tsv"),
                 encoding="utf-8").read().splitlines() if l.strip()]
    hdr, body = rows[0], rows[1:]
    di, ti, pi = hdr.index("dataset"), hdr.index("tier"), hdr.index("matched_perm_p")
    out = {r[di]: r[pi] for r in body if r[ti] == tier}
    assert len(out) == 5, f"expected 5 cohorts at tier {tier}, got {sorted(out)}"
    return out


def _spearman():
    """The continuous-evidence Spearman, parsed from the captured run of
    src/proteome/continuous_test.py rather than typed. The manuscript's row is Track B
    deCODE/DiRECT on the leave-eGFR-out (non-eGFR) set."""
    import re
    txt = open(os.path.join(os.path.dirname(H), "results",
                            "proteome_continuous_test.txt"), encoding="utf-8").read()
    m = re.search(r"\[Track B deCODE/DiRECT \(non-eGFR\)\][^\n]*?raw rho=([-+][\d.]+) "
                  r"p=([\d.]+)", txt)
    assert m, "could not parse the Track B (non-eGFR) Spearman out of the captured run"
    return float(m.group(1)), float(m.group(2))


_SMR = _methylome_perm("smr_primary")            # the tier Table 2 displays
_MRS = _methylome_perm("mr_sig")                 # the broader tier, used by C7
_RHO, _P_RHO = _spearman()

# A9-A13: the five methylome magnitude tests. They were labelled "(mr_sig)" while carrying the
# smr_primary delta, which is the mislabel Table 2's note had; the tier is now stated correctly
# and the P comes from that tier.
for _id, _ds in [("A9", "Benton"), ("A10", "DIRECT-PLUS"), ("A11", "DRIFT2"),
                 ("A12", "Leipzig"), ("A13", "PREDIMED")]:
    _r = next(r for r in mult_rows if r[0] == _id)
    _r[3] = _SMR[_ds]
    _r[2] = _r[2].replace("variance-matched, mr_sig", "variance-matched, smr_primary") \
                 .replace("(mr_sig)", "(smr_primary)")
assert not any("mr_sig" in r[2] for r in mult_rows if r[0].startswith("A1") or r[0] == "A9"), \
    "a family-A methylome row still names the mr_sig tier"

# C6/C7: the two methylome stringency tiers. These carried 0.22 and 0.07 -- the v1.0 values,
# the same stale pair that was drawing Figure 5a clear of a threshold one of them does not clear.
next(r for r in mult_rows if r[0] == "C6")[3] = _SMR["DIRECT-PLUS"]
next(r for r in mult_rows if r[0] == "C7")[3] = _MRS["DIRECT-PLUS"]

# The Spearman, on BOTH surfaces it appears on, from one parse.
_RHO_TXT = f"ρ={_RHO:+.2f}".replace("+", "+").replace("-", "−")
for _row in spec_rows:
    for _j, _c in enumerate(_row):
        if isinstance(_c, str) and _c.startswith("ρ=") and "Spearman" not in _c:
            _row[_j] = f"{_RHO_TXT}, P={_P_RHO:.2f}"
next(r for r in mult_rows if r[0] == "F1")[3] = f"{_P_RHO:.2f}"

# M9-M13: the methylome rows of the master spec quote delta and P. Read them out of the table
# the manuscript actually prints, so the two cannot disagree.
_t2 = [l.split("\t") for l in open(_canon("table2.tsv"), encoding="utf-8").read().splitlines()
       if l.strip()]
_t2h, _t2b = _t2[0], _t2[1:]
_ai, _di, _pi = (_t2h.index("Analysis"), _t2h.index("Cliff's δ (95% CI)"),
                 _t2h.index("Permutation P"))
_T2 = {r[_ai].split(" (")[0]: (r[_di], r[_pi]) for r in _t2b}
for _id, _ds in [("M9", "Benton"), ("M10", "DIRECT-PLUS"), ("M11", "DRIFT2"),
                 ("M12", "Leipzig"), ("M13", "PREDIMED")]:
    _r = next(r for r in spec_rows if r[0] == _id)
    _d, _p = _T2[_ds]
    for _j, _c in enumerate(_r):
        if isinstance(_c, str) and _c.startswith("δ="):
            _r[_j] = f"δ={_d.replace(' [', ' [').replace(', ', ',')}; P={_p} (smr_primary)"

# Recompute BH q WITHIN each family from the current P values. Family C was hardcoded, so its
# q was computed on top of the two stale methylome P above.
def _bh(prefix):
    idx = [i for i, r in enumerate(mult_rows) if r[1].startswith(prefix)]
    ps = sorted((float(mult_rows[i][3]), i) for i in idx)
    n, run, q = len(ps), 1.0, {}
    for k in range(n - 1, -1, -1):
        run = min(run, ps[k][0] * n / (k + 1))
        q[ps[k][1]] = min(run, 1.0)
    for i in idx:
        mult_rows[i][4] = f"{q[i]:.3g}"


_bh("A —")
_bh("C —")

# S1, the synthesis row, quotes the random-effects pool. It still read the pre-fix
# "δ=−0.003 [−0.016,+0.010]" after the methylome re-derivation moved five of the thirteen
# effect sizes. Read it from the file pooled_delta.py writes.
_pl = [l.split("\t") for l in open(_canon("source_data", "pooled_delta.tsv"),
                                   encoding="utf-8").read().splitlines() if l.strip()]
_plh, _plv = _pl[0], _pl[1]
_pool = dict(zip(_plh, _plv))
_S1 = next(r for r in spec_rows if r[0] == "S1")
for _j, _c in enumerate(_S1):
    if isinstance(_c, str) and _c.startswith("pooled δ="):
        _S1[_j] = ("pooled δ={:+.3f} [{:+.3f},{:+.3f}]; I²={:.0f}%; τ²≈0"
                   .format(float(_pool["pooled_delta"]), float(_pool["ci_lo"]),
                           float(_pool["ci_hi"]), float(_pool["I2_pct"]))
                   .replace("-", "−"))
assert any(isinstance(c, str) and c.startswith("pooled δ=+0.001") for c in _S1), \
    "the S1 synthesis row did not pick up the derived pooled estimate"

# The spec table is written at line 79, BEFORE this block runs, so its rows must be re-emitted
# now that they are derived. Caught because the Spearman cell still read P=0.31 after the first
# run of this fix -- an edit applied after the write is an edit that never shipped.
write_md_tsv("MASTER_ANALYSIS_SPEC", spec_header, spec_rows, spec_preamble)
assert not any(isinstance(c, str) and "P=0.31" in c for r in spec_rows for c in r), \
    "the superseded Spearman P=0.31 is still in the master spec"
write_md_tsv("MULTIPLICITY_TABLE", mult_header, mult_rows, mult_preamble)
print("wrote MASTER_ANALYSIS_SPEC.{md,tsv} + MULTIPLICITY_TABLE.{md,tsv}")
print(f"spec rows={len(spec_rows)} multiplicity rows={len(mult_rows)}")
