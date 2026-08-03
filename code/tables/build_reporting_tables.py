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
 ["M10","Methylome","DIRECT-PLUS","Mediterranean diet","Blood","256","1531/7650","Within-person Δ (RCT arm)","|Δβ|","SMR/HEIDI; baseline-variance-matched primary","nominated vs variance-matched non-nominated (variance-matched mr_sig δ; CI excludes 0 but permutation P NS=0.068)","Feature-level; co-methylation blocks NOT yet resampled","δ=+0.033 [+0.001,+0.065]; P=0.068 (mr_sig)","primary"],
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
# Recompute family-A (magnitude) BH q from current P values (methylome P now at the mr_sig tier; pure-python BH within family).
_A=[i for i,r in enumerate(mult_rows) if r[1].startswith("A —")]
_ps=sorted((float(mult_rows[i][3]),i) for i in _A); _n=len(_ps); _run=1.0; _q={}
for _k in range(_n-1,-1,-1):
    _run=min(_run, _ps[_k][0]*_n/(_k+1)); _q[_ps[_k][1]]=min(_run,1.0)
for _i in _A: mult_rows[_i][4]=f"{_q[_i]:.3g}"
write_md_tsv("MULTIPLICITY_TABLE", mult_header, mult_rows, mult_preamble)
print("wrote MASTER_ANALYSIS_SPEC.{md,tsv} + MULTIPLICITY_TABLE.{md,tsv}")
print(f"spec rows={len(spec_rows)} multiplicity rows={len(mult_rows)}")
