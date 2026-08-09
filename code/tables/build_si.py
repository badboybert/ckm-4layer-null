#!/usr/bin/env python
"""Assemble the Supplementary Information document for the 4-layer-null manuscript:
Supplementary Tables S1-S10 (captions + embedded small tables / pointers for large ones),
Supplementary Figure legends S1-S4, and figure alt text. Writes SUPPLEMENTARY_INFORMATION.md."""
import os, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); SUPP = os.path.join(H, "supp")

# (file, caption, embed) — True embeds the table inline, False adds the
# machine-readable pointer line, None prints the caption alone (for tables whose
# caption already says where the data are).
TABLES = [
 ("S1_feature_flow.tsv", "**Supplementary Table S1. Feature flow per layer.** Per molecular layer: measured features, the analysis universe (the set entering each contrast, i.e. nominated + comparison, and therefore smaller than the cis-instrumented universe), the genetically nominated set, and the non-nominated comparison set. Proteome counts below the measured row are SomaScan aptamers, the unit the contrast was run on (1,736 aptamers over 1,607 distinct proteins); the methylome comparison count is the baseline-variance-matched subsample, five per nominated CpG, not the full non-nominated population, so the methylome analysis universe is much smaller than its instrumented, measured set. These are the per-representative-contrast sets (the methylome row uses the DIRECT-PLUS cohort; per-cohort methylome counts are in Table 2), a different denominator from the deduplicated nominated master list in Table S2 — the two are not directly comparable feature-by-feature.", True),
 ("S2_nominated_features.tsv", "**Supplementary Table S2. Genetically nominated features (all four layers).** One row per nominated feature with stable identifier (UniProt / Ensembl gene / CpG / HMDB), the CKM outcome(s) it was nominated for, the nomination tier, and instrument details where available (n=1,875: proteome 84, transcriptome 81, methylome 1,395, metabolome 315). These counts are the deduplicated nominated features (with stable identifiers) across all eight CKM outcomes and nomination tiers — a different denominator from the per-representative-contrast counts in Table S1, so the two are not directly comparable feature-by-feature. The transcriptome set uses cis-MR p<0.05 and colocalization (the source is_causal field is unpopulated and was not used). Methylome instrument counts/F and transcriptome MR outcomes are not available at feature level on disk (NA). Provided as a machine-readable file.", False),
 ("S3_per_outcome_counts.tsv", "**Supplementary Table S3. Per-outcome nomination counts, metabolome (eGFR dominance).** Number of METABOLITES nominated for each CKM outcome — the metabolome is shown as representative, and the same dominance holds in every layer — illustrating that estimated glomerular filtration rate, the only quantitative trait and the best-powered GWAS, dominates the nominated set. Counts are per outcome, so a metabolite nominated for several outcomes is counted in each.", True),
 ("S4_instrument_diagnostics.tsv", "**Supplementary Table S4. Instrument diagnostics.** Median cis-instrument F-statistic, percentage with F>10, and percentage of multi-signal loci, for the proteome and metabolome (transcriptome and methylome feature-level cis-instrument F are not available; see Table S2). Metabolome multi-signal percentage is not defined — metabolites were clustered by shared metaboQTL gene — and is marked NA.", True),
 ("S5a_estimand_ancestry.tsv", "**Supplementary Table S5a. Intervention estimand and ancestry per response cohort.**", True),
 ("S5b_source_overlap.tsv", "**Supplementary Table S5b. Source-overlap and ancestry audit.** QTL and outcome-GWAS sources, ancestry, and overlap with the response cohorts (overlap is minimal and, where present, biases two-sample MR toward observational association, making a null conservative).", True),
 ("S6a_methylome_variance_balance.tsv", "**Supplementary Table S6a. Methylome baseline-variance balance and matched effect size.** Per dataset and nomination tier: paired n, nominated and matched-comparison feature counts, raw permutation P, the variance-matched permutation P with its interquartile range, baseline-SD of nominated vs comparison CpGs and its Mann-Whitney P, OLS-adjusted P, and the matched Cliff's δ with 95% CI. The matched permutation P is the MEDIAN over 40 independent 5:1 matched draws, and the q25/q75 columns are the interquartile range across those draws: the statistic is sensitive to which comparison CpGs are drawn, so a single draw is not a property of the data.", True),
 ("S6b_proteome_instrument_balance.tsv", "**Supplementary Table S6b. Proteome instrument-strength balance.** Per-instrument cis-F for nominated (n=90) vs comparison (n=1,595) SomaScan aptamer measurements, with summary balance statistics (standardized mean difference of raw and log F; Kolmogorov-Smirnov D and P) and UniProt/gene identifiers. Provided as a machine-readable file.", False),
 ("S7_directional.tsv", "**Supplementary Table S7. Restorative-direction (directional) results.** Per stratum: nominated restorative count/total and percentage, comparison percentage, odds ratio with 95% CI, exact binomial P vs 0.5, within-family Benjamini-Hochberg q (computed across these 15 directional strata; distinct from the manuscript multiplicity-table family-B definition), and Fisher P. Includes the EMPEROR (SGLT2i) and HERITAGE (exercise) strata. For two-group strata, the odds-ratio Wald P reported in the main text (e.g. HERITAGE OR 1.64, P = 0.18) corresponds to the OR and its 95% CI; the binomial-vs-0.5 and Fisher P columns are complementary one-group and exact tests. The margin-preserving permutation (Methods) is the primary directional test; the binomial-vs-0.5 and odds-ratio columns are descriptive secondary summaries.", True),
 ("S8a_crossplatform_proteins.tsv", "**Supplementary Table S8a. Cross-platform nominated proteins.** Proteins nominated on both Olink/UKB-PPP and SomaScan/deCODE, and whether each responded preferentially.", True),
 ("S8b_node_bridge_matrix.tsv", "**Supplementary Table S8b. Cross-layer node-bridge matrix.** Full member-gene lists (no ellipsis) for every pairwise, three-way and four-way overlap among the 74 multi-layer reversal-tested genetically-nominated nodes (HGNC symbols). The node universe is the set of genes nominated for any non-eGFR CKM outcome and reversal-tested in at least two layers; 'NA' denotes no shared genes. Provided as a single-header, tab-separated, machine-readable file.", True),
 ("S9_software_versions.tsv", "**Supplementary Table S9. Software, package versions, random seeds, and code/data availability.**", True),
 ("S10a_cellcomp_contrast.tsv", "**Supplementary Table S10a. Cell-composition sensitivity of the methylome contrast.** Variance-matched permutation P for nominated vs comparison CpGs, before (matchP_unadj) and after (matchP_celladj) adjusting each CpG's within-person change for the within-person change in EpiDISH-estimated blood cell-type proportions, for the three blood cohorts under both the eGFR-inclusive and leave-eGFR-out nominated sets, with within-config Benjamini-Hochberg q. No tier survives FDR in either configuration. (For DIRECT-PLUS and Leipzig the recomputed unadjusted per-CpG changes agree with the deposited reversal tables to within 3 × 10⁻⁸, the deposited files' stored precision; for DRIFT2 about a fifth of probes carry no paired value owing to QC/pairing, and its contrasts are likewise non-significant.)", True),
 ("S10b_cellcomp_fractions.tsv", "**Supplementary Table S10b. Mean within-person change in estimated blood cell-type fractions** (post - pre) per cohort, from EpiDISH reference-based deconvolution.", True),
 # S11/S12 are generated into supp/ by build_supp_tables.py from MASTER_ANALYSIS_SPEC.tsv
 # and MULTIPLICITY_TABLE.tsv. They were added to the shipped .md BY HAND, so re-running
 # this generator silently deleted both -- the same regenerate-reverts-a-fix trap as the
 # rho = 0.86 sentence above. Listed here, they cannot be lost again.
 ("S11_master_analysis_spec.tsv", "**Supplementary Table S11. Master analysis specification.** Every analysis with its layer, dataset/cohort, intervention class, tissue, participant N, nominated/comparison feature counts, estimand, response metric, nomination tier, comparator rule, dependence/resampling unit, effect estimate (95% CI; permutation P) and pre-specified or post-hoc status. Machine-readable in Additional file 2.", None),
 ("S12_multiplicity_table.tsv", "**Supplementary Table S12. Multiplicity table.** Every statistical test with its family, raw P, Benjamini-Hochberg q within that family, pre-specified or post-hoc status, and whether it survives false-discovery control at q < 0.05. Machine-readable in Additional file 2.", None),
]

SUPP_FIGS = """## Supplementary Figure legends

**Supplementary Figure S1. Random-effects subgroup synthesis.** Pooled Cliff's δ overall and by molecular layer, all within the small-effect reference region (±0.10).

**Supplementary Figure S2. Cross-layer node concordance.** 45/84 (54%) of layer-pairs concordant in restorative direction, indistinguishable from the within-node permutation expectation and underpowered; hypothesis-generating only.

**Supplementary Figure S3. eGFR-set dominance in the metabolome.** Per-outcome nominated-set size for the METABOLOME, shown as representative of every layer (the panel's axis is labeled accordingly), showing that eGFR — the only quantitative outcome — dominates the nominated set and motivating the pre-specified leave-eGFR-out primary analysis.

**Supplementary Figure S4. Exploratory directional analysis.** Restorative-direction forest (per-layer and pooled odds ratios; one interval marginally excludes 1, PREDIMED at odds ratio 0.90, 95% CI 0.82 to 0.998, and no stratum is significant after false-discovery control, minimum q = 0.41); the margin-preserving permutation results are reported in the Results and Methods; inconclusive."""

ALT_TEXT = """## Figure alt text (accessibility)

- **Figure 1.** Four-stage study-design schematic (molecular layers -> genetic nomination -> nominated vs comparison groups -> molecular response), a log-scale feature-flow chart per layer, and a calibration panel showing canonical causal proteins recovered.
- **Figure 2.** Four panels: (a) forest of Cliff's δ (nominated vs comparison response magnitude) with 95% CIs for all 13 analyses, colored by layer, against a ±0.10 reference band, pooled estimate near zero; (b) pooled δ per intervention class (single-analysis classes shown as points, not pooled); (c) magnitude-by-direction scatter clustering at the null origin; (d) label-permutation null distributions for representative proteome/transcriptome/metabolome cells with the observed delta within the null.
- **Figure 3.** Violin-and-box plots of per-feature response magnitude for nominated vs comparison features, one representative dataset per layer; distributions overlap.
- **Figure 4.** Five-panel methylome confound analysis: (a) baseline-SD density (nominated lower-variance) in two cohorts; (b) permutation P rising from raw to adjusted; (c) island/promoter enrichment odds ratios; (d) variance-matched permutation P across cohorts x tiers, 14 of 15 above 0.05 (DIRECT-PLUS at the MR-significant tier is the exception); (e) leave-eGFR-out permutation P before vs after blood cell-composition adjustment, showing the single-cohort (DIRECT-PLUS) signal rising above 0.05 after adjustment.
- **Figure 5.** Robustness panels: permutation P across nomination-stringency tiers; cis-instrument F distributions; baseline instrument-strength balance; metabolite gene-clustering effect on intervals.
- **Supplementary Figures S1-S4.** As described in the legends above."""

def md_table(df, maxrows=40):
    df = df.head(maxrows).copy()
    # Columns whose non-null values are all whole numbers are counts that pandas
    # coerced to float when NA was present (e.g. 92.0); render them as integers.
    for c in df.columns:
        if df[c].dtype.kind == "f":
            nn = df[c].dropna()
            if len(nn) and (nn == nn.round()).all():
                df[c] = df[c].astype("Int64")
    h = "| " + " | ".join(str(c) for c in df.columns) + " |"
    sep = "|" + "|".join(["---"] * len(df.columns)) + "|"
    # "NA", not blank. build_supp_tables.py writes the .tsv with na_rep="NA" and the workbook
    # carries that through, so printing a blank here made Additional file 1 disagree with
    # Additional file 2 in 59 cells -- and two SI legends explicitly tell the reader those
    # cells say "NA", so the document contradicted itself on its own page.
    rows = ["| " + " | ".join("NA" if pd.isna(v) else str(v) for v in r) + " |"
            for r in df.itertuples(index=False)]
    return "\n".join([h, sep] + rows)

out = ["# Supplementary Information",
       "",
       "Genetically nominated cardiovascular-kidney-metabolic features are not consistently more responsive to weight-loss and cardiometabolic interventions",
       "",
       "## Supplementary Tables", ""]
for fn, cap, embed in TABLES:
    fp = os.path.join(SUPP, fn)
    out.append(cap)
    if embed and os.path.exists(fp):
        df = pd.read_csv(fp, sep="\t", comment="#" if fn.startswith("S8b") else None)
        out.append("")
        out.append(md_table(df))
    elif embed is False:
        out.append("\n*(Provided as a machine-readable supplementary file.)*")
    out.append("")
out.append(SUPP_FIGS); out.append(""); out.append(ALT_TEXT); out.append("")
_si = "\n".join(out)
open(os.path.join(H, "SUPPLEMENTARY_INFORMATION.md"), "w", encoding="utf-8").write(_si)
# Both of these were fixed by hand-editing the OUTPUT and were silently reverted the next
# time this generator ran. Asserted here, in the generator, so that cannot recur.
for _retired in ("genomic inflation", "Spearman rho = 0.86", "Spearman ρ = 0.86",
                 "rho = 0.86", "ρ = 0.86"):
    assert _retired not in _si, (
        f"the retired nominated-set-size vs genomic-inflation claim is back in the SI: {_retired!r}")
for _t in ("**Supplementary Table S11.", "**Supplementary Table S12."):
    assert _t in _si, f"{_t} missing from the SI -- A1 reverted"
print("wrote SUPPLEMENTARY_INFORMATION.md with", len(TABLES), "tables + supp-fig legends + alt text")
