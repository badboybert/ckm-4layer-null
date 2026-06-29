# Genetic nomination vs molecular response across four molecular layers (CKM)

Analysis code and frozen source data for:

> **Genetic nomination for cardiovascular-kidney-metabolic disease is not consistently associated with greater molecular response to heterogeneous weight-loss interventions.**

The study tests, across four molecular layers (plasma proteome, liver/adipose transcriptome, blood/adipose methylome, plasma metabolome), whether features genetically nominated for CKM disease (cis-QTL Mendelian randomization + colocalization / SMR–HEIDI against eight CKM GWAS) respond more to weight-loss and cardiometabolic interventions than adequately-instrumented non-nominated comparison features. The answer is a calibrated null, plus a methylation baseline-variance methodological lesson.

## Repository layout

```
code/
  figures/   R scripts that render Figures 1–5 and Supplementary Figures S1–S4 (+ locked theme)
  tables/    Python builders for the main/supplementary tables, the SI document, and the docx
  analysis/  key analysis scripts (contrast engine, methylome cell-composition, HERITAGE exercise arm)
source_data/          frozen, machine-readable inputs for every figure and main table
supplementary_tables/ Supplementary Tables S1–S10 (machine-readable)
```

## Reproducing the display items

Every figure and main table is regenerated from `source_data/` by the script below. **No upstream genetic data is needed** to reproduce the display items — `source_data/` holds the frozen, processed inputs.

| Display item | Script | Key source files |
|---|---|---|
| Figure 1 (design, flow, calibration) | `code/figures/figFinal.R` | `flow.tsv`, `calibration.tsv` |
| Figure 2 (magnitude null, 4 panels) | `code/figures/render_figure2.R` | `magnitude_effects.csv`, `meta_subgroup.tsv`, `dualnull.tsv`, `perfeature_magnitude.tsv` → writes `permutation_null.tsv` |
| Figure 3 (per-feature response) | `code/figures/figAB.R` | `perfeature_magnitude.tsv` |
| Figure 4 (methylome variance confound, 5 panels, landscape) | `code/figures/render_figure4.R` | `variance_dist_sample.csv`, `methylation_contrast_summary.tsv`, `supplementary_tables/S10a_cellcomp_contrast.tsv` |
| Figure 5 (robustness) | `code/figures/figG.R` | `stringency_robustness.csv`, `rob_*.tsv` |
| Suppl. Fig. S1 (layer subgroup synthesis) | `code/figures/figCDEF.R` | `meta_subgroup.tsv` |
| Suppl. Figs. S2–S4 (node concordance; eGFR dominance; directional) | `code/figures/fig_panels.R` | `node_reversal_concordance.tsv`, `egfr_dominance.csv`, `methylation_restorative_or.tsv`, `metabolome_restorative.tsv` |
| Tables 1–2 | `code/tables/build_tables.py` | `table1.tsv`, `table2.tsv` |
| Supplementary Information + tables | `code/tables/build_si.py` | `supplementary_tables/*` |
| Master analysis-spec + multiplicity tables | `code/tables/build_reporting_tables.py` | `table1.tsv`, `table2.tsv`, `S7_directional.tsv` |
| HERITAGE exercise arm | `code/analysis/heritage_jci_response.py` | requires the Robbins et al. *JCI Insight* 2023 supplement (PMID 37036009) — see Data provenance |

`source_data/source_data_manifest.tsv` maps every panel to its file.

## Setup

**R** (≥ 4.4): `ggplot2`, `cowplot`, `scales`, `dplyr`. The figure scripts source `code/figures/theme_publication_ckm.R`.
**Python** (≥ 3.10): see `requirements.txt` (`pandas`, `numpy`, `scipy`, `statsmodels`, `openpyxl`, `python-docx`).

> **Paths.** Each script sets a `ROOT`/`H` path near the top for the original environment. After cloning, set that variable to your local clone path (one edit per script), or run scripts from the repo root.

## Data provenance

`source_data/` contains **processed** results only. They were derived from public resources:

- **cis-QTL atlases**: UKB-PPP and deCODE (pQTL), GTEx / eQTLGen / eQTL Catalogue (eQTL), GoDMC (mQTL), Chen et al. CLSA (metaboQTL).
- **CKM outcome GWAS** (8): type 2 diabetes, coronary artery disease, atrial fibrillation, heart failure, stroke, chronic kidney disease, eGFR, NAFLD.
- **Intervention-response cohorts** (per-feature change data from the published papers): DiRECT (PMID 29221645; proteome 38030643; metabolome 37878066), By-Band-Sleeve (proteome 38030643; metabolome — Smith et al. *Wellcome Open Res* 2025, PMID 41836647), DIRECT-PLUS (33461965; methylome 37743489), Leipzig (39002385), DRIFT2 (37630778), Benton (25651499), PREDIMED/Arpón (28181167), Bagheri (38906372), STEP/semaglutide (39753963), EMPEROR/empagliflozin (36017745), HERITAGE/exercise (37036009; GSE83452 28679947; GSE84046 28337029).

The **upstream Mendelian-randomization / colocalization pipeline** (raw GWAS/QTL → nomination) is not bundled because it depends on these large external datasets; the `code/analysis/` scripts document the contrast and nomination logic, and the frozen `source_data/` lets a reviewer reproduce every reported number from there.

## License & citation

Code released under the MIT License (see `LICENSE`). If you use this code or data, please cite the manuscript (citation to be added on publication) and this archived release (Zenodo DOI 10.5281/zenodo.20965272).

> Note: `source_data/source_data_manifest.tsv` was generated for the submission package and its `package_path` / `generating_script` columns refer to that packaging and to upstream data-prep scripts (not bundled here, per Data provenance). Within this repo, use the figure/table map above.
