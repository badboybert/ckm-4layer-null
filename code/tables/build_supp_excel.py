#!/usr/bin/env python
"""Build Supplementary Data 1: one Excel workbook, an Index sheet + one worksheet per
supplementary table (S1-S10b), from the deposited TSVs. Author metadata = Bertrand Chin-Ming Tan."""
import csv
import openpyxl
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.page import PageMargins
from openpyxl.worksheet.properties import PageSetupProperties


def setup_print(ws, ncol, nrow, header_text=None):
    """Landscape + fit all columns to one page wide + repeat the header row, plus a running
    page header naming the table, so the portal's Excel->PDF proof is clean AND every page
    shows which supplementary table it belongs to."""
    ws.page_setup.orientation = "landscape"
    ws.page_setup.fitToWidth = 1     # all columns on one page-width
    ws.page_setup.fitToHeight = 0    # as many pages tall as needed
    ws.sheet_properties.pageSetUpPr = PageSetupProperties(fitToPage=True)  # activates fit-to-page
    ws.page_setup.paperSize = 1      # US Letter
    ws.print_title_rows = "1:1"      # column-header row repeats on every printed page
    ws.print_area = "A1:%s%d" % (get_column_letter(ncol), nrow)
    ws.page_margins = PageMargins(left=0.4, right=0.4, top=0.7, bottom=0.5, header=0.35, footer=0.3)
    if header_text:                  # running title on EVERY page (identifies the table when scrolling)
        ws.oddHeader.center.text = header_text
        ws.oddHeader.center.size = 9
        ws.oddFooter.right.text = "Page &P of &N"
        ws.oddFooter.right.size = 8

BASE = "C:/Users/Bert/Downloads/CKM papers/weight-loss.omics/4-layers null"
TDIR = BASE + "/submission package/05_supplementary/tables"
OUT = BASE + "/Supplementary_Data_1.xlsx"

ORDER = [
    "S1_feature_flow", "S2_nominated_features", "S3_per_outcome_counts",
    "S4_instrument_diagnostics", "S5a_estimand_ancestry", "S5b_source_overlap",
    "S6a_methylome_variance_balance", "S6b_proteome_instrument_balance",
    "S7_directional", "S8a_crossplatform_proteins", "S8b_node_bridge_matrix",
    "S9_software_versions", "S10a_cellcomp_contrast", "S10b_cellcomp_fractions",
]

CAP = {
    "S1": "Feature flow per layer: measured features cis-instrumented, genetically nominated, and entering the comparison group, per molecular layer (per-representative-contrast sets).",
    "S2": "Genetically nominated features across all four layers (n=1,875) with stable IDs (UniProt/Ensembl/CpG/HMDB), nominating CKM outcome(s) and nomination tier.",
    "S3": "Per-outcome nomination counts, showing eGFR (the only quantitative trait, best-powered GWAS) dominates the nominated set.",
    "S4": "Instrument diagnostics: median cis-instrument F, %F>10, and %multi-signal loci (proteome and metabolome).",
    "S5a": "Intervention estimand and ancestry per response cohort.",
    "S5b": "Source-overlap and ancestry audit: QTL and outcome-GWAS sources, ancestry, and overlap with the response cohorts.",
    "S6a": "Methylome baseline-variance balance and matched effect size per dataset and nomination tier (paired n, raw/variance-matched permutation P, baseline-SD balance, matched Cliff's delta).",
    "S6b": "Proteome instrument-strength balance: per-instrument cis-F for nominated vs comparison proteins with SMD and Kolmogorov-Smirnov statistics and UniProt/gene IDs.",
    "S7": "Restorative-direction (directional) results per stratum: counts, odds ratio with 95% CI, exact binomial and Fisher P, within-family BH q (incl. EMPEROR and HERITAGE).",
    "S8a": "Cross-platform nominated proteins (Olink/UKB-PPP and SomaScan/deCODE) and whether each responded preferentially.",
    "S8b": "Cross-layer node-bridge matrix: full member-gene lists (HGNC) for all pairwise/three-way/four-way overlaps among the 74 multi-layer reversal-tested nominated nodes.",
    "S9": "Software, package versions, random seeds, and code/data availability.",
    "S10a": "Cell-composition sensitivity of the methylome contrast: variance-matched permutation P before and after blood cell-type adjustment, per cohort and nominated-set configuration, with BH q.",
    "S10b": "Mean within-person change in estimated blood cell-type fractions (post - pre) per cohort (EpiDISH reference-based deconvolution).",
}

BOLD = Font(bold=True)
wb = openpyxl.Workbook()
index = wb.active
index.title = "Index"
index.append(["Supplementary Table", "Worksheet", "Rows (excl. header)", "Columns", "Title / description"])
for c in index[1]:
    c.font = BOLD

for fn in ORDER:
    sid = fn.split("_")[0]
    with open(TDIR + "/" + fn + ".tsv", encoding="utf-8") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    ws = wb.create_sheet(title=sid)
    for r in rows:
        ws.append(r)
    for c in ws[1]:
        c.font = BOLD
    if sid in ("S2", "S6b"):
        ws.freeze_panes = "B2"                 # freeze header row + identifier column
        ws.auto_filter.ref = ws.dimensions     # AutoFilter on the large data sheets
    else:
        ws.freeze_panes = "A2"
    ncol = max(len(r) for r in rows)
    scan = rows[: min(len(rows), 250)]
    for j in range(ncol):
        w = max((len(str(r[j])) for r in scan if j < len(r)), default=8)
        ws.column_dimensions[get_column_letter(j + 1)].width = min(max(w + 2, 8), 60)
    short = CAP.get(sid, sid)
    for sep in (":", " ("):
        if sep in short:
            short = short.split(sep)[0]
    short = short.strip().rstrip(".")[:60]
    setup_print(ws, ncol, len(rows), header_text="Supplementary Table %s — %s" % (sid, short))
    index.append(["Table " + sid, sid, len(rows) - 1, ncol, CAP.get(sid, "")])

for w, col in zip((16, 11, 18, 9, 100), "ABCDE"):
    index.column_dimensions[col].width = w
for row in index.iter_rows(min_row=2):
    row[4].alignment = Alignment(wrap_text=True, vertical="top")
index.freeze_panes = "A2"
setup_print(index, 5, index.max_row, header_text="Supplementary Data 1 — Index of Supplementary Tables")

p = wb.properties
p.creator = "Bertrand Chin-Ming Tan"
p.lastModifiedBy = "Bertrand Chin-Ming Tan"
p.title = "Supplementary Data 1 - Supplementary Tables S1-S10"
p.description = ""
p.keywords = ""
wb.save(OUT)
print("saved", OUT)
print("sheets:", wb.sheetnames)
