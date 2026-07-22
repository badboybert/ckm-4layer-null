#!/usr/bin/env python
"""Compose the single merged submission manuscript for Communications Medicine:
title page + body (figures embedded) + Tables 1-2, with the tables in a landscape section.
Reuses the canonical build_manuscript_docx.py (borders, header-repeat, 9pt, clean metadata),
then post-processes only the tables region to landscape (no cross-document style risk)."""
import os, re, subprocess, sys
from copy import deepcopy
from datetime import datetime
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.section import WD_ORIENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

BASE = "C:/Users/Bert/Downloads/CKM papers/weight-loss.omics/4-layers null"
BUILDER = BASE + "/build_docx_flat.py"
MAN = BASE + "/MANUSCRIPT.md"
TBL = BASE + "/submission package/04_main_tables/TABLES.md"
MERGED_MD = BASE + "/MANUSCRIPT_merged.md"
OUT = BASE + "/MANUSCRIPT_merged.docx"

man = open(MAN, encoding="utf-8").read()
tbl = open(TBL, encoding="utf-8").read()

# ---- title page (inserted between the H1 title and the Abstract) ----
title_page = """
**Cheng-Yu Hsueh** (1,2), **Ko-Ting Chen** (3,4,5), **Bertrand Chin-Ming Tan** (1,2,3,6),*

1. Department of Biomedical Sciences, College of Medicine, Chang Gung University, Taoyuan City 33302, Taiwan
2. Graduate Institute of Biomedical Sciences, College of Medicine, Chang Gung University, Taoyuan City 33302, Taiwan
3. Department of Neurosurgery, Linkou Chang Gung Memorial Hospital, Taoyuan, Taiwan
4. School of Medicine, Chang Gung University, Taoyuan, Taiwan
5. Neuroscience Research Center, Linkou Chang Gung Memorial Hospital, Taoyuan, Taiwan
6. Center for Bioenergetics and Metabolic Translational Research, Chang Gung University, Taoyuan City 33302, Taiwan

*Correspondence:* Bertrand Chin-Ming Tan, Department of Biomedical Sciences, College of Medicine, Chang Gung University, 259 Wenhua 1st Road, Guishan District, Taoyuan 33302, Taiwan; btan@mail.cgu.edu.tw; ORCID 0000-0002-2218-7115

*Running title:* Genetic nomination vs molecular response in CKM

*Keywords:* Mendelian randomization; multi-omics; DNA methylation; weight loss; cardiovascular-kidney-metabolic disease
"""

idx = man.find("## Abstract")
assert idx != -1, "Abstract heading not found in MANUSCRIPT.md"
head = man[:idx].rstrip()      # "# <title>"
rest = man[idx:].rstrip()      # "## Abstract ... <end of body>"

# ---- Declarations: place after Methods, before Figure legends (=> before References) ----
decl = open(BASE + "/DECLARATIONS.md", encoding="utf-8").read()
decl = re.sub(r"### Ethics and consent.*?(?=\n### )", "", decl, flags=re.DOTALL)  # ethics already in Methods
decl = re.sub(r"\s*\[Per-author CRediT[^\]]*\]", "", decl)   # strip internal author note
decl = re.sub(r"\s*\[Add any computing[^\]]*\]", "", decl)   # strip internal author note
decl = decl.strip()
figpos = rest.find("## Figure legends")
assert figpos != -1, "Figure legends heading not found"
rest = rest[:figpos] + decl + "\n\n---\n\n" + rest[figpos:]

# ---- tables markdown (drop the top "# Main tables" title line) ----
tables_md = "\n".join(l for l in tbl.splitlines() if l.strip() != "# Main tables").strip()

merged = head + "\n" + title_page + "\n---\n\n" + rest + "\n\n---\n\n" + tables_md + "\n"
open(MERGED_MD, "w", encoding="utf-8").write(merged)

# ---- build via the canonical builder (portrait; figures + tables rendered) ----
subprocess.run([sys.executable, BUILDER, MERGED_MD, OUT], check=True)

# ---- post-process: put the Tables section (Table 1 onward) in landscape ----
doc = Document(OUT)
body = doc.element.body
final_sectPr = body.find(qn("w:sectPr"))            # portrait, body-final
target = None
for p in doc.paragraphs:
    if p.text.strip().startswith("Table 1."):
        target = p._p
        break
if target is None:
    raise SystemExit("Table 1 heading not found in built docx")

# insert a section-closing paragraph (copy of portrait sectPr) right before Table 1
close_p = OxmlElement("w:p")
pPr = OxmlElement("w:pPr")
pPr.append(deepcopy(final_sectPr))
close_p.append(pPr)
target.addprevious(close_p)

# make the last section landscape (US Letter)
sec = doc.sections[-1]
sec.orientation = WD_ORIENT.LANDSCAPE
sec.page_width = Pt(792)
sec.page_height = Pt(612)
for m in ("top_margin", "bottom_margin", "left_margin", "right_margin"):
    setattr(sec, m, Pt(72))

# unequal fixed column widths for the two landscape main tables (readability; no mid-word breaks)
def _set_widths(tbl, widths):
    tbl.autofit = False
    lay = OxmlElement("w:tblLayout"); lay.set(qn("w:type"), "fixed"); tbl._tbl.tblPr.append(lay)
    grid = tbl._tbl.find(qn("w:tblGrid"))          # keep tblGrid consistent with per-cell widths
    if grid is not None:
        for gc in list(grid.findall(qn("w:gridCol"))):
            grid.remove(gc)
        for w in widths:
            gc = OxmlElement("w:gridCol"); gc.set(qn("w:w"), str(int(w * 1440))); grid.append(gc)
    for r in tbl.rows:
        for i, w in enumerate(widths):
            if i < len(r.cells):
                r.cells[i].width = Inches(w)
if len(doc.tables) >= 2:
    _set_widths(doc.tables[0], [1.25, 0.9, 1.1, 0.6, 0.95, 0.9, 1.7, 1.55])  # Table 1 (8 cols)
    _set_widths(doc.tables[1], [1.25, 1.45, 0.7, 1.05, 1.6, 1.1, 1.45])      # Table 2 (7 cols)

# re-affirm clean core metadata
cp = doc.core_properties
cp.author = "Bertrand Chin-Ming Tan"
cp.last_modified_by = "Bertrand Chin-Ming Tan"
cp.comments = ""
cp.modified = datetime(2026, 7, 8)
doc.save(OUT)

# ---- verify ----
v = Document(OUT)
print("OUT:", OUT)
print("images=%d tables=%d sections=%d paras=%d" % (
    len(v.inline_shapes), len(v.tables), len(v.sections), len(v.paragraphs)))
for i, s in enumerate(v.sections):
    o = "LANDSCAPE" if s.orientation == WD_ORIENT.LANDSCAPE else "PORTRAIT"
    print("  section %d: %s  %dx%d pt" % (i, o, int(s.page_width), int(s.page_height)))
print("author:", v.core_properties.author, "| comments:", repr(v.core_properties.comments))
