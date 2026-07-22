#!/usr/bin/env python
"""Build a docx from Markdown with FLAT headings: the title, section headings (Abstract,
Results, ...) and subheadings share the BODY font (Arial) and colour (black) — distinguished
only by bold and a light size step. A style variant of build_manuscript_docx.py; independent
output (does not touch the submission files). Usage: build_docx_flat.py [in.md] [out.docx] [landscape]."""
import os, re, sys
from datetime import datetime
from docx import Document
from docx.shared import Pt, RGBColor, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.enum.section import WD_ORIENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

HERE = os.path.dirname(os.path.abspath(__file__))
MD = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, "MANUSCRIPT.md")
OUT = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.join(HERE, "MANUSCRIPT_flatheadings.docx")
LANDSCAPE = len(sys.argv) > 3 and sys.argv[3].lower() == "landscape"
FIGMAP = {f"Figure {k}": os.path.join(HERE, "figures", f"Figure_{k}.png") for k in range(1, 6)}
SUPPFIGMAP = {f"Supplementary Figure S{k}": os.path.join(HERE, "figures", f"SupplFig_S{k}.png") for k in range(1, 6)}

BODY_FONT = "Arial"
BODY_PT = 11
BLACK = RGBColor(0, 0, 0)                 # same colour as body text
HEAD_PT = {0: 14, 1: 12, 2: 11}           # title / section / subsection (size step only; font+colour = body)

doc = Document()
cp = doc.core_properties                  # clean metadata + author (global rule §8; manuscript = corresponding author)
cp.author = "Bertrand Chin-Ming Tan"; cp.last_modified_by = "Bertrand Chin-Ming Tan"
cp.comments = ""; cp.created = datetime(2026, 7, 1); cp.modified = datetime(2026, 7, 1)
n = doc.styles["Normal"]; n.font.name = BODY_FONT; n.font.size = Pt(BODY_PT); n.font.color.rgb = BLACK
pf = n.paragraph_format; pf.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE; pf.space_after = Pt(6)

sect = doc.sections[0]
if LANDSCAPE:
    sect.orientation = WD_ORIENT.LANDSCAPE; sect.page_width, sect.page_height = Pt(792), Pt(612)
else:
    sect.page_width, sect.page_height = Pt(612), Pt(792)
for m in ("top_margin", "bottom_margin", "left_margin", "right_margin"):
    setattr(sect, m, Pt(72))
ln = OxmlElement("w:lnNumType"); ln.set(qn("w:countBy"), "1"); ln.set(qn("w:restart"), "continuous")
sect._sectPr.append(ln)

INLINE = re.compile(r"(\*\*[^*]+\*\*|\*[^*]+\*)")
def strip_links(t):
    return re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", t).replace("`", "")
def add_runs(par, text):
    for seg in INLINE.split(strip_links(text)):
        if not seg:
            continue
        if seg.startswith("**") and seg.endswith("**"):
            par.add_run(seg[2:-2]).bold = True
        elif seg.startswith("*") and seg.endswith("*"):
            par.add_run(seg[1:-1]).italic = True
        else:
            par.add_run(seg)

def flat_heading(text, level, center=False):
    # keep the outline level (nav/TOC) but force the run to the body font + colour
    h = doc.add_heading("", level=level)
    run = h.add_run(strip_links(text))
    run.font.name = BODY_FONT
    run.font.size = Pt(HEAD_PT[level])
    run.font.color.rgb = BLACK
    run.bold = True
    if center:
        h.alignment = WD_ALIGN_PARAGRAPH.CENTER
    return h

def add_table(rows):
    cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows]
    header, body = cells[0], cells[2:]
    t = doc.add_table(rows=1, cols=len(header)); t.style = "Light Grid Accent 1"
    for j, hh in enumerate(header):
        p = t.rows[0].cells[j].paragraphs[0]; add_runs(p, hh)
        for run in p.runs:
            run.bold = True
    for brow in body:
        rc = t.add_row().cells
        for j in range(len(header)):
            add_runs(rc[j].paragraphs[0], brow[j] if j < len(brow) else "")
    # repeat the header row on each page and keep rows from splitting across pages
    hdrPr = t.rows[0]._tr.get_or_add_trPr()
    _th = OxmlElement("w:tblHeader"); _th.set(qn("w:val"), "true"); hdrPr.append(_th)
    for row in t.rows:
        row._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))
        for c in row.cells:
            for p in c.paragraphs:
                p.paragraph_format.space_after = Pt(1)
                for run in p.runs:
                    run.font.size = Pt(9)
    doc.add_paragraph()

raw = re.sub(r"<!--.*?-->", "", open(MD, encoding="utf-8").read(), flags=re.DOTALL)
lines = raw.splitlines()
i = 0
while i < len(lines):
    ln_ = lines[i]
    if re.match(r"^\|.*\|", ln_):
        blk = []
        while i < len(lines) and lines[i].strip().startswith("|"):
            blk.append(lines[i]); i += 1
        if len(blk) >= 2:
            add_table(blk)
        continue
    if ln_.startswith("# "):
        flat_heading(ln_[2:], 0, center=True)
    elif ln_.startswith("## "):
        flat_heading(ln_[3:], 1)
    elif ln_.startswith("### "):
        flat_heading(ln_[4:], 2)
    elif ln_.startswith("---"):
        pass
    elif re.match(r"^[-*] ", ln_):
        add_runs(doc.add_paragraph(style="List Bullet"), ln_[2:])
    elif re.match(r"^\d+\. ", ln_):
        add_runs(doc.add_paragraph(style="List Number"), re.sub(r"^\d+\. ", "", ln_))
    elif ln_.strip() == "":
        pass
    else:
        m = re.match(r"^\*\*(Figure \d+)\.", ln_)
        ms = re.match(r"^\*\*(Supplementary Figure S\d+)\.", ln_)
        if m and FIGMAP.get(m.group(1)) and os.path.exists(FIGMAP[m.group(1)]):
            pic = doc.add_paragraph(); pic.alignment = WD_ALIGN_PARAGRAPH.CENTER
            pic.add_run().add_picture(FIGMAP[m.group(1)], width=Inches(6.5))
        elif ms and SUPPFIGMAP.get(ms.group(1)) and os.path.exists(SUPPFIGMAP[ms.group(1)]):
            pic = doc.add_paragraph(); pic.alignment = WD_ALIGN_PARAGRAPH.CENTER
            pic.add_run().add_picture(SUPPFIGMAP[ms.group(1)], width=Inches(6.0))
        add_runs(doc.add_paragraph(), ln_)
    i += 1

doc.save(OUT)
print("wrote", OUT, "(", len(doc.paragraphs), "paragraphs )")
