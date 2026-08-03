#!/usr/bin/env python
"""Build a docx from Markdown with FLAT headings: the title, section headings (Abstract,
Results, ...) and subheadings share the BODY font (Arial) and colour (black) — distinguished
only by bold and a light size step. A style variant of build_manuscript_docx.py; independent
output (does not touch the submission files). Usage: build_docx_flat.py [in.md] [out.docx] [landscape].

Importable: `from build_docx_flat import build`. The CLI path is unchanged — do NOT fork this
file to get a variant (BMC needs one with figures left out); pass the flags instead, so a fix
here reaches every caller. Forked builders are how two generators came to hardcode retired
strings that regenerating silently restored."""
import os, re, sys
from datetime import datetime
from docx import Document
from docx.shared import Pt, RGBColor, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.enum.section import WD_ORIENT
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

HERE = os.path.dirname(os.path.abspath(__file__))
FIGMAP = {f"Figure {k}": os.path.join(HERE, "figures", f"Figure_{k}.png") for k in range(1, 6)}
SUPPFIGMAP = {f"Supplementary Figure S{k}": os.path.join(HERE, "figures", f"SupplFig_S{k}.png") for k in range(1, 6)}

BODY_FONT = "Arial"
BODY_PT = 11
BLACK = RGBColor(0, 0, 0)                 # same colour as body text
HEAD_PT = {0: 14, 1: 12, 2: 11}           # title / section / subsection (size step only; font+colour = body)

INLINE = re.compile(r"(\*\*[^*]+\*\*|\*[^*]+\*)")
# Bare URLs and DOIs, for the optional `linkify` pass. Trailing punctuation is excluded so
# a sentence-final period or a closing bracket does not end up inside the link target.
LINK_RX = re.compile(r"(https?://[^\s)\]]*[^\s)\].,;:]|\b10\.\d{4,9}/[^\s)\]]*[^\s)\].,;:])")


def strip_links(t):
    return re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", t).replace("`", "")


def build(md_path, out_path, landscape=False, embed_figures=True, linkify=False,
          figmap=None, suppfigmap=None):
    """Render `md_path` to `out_path`. Returns the Document.

    embed_figures  False leaves the figure legends as text and embeds no images — what BMC
                   wants, since figures are uploaded as separate files.
    linkify        turn bare URLs and DOIs into real Word hyperlinks (BMC asks for links in
                   Availability of data and materials).
    """
    figmap = FIGMAP if figmap is None else figmap
    suppfigmap = SUPPFIGMAP if suppfigmap is None else suppfigmap

    doc = Document()
    cp = doc.core_properties                  # clean metadata + author (global rule §8; manuscript = corresponding author)
    cp.author = "Bertrand Chin-Ming Tan"; cp.last_modified_by = "Bertrand Chin-Ming Tan"
    cp.comments = ""; cp.created = datetime(2026, 7, 1); cp.modified = datetime(2026, 7, 1)
    n = doc.styles["Normal"]; n.font.name = BODY_FONT; n.font.size = Pt(BODY_PT); n.font.color.rgb = BLACK
    pf = n.paragraph_format; # HG, verbatim: "Use double-line spacing".
    pf.line_spacing_rule = WD_LINE_SPACING.DOUBLE; pf.space_after = Pt(6)

    sect = doc.sections[0]
    if landscape:
        sect.orientation = WD_ORIENT.LANDSCAPE; sect.page_width, sect.page_height = Pt(792), Pt(612)
    else:
        sect.page_width, sect.page_height = Pt(612), Pt(792)
    for m in ("top_margin", "bottom_margin", "left_margin", "right_margin"):
        setattr(sect, m, Pt(72))
    ln = OxmlElement("w:lnNumType"); ln.set(qn("w:countBy"), "1"); ln.set(qn("w:restart"), "continuous")
    sect._sectPr.append(ln)

    def add_hyperlink(par, url, text):
        r_id = par.part.relate_to(url, RT.HYPERLINK, is_external=True)
        hl = OxmlElement("w:hyperlink"); hl.set(qn("r:id"), r_id)
        r = OxmlElement("w:r"); rPr = OxmlElement("w:rPr")
        for tag, val in (("w:color", "0563C1"), ("w:u", "single")):
            e = OxmlElement(tag); e.set(qn("w:val"), val); rPr.append(e)
        r.append(rPr)
        t = OxmlElement("w:t"); t.text = text; t.set(qn("xml:space"), "preserve"); r.append(t)
        hl.append(r); par._p.append(hl)

    def plain(par, text):
        if not linkify:
            par.add_run(text); return
        for i, seg in enumerate(LINK_RX.split(text)):
            if not seg:
                continue
            if i % 2:                                        # odd segments are the matches
                add_hyperlink(par, seg if seg.startswith("http") else "https://doi.org/" + seg, seg)
            else:
                par.add_run(seg)

    def add_runs(par, text):
        for seg in INLINE.split(strip_links(text)):
            if not seg:
                continue
            if seg.startswith("**") and seg.endswith("**"):
                par.add_run(seg[2:-2]).bold = True
            elif seg.startswith("*") and seg.endswith("*"):
                par.add_run(seg[1:-1]).italic = True
            else:
                plain(par, seg)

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
        t = doc.add_table(rows=1, cols=len(header))
        # HG, verbatim: "Color and shading may not be used." The previous style
        # ("Light Grid Accent 1") shaded the header row and banded the body.
        t.style = "Table Grid"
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
        # A WIDE table needs a smaller face or Word breaks headers and values mid-token.
        # Supplementary Table S6a (15 columns) printed "dat/ase/t", "1.7/e-/06" and, worse,
        # stranded the minus sign of a negative bound on its own line -- 58 numbers were
        # present in the .docx and absent from the printed page. The cell string is one
        # token, so no .docx-text check can see it; only rendering and reading back can.
        pt = 9 if len(header) <= 8 else 7 if len(header) <= 12 else 6
        if len(header) > 12:
            # Word's autofit gave a long free-text column most of the width and squeezed the
            # numeric ones below the width of their own values, so a negative bound wrapped
            # and left its minus sign alone on a line -- readable as a missing value. Fixed
            # layout with an equal share stops any column being starved.
            lay = OxmlElement("w:tblLayout"); lay.set(qn("w:type"), "fixed")
            t._tbl.tblPr.append(lay)
            share = Inches(9.0 / len(header))
            for r in t.rows:
                for cell in r.cells:
                    cell.width = share
        for row in t.rows:
            row._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))
            for c in row.cells:
                for p in c.paragraphs:
                    p.paragraph_format.space_after = Pt(1)
                    for run in p.runs:
                        run.font.size = Pt(pt)
        doc.add_paragraph()

    raw = re.sub(r"<!--.*?-->", "", open(md_path, encoding="utf-8").read(), flags=re.DOTALL)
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
            # LITERAL numbers, hanging-indented -- NOT Word's "List Number" style.
            # That style stripped the "N. " and delegated numbering to Word, and because
            # the title-page affiliations and the reference list are both Markdown ordered
            # lists they landed on ONE numId with no restart: affiliations printed 1.-6.
            # and the references printed 7.-53. while the in-text citations said [1]-[47].
            # Nothing could see it -- the paragraph TEXT was numeral-free, so every text
            # based check passed. A literal number is part of the text, so it renders
            # correctly AND becomes checkable.
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.3)
            p.paragraph_format.first_line_indent = Inches(-0.3)
            add_runs(p, ln_)
        elif ln_.strip() == "":
            pass
        else:
            m = re.match(r"^\*\*(Figure \d+)\.", ln_)
            ms = re.match(r"^\*\*(Supplementary Figure S\d+)\.", ln_)
            if embed_figures and m and figmap.get(m.group(1)) and os.path.exists(figmap[m.group(1)]):
                pic = doc.add_paragraph(); pic.alignment = WD_ALIGN_PARAGRAPH.CENTER
                pic.add_run().add_picture(figmap[m.group(1)], width=Inches(6.5))
            elif embed_figures and ms and suppfigmap.get(ms.group(1)) and os.path.exists(suppfigmap[ms.group(1)]):
                pic = doc.add_paragraph(); pic.alignment = WD_ALIGN_PARAGRAPH.CENTER
                pic.add_run().add_picture(suppfigmap[ms.group(1)], width=Inches(6.0))
            add_runs(doc.add_paragraph(), ln_)
        i += 1

    doc.save(out_path)
    return doc


if __name__ == "__main__":
    MD = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, "MANUSCRIPT.md")
    OUT = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.join(HERE, "MANUSCRIPT_flatheadings.docx")
    LANDSCAPE = len(sys.argv) > 3 and sys.argv[3].lower() == "landscape"
    _doc = build(MD, OUT, LANDSCAPE)
    print("wrote", OUT, "(", len(_doc.paragraphs), "paragraphs )")
