#!/usr/bin/env python
"""Figure 1 panel (a) -- the study-design schematic.

WHY THIS FILE EXISTS. The panel shipped as `figures/Figure_1a_source.png` and had NO
generator anywhere in the tree: the only artifacts were a .png/.pdf/.svg inside
`review v7/Figure_1a_AI_safe_programmatic_replacement.zip`, produced by a matplotlib
script that was never saved. Every geometry constant below was recovered from that SVG
(glyph-path `<use>` runs give the exact strings; `<g id="text_N">` transforms give the
baseline positions and `scale x 100` gives the point size; the `patch_N` path bboxes give
the boxes). Regenerating rather than editing pixels is the project's standing rule.

WHAT CHANGED relative to the recovered original (reviewer item C4, HG_final_submission_sweep):
the "Response readout" box listed `diet / bariatric / GLP-1RA / SGLT2i / exercise` as one
undifferentiated set. That is wrong twice over -- behavioral weight loss (DRIFT2) is one of
the 13 primary magnitude cells and was missing, and GLP-1RA (STEP) and exercise (HERITAGE)
are NOT magnitude cells at all but response-enrichment sensitivity checks. The box now
separates the two, and the split is ASSERTED against table1.tsv / table2.tsv at build time
rather than typed -- see `_derive_intervention_classes`.

Canvas is 851.4 x 291.6 pt at 300 dpi = 3547 x 1215 px, identical to the recovered file,
so `figFinal.R` composes it into Figure 1 at the same 3:1 cell without redesign.
"""
import os
import re
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "figures")

# ---------------------------------------------------------------- canvas ---------------
W, H = 851.4, 291.6           # points; SVG viewBox of the recovered original
DPI = 300
BLACK = "#000000"
GREY3, GREY5 = "#333333", "#555555"
EDGE = "#4a4a4a"
BLUE_FILL, WARM_FILL = "#f4faff", "#fff8ee"
ACCENT = "#c97200"            # the orange used for the two "this is the readout" boxes
# The layer palette is NOT typed here. Panel (a) is the figure's colour key and panel (b) is
# the plot it keys, and they disagreed: the key printed methylome as #E69F00 while figFinal.R
# drew the methylome series in #D55E00, so a reader using the key could not find the amber
# series anywhere in the plot. Both panels now read one definition -- the LAY vector in
# figFinal.R, parsed below -- so the two cannot drift again.
def _layer_colors():
    r = open(os.path.join(HERE, "figFinal.R"), encoding="utf-8").read()
    m = re.search(r"^LAY\s*<-\s*c\((.*?)\)\s*$", r, re.M)
    assert m, "figFinal.R no longer defines LAY in the form this parser expects"
    pal = dict(re.findall(r'(\w+)\s*=\s*"(#[0-9A-Fa-f]{6})"', m.group(1)))
    order = ["Proteome", "Methylome", "Transcriptome", "Metabolome"]   # panel (a) reading order
    missing = [k for k in order if k not in pal]
    assert not missing, f"figFinal.R's LAY is missing {missing}"
    return [(k.lower(), pal[k].lower()) for k in order]


LAYER_COLORS = _layer_colors()

# stage boxes: (x0, x1, fill).  y is shared.
BOX_Y0, BOX_Y1 = 46.008, 212.328
BOXES = [(28.125, 216.450, BLUE_FILL), (224.820, 434.070, BLUE_FILL),
         (442.440, 647.500, WARM_FILL), (655.880, 844.200, WARM_FILL)]
BANNER = (28.125, 844.200, 226.190, 270.540)
ARROW_X = [(209.95, 221.15), (427.57, 438.77), (641.00, 652.20)]   # base x, tip x
ARROW_Y = 129.17
ARROW_H = 11.2
ROUND = 6.0                   # corner radius, points


def _cx(i):
    return (BOXES[i][0] + BOXES[i][1]) / 2.0


# ---------------------------------------------------- derived, not typed ---------------
def _read_tsv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# Which intervention class each of the 13 primary magnitude analyses belongs to. The keys
# are the parenthetical tokens Table 2 already carries in its Analysis column, so a new or
# renamed analysis fails the assert below instead of silently changing the figure's meaning.
_TOKEN_TO_CLASS = {
    "bariatric": ("bariatric",), "RYGB": ("bariatric",),
    "diet": ("diet",), "GSE84046": ("diet",),          # "adipose CR" = caloric restriction
    "diet+bariatric": ("diet", "bariatric"),
    "SGLT2i": ("SGLT2i",), "behavioral": ("behavioral",),
}
# The two Table 1 cohorts that are NOT magnitude cells. Named here so the assert can prove
# they are absent from Table 2 rather than assuming it.
_SENSITIVITY_COHORTS = {"STEP": "GLP-1RA", "HERITAGE": "exercise"}


def _derive_intervention_classes():
    """Return (primary_classes, sensitivity_labels), both derived from the shipped tables.

    Fails the build if Table 2 gains an analysis whose intervention class is unmapped, if a
    sensitivity cohort turns up among the magnitude cells, or if the two tables stop
    agreeing on how many analyses there are.
    """
    t1 = _read_tsv(os.path.join(HERE, "table1.tsv"))
    t2 = _read_tsv(os.path.join(HERE, "table2.tsv"))
    assert len(t2) == 13, f"Table 2 has {len(t2)} analyses, not the 13 the figure describes"
    assert len(t1) == len(t2) + len(_SENSITIVITY_COHORTS), (
        f"Table 1 has {len(t1)} rows; expected {len(t2)} magnitude cells + "
        f"{len(_SENSITIVITY_COHORTS)} sensitivity cohorts")

    primary, unmapped = [], []
    for row in t2:
        label = row["Analysis"]
        tok = label[label.rfind("(") + 1: label.rfind(")")] if "(" in label else ""
        if tok not in _TOKEN_TO_CLASS:
            unmapped.append(label)
            continue
        for cls in _TOKEN_TO_CLASS[tok]:
            if cls not in primary:
                primary.append(cls)
    assert not unmapped, f"Table 2 analyses with no intervention class mapped: {unmapped}"

    # A sensitivity cohort must not appear in Table 2 under any spelling.
    t2_text = " ".join(r["Analysis"] for r in t2).lower()
    for cohort in _SENSITIVITY_COHORTS:
        assert cohort.lower() not in t2_text, (
            f"{cohort} is a response-enrichment check, but it appears in Table 2")
    # ...and must appear in Table 1, carrying the class the figure prints for it.
    t1_by_cohort = {r["Cohort"]: r["Intervention (class)"] for r in t1}
    for cohort, shown in _SENSITIVITY_COHORTS.items():
        assert cohort in t1_by_cohort, f"{cohort} is missing from Table 1"
        assert shown.lower().split("-")[0] in t1_by_cohort[cohort].lower(), (
            f"Table 1 calls {cohort} '{t1_by_cohort[cohort]}', but the figure prints "
            f"'{shown}'")

    order = ["diet", "bariatric", "behavioral", "SGLT2i"]
    assert set(primary) == set(order), f"derived primary classes {sorted(primary)} != {order}"
    return order, list(_SENSITIVITY_COHORTS.values())


# ---------------------------------------------------------------- drawing ---------------
def _rbox(ax, x0, x1, y0, y1, fill, edge, lw, r=ROUND, z=1):
    ax.add_patch(FancyBboxPatch(
        (x0 + r, y0 + r), (x1 - x0) - 2 * r, (y1 - y0) - 2 * r,
        boxstyle=f"round,pad={r}", facecolor=fill, edgecolor=edge, linewidth=lw,
        mutation_aspect=1.0, zorder=z))


def build():
    primary, sensitivity = _derive_intervention_classes()
    _man = open(os.path.join(HERE, "MANUSCRIPT.md"), encoding="utf-8").read()
    assert "response-enrichment check" in _man, (
        "the panel labels STEP/HERITAGE 'response-enrichment checks'; the manuscript "
        "no longer uses that term, so the figure and the text would disagree")

    fig = plt.figure(figsize=(W / 72.0, H / 72.0), dpi=DPI)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)                       # SVG orientation: y grows downward
    ax.axis("off")
    ax.set_facecolor("white")
    fig.patch.set_facecolor("white")

    for x0, x1, fill in BOXES:
        _rbox(ax, x0, x1, BOX_Y0, BOX_Y1, fill, EDGE, 1.4)
    _rbox(ax, BANNER[0], BANNER[1], BANNER[2], BANNER[3], "#f8f8f8", "#d0d0d0", 0.8, r=4.0)

    for xb, xt in ARROW_X:
        ax.add_patch(Polygon([(xb, ARROW_Y - ARROW_H / 2), (xb, ARROW_Y + ARROW_H / 2),
                              (xt, ARROW_Y)], closed=True, facecolor=EDGE,
                             edgecolor="none", zorder=2))

    placed = []                              # (text-artist, container index or None)

    def txt(x, y, s, size, color=BLACK, weight="normal", ha="center", box=None):
        t = ax.text(x, y, s, fontsize=size, color=color, fontweight=weight,
                    ha=ha, va="baseline", zorder=3)
        placed.append((t, box, s))
        return t

    # panel letter (baked into the raster so the composite does not add a second one).
    # box="free": it sits outside every container, so the fit assert has nothing to check.
    txt(17.24, 37.51, "a", 18, weight="bold", ha="left", box="free")

    # --- box 1: feature universe ---
    txt(_cx(0), 70.39, "Feature universe", 13, weight="bold", box=0)
    txt(_cx(0), 89.02, "every measured feature", 10.2, box=0)
    for i, (name, col) in enumerate(LAYER_COLORS):
        y = 119.51 + i * 17.186
        ax.plot([81.693], [y - 2.82], marker="o", markersize=8.66, color=col,
                markeredgecolor=col, zorder=3)
        txt(95.08, y, name, 10.2, ha="left", box=0)
    txt(_cx(0), 196.74, "instrumented features enter comparison", 8.8, GREY3, box=0)

    # --- box 2: genetic nomination ---
    txt(_cx(1), 70.39, "Genetic nomination", 13, weight="bold", box=1)
    txt(_cx(1), 89.02, "cis-QTL MR vs 8 CKM GWAS", 10.2, box=1)
    txt(_cx(1), 111.03, "shared-signal filters:", 9.6, box=1)
    txt(_cx(1), 130.32, "coloc / SMR–HEIDI / pleiotropy checks", 9.2, box=1)
    _rbox(ax, 258.30, 400.59, 156.89, 180.45, "#ffffff", "#8aa0b6", 1.0, r=5.0, z=2)
    txt(_cx(1), 171.21, "high-confidence CKM set", 9.2, box=1)

    # --- box 3: group contrast ---
    txt(_cx(2), 70.39, "Group contrast", 13, weight="bold", box=2)
    _rbox(ax, 471.32, 618.63, 92.58, 114.75, "#ffffff", ACCENT, 1.2, r=5.0, z=2)
    txt(_cx(2), 106.34, "nominated", 9.7, box=2)
    txt(_cx(2), 138.91, "vs", 10.2, GREY5, box=2)
    _rbox(ax, 462.95, 627.00, 148.02, 170.19, "#ffffff", "#8a8a8a", 1.0, r=5.0, z=2)
    txt(_cx(2), 161.64, "non-nominated comparison", 9.2, box=2)
    txt(_cx(2), 196.74, "same adequately instrumented universe", 8.8, GREY3, box=2)

    # --- box 4: response readout (the C4 change lives here) ---
    txt(_cx(3), 70.39, "Response readout", 13, weight="bold", box=3)
    txt(_cx(3), 88.10, "paired intervention cohorts", 10.2, box=3)
    txt(_cx(3), 102.50, "13 primary magnitude cells:", 8.3, GREY5, box=3)
    txt(_cx(3), 116.00, " · ".join(primary), 9.0, GREY3, box=3)
    txt(_cx(3), 130.00, "response-enrichment checks:", 8.3, GREY5, box=3)
    txt(_cx(3), 142.00, " · ".join(sensitivity), 8.6, GREY3, box=3)
    _rbox(ax, 676.38, 823.69, 151.90, 174.35, "#ffffff", ACCENT, 1.1, r=5.0, z=2)
    txt(_cx(3), 165.48, "magnitude |Δ| + direction", 8.9, box=3)
    txt(_cx(3), 196.71, "methylome: baseline-variance matched", 8.7, GREY3, box=3)

    # --- banner ---
    bx = (BANNER[0] + BANNER[1]) / 2.0
    txt(bx, 245.50, "Primary analysis: rank-based nominated-vs-comparison response "
                    "magnitude (Cliff's δ) with label-permutation P", 9.7)
    txt(bx, 257.64, "Directional restoration and cross-layer node concordance are "
                    "secondary/exploratory; intervals are descriptive under feature "
                    "dependence", 8.5, GREY5)

    # ---- assert every string actually fits the box it is inside -----------------------
    # A schematic that overflows its own box is the one defect a pixel-identity gate cannot
    # see, and the C4 edit lengthened three lines. Measured, not eyeballed.
    fig.canvas.draw()
    inv = ax.transData.inverted()
    overflow = []
    checked = 0
    for t, box, s in placed:
        if box == "free":
            continue
        if box is None:
            x0, x1 = BANNER[0], BANNER[1]
        else:
            x0, x1 = BOXES[box][0], BOXES[box][1]
        checked += 1
        bb = t.get_window_extent(fig.canvas.get_renderer())
        (dx0, _), (dx1, _) = inv.transform([(bb.x0, bb.y0), (bb.x1, bb.y1)])
        pad = 4.0
        if dx0 < x0 + pad or dx1 > x1 - pad:
            overflow.append((s, round(dx0, 1), round(dx1, 1), x0, x1))
    assert not overflow, "text overflows its container box: " + repr(overflow)
    assert checked == len(placed) - 1, (
        f"the fit assert examined {checked} strings but {len(placed)} were drawn -- a "
        f"string with no container silently escapes the check")

    os.makedirs(OUT, exist_ok=True)
    png = os.path.join(OUT, "Figure_1a_source.png")
    fig.savefig(png, dpi=DPI, facecolor="white")
    fig.savefig(os.path.join(OUT, "Figure_1a_source.pdf"), facecolor="white")
    plt.close(fig)

    from PIL import Image
    w, h = Image.open(png).size
    assert (w, h) == (3547, 1215), f"canvas drifted: {w}x{h}, expected 3547x1215"
    print(f"wrote figures/Figure_1a_source.png ({w}x{h} px, {W}x{H} pt @ {DPI} dpi)")
    print(f"  primary magnitude classes (derived from table2.tsv): {primary}")
    print(f"  response-enrichment checks (derived from table1.tsv): {sensitivity}")
    return png


if __name__ == "__main__":
    build()
