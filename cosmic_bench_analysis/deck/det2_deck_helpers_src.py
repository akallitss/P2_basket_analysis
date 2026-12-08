"""Build the weekly-meeting deck on the IRFU template (road.pptx)."""
import copy, sys
import math
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.oxml.ns import qn
from lxml import etree
from PIL import Image

TMP = "/local/home/ak271430/.claude/jobs/6a168f88/tmp"
FIG = TMP + "/figs/"
OUT = sys.argv[1]

RED = RGBColor(0xE5, 0x00, 0x19)
DARK = RGBColor(0x26, 0x26, 0x26)
NAVY = RGBColor(0x3E, 0x4A, 0x83)
TEAL = RGBColor(0x00, 0x93, 0xA7)
GREY = RGBColor(0x6B, 0x6B, 0x6B)
LIGHT = RGBColor(0xF2, 0xF2, 0xF2)
PALERED = RGBColor(0xFD, 0xE8, 0xEA)
PALENAVY = RGBColor(0xE8, 0xEA, 0xF3)
GREEN = RGBColor(0x2E, 0x8B, 0x3E)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
FONT = "Arial"

prs = Presentation(TMP + "/road.pptx")
slides = list(prs.slides)
title_slide, backup_div, ref = slides[0], slides[12], slides[2]

# footer + slide-number placeholders copied from an existing content slide
foot_xml = [copy.deepcopy(sh._element) for sh in ref.shapes
            if sh.is_placeholder and sh.placeholder_format.idx in (11, 12)]

# drop every slide except title and backup divider
sldIdLst = prs.slides._sldIdLst
for sldId, s in zip(list(sldIdLst), slides):
    if s is title_slide or s is backup_div:
        continue
    prs.part.drop_rel(sldId.rId)
    sldIdLst.remove(sldId)

from pptx.opc.packuri import PackURI
backup_div.part.partname = PackURI("/ppt/slides/slide900.xml")
LAYOUT = [l for l in prs.slide_layouts if l.name == "Title and Content"][0]


# ---------------------------------------------------------------- helpers
def new_slide(title, notes=None):
    s = prs.slides.add_slide(LAYOUT)
    for ph in list(s.placeholders):
        if ph.placeholder_format.idx == 1:
            ph._element.getparent().remove(ph._element)
    s.shapes.title.text = title
    for x in foot_xml:
        s.shapes._spTree.append(copy.deepcopy(x))
    if notes:
        s.notes_slide.notes_text_frame.text = notes
    return s


def _bullet(p, level, char="•"):
    pPr = p._p.get_or_add_pPr()
    mar = 228600 + level * 228600
    pPr.set("marL", str(mar))
    pPr.set("indent", str(-228600 + 0))
    for tag in ("a:buNone", "a:buChar", "a:buAutoNum"):
        for e in pPr.findall(qn(tag)):
            pPr.remove(e)
    bu = etree.SubElement(pPr, qn("a:buChar"))
    bu.set("char", char if level == 0 else "–")


def _nobullet(p):
    pPr = p._p.get_or_add_pPr()
    pPr.set("marL", "0"); pPr.set("indent", "0")
    etree.SubElement(pPr, qn("a:buNone"))


def text(slide, x, y, w, h, paras, size=15, anchor=MSO_ANCHOR.TOP, name=None,
         align=PP_ALIGN.LEFT, space=4):
    """paras: list of str or dict(t=..., lvl=0, b=False, c=None, bullet=True, size=None)
    t may be a list of (text, {b, c, i}) runs."""
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    if name:
        tb.name = name
    tf = tb.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = anchor
    tf.margin_left = tf.margin_right = Inches(0.05)
    tf.margin_top = tf.margin_bottom = Inches(0.03)
    first = True
    for para in paras:
        if isinstance(para, str):
            para = dict(t=para)
        p = tf.paragraphs[0] if first else tf.add_paragraph()
        first = False
        p.alignment = align
        p.space_after = Pt(para.get("sa", space))
        if para.get("bullet", True) and not para.get("head"):
            _bullet(p, para.get("lvl", 0))
        else:
            _nobullet(p)
        runs = para["t"] if isinstance(para["t"], list) else [(para["t"], {})]
        for rt, ro in runs:
            r = p.add_run()
            r.text = rt
            f = r.font
            f.name = FONT
            f.size = Pt(ro.get("size", para.get("size", size if para.get("lvl", 0) == 0 else size - 2)))
            f.bold = ro.get("b", para.get("b", para.get("head", False)))
            f.italic = ro.get("i", False)
            col = ro.get("c", para.get("c", RED if para.get("head") else DARK))
            f.color.rgb = col
    return tb


def pic(slide, path, x, y, w=None, h=None, name=None):
    """Place image inside box (x,y,w,h), keep aspect, centred in the box."""
    W, H = Image.open(path).size
    ar = W / H
    if w and h:
        if w / h > ar:
            ww, hh = h * ar, h
        else:
            ww, hh = w, w / ar
        x += (w - ww) / 2
    elif w:
        ww, hh = w, w / ar
    else:
        ww, hh = h * ar, h
    p = slide.shapes.add_picture(path, Inches(x), Inches(y), Inches(ww), Inches(hh))
    if name:
        p.name = name
    return p


def box(slide, x, y, w, h, txt, fill=LIGHT, line=None, color=DARK, size=13, bold=False,
        shape=MSO_SHAPE.ROUNDED_RECTANGLE, align=PP_ALIGN.CENTER, name=None):
    s = slide.shapes.add_shape(shape, Inches(x), Inches(y), Inches(w), Inches(h))
    if name:
        s.name = name
    if shape == MSO_SHAPE.ROUNDED_RECTANGLE:
        s.adjustments[0] = 0.12
    s.fill.solid(); s.fill.fore_color.rgb = fill
    if line is None:
        s.line.fill.background()
    else:
        s.line.color.rgb = line; s.line.width = Pt(1.25)
    s.shadow.inherit = False
    tf = s.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = Inches(0.08)
    tf.margin_top = tf.margin_bottom = Inches(0.04)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    lines = txt if isinstance(txt, list) else [txt]
    for i, ln in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align
        runs = ln if isinstance(ln, list) else [(ln, {})]
        for rt, ro in runs:
            r = p.add_run(); r.text = rt
            r.font.name = FONT
            r.font.size = Pt(ro.get("size", size))
            r.font.bold = ro.get("b", bold if i == 0 else False)
            r.font.color.rgb = ro.get("c", color)
    return s


def arrow(slide, x1, y1, x2, y2, color=GREY, width=1.75):
    c = slide.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1), Inches(y1), Inches(x2), Inches(y2))
    c.line.color.rgb = color
    c.line.width = Pt(width)
    ln = c.line._get_or_add_ln()
    tail = etree.SubElement(ln, qn("a:tailEnd"))
    tail.set("type", "triangle"); tail.set("w", "med"); tail.set("len", "med")
    return c


def caption(slide, x, y, w, t, size=10):
    return text(slide, x, y, w, 0.3, [dict(t=t, bullet=False, c=GREY, size=size)], size=size)


def table(slide, x, y, w, col_w, rows, size=11, row_h=0.36, head_fill=RED, name=None,
          first_col_bold=True, fills=None):
    nr, nc = len(rows), len(rows[0])
    gt = slide.shapes.add_table(nr, nc, Inches(x), Inches(y), Inches(w), Inches(row_h * nr))
    if name:
        gt.name = name
    t = gt.table
    tblPr = t._tbl.tblPr
    # neutral look: drop the banding/style id influence
    tblPr.set("firstRow", "1"); tblPr.set("bandRow", "0")
    for j, cw in enumerate(col_w):
        t.columns[j].width = Inches(cw)
    for i, row in enumerate(rows):
        t.rows[i].height = Inches(row_h)
        for j, val in enumerate(row):
            cell = t.cell(i, j)
            cell.margin_left = cell.margin_right = Inches(0.06)
            cell.margin_top = cell.margin_bottom = Inches(0.03)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            tf = cell.text_frame; tf.word_wrap = True
            runs = val if isinstance(val, list) else [(val, {})]
            p = tf.paragraphs[0]
            for rt, ro in runs:
                r = p.add_run(); r.text = rt
                r.font.name = FONT; r.font.size = Pt(ro.get("size", size))
                if i == 0:
                    r.font.bold = True; r.font.color.rgb = WHITE
                else:
                    r.font.bold = ro.get("b", first_col_bold and j == 0)
                    r.font.color.rgb = ro.get("c", DARK)
            cell.fill.solid()
            if i == 0:
                cell.fill.fore_color.rgb = head_fill
            elif fills and fills.get((i, j)) is not None:
                cell.fill.fore_color.rgb = fills[(i, j)]
            else:
                cell.fill.fore_color.rgb = LIGHT if i % 2 == 0 else WHITE
    return gt


def stat(slide, x, y, w, big, small, color=RED):
    text(slide, x, y, w, 0.75, [dict(t=big, bullet=False, b=True, c=color, size=36)],
         align=PP_ALIGN.LEFT)
    text(slide, x, y + 0.72, w, 0.7, [dict(t=small, bullet=False, c=DARK, size=13)])


# ---------------------------------------------------------------- plain helpers
from pptx.chart.data import CategoryChartData
from pptx.enum.chart import XL_CHART_TYPE, XL_LEGEND_POSITION, XL_MARKER_STYLE

LINEGREY = "A6A6A6"


def _cell_lines(cell, top=None, bottom=None):
    tcPr = cell._tc.get_or_add_tcPr()
    for tag in ("a:lnL", "a:lnR", "a:lnT", "a:lnB"):
        for e in tcPr.findall(qn(tag)):
            tcPr.remove(e)
    els = []
    for tag, spec in (("a:lnL", None), ("a:lnR", None), ("a:lnT", top), ("a:lnB", bottom)):
        ln = etree.Element(qn(tag))
        if spec is None:
            ln.set("w", "0"); etree.SubElement(ln, qn("a:noFill"))
        else:
            ln.set("w", str(spec[1]))
            sf = etree.SubElement(ln, qn("a:solidFill"))
            c = etree.SubElement(sf, qn("a:srgbClr")); c.set("val", spec[0])
        els.append(ln)
    for i, e in enumerate(els):
        tcPr.insert(i, e)


def plain_table(slide, x, y, col_w, rows, size=12, row_h=0.4, name=None, grey_rows=()):
    nr, nc = len(rows), len(rows[0])
    gt = slide.shapes.add_table(nr, nc, Inches(x), Inches(y), Inches(sum(col_w)), Inches(row_h * nr))
    if name:
        gt.name = name
    t = gt.table
    tblPr = t._tbl.tblPr
    tblPr.set("firstRow", "0"); tblPr.set("bandRow", "0")
    sid = tblPr.find(qn("a:tableStyleId"))
    if sid is not None:
        tblPr.remove(sid)
    for j, cw in enumerate(col_w):
        t.columns[j].width = Inches(cw)
    for i, row in enumerate(rows):
        t.rows[i].height = Inches(row_h)
        for j, val in enumerate(row):
            cell = t.cell(i, j)
            cell.margin_left = cell.margin_right = Inches(0.06)
            cell.margin_top = cell.margin_bottom = Inches(0.03)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            tf = cell.text_frame; tf.word_wrap = True
            runs = val if isinstance(val, list) else [(val, {})]
            p = tf.paragraphs[0]
            for rt, ro in runs:
                r = p.add_run(); r.text = rt
                r.font.name = FONT; r.font.size = Pt(ro.get("size", size))
                r.font.bold = ro.get("b", i == 0 or j == 0)
                r.font.color.rgb = ro.get("c", GREY if i in grey_rows else DARK)
            cell.fill.background()
            _cell_lines(cell,
                        top=("262626", 12700) if i == 0 else None,
                        bottom=("262626", 12700) if i in (0, nr - 1) else (LINEGREY, 6350))
    return gt


def outline(slide, x, y, w, h, txt, size=13, bold=False, align=PP_ALIGN.CENTER, name=None):
    return box(slide, x, y, w, h, txt, fill=WHITE, line=DARK, color=DARK, size=size, bold=bold,
               shape=MSO_SHAPE.RECTANGLE, align=align, name=name)


def style_chart(ch, size=11):
    ch.font.name = FONT
    ch.font.size = Pt(size)
    ch.font.color.rgb = DARK


# ---------------------------------------------------------------- 1 title
for sh in title_slide.shapes:
    if not sh.has_text_frame:
        continue
    tf = sh.text_frame
    old = tf.text.strip()

    def settext(new):
        paras = tf.paragraphs
        # keep the formatting of the last non-empty run
        runs = [r for p in paras for r in p.runs if r.text.strip()]
        keep = runs[-1] if runs else None
        for p in paras:
            for r in list(p.runs):
                if keep is None or r._r is not keep._r:
                    r._r.getparent().remove(r._r)
        if keep is not None:
            keep.text = new
    if "RoadMap" in old:
        settext("P2 Micromegas: R&D Final Phase and Detector Performance")
    elif "February" in old:
        settext("Wednesday, 18 November 2026")
    elif "Gairot" in old:
        settext("A. Kallitsopoulou")
title_slide.notes_slide.notes_text_frame.text = (
    "Focus of this week: recap the surviving ideas for increasing the detector gain "
    "and show progress from the ongoing studies (cosmics, Fe55, simulation).")

# ================================================================ section 1: detector R&D final phase
GS = TMP + "/gs/"


def divider(label_text, notes=None):
    s = prs.slides.add_slide(backup_div.slide_layout)
    for ph in list(s.placeholders):
        ph._element.getparent().remove(ph._element)
    for sh in backup_div.shapes:
        el = copy.deepcopy(sh._element)
        s.shapes._spTree.append(el)
    for sh in s.shapes:
        if sh.has_text_frame and sh.text_frame.text.strip() == "Back Up":
            r = sh.text_frame.paragraphs[0].runs
            r[0].text = label_text
            for extra in r[1:]:
                extra._r.getparent().remove(extra._r)
            sh.width = Inches(9.0)
    if notes:
        s.notes_slide.notes_text_frame.text = notes
    return s


divider("Detector R&D Final Phase", "Status of the modifications for the end-of-2026 production: mechanics and PCB.")

# ---------------------------------------------------------------- R&D 1: mechanics
s = new_slide("Final Phase: Mechanics",
              "From the 'P2 Micromegas Revision' deck. Drift frame V3 is a 2D drawing (DXF): the drift-wire slot, "
              "foam slot, bores and heights cannot be checked until a 3D file or section is available. Connectors "
              "FX20-140P move to the PCB back with 10 mm clearance to the carbon back. The figure shows the frame "
              "NOW and the proposed NEW layout (hole symbols enlarged); the +1.5 mm overhang drawn there was "
              "illustrative only.")
rows = [["Part", "Changes", "Status / open"],
        ["3D drift frame", "Extension behind the connectors (supports the whole PCB), holes for the connector "
                           "clips, HV openings at the corners, screw holes matching the PCB, corner slot for a "
                           "conductive foam (drift contact)",
         "V3 received (2D); extension behind the connectors still missing; no place yet for the HV filter boxes"],
        ["Carbon drift piece", "Small square extension that presses on the foam; 3 mm",
         "Check the gas-flow channel; choose the conductive foam"],
        ["Carbon back", "Holes matching the new pattern; connector extension removed (connectors on the PCB "
                        "back); 3 mm; support pattern; slots for the FX20", "—"]]
plain_table(s, 0.5, 1.3, [1.45, 3.05, 2.2], rows, size=11, row_h=1.0, name="Mechanics table")
pic(s, GS + "mm_s7.png", 7.4, 1.25, w=5.5, name="Fig frame now new")
caption(s, 7.4, 4.45, 5.5, "Drift frame, NOW and NEW: extension behind the connectors (orange), HV openings, "
        "37 screw holes", size=10)
text(s, 0.5, 5.6, 12.3, 1.2, [
    dict(t="Goal: production at the end of 2026", b=True, bullet=False),
    dict(t="Next: the frame maker adds the extension behind the connectors; 3D file needed to check the slots"),
], size=14, space=4)

# ---------------------------------------------------------------- R&D 2: PCB and insulation mask
s = new_slide("Final Phase: PCB and Insulation Mask",
              "From the 'P2 Micromegas Revision' and 'P2 PCB Revision' decks and the final-version check of "
              "13 Nov (12 Nov PCB on frame V3): 27 of 37 screw holes aligned; straight sides and inner arc all "
              "aligned; outer arc: the PCB keeps 9 positions between the signal lines while the frame has 13 at "
              "equal pitch, so the frame holes should take the PCB positions (moving PCB holes would cut tracks); "
              "the two outer-arc end holes were moved by about 2.45 mm by the designer (to ask why). No hole "
              "touches the O-ring groove or the gas channel.")
rows = [["Part", "Changes", "Status / open"],
        ["PCB", "Screw holes made regular along the sides; one corner pad given up for a new drift pad, "
                "connected to the drift contact; bigger mesh-contact pad; bigger alignment marks; connectors "
                "on the back",
         "12 Nov PCB on frame V3: 27 of 37 screw holes aligned; outer arc to adapt on the frame side"],
        ["Insulation mask", "Openings for the drift pad, the mesh-pad contact and the alignment marks; "
                            "screw openings updated", "Mask files prepared"],
        ["Open questions", "The sacrificed signal pad (sector 0): ground or floating? Where is the ground point?",
         "To ask the electronics designer"]]
plain_table(s, 0.5, 1.3, [1.45, 3.05, 2.2], rows, size=11, row_h=1.0, name="PCB table")
pic(s, GS + "mm_s24.png", 7.6, 1.2, w=5.2, name="Fig PCB now new")
caption(s, 7.6, 4.6, 5.2, "PCB, NOW and NEW: screw holes, connectors moved to the back, alignment marks, "
        "drift pad in corner A", size=10)
text(s, 0.5, 5.6, 12.3, 1.2, [
    dict(t="The PCB outline does not change; only holes, pads and marks move", b=True, bullet=False),
    dict(t="Next: send the hole check to the frame maker and the designer; check the next PCB delivery"),
], size=14, space=4)

divider("Detector Performance", "Second part: how to increase the gain seen by the VMM.")


# ---------------------------------------------------------------- 2 motivation
s = new_slide("Why We Need More Gain: VMM 85 % vs DREAM 96 %",
              "SPS July 2026, same chambers, same tracks, same cuts. The deficit is the VMM "
              "discriminator, not the chamber. Low-gain pads lose most.")
pic(s, FIG + "vmm_vs_dream_gain.jpg", 0.5, 1.25, w=7.2, name="Fig VMM vs DREAM by pad gain")
caption(s, 0.5, 5.35, 7.2, "SPS July 2026, P2_OUT: pads grouped by local gain; green ticks = VMM "
        "per-chip thresholds")
text(s, 8.0, 1.3, 4.9, 5.3, [
    dict(t="What the beam test showed", head=True, size=17),
    dict(t=[("P2_OUT: VMM ", {}), ("85 %", {"b": True}), (" vs DREAM ", {}), ("96 %", {"b": True}),
            (" on the same tracks", {})]),
    dict(t="Pad gain varies ×3.9 across the chamber"),
    dict(t="Pads at 0.58× gain: VMM 63 % vs DREAM 92 %"),
    dict(t="The best VMM pads already reach 95–96 %"),
    dict(t="→ the chamber works, the VMM readout is gain-starved", b=True, c=RED, bullet=False, sa=14),
    dict(t="Two ways to close the gap", head=True, size=17),
    dict(t=[("A  Electronics", {"b": True}), (": let the VMM see smaller signals", {})]),
    dict(t=[("B  Detector", {"b": True}), (": make more, and more uniform, signal", {})]),
    dict(t="…without losing timing (≲ 20 ns), e/γ separation or stability", c=GREY, bullet=False),
], size=15)

# ---------------------------------------------------------------- 3 roadmap diagram
s = new_slide("", "Schematic from my notes of 21 Oct. Electronics priority: gain first, then "
              "thresholds, peaking time last. Detector side: drift gap, gas, amplification gap "
              "and homogeneity.")
_t = s.shapes.title
_t._element.getparent().remove(_t._element)
box(s, 4.17, 0.75, 5.0, 0.9, [[("Low VMM efficiency", {"b": True, "size": 20})],
                              [("compared to DREAM, SPS beam test", {"c": GREY, "size": 14})]],
    fill=WHITE, line=DARK, shape=MSO_SHAPE.RECTANGLE, name="Problem")
arrow(s, 5.3, 1.65, 3.4, 2.3, color=DARK, width=1.5)
arrow(s, 8.03, 1.65, 9.93, 2.3, color=DARK, width=1.5)


def numbered(slide, x, y, w, h, items, note):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame; tf.word_wrap = True
    for k, (main, sub) in enumerate(items):
        p = tf.paragraphs[0] if k == 0 else tf.add_paragraph()
        p.space_after = Pt(8)
        pPr = p._p.get_or_add_pPr()
        pPr.set("marL", "342900"); pPr.set("indent", "-342900")
        an = etree.SubElement(pPr, qn("a:buAutoNum")); an.set("type", "arabicPeriod")
        for rt, col in ((main, DARK), (sub, GREY)):
            if not rt:
                continue
            r = p.add_run(); r.text = rt
            r.font.name = FONT; r.font.size = Pt(16); r.font.color.rgb = col
    p = tf.add_paragraph(); p.space_before = Pt(6)
    _nobullet(p)
    r = p.add_run(); r.text = note
    r.font.name = FONT; r.font.size = Pt(14); r.font.italic = True; r.font.color.rgb = GREY
    return tb


box(s, 0.6, 2.3, 5.6, 0.6, "A   Electronics (VMM3a)", fill=WHITE, line=DARK, color=DARK,
    size=18, bold=True, shape=MSO_SHAPE.RECTANGLE)
numbered(s, 0.7, 3.1, 5.5, 2.3, [
    ("VMM gain 3 → 4.5 mV/fC", "  (first)"),
    ("Thresholds: lower and equalise, global and per channel", "  (second)"),
    ("Peaking time", "  (last)")],
    "…as long as the S/N stays good")
box(s, 7.13, 2.3, 5.6, 0.6, "B   Detector gain & homogeneity", fill=WHITE, line=DARK, color=DARK,
    size=18, bold=True, shape=MSO_SHAPE.RECTANGLE)
numbered(s, 7.23, 3.1, 5.5, 2.3, [
    ("Drift gap 4 → 5 mm (more primaries)", ""),
    ("Gas: quencher fraction, Ar vs Ne", ""),
    ("Amplification gap / mesh HV, safe without sparking", ""),
    ("Gain uniformity across the plane", "")],
    "key question: drift gap or amplification gap?")
text(s, 0.6, 5.65, 12.1, 0.9, [
    dict(t=[("Constraints:  ", {"b": True}),
            ("time resolution ≲ 20 ns  ·  e/γ separation  ·  no sparking / stability  ·  S/N", {})],
         bullet=False, sa=6),
    dict(t=[("Studies:  ", {"b": True}),
            ("cosmic stand (3 chambers, VMM)  ·  Fe55 gain map  ·  SPS data  ·  "
             "simulation (Geant4 + Heed + Garfield/Magboltz)", {})], bullet=False),
], size=15)

# ---------------------------------------------------------------- 4 ideas table
s = new_slide("Surviving Ideas for More Gain: What We Have on Each",
              "Only ideas with something measured or simulated behind them. The amplification-gap "
              "option is dropped: only the 150 um bulk is available to us.")
rows = [
    ["Idea", "What it buys", "Price / risk", "What we have", "Status"],
    ["A1  VMM gain 3 → 4.5 mV/fC", "×1.5 signal over threshold", "S/N, saturation",
     "measured: SPS (4.5 better than 3.0 at every peaking time)", "in use"],
    ["A2  Lower + per-channel thresholds", "SPS model: P2_OUT 84 → 85–88 % in beam", "noisy channels → masks",
     "measured: cosmics, global scan + per-channel trims", "in progress"],
    ["A3  Peaking time", "higher ε at 200 ns than at 25–100 ns", "rate / pile-up",
     "measured: SPS scan 25–200 ns", "in use (200 ns)"],
    ["B1  Mesh HV", "×e per 22–32 V", "sparks, stability",
     "measured: SPS HV scan, Fe55", "spark-limited"],
    ["B2  Drift gap 4 → 5 mm", "+28 % primaries", "timing; photons +5–15 %",
     "simulation only", "to quantify"],
    ["B3  Ar/iso 95/5 → 90/10", "+7 % primaries, better transparency", "HV for the same gain?",
     "simulation only", "candidate"],
    ["B4  Ne-based gas", "1.3–1.7× fewer photon fakes", "half the primaries",
     "simulation only", "dropped"],
]
plain_table(s, 0.5, 1.3, [2.95, 3.0, 2.15, 3.03, 1.2], rows, size=12, row_h=0.6,
            name="Ideas table", grey_rows=(7,))
caption(s, 0.5, 6.25, 12.3, "Primaries: 100 MeV e⁻, Geant4 + Heed. SPS threshold model from the July data. "
        "The A-side story follows: SPS → cosmic stand → global threshold → per-channel thresholds.", size=11)

# ---------------------------------------------------------------- 5 SPS (merged)
s = new_slide("SPS: What We Saw, Why We Went to Cosmics",
              "Same chambers, same tracks, same cuts for DREAM and VMM. Left: VMM efficiency vs peaking time at "
              "3.0 and 4.5 mV/fC (DREAM 0.91-0.97). Middle: the mesh HV scan and the x1.5 amplifier-gain step fall on "
              "one Landau-past-threshold curve. Right: the same configuration file with only the per-chip threshold "
              "lines changed, four pairs 36 min apart.")
pic(s, FIG + "s24_right.png", 0.5, 1.15, w=5.1, name="Fig SPS gain and peaking")
pic(s, FIG + "s25_left2.png", 5.85, 1.45, w=7.0, name="Fig SPS HV and thresholds")
text(s, 0.5, 5.05, 6.0, 1.8, [
    dict(t="What the SPS data show", head=True, size=15),
    dict(t="DREAM 0.94–0.97 on the same tracks; VMM at best 0.85"),
    dict(t="Every electronics knob (gain, peaking time, threshold) still moves the VMM efficiency"),
    dict(t="→ the chamber works; the VMM signal is too small for its threshold", b=True, bullet=False),
], size=13, space=3)
text(s, 6.85, 5.05, 6.0, 1.8, [
    dict(t="What they could not tell → cosmic stand", head=True, size=15),
    dict(t="Only one threshold per chip, set from noise onsets"),
    dict(t="Efficiency vs threshold was only modelled, never scanned"),
    dict(t="In the beam hall the noise sat 5–10 DAC higher than on the bench"),
], size=13, space=3)


# ---------------------------------------------------------------- 6b what we call the threshold
s = new_slide("What We Call the Threshold",
              "The sdt DAC sets one absolute voltage per chip; each channel sits on its own baseline. "
              "The quantity that decides efficiency and noise is the distance threshold minus baseline.")
pic(s, FIG + "fig6_pulse_cartoon.png", 0.5, 1.25, w=6.5, name="Fig pulse cartoon")
caption(s, 0.5, 4.6, 6.5, "One VMM channel, 200 ns peaking: a pulse is recorded only if it climbs "
        "from the baseline above the threshold")
text(s, 7.3, 1.25, 5.6, 5.4, [
    dict(t="One threshold per chip", head=True, size=15),
    dict(t="10-bit DAC sdt, shared by the 64 channels: threshold = 0.801 × sdt + 25.2 mV (1 count ≈ 0.8 mV)"),
    dict(t="Each channel rests on its own baseline, ~150–180 mV"),
    dict(t="What matters: d = threshold − baseline", head=True, size=15),
    dict(t="The same sdt 230 is 48 counts above baseline on VMM 18, only 29 on VMM 14"),
    dict(t="July SPS: d from ≈ 20 (VMM 10) to > 100 (VMM 4, 9) — one config value, very different thresholds"),
    dict(t="At 4.5 mV/fC: chips fill with noise once d ≲ 10–20 ADC (≈ 2–4 fC, 2–4 σ of the baseline noise)"),
    dict(t="Per channel", head=True, size=15),
    dict(t="5-bit trim lowers one channel by ~1.1 mV per step (working since 13 Nov)"),
], size=13, space=3)

# ---------------------------------------------------------------- 6c SPS noise scan + extrapolation
s = new_slide("SPS: Noise Scan and Extrapolation",
              "Bench noise scan at CERN without beam, then a model: DREAM pulse-height spectra of the same "
              "pads cut at the VMM threshold. It reproduces July and predicts what lower thresholds give.")
pic(s, FIG + "fig9_bench_noise_scan.png", 0.5, 1.25, w=6.1, name="Fig bench noise scan")
caption(s, 0.5, 3.33, 6.1, "Bench, no beam (29–30 Jul): noise hits per chip vs sdt, P2_OUT chips")
text(s, 0.5, 3.75, 6.1, 1.6, [
    dict(t="Each chip turns on with noise at its own sdt (215–230 at 4.5 mV/fC)"),
    dict(t="The noise starts in 1–3 channels per chip, then spreads"),
    dict(t="This scan gave the July “opt” configuration"),
], size=13, space=3)
pic(s, FIG + "fig11_clean.png", 7.0, 1.2, w=5.8, name="Fig eff vs threshold model")
caption(s, 7.0, 4.85, 5.8, "Model: the DREAM pulse-height spectrum of every P2_OUT pad, cut at a VMM threshold d above the baseline. Dots: where each chip sat in July", size=10)
text(s, 0.5, 5.4, 12.3, 1.4, [
    dict(t="Model reproduces July: 83.7 % (measured 85.3 %) vs DREAM 95.6 %"),
    dict(t="Each chip just above its own noise, 3 channels masked → ~91 %; with per-channel trims ~93 %"),
    dict(t="In the beam hall the noise onsets are 5–10 DAC higher → gain over July shrinks to ~5–7 points (chip average 80 → 85–88 %)"),
    dict(t="→ lowering and equalising the thresholds should recover efficiency: the cosmic stand tests this directly",
         b=True, bullet=False),
], size=13, space=3)


# ---------------------------------------------------------------- 7 cosmic bench setup
s = new_slide("Cosmic Stand: Three P2 Chambers + Scintillators",
              "Same three chambers as at SPS, lying flat with the SPS spacing. Two scintillators above "
              "the stack, one below; their coincidence is recorded by the VMM DAQ itself on hybrid H0.")
pic(s, FIG + "../setup_s.jpg", 0.5, 1.15, h=5.6, name="Photo cosmic stand")
# side-view schematic
X0, W0 = 5.05, 3.0
outline(s, X0 + 0.35, 1.3, W0 - 0.7, 0.32, "2 scintillators", size=11)
cham = [("P2_IN (det3)", "z = 320 mm", 2.35), ("P2_MID (det2)", "z = 630 mm", 3.45),
        ("P2_OUT (det1)", "z = 940 mm", 4.55)]
for nm, z, yy in cham:
    outline(s, X0, yy, W0, 0.42, [[(nm, {"b": True, "size": 12})]], size=12)
    text(s, X0, yy + 0.43, W0, 0.3, [dict(t=z, bullet=False, c=GREY, size=11)], align=PP_ALIGN.CENTER)
outline(s, X0 + 0.35, 5.75, W0 - 0.7, 0.32, "1 scintillator", size=11)
mu = s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(X0 + 2.62), Inches(1.15),
                            Inches(X0 + 2.85), Inches(6.3))
mu.line.color.rgb = RED; mu.line.width = Pt(1.5); mu.line.dash_style = 4
text(s, X0 + 2.75, 1.0, 0.5, 0.3, [dict(t="μ", bullet=False, c=RED, size=14, b=True)])
text(s, 8.4, 1.25, 4.5, 5.5, [
    dict(t="Readout", head=True, size=15),
    dict(t="VMM3a, 4.5 mV/fC, 200 ns peaking time"),
    dict(t="3 connectors per chamber (~1/3 of the area), 9 hybrids, 18 VMMs, Samtec 2 m cables"),
    dict(t="Chambers", head=True, size=15),
    dict(t="HV mesh/drift 420/720, 430/730, 430/730 V"),
    dict(t="Ar/iso 95/5"),
    dict(t="Trigger", head=True, size=15),
    dict(t="3 scintillators; their coincidence goes into hybrid H0 → time stamp in the same data stream"),
    dict(t="No external trigger: the VMMs run self-triggered, muons are tagged offline"),
    dict(t="Expected (toy MC, ε = 1): ~2080 triple coincidences / h", c=GREY),
], size=13, space=3)

# ================================================================ step-by-step threshold schematic
BASEL = [158, 165, 152, 170, 161, 149, 163, 175, 157, 160, 168, 154]   # mV, illustrative
SIG = 3.5                                                                # mV noise sigma (default)
SIGS = [3.2, 2.6, 3.6, 4.4, 3.0, 2.5, 3.4, 4.6, 2.8, 3.1, 3.9, 2.4]    # mV, illustrative per channel
NSTEPS = 5
PX0, PX1, PYT, PYB = 1.15, 7.55, 1.45, 5.75
MV0, MV1 = 140.0, 212.0
NOISEFILL = RGBColor(0xD9, 0xD9, 0xD9)


def ymv(mv):
    return PYB - (mv - MV0) / (MV1 - MV0) * (PYB - PYT)


def xch(i):
    return PX0 + 0.42 + i * 0.52


def hline(slide, x1, x2, y, color, width=1.5, dash=None, name=None):
    c = slide.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1), Inches(y), Inches(x2), Inches(y))
    c.line.color.rgb = color; c.line.width = Pt(width)
    if dash:
        c.line.dash_style = dash
    if name:
        c.name = name
    return c


def vline(slide, x, y1, y2, color, width=1.0, arrow_end=False, arrow_both=False):
    c = slide.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x), Inches(y1), Inches(x), Inches(y2))
    c.line.color.rgb = color; c.line.width = Pt(width)
    ln = c.line._get_or_add_ln()
    if arrow_end or arrow_both:
        e = etree.SubElement(ln, qn("a:tailEnd")); e.set("type", "triangle"); e.set("w", "sm"); e.set("len", "sm")
    if arrow_both:
        e = etree.SubElement(ln, qn("a:headEnd")); e.set("type", "triangle"); e.set("w", "sm"); e.set("len", "sm")
    return c


def label(slide, x, y, w, t, size=11, color=DARK, bold=False, align=PP_ALIGN.LEFT, italic=False):
    tb = text(slide, x, y, w, 0.3, [dict(t=[(t, {"b": bold, "c": color, "i": italic})], bullet=False, size=size)],
              size=size, align=align)
    tb.text_frame.margin_left = tb.text_frame.margin_right = 0
    return tb


def chip_frame(slide, step):
    # axes
    vline(slide, PX0, PYT - 0.05, PYB, DARK, 1.0)
    hline(slide, PX0, PX1, PYB, DARK, 1.0)
    for mv in (150, 160, 170, 180, 190, 200):
        y = ymv(mv)
        hline(slide, PX0 - 0.06, PX0, y, DARK, 0.75)
        label(slide, PX0 - 0.55, y - 0.12, 0.45, str(mv), size=10, color=GREY, align=PP_ALIGN.RIGHT)
    lb = text(slide, -0.35, 3.45, 2.2, 0.3, [dict(t="shaper output [mV]", bullet=False, c=GREY, size=11)],
              align=PP_ALIGN.CENTER)
    lb.rotation = 270
    for i in range(len(BASEL)):
        label(slide, xch(i) - 0.2, PYB + 0.03, 0.4, str(i + 1), size=10, color=GREY, align=PP_ALIGN.CENTER)
    label(slide, PX0, PYB + 0.3, PX1 - PX0, "channels of one VMM chip (12 of the 64 shown, illustrative values)",
          size=11, color=GREY, align=PP_ALIGN.CENTER)
    # step indicator
    if step is None:
        return
    tb = slide.shapes.add_textbox(Inches(PX1 - 2.4), Inches(1.1), Inches(2.4), Inches(0.3))
    p = tb.text_frame.paragraphs[0]; p.alignment = PP_ALIGN.RIGHT
    for k in range(1, NSTEPS + 1):
        r = p.add_run(); r.text = f" {k} "
        r.font.name = FONT; r.font.size = Pt(13)
        r.font.bold = (k == step); r.font.color.rgb = RED if k == step else RGBColor(0xBF, 0xBF, 0xBF)


def channels(slide, masked=(), live_color=DARK, masked_text="masked"):
    for i, b in enumerate(BASEL):
        x = xch(i)
        top, bot = ymv(b + 2 * SIGS[i]), ymv(b - 2 * SIGS[i])
        r = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x - 0.17), Inches(top), Inches(0.34), Inches(bot - top))
        r.fill.solid(); r.fill.fore_color.rgb = NOISEFILL; r.line.fill.background(); r.shadow.inherit = False
        hline(slide, x - 0.17, x + 0.17, ymv(b), GREY if i in masked else live_color, 2.0)
        if i in masked:
            label(slide, x - 0.45, top - 0.3, 0.9, masked_text, size=9, color=RED, align=PP_ALIGN.CENTER,
                  bold=True)
            for (a1, b1, a2, b2) in ((x - 0.17, top, x + 0.17, bot), (x - 0.17, bot, x + 0.17, top)):
                c = slide.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(a1), Inches(b1), Inches(a2), Inches(b2))
                c.line.color.rgb = RED; c.line.width = Pt(1.25)


def chip_threshold(slide, mv, txt="chip threshold (one sdt for all 64 channels)", dash=None):
    y = ymv(mv)
    hline(slide, PX0, PX1, y, RED, 2.0, dash=dash)
    label(slide, PX0 + 0.05, y - 0.3, 5.5, txt, size=11, color=RED)


def distance(slide, i, top_mv, txt=None, side=1):
    x = xch(i) + 0.24 * side
    vline(slide, x, ymv(top_mv), ymv(BASEL[i]), DARK, 1.0, arrow_both=True)
    d = top_mv - BASEL[i]
    label(slide, x + (0.05 if side > 0 else -0.75), (ymv(top_mv) + ymv(BASEL[i])) / 2 - 0.12, 0.7,
          txt or f"d = {d:.0f}", size=10, color=DARK, bold=True, align=PP_ALIGN.LEFT if side > 0 else PP_ALIGN.RIGHT)


def legend_noise(slide):
    y = PYT - 0.02
    r = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(PX0 + 0.1), Inches(y + 0.05), Inches(0.25), Inches(0.18))
    r.fill.solid(); r.fill.fore_color.rgb = NOISEFILL; r.line.fill.background(); r.shadow.inherit = False
    label(slide, PX0 + 0.4, y - 0.02, 2.3, "noise band (baseline ± 2σ)", size=10, color=GREY)
    hline(slide, PX0 + 2.75, PX0 + 3.0, y + 0.14, DARK, 2.0)
    label(slide, PX0 + 3.05, y - 0.02, 1.4, "baseline", size=10, color=GREY)


STEP_T = "Thresholds, Step by Step"

# ---------------------------------------------------------------- 8 timeline of the cosmic stand
s = new_slide("Cosmic Stand: Timeline of the Measurements",
              "From the first noise runs to per-channel thresholds, 22 Oct to 16 Nov 2026.")
events = [
    ("22 Oct", "Stand running: 3 chambers on VMM, no trigger. Noise scans per chip, HV off and on"),
    ("25 Oct", "No measurable muon signal at any threshold: only noise"),
    ("26 Oct", "HV raised to 420/720 – 430/730 V; read-out on connectors c3–c5"),
    ("29–30 Oct", "Scintillators added, coincidence into hybrid H0: chamber hits 200–250 ns after it"),
    ("31 Oct–1 Nov", "First threshold scan (wk1): gas ran out → discarded"),
    ("2–3 Nov", "Gas back, HV controlled remotely; chambers recovered overnight"),
    ("3–5 Nov", "Global threshold scan wk2, K = +64 → −16, 3–4 h per point"),
    ("12–13 Nov", "Baselines read per channel, trims measured, chips equalised (HV off)"),
    ("16 Nov", "Single-channel efficiency vs threshold; noise σ from rate scans"),
]
LY = 3.75
n = len(events)
xs = [1.65 + i * (10.05 / (n - 1)) for i in range(n)]
hline(s, 0.9, 12.45, LY, DARK, 1.5)
for i, ((d, t), x) in enumerate(zip(events, xs)):
    dot = s.shapes.add_shape(MSO_SHAPE.OVAL, Inches(x - 0.08), Inches(LY - 0.08), Inches(0.16), Inches(0.16))
    dot.fill.solid(); dot.fill.fore_color.rgb = RED if i in (3, 6, 7) else DARK
    dot.line.fill.background(); dot.shadow.inherit = False
    up = (i % 2 == 0)
    if up:
        vline(s, x, LY - 0.45, LY - 0.08, GREY, 0.75)
        text(s, x - 1.1, 1.2, 2.2, 1.7, [dict(t=t, bullet=False, size=12)], anchor=MSO_ANCHOR.BOTTOM,
             align=PP_ALIGN.CENTER)
        label(s, x - 1.1, LY - 0.78, 2.2, d, size=13, bold=True, align=PP_ALIGN.CENTER,
              color=RED if i in (3, 6, 7) else DARK)
    else:
        vline(s, x, LY + 0.08, LY + 0.45, GREY, 0.75)
        label(s, x - 1.1, LY + 0.48, 2.2, d, size=13, bold=True, align=PP_ALIGN.CENTER,
              color=RED if i in (3, 6, 7) else DARK)
        text(s, x - 1.1, LY + 0.82, 2.2, 1.9, [dict(t=t, bullet=False, size=12)], align=PP_ALIGN.CENTER)
text(s, 0.5, 6.05, 12.3, 0.7, [
    dict(t=[("Key steps (red): ", {"b": True}),
            ("the scintillator tag made muons visible; the global scan showed its limit; the per-channel trims "
             "address it", {})], bullet=False, size=14),
])


# ---------------------------------------------------------------- step 1
s = new_slide(STEP_T,
              "Step 1. One chip: one threshold for 64 channels, each channel on its own baseline with its own noise. "
              "The same sdt gives each channel a different distance d.")
chip_frame(s, 1); legend_noise(s); channels(s); chip_threshold(s, 195)
distance(s, 5, 195); distance(s, 7, 195)
text(s, 8.0, 1.3, 4.9, 5.4, [
    dict(t="1. One chip, 64 channels", head=True, size=16),
    dict(t="The chip has one threshold voltage, set by the DAC sdt"),
    dict(t="Each channel rests on its own baseline and has its own noise (grey band)"),
    dict(t="A hit needs the pulse to climb from the baseline to the threshold: what counts is d = threshold − baseline"),
    dict(t="Same sdt, different d: here 46 mV on channel 6 but only 20 mV on channel 8"),
], size=14, space=6)

# ---------------------------------------------------------------- step 2
s = new_slide(STEP_T,
              "Step 2. The baseline of every channel, read back with the chip's monitor output.")
chip_frame(s, 2); legend_noise(s); channels(s); chip_threshold(s, 195)
lo, hi = min(BASEL), max(BASEL)
xb = PX1 - 0.15
vline(s, xb, ymv(hi), ymv(lo), NAVY, 1.25, arrow_both=True)
hline(s, xch(7) + 0.2, xb, ymv(hi), NAVY, 0.75, dash=4)
hline(s, xch(5) + 0.2, xb, ymv(lo), NAVY, 0.75, dash=4)
label(s, xb - 1.0, (ymv(hi) + ymv(lo)) / 2 - 0.15, 0.95, "spread", size=10, color=NAVY, bold=True,
      align=PP_ALIGN.RIGHT)
text(s, 8.0, 1.3, 4.9, 5.4, [
    dict(t="2. The baseline of every channel", head=True, size=16),
    dict(t="The chip can send the resting level of one channel to a small ADC on the hybrid: that is its baseline, in mV"),
    dict(t="All 1280 channels in 9 min, in 1 mV steps; stable to ±0.5 mV over hours"),
    dict(t="Inside one chip the baselines spread by 2.3 mV rms; chip averages go from 155 to 173 mV"),
    dict(t="Before 13 Nov we only had one inferred value per chip (±8 DAC)", c=GREY),
], size=14, space=6)

# ---------------------------------------------------------------- step 3
s = new_slide(STEP_T,
              "Step 3. The noise of every channel: lower the threshold in small steps and count each channel's "
              "noise hits. The count rises like the tail of a Gaussian; its width is the noise rms sigma.")
chip_frame(s, 3); legend_noise(s); channels(s)
for k, mv in enumerate((200, 193, 186, 179)):
    hline(s, PX0, PX1, ymv(mv), RED if k == 0 else RGBColor(0xE8, 0x9A, 0xA3), 1.25, dash=4)
label(s, PX0 + 0.05, ymv(200) - 0.3, 5.0, "chip threshold lowered step by step (0.8 mV)", size=11, color=RED)
vline(s, PX1 - 0.3, ymv(200), ymv(179), RED, 1.25, arrow_end=True)
for i in (3, 7):
    x = xch(i)
    label(s, x - 0.45, ymv(BASEL[i] + 2 * SIGS[i]) - 0.32, 0.9, "wide noise", size=9, color=DARK, bold=True,
          align=PP_ALIGN.CENTER)
label(s, xch(11) - 0.45, ymv(BASEL[11] + 2 * SIGS[11]) - 0.32, 0.9, "quiet", size=9, color=DARK, bold=True,
      align=PP_ALIGN.CENTER)
text(s, 8.0, 1.3, 4.9, 5.4, [
    dict(t="3. The noise of every channel", head=True, size=16),
    dict(t="Lower the chip threshold in steps of 0.8 mV and count each channel's noise hits (15 s per step, all chips at once, ~30 min)"),
    dict(t="Near the baseline the count rises steeply, like the tail of a Gaussian: its width is the channel's noise rms σ"),
    dict(t="Channels with wide noise start counting earlier than quiet ones"),
    dict(t="Done with HV off, then with HV on (the chamber adds noise)", c=GREY),
], size=14, space=6)

# ---------------------------------------------------------------- data A: one channel's noise curve
s = new_slide("The Noise of One Channel: Measured",
              "16 Nov fast rate scan, all 18 detector chips, HV off. Fit: rate = f0 exp(-d^2 / 2 sigma^2) with the "
              "centre fixed at the monitor baseline. Same scan repeated: sigma agrees within a few percent per "
              "channel. The 50 Hz crossings are read off the measured points.")
pic(s, FIG + "noise_curves.png", 0.5, 1.2, w=7.0, name="Fig noise curves")
caption(s, 0.5, 5.4, 7.0, "Three real channels with different noise. Dots: measured noise hits per second; "
        "lines: Gaussian noise tail")
text(s, 7.8, 1.3, 5.1, 5.4, [
    dict(t="How to read it", head=True, size=16),
    dict(t="Each dot: one threshold step, noise hits per second of that channel"),
    dict(t="Far from the baseline the channel is quiet; closer, the count rises steeply"),
    dict(t="The steepness gives the noise σ: 2.3, 3.1 and 4.0 mV here"),
    dict(t="What it means", head=True, size=16),
    dict(t="For the same noise rate (50 Hz) these channels need ≈ 10, 13 and 17 mV above their baseline"),
    dict(t="→ the right threshold differs by ~7 mV between channels of the same detector", b=True),
], size=14, space=6)

# ---------------------------------------------------------------- data B: spreads
s = new_slide("How Different the Channels Are",
              "1150 channels on 18 chips, 16 Nov fast scan, HV off. Left: baseline minus the median of its own chip "
              "(two outlier channels left out). Middle: noise sigma (1105 channels with a good fit). Right: threshold "
              "above baseline where the measured noise rate crosses 50 Hz.")
pic(s, FIG + "noise_spreads.png", 0.5, 1.25, w=12.33, name="Fig noise spreads")
text(s, 0.5, 5.2, 12.3, 1.6, [
    dict(t="Baseline: 2.3 mV rms between the channels of a chip · noise σ: median 3.1 mV (1.8–3.8 mV for 80 % of the channels)"),
    dict(t="Threshold for 50 Hz of noise: median 12 mV above baseline, from 5.6 to 17 mV (80 % of the channels)"),
    dict(t="→ one threshold per chip must sit above its worst channel; with trims each channel can sit at its own point",
         b=True, bullet=False),
], size=14, space=5)

# ---------------------------------------------------------------- step 4 (global limit)
s = new_slide(STEP_T,
              "Step 4. The global scan lowers the chip threshold. The channel whose noise reaches it first "
              "must be masked; the quiet channels are still far from their baseline. This is the limit.")
chip_frame(s, 4); legend_noise(s); channels(s, masked=(7,)); chip_threshold(s, 180, txt="chip threshold lowered")
y0, y1 = ymv(195), ymv(180)
vline(s, PX1 - 0.3, y0, y1, RED, 1.25, arrow_end=True)
hline(s, PX1 - 0.6, PX1, y0, RED, 1.0, dash=4)
distance(s, 5, 180)
text(s, 8.0, 1.3, 4.9, 5.4, [
    dict(t="4. Lowering the global threshold", head=True, size=16),
    dict(t="Scan: sdt = safe + K per chip (safe = noise onset with HV on + 8 DAC), K from +64 to −16"),
    dict(t="At each K a probe run: channels above 50 Hz are masked, then 3–4 h of cosmics"),
    dict(t=[("The limit: ", {"b": True, "c": RED}),
            ("the noisiest channel reaches the threshold first. Going lower masks more and more channels "
             "(wk2: 6 → 149), while the quiet ones still sit 25–30 mV above their baseline", {})]),
], size=14, space=6)


# ---------------------------------------------------------------- 9 global threshold scan (simple)
def kline_chart(slide, x, y, w, h, cats, series, title, ymin, ymax, unit, fmt='0.0', name=None):
    cd = CategoryChartData(); cd.categories = cats
    for nm, vals in series:
        cd.add_series(nm, vals)
    gf = slide.shapes.add_chart(XL_CHART_TYPE.LINE_MARKERS, Inches(x), Inches(y), Inches(w), Inches(h), cd)
    if name:
        gf.name = name
    ch = gf.chart; style_chart(ch, 12)
    ch.has_title = True
    ch.chart_title.text_frame.text = title
    r = ch.chart_title.text_frame.paragraphs[0].runs[0]; r.font.size = Pt(14); r.font.bold = True
    ch.has_legend = True; ch.legend.position = XL_LEGEND_POSITION.BOTTOM; ch.legend.include_in_layout = False
    va = ch.value_axis; va.minimum_scale = ymin; va.maximum_scale = ymax
    va.major_unit = unit; va.tick_labels.number_format = fmt; va.tick_labels.number_format_is_linked = False
    va.major_gridlines.format.line.color.rgb = RGBColor(0xD9, 0xD9, 0xD9)
    va.format.line.fill.background()
    for ser, col in zip(ch.series, ("2E75B6", "ED7D31", "2CA02C")):
        ser.format.line.color.rgb = RGBColor.from_string(col); ser.format.line.width = Pt(2.25)
        ser.marker.style = XL_MARKER_STYLE.CIRCLE; ser.marker.size = 7
        ser.marker.format.fill.solid(); ser.marker.format.fill.fore_color.rgb = RGBColor.from_string(col)
        ser.marker.format.line.color.rgb = RGBColor.from_string(col); ser.smooth = False
    return gf


s = new_slide("Global Threshold Scan: What We Measured",
              "wk2 scan, 3-5 Nov. K = chip threshold relative to its noise reference, in DAC counts "
              "(1 count = 0.8 mV). Left: efficiency of each chamber on its live pads. Right: share of pads "
              "still live after masking. Data: analysis_wk2/summary.txt (live area, any hit).")
KC = ["+40", "+12", "0", "−4", "−6", "−8", "−10", "−12", "−14", "−16"]
kline_chart(s, 0.5, 1.2, 6.05, 3.5, KC,
            [("P2_IN", (.653, .723, .749, .734, .739, .735, .729, .770, .715, .662)),
             ("P2_MID", (.695, .741, .764, .755, .754, .722, .703, .749, .700, .685)),
             ("P2_OUT", (.600, .739, .790, .798, .800, .761, .762, .750, .690, .702))],
            "efficiency", 0.5, 0.9, 0.1, '0.0', name="Chart eff vs K")
kline_chart(s, 6.8, 1.2, 6.05, 3.5, KC,
            [("P2_IN", (98, 98, 98, 97, 97, 96, 95, 93, 91, 86)),
             ("P2_MID", (97, 96, 97, 93, 89, 86, 85, 80, 76, 73)),
             ("P2_OUT", (99, 99, 99, 96, 95, 92, 88, 81, 77, 73))],
            "pads still live [%]", 70, 100, 10, '0', name="Chart live pads vs K")
text(s, 0.5, 4.72, 12.3, 0.35, [dict(t="horizontal axis: chip threshold K, from high (left) to low (right);  "
                                      "1 step of K = 0.8 mV", bullet=False, c=GREY, size=12)],
     align=PP_ALIGN.CENTER)
numbered(s, 0.6, 5.08, 12.2, 1.5, [
    ("Lowering the threshold down to K = 0 raises the efficiency (P2_OUT 0.60 → 0.79)", ""),
    ("Below K = 0 it gains nothing more: about 0.75 on every chamber", ""),
    ("At the same time noisy channels must be masked: up to a quarter of the pads are switched off", "")],
    "→ the global threshold has reached its limit (step 4)")


# ---------------------------------------------------------------- 10 why equalising pays: eff vs d
s = new_slide("Why Equalising the Thresholds Pays",
              "Same wk2 cosmic data, now channel by channel: every channel's efficiency against how far its "
              "threshold sits above its own baseline. Single-channel efficiency from scintillator-confirmed "
              "tags, counting estimator (toy closure unbiased).")
pic(s, FIG + "eff_vs_d_clean.png", 0.5, 1.2, w=7.6, name="Fig eff vs d")
text(s, 8.4, 1.3, 4.5, 5.4, [
    dict(t="What it shows", head=True, size=16),
    dict(t="With one threshold per chip, channels end up at very different distances from their baseline"),
    dict(t="Channels close to their baseline (20–40 mV) see 0.75–0.85 of the muons"),
    dict(t="Channels left far from it (above 60 mV) see only 0.45–0.65"),
    dict(t="What trims change", head=True, size=16),
    dict(t="They bring every channel to the same low distance: no channel is left in the poor group"),
    dict(t="Even the best group stays below DREAM: the chambers also need more gain", b=True),
], size=14, space=6)

# ---------------------------------------------------------------- step 6 (own noise)
NSIG = 4.0
tgt = [b + NSIG * s_ for b, s_ in zip(BASEL, SIGS)]
TOPC = max(tgt) + 2.2
s = new_slide(STEP_T,
              "Step 6. R is the number of noise hits per second we accept on every channel. Each channel's threshold "
              "is the point where its own measured noise curve (step 3) falls to R. Example on a real channel "
              "(chip 18 ch 55): R = 50 Hz gives 12.9 mV above baseline, R = 5 Hz gives 14.5 mV. R = 50 Hz was the "
              "first choice: about 40-60 kHz of noise for the whole stand; R = 100 Hz is above the DAQ data-rate "
              "limit with HV on. HV off result: median 12.5 mV above baseline, 4.7 mV lower than the 13 Nov file. "
              "Cosmics at R = 2, 5, 10, 20, 50 Hz run today to choose R from the efficiency.")
chip_frame(s, 5); legend_noise(s); channels(s)
chip_threshold(s, TOPC, txt="chip threshold: highest target + 2 trim steps", dash=4)
for i, t_ in enumerate(tgt):
    x = xch(i)
    hline(s, x - 0.2, x + 0.2, ymv(t_), RED, 2.5)
    vline(s, x + 0.12, ymv(TOPC), ymv(t_) - 0.02, RGBColor(0xBF, 0xBF, 0xBF), 0.75, arrow_end=True)
distance(s, 11, tgt[11], txt=f"{tgt[11] - BASEL[11]:.0f} mV", side=-1)
distance(s, 7, tgt[7], txt=f"{tgt[7] - BASEL[7]:.0f} mV")
text(s, 8.0, 1.3, 4.9, 2.6, [
    dict(t="5. Each channel at its own noise level", head=True, size=16),
    dict(t="R = noise hits per second we accept on each channel"),
    dict(t="The trim (31 steps of 1.1 mV) only lowers: chip set high, each channel trimmed down"),
    dict(t="Threshold = where the channel's noise curve (step 3) falls to R (graph)"),
    dict(t="Lower R → higher thresholds; R = 2…50 Hz tested today"),
], size=13, space=4)
pic(s, FIG + "r_choice.png", 8.3, 3.85, w=3.9, name="Fig R choice")
caption(s, 8.15, 6.33, 4.6, "one real channel: R = 50 Hz → 12.9 mV, R = 5 Hz → 14.5 mV", size=10)

# ---------------------------------------------------------------- per-channel thresholds: where we are (merged)
s = new_slide("Per-Channel Thresholds: Where We Are",
              "16 Nov, HV off: target file from the fast scan, closed-loop rate tuning (file target50_p2_rt3): "
              "per-channel median 30 Hz, p90 70, p99 102 Hz; thresholds median 12.5 mV above baseline, 4.7 mV lower "
              "than trimmed_Km18_v1 (13 Nov). Night 16/17 Nov: threshold-above-baseline scan HV off and HV on; with HV "
              "on the 10 Hz point moves up by 1.3 mV (median) and the HV-off file gives ~340 Hz per channel; new file "
              "bscan_hvon50_v1 (chip medians 10.6-19.1 mV above baseline, 8 burst channels masked). 17 Nov: day ladder "
              "R = 2, 5, 10, 20, 50 Hz plus the 13 Nov file as reference, 12 runs of 50 min from run_236; R = 100 Hz "
              "was above the data-rate limit. Efficiency analysis of these runs not done yet.")
text(s, 0.5, 1.3, 6.0, 5.4, [
    dict(t="Done on the bench", head=True, size=16),
    dict(t="Every channel set at 50 Hz of its own noise (HV off): about 30 Hz per channel measured, "
           "thresholds ~5 mV lower than the first trimmed file"),
    dict(t="With HV on the noise starts ~1.3 mV higher: a separate HV-on file, with 8 bursting channels masked"),
    dict(t="Cosmics with HV on taken on 17 Nov with every channel at R = 2, 5, 10, 20 and 50 Hz of its own noise, "
           "plus the 13 Nov file as reference"),
], size=15, space=8)
text(s, 6.85, 1.3, 6.0, 5.4, [
    dict(t="Still in progress", head=True, size=16),
    dict(t="Efficiency of these runs: the analysis has started, including how best to estimate the efficiency "
           "channel by channel with the new files"),
    dict(t="Choose R: efficiency against noise hits and data rate"),
    dict(t="Compare with the DREAM bench efficiency of the same chambers"),
    dict(t="Open items: a small hit floor common to many channels; two read-out faults to report to the "
           "firmware developers"),
    dict(t="Results on the efficiency are not ready yet: work in progress", b=True, bullet=False),
], size=15, space=8)


# ---------------------------------------------------------------- B1 Fe55 gain map (simple)
s = new_slide("B – Gain Uniformity: det1 Fe55 Gain Map",
              "Per-pad Fe55 photopeak, VMM readout, broad source. Run 161639: drift 750 / mesh 420 V, Ar/iso 95/5. "
              "728 pads with a valid peak. RMS/mean 21-30 % depending on the run (30 % here); literature for a good "
              "plane 3-13 %. Neighbouring pads: r = +0.70 to +0.91; adjacent channel numbers: r = -0.01 to -0.16 "
              "(the strip-to-pad mapping is interleaved, so the two tests are independent). Absolute gain 2.3k-5.7k "
              "depends on HV and VMM gain; the absolute scale assumes a 1000 mV ADC full scale, not yet confirmed.")
pic(s, FIG + "fe55_simple.png", 0.5, 1.2, w=7.3, name="Fig Fe55 map")
text(s, 8.1, 1.4, 4.8, 5.2, [
    dict(t="Gain of every pad, measured with an Fe55 source (VMM readout)"),
    dict(t=[("The gain changes by ", {}), ("21–30 %", {"b": True}), (" over the plane; a good plane: 3–13 %", {})]),
    dict(t="Neighbouring pads have similar gain; the channel number does not matter → it is the detector, not the electronics"),
    dict(t="→ raising the average gain alone leaves the low pads below threshold", b=True, bullet=False),
], size=16, space=10)


# ---------------------------------------------------------------- B2 same pattern with DREAM cosmics
s = new_slide("Same Pattern with DREAM Cosmics on det1",
              "Fe55 run 161639 (VMM, Sep) vs cosmic long run det1_long5 (DREAM, mesh 415 / drift 615 V, 19 Jul), "
              "488 pads with enough statistics in both. Cosmic value = median pulse height per pad above 300 ADC. "
              "Correlation r = 0.84 (R^2 = 0.70). Stage 24_gain_timing, P2_basket_analysis.")
pic(s, FIG + "fe55_vs_cosmic.png", 0.5, 1.25, w=12.33, name="Fig Fe55 vs cosmic")
text(s, 0.5, 5.0, 12.3, 1.8, [
    dict(t="Two different measurements: Fe55 X-rays read by the VMM in September, cosmic muons read by DREAM in July"),
    dict(t="They show the same map: high-gain island around x ≈ 420 mm, low band on the left (r = 0.84 over 488 pads)"),
    dict(t="→ the gain pattern belongs to the chamber and was stable over two months", b=True, bullet=False),
], size=14, space=5)

# ---------------------------------------------------------------- B3 two chambers, two trends
s = new_slide("Two Chambers, Two Different Trends",
              "DREAM cosmic bench, long runs: det1 19 Jul (mesh 415 / drift 615 V), det5 9 Sep (mesh 420 / drift 820 V), "
              "Ar/iso 95/5. Per pad: median pulse height of hits above 300 ADC (not saturated) and median peak time "
              "(parabola), per-connector median removed (cable delays). Pads with >= 20 hits, 1 % tails cut: det1 820 "
              "pads, det5 852 pads. Correlation ln(pulse height) vs peak time: det1 -0.63, det5 +0.46. 90 % of pads: "
              "det1 0.77-1.53x, det5 0.86-1.15x the chamber median. Fe55 map of det5 not yet taken.")
pic(s, FIG + "det1_det5.png", 0.45, 1.2, w=8.7, name="Fig det1 vs det5")
text(s, 9.15, 1.3, 3.75, 5.4, [
    dict(t="det1", head=True, size=16),
    dict(t="Pulse height varies a lot: 0.77–1.53× of the median"),
    dict(t="Pads with more gain peak earlier"),
    dict(t="det5", head=True, size=16),
    dict(t="Pulse height nearly uniform: 0.86–1.15×"),
    dict(t="Peak time varies more, as one large dome"),
    dict(t="Pads with bigger pulses peak later"),
    dict(t="→ the opposite trends point to two different causes (next slide)", b=True, bullet=False),
], size=14, space=5)

# ---------------------------------------------------------------- B4 bow or amplification gap
s = new_slide("Two Causes: Board Bow or Amplification Gap",
              "A bow of the board/mesh changes the 4 mm drift gap: a larger gap gives a longer drift (later peak) and "
              "more primary electrons (bigger pulse), so time and pulse height go up together. det5: dome of 0.7-1.2 mm, "
              "pulse height vs timing r = +0.96 on raw binned data, timing swing scales as 1/v_d over the drift scan "
              "(1050 +- 210 um). A change of the 150 um amplification gap changes the gain exponentially and not the "
              "drift: a bigger pulse crosses earlier (time walk), so time goes down with gain. det1: -20.8 +- 0.7 ns "
              "per e-fold of Fe55 gain, no smooth bow (a quadratic surface explains 33 % of its timing map). "
              "std(ln G) = 0.27 corresponds to roughly 10 um rms of amplification gap (scaled from the Garfield "
              "gain-vs-gap simulation, beam gas): order of magnitude only. Caveat: det1_long5 has known pathologies; "
              "a clean-window rerun was not done.")


def curve(slide, pts, color=DARK, width=2.0, dash=None):
    for (x1, y1), (x2, y2) in zip(pts, pts[1:]):
        c = slide.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1), Inches(y1), Inches(x2), Inches(y2))
        c.line.color.rgb = color; c.line.width = Pt(width)
        if dash:
            c.line.dash_style = dash


npt = 21
for k, (X0, ttl) in enumerate(((0.6, "A. The board bows: the drift gap changes"),
                                (6.95, "B. The amplification gap changes"))):
    W0 = 5.75
    label(s, X0, 1.2, W0, ttl, size=15, bold=True)
    xs_ = [X0 + 0.2 + i * (W0 - 0.4) / (npt - 1) for i in range(npt)]
    hline(s, X0 + 0.2, X0 + W0 - 0.2, 1.95, DARK, 2.0)
    label(s, X0 + W0 - 2.0, 1.68, 1.8, "drift electrode", size=10, color=GREY, align=PP_ALIGN.RIGHT)
    if k == 0:
        bow = [0.4 * (1 - ((i - (npt - 1) / 2) / ((npt - 1) / 2)) ** 2) for i in range(npt)]
        curve(s, [(x, 2.75 + b) for x, b in zip(xs_, bow)], RED, 2.0)
        curve(s, [(x, 2.9 + b) for x, b in zip(xs_, bow)], DARK, 3.0)
        label(s, X0 + 0.25, 2.42, 1.9, "mesh (red) + PCB", size=10, color=GREY)
        vline(s, X0 + W0 / 2, 1.98, 3.12, NAVY, 1.0, arrow_both=True)
        label(s, X0 + W0 / 2 + 0.08, 2.25, 2.0, "4 mm + ~1 mm", size=11, color=NAVY, bold=True)
        eff = "larger gap → longer drift and more electrons → LATER and BIGGER pulses"
        seen = [dict(t="Seen on det5", head=True, size=15),
                dict(t="Peak time forms one dome; bigger pulses come later"),
                dict(t="The dome shrinks as the drift field rises (as 1 / drift velocity): it is geometry"),
                dict(t="Size: 0.7–1.2 mm on the 4 mm drift gap")]
    else:
        hline(s, X0 + 0.2, X0 + W0 - 0.2, 3.05, RED, 2.0)
        wav = [0.07 * math.sin(i / (npt - 1) * 2.4 * math.pi) for i in range(npt)]
        curve(s, [(x, 3.25 + w_) for x, w_ in zip(xs_, wav)], DARK, 3.0)
        label(s, X0 + W0 - 1.9, 2.8, 1.7, "mesh", size=10, color=RED, align=PP_ALIGN.RIGHT)
        label(s, X0 + 0.25, 3.35, 1.0, "PCB", size=10, color=GREY)
        label(s, X0 + W0 / 2 - 0.4, 3.38, 2.8, "150 µm ± ~10 µm", size=11, color=NAVY, bold=True)
        label(s, X0 + W0 / 2 + 0.08, 2.35, 2.2, "4 mm, unchanged", size=11, color=GREY)
        eff = "smaller gap → much more gain, same drift → bigger pulse crosses EARLIER (time walk)"
        seen = [dict(t="Seen on det1", head=True, size=15),
                dict(t="Gain varies by 21–30 %, same map with Fe55 and with cosmics"),
                dict(t="Bigger pulses come earlier; no dome in the timing"),
                dict(t="About 10 µm rms of the 150 µm gap would be enough (rough estimate)")]
    text(s, X0, 3.7, W0, 0.6, [dict(t=eff, bullet=False, size=13, b=True)])
    text(s, X0, 4.35, W0, 2.3, seen, size=13, space=4)
text(s, 0.6, 6.4, 12.1, 0.4, [dict(t="Next: flatness of the bare boards; Fe55 gain map of det5",
                                    bullet=False, c=GREY, size=13)])


# ---------------------------------------------------------------- B4 simulation (short)
s = new_slide("B – Simulation: Short Status",
              "Geant4 + Heed, 100 MeV electrons at 0 degrees: mean number of primary electrons in the drift gas and the "
              "fraction of events with fewer than 10. Since 1 Nov the chain runs on the Feynman cluster and is handed "
              "over to a student; next step is the timing toy for the drift gap and gas question, then Stage B to VMM "
              "efficiency.")
rows = [["Drift gas (100 MeV e⁻)", "Mean primaries", "Events with < 10"],
        ["Ar/iso 95/5, 4 mm (now)", "44", "1.9 %"],
        ["Ar/iso 95/5, 5 mm", "56  (+28 %)", "0.1 %"],
        ["Ar/iso 90/10, 4 mm", "47  (+7 %)", "0.8 %"],
        ["Ne/iso 95/5, 4 mm", "21", "26 %"]]
plain_table(s, 0.5, 1.35, [3.2, 2.2, 2.1], rows, size=14, row_h=0.5, name="Primaries table")
text(s, 8.0, 1.35, 4.9, 3.0, [
    dict(t="5 mm drift gap: the most robust gain in signal"),
    dict(t="90/10: small gain, slightly better mesh transparency"),
    dict(t="Neon: too few primaries for MIPs → dropped"),
], size=15, space=8)
text(s, 0.5, 4.3, 12.3, 2.2, [
    dict(t="Status", head=True, size=16),
    dict(t="Little progress since October; the chain now runs on the Feynman cluster and is handed over to a student"),
    dict(t="Open: what a 5 mm gap costs in time resolution (timing toy), then the full chain to VMM efficiency"),
], size=15, space=6)


# ---------------------------------------------------------------- summary (merged with timing constraint)
s = new_slide("Summary and Next Steps",
              "Timing details for questions: best sigma_t on det1 is 21 ns at 500 V/cm drift field (cosmic bench, "
              "DREAM, Ar/iso 95/5, 4 mm); sigma_t is about 0.4 times the drift-time spread for det1 and det5 at every "
              "field, i.e. set by the conversion depth and drift velocity, not by noise or planarity. At SPS "
              "(Ar/CO2/iso) single-station sigma_t is 16-19 ns at drift >= 700 V. Fe55 gain vs cosmic peak time on "
              "det1: -20.8 +- 0.7 ns per e-fold. Open timing questions: sigma_t vs drift gap (5 mm), signal shape at "
              "higher gain, drift gap or amplification gap (frac30/peak shift ratio 0.53).")
text(s, 0.5, 1.3, 6.0, 5.4, [
    dict(t="What we learned", head=True, size=16),
    dict(t="The VMM loses efficiency at its threshold: the chamber works, the signal is short (SPS)"),
    dict(t="One threshold per chip is limited by its noisiest channels; per-channel trims now put every "
           "channel at its own noise level (bench, HV off and on)"),
    dict(t="Even at the lowest thresholds the cosmic efficiency stays around 0.75–0.8: the chambers also need more gain"),
    dict(t="Two chambers, two causes: det1's gain varies by 21–30 % (amplification gap, same map in Fe55 and "
           "cosmics); det5's gain is uniform but its board bows by ~1 mm (seen in the timing)"),
    dict(t="Timing must stay below about 20 ns (best on det1 today: 21 ns). Higher and more uniform gain helps: "
           "pads with more gain fire earlier, so uneven gain spreads the timing"),
], size=14, space=6)
text(s, 6.85, 1.3, 6.0, 5.4, [
    dict(t="Surviving ideas and next steps", head=True, size=16),
    dict(t=[("VMM gain 4.5 mV/fC with per-channel thresholds: ", {"b": True}),
            ("cosmics with HV on at R = 2–50 Hz taken; efficiency analysis in progress", {})]),
    dict(t=[("Gain uniformity: ", {"b": True}), ("measure the flatness of the bare board; Fe55 map of det5", {})]),
    dict(t=[("Drift gap 5 mm: ", {"b": True}),
            ("28 % more primary electrons; its cost in time resolution still to be simulated", {})]),
    dict(t=[("Ar/iso 90/10: ", {"b": True}), ("a small gain; mesh HV: limited by sparks; neon: dropped", {})]),
    dict(t="For discussion: which detector change goes into the next prototype?", b=True, bullet=False),
], size=14, space=6)


# ---------------------------------------------------------------- backup slides
backups = []
s = new_slide("Backup – DREAM vs VMM3a on the Same Chambers",
              "SPS July 2026. Every electronics knob still moves the VMM efficiency.")
pic(s, FIG + "s24_dream_vs_vmm.png", 0.5, 1.3, w=12.33)
backups.append(s)
s = new_slide("Backup – Own-Pad Efficiency vs Threshold",
              "Relative own-pad efficiency per channel vs threshold distance from baseline.")
pic(s, FIG + "relative_own_pad.png", 0.9, 1.3, w=11.5)
backups.append(s)
s = new_slide("Backup – Photon Detection Probability",
              "P(at least one primary in the drift gas) per photon, 4 mm vs 5 mm, Ar vs Ne.")
pic(s, FIG + "fig1_P_detect.png", 0.5, 1.3, w=12.33)
caption(s, 0.5, 6.2, 12.3, "Wall conversions (mostly the mesh) dominate; 5 mm: photons +5–15 %, "
        "electron deposit +40 %")
backups.append(s)
s = new_slide("Backup – det1 Drift Scan Split by Local Gain",
              "Cosmic det1, Ar/iso 95/5, mesh 415 V: amplitude vs drift field for low/mid/high-gain pads.")
pic(s, FIG + "fig_det1_drift_scan_by_gain.png", 0.5, 1.4, w=12.33)
backups.append(s)

# ---------------------------------------------------------------- 10 B: simulation gain vs gap
s = new_slide("Backup – Simulation: Gain vs Amplification Gap",
              "COMSOL field map of the real mesh cell + Garfield avalanche, Penning transfer as "
              "free parameter, compared with SPS MIP and Fe55 data.")
pic(s, FIG + "fig_gain_vs_data.png", 0.5, 1.2, w=12.33, name="Fig gain vs data")
rows = [["Gap (450 V, Ar/CO2/iso)", "120 µm", "135 µm", "150 µm", "165 µm"],
        ["Simulated gain (r = 0.4)", "4.1 × 10⁴", "2.7 × 10⁴", "1.8 × 10⁴", "1.2 × 10⁴"]]
table(s, 0.5, 5.15, 6.6, [2.6, 1.0, 1.0, 1.0, 1.0], rows, size=12, row_h=0.4, name="Gain vs gap")
text(s, 7.4, 5.05, 5.5, 1.7, [
    dict(t="Penning r ≈ 0.36 matches both SPS (MIP) and Fe55 gains"),
    dict(t="e-folding ≈ 30 V at every gap → the slope alone cannot tell the gap"),
    dict(t="Open: data slope is steeper (22–28 V) than sim (31–35 V)", c=RED),
], size=13)

backups.append(s)
# ---------------------------------------------------------------- 8 scintillator: first signal
s = new_slide("Backup – Scintillator Tag Timing",
              "22-25 Oct without trigger: noise per chip measured, but no measurable muon signal. "
              "29-30 Oct: scintillators added, chamber hits appear 200-250 ns after the coincidence.")
pic(s, FIG + "v1_scint_timing.png", 0.5, 1.25, w=6.4, name="Fig scint timing")
caption(s, 0.5, 4.7, 6.4, "Chamber hits relative to the nearest scintillator coincidence; "
        "tag window 140–310 ns")
text(s, 7.2, 1.25, 5.7, 5.4, [
    dict(t="22–25 Oct: no trigger", head=True, size=15),
    dict(t="Noise mapped per chip and channel; onset spread ~16 DAC between chips, also with HV off → electronics"),
    dict(t="VMM 4 / 7 / 9: bursts and blocks of channels with a high baseline"),
    dict(t="No measurable muon signal at any threshold"),
    dict(t="29–30 Oct: scintillators", head=True, size=15),
    dict(t="Chamber hits 200–250 ns after the coincidence, almost no background"),
    dict(t="1 h reference run: 0.77 / 0.63 / 0.64 hits per coincidence (IN / MID / OUT)"),
    dict(t="1 Nov: gas ran out → first scan (wk1) discarded; chambers recovered by 3 Nov"),
    dict(t="→ every chamber now has a muon reference to measure ε vs threshold", b=True, bullet=False),
], size=13, space=3)

backups.append(s)

# ---------------------------------------------------------------- 8b how the cosmic scan was set
s = new_slide("Backup – Planned Cosmic Scan Grid",
              "Each chip is stepped relative to its own reference, never one common sdt. Adaptive scan: "
              "probe run, mask what is too noisy, then a long cosmic run at that point.")
pic(s, FIG + "fig22_cosmic_scan_grid.png", 0.5, 1.25, w=6.9, name="Fig scan grid")
caption(s, 0.5, 4.6, 6.9, "First plan (22 Oct): sdt per chip = baseline + d (squares: noise scan, dots: "
        "cosmic scan, bar: July setting). Baselines span sdt 180–212")
text(s, 7.65, 1.25, 5.25, 5.4, [
    dict(t="Threshold reference per chip", head=True, size=15),
    dict(t="safe = noise onset with HV on + 8 DAC"),
    dict(t="Scan variable K = sdt − safe: +64 → −16 DAC (≈ +51 → −13 mV)"),
    dict(t="At each point", head=True, size=15),
    dict(t="Short probe run: channels above 50 Hz are masked (max 20 per chip, ≤ 30 MB/min)"),
    dict(t="Then a 3–4 h cosmic run; 3 passes over K, some points repeated"),
    dict(t="Fixed: 4.5 mV/fC, 200 ns, HV and gas"),
    dict(t="Efficiency", head=True, size=15),
    dict(t="Tag = scintillator coincidence + hits in the two other chambers → predicted point in the probe chamber"),
], size=13, space=3)
text(s, 0.5, 5.35, 6.9, 1.3, [
    dict(t="A common sdt would be wrong twice: below the baseline of 8 chips (they flood) and still 20 counts "
           "above it on VMM 15", bullet=False, c=GREY, size=12),
])


backups.append(s)

# ---------------------------------------------------------------- step 5 (trim)
TARGET = 14.0
s = new_slide("Backup – The Per-Channel Trim",
              "Step 5. The trim lowers one channel at a time, by up to 31 steps of about 1.1 mV. Because it can only "
              "lower, the chip threshold is set high and every channel is trimmed down to its target. "
              "First version, 13 Nov: the same distance d for every channel.")
chip_frame(s, None); legend_noise(s); channels(s); chip_threshold(s, 200, txt="chip threshold set high", dash=4)
for i, b in enumerate(BASEL):
    x = xch(i)
    hline(s, x - 0.2, x + 0.2, ymv(b + TARGET), RED, 2.5)
    vline(s, x + 0.12, ymv(200), ymv(b + TARGET) - 0.02, RGBColor(0xBF, 0xBF, 0xBF), 0.75, arrow_end=True)
distance(s, 5, BASEL[5] + TARGET, txt=f"d = {TARGET:.0f}", side=-1)
distance(s, 7, BASEL[7] + TARGET, txt=f"d = {TARGET:.0f}")
text(s, 8.0, 1.3, 4.9, 5.4, [
    dict(t="The per-channel trim", head=True, size=16),
    dict(t="Each channel has a 5-bit trim: 0–31 steps of ~1.1 mV"),
    dict(t="It can only lower a channel: so the chip threshold is set high and every channel is trimmed down (grey arrows)"),
    dict(t="First version (13 Nov): the same distance d above baseline for every channel (red bars)"),
    dict(t="Measured: spread inside a chip 3.8 → 0.7 mV rms"),
], size=14, space=6)

backups.append(s)

# ---------------------------------------------------------------- 11 per-channel trims on the bench: result
s = new_slide("Backup – Bench Result 1: Same Distance",
              "13 Nov, HV off (electronic noise and test pulses only). Details for questions: trim 0.97-1.25 mV "
              "per step, 31 steps; baseline and threshold of all 1280 channels read back in 9 min; 135 noisy "
              "channels raised by 2-8 steps; blind blocks on VMM 4/7/9 were a configuration effect, cured with "
              "sl = 1 per channel; lowering all chips further by 3/6/9/12 mV needs 274/498/688/781 of 960 "
              "channels raised back, so the floor is only ~3 mV lower.")
bins = list(range(-14, 13))
before = [1, 1, 2, 1, 1, 10, 9, 19, 27, 44, 69, 88, 82, 103, 129, 96, 91, 88, 63, 35, 33, 16, 16, 6, 3, 2, 1]
after = {-2: 14, -1: 127, 0: 657, 1: 210, 2: 26, 4: 1, 5: 1}
cd = CategoryChartData()
cd.categories = [("%+d" % b if b else "0") for b in bins]
cd.add_series("before trims", before)
cd.add_series("after trims", [after.get(b, 0) for b in bins])
gf = s.shapes.add_chart(XL_CHART_TYPE.COLUMN_CLUSTERED, Inches(0.5), Inches(1.2), Inches(7.4), Inches(4.3), cd)
gf.name = "Chart threshold spread"
ch = gf.chart; style_chart(ch, 11)
ch.has_title = True
ch.chart_title.text_frame.text = "where each channel's threshold sits, compared with its chip's average [mV]"
r = ch.chart_title.text_frame.paragraphs[0].runs[0]; r.font.size = Pt(13); r.font.bold = False
ch.has_legend = True; ch.legend.position = XL_LEGEND_POSITION.TOP; ch.legend.include_in_layout = False
ch.plots[0].gap_width = 30; ch.plots[0].overlap = 0
va = ch.value_axis; va.major_gridlines.format.line.color.rgb = RGBColor(0xD9, 0xD9, 0xD9)
va.format.line.fill.background(); va.has_title = True; va.axis_title.text_frame.text = "channels"
va.axis_title.text_frame.paragraphs[0].runs[0].font.size = Pt(11)
va.axis_title.text_frame.paragraphs[0].runs[0].font.bold = False
ch.category_axis.tick_labels.font.size = Pt(9)
for ser, col in zip(ch.series, ("BFBFBF", "2E75B6")):
    ser.format.fill.solid(); ser.format.fill.fore_color.rgb = RGBColor.from_string(col)
stat(s, 8.4, 1.25, 4.5, "276 → 1", "channels switched off (masked), 18 chips", color=DARK)
stat(s, 8.4, 2.75, 4.5, "3.8 → 0.7 mV", "spread of the thresholds inside a chip", color=DARK)
stat(s, 8.4, 4.25, 4.5, "114 → 0", "blind channels (could not see a signal)", color=DARK)
text(s, 0.5, 5.75, 12.3, 1.0, [
    dict(t="Every channel now sits at the same distance above its own baseline, and none has to be switched off"),
    dict(t="Measured with HV off. Next: the same file on the cosmic stand with the chambers on", c=GREY),
], size=15, space=4)


backups.append(s)

# ---------------------------------------------------------------- step 7 (rate check + masks)
BURST = 8
s = new_slide("Backup – Check the Rates, Mask Only Bursts",
              "Step 7. Take 60 s of noise with the new file and count each channel's hits. A channel above 2R "
              "(here 180 Hz) is raised by 1-2 trim steps: one step is 1.1 mV and cuts its noise roughly 5x (3-8x "
              "depending on its sigma). It is off because the target comes from a scan with 1 mV resolution and "
              "the noise drifts in time; near 50 Hz, 1 mV is a factor ~4 in rate. Below R/4: lowered, never closer "
              "than 6 mV to the baseline. A burst channel fires at 0.1-0.8 MHz whatever its threshold "
              "(e.g. chip 10 ch 22 at ~300 kHz): not Gaussian noise, so it is masked. HV off after one iteration: "
              "median 30 Hz, p90 70, p99 ~100 Hz.")
chip_frame(s, None); legend_noise(s); channels(s, masked=(BURST,), masked_text="burst")
chip_threshold(s, TOPC, txt="chip threshold: highest target + 2 trim steps", dash=4)
rates = ["32 Hz", "45 Hz", "28 Hz", "51 Hz", "35 Hz", "22 Hz", "40 Hz", "38 Hz", None, "30 Hz", None, "27 Hz"]
for i, t_ in enumerate(tgt):
    if i == BURST:
        continue
    x = xch(i)
    if i == 10:
        hline(s, x - 0.2, x + 0.2, ymv(t_), RGBColor(0xBF, 0xBF, 0xBF), 1.5, dash=4)
        label(s, x - 0.45, ymv(t_) + 0.03, 0.9, "was 180 Hz", size=9, color=RED, bold=True, align=PP_ALIGN.CENTER)
        hline(s, x - 0.2, x + 0.2, ymv(t_ + 2.2), RED, 2.5)
        label(s, x - 0.7, ymv(t_ + 2.2) - 0.27, 1.4, "+2 steps: ~10 Hz", size=9, color=RED, bold=True,
              align=PP_ALIGN.CENTER)
        continue
    hline(s, x - 0.2, x + 0.2, ymv(t_), RED, 2.5)
    ly = ymv(t_) + 0.03 if i == 7 else ymv(t_) - 0.27
    label(s, x - 0.3, ly, 0.6, rates[i], size=9, color=DARK, align=PP_ALIGN.CENTER)
text(s, 8.0, 1.3, 4.9, 5.5, [
    dict(t="Check the rates, mask only bursts", head=True, size=16),
    dict(t="Take 60 s of noise with the new file and count each channel's hits"),
    dict(t=[("Too noisy ", {"b": True}), ("(above 2R = 100 Hz, e.g. 180 Hz): raise it by 1–2 trim steps. "
                                          "One step = 1.1 mV and cuts its noise about ×5 (curve of step 3)", {})]),
    dict(t=[("Too quiet ", {"b": True}), ("(below R/4): lower it, never closer than 6 mV to the baseline", {})]),
    dict(t="Why 180 Hz at all? The target comes from a scan in 1 mV steps and the noise drifts: near 50 Hz, "
           "1 mV is a factor ~4 in rate", c=GREY),
    dict(t=[("Burst ", {"b": True}), ("= a channel that suddenly fires at 100 kHz or more, whatever its threshold: "
                                       "not normal noise. Only those are masked", {})]),
    dict(t="After one check: median 30 Hz, 99 % of channels below ~100 Hz (HV off)", b=True),
], size=13, space=4)


backups.append(s)

# ---------------------------------------------------------------- backup: why not the pulser method
s = new_slide("Backup – Why Not the Internal-Pulser Method",
              "Talk sentence: the pulser method measures the noise with the ADC at the moment of a pulse, and that "
              "snapshot is disturbed by the pulse itself and by a chip-wide common motion. It did not follow the real "
              "noise channel by channel, so we measured the noise where it matters, at the threshold comparator, by "
              "counting noise hits. Method of the reference note (P2 soft utilities). Test on chips 2-3, 16 Nov, "
              "HV off.")
text(s, 0.5, 1.3, 5.6, 5.4, [
    dict(t="The method", head=True, size=16),
    dict(t="The chip's internal pulser fires every third channel"),
    dict(t="When a pulsed channel fires, its two neighbours are read out too, with no signal on them"),
    dict(t="~100 000 such read-outs per channel: mean = pedestal, spread = noise σ"),
    dict(t="Fast; used in the reference note"),
    dict(t="The test that decided", head=True, size=16),
    dict(t="Same channels, pulser σ vs noise-rate-scan σ"),
    dict(t="Chip 2: agree within ~9 %"),
    dict(t="Chip 3: pulser σ too large in the middle of the chip; channel-by-channel correlation only r ≈ 0.45–0.57"),
], size=14, space=5)
text(s, 6.6, 1.3, 6.3, 5.4, [
    dict(t="Three problems", head=True, size=16),
    dict(t=[("Read-out at the pulse instant. ", {"b": True}),
            ("The pulse disturbs the neighbours: doubling it raised their level by ~3 ADC counts and increased their σ", {})]),
    dict(t=[("The whole chip moves together. ", {"b": True}),
            ("From pulse to pulse the chip shifts by ~3 ADC counts (0.6–1 expected for independent channels). "
             "This adds to every channel's σ, more in the middle of the chip", {})]),
    dict(t=[("Wrong instrument. ", {"b": True}),
            ("What decides a hit is the noise at the threshold comparator, in mV. The pulser measures with the ADC, "
             "in counts: the conversion to mV is not reliable and the two do not see exactly the same noise", {})]),
    dict(t="→ set aside for setting thresholds; may come back as a fast relative check (HV on/off, cables) "
           "once the common motion is understood", b=True, bullet=False),
], size=14, space=7)
backups.append(s)

# ---------------------------------------------------------------- backup: how sigma is measured
s = new_slide("Backup – How σ Is Measured: Noise Rate Scan",
              "Talk sentence: we read each channel's baseline directly on the chip, then lower its threshold step by "
              "step and count how often noise alone crosses it. How fast that rate falls as the threshold rises gives "
              "the size of the noise, sigma, about 3 mV, measured at the comparator itself. Repeat of the same scan "
              "(chips 2-3): 0.5-0.7 % per channel; whole detector scanned twice: a few % (10 % on 3 chips). Trim scan "
              "vs chip-threshold scan: ~3 %. About 150 channels have their noise centre a few mV below the monitor "
              "baseline, where the formula fits badly; the final files therefore use the measured crossing of R. "
              "Example numbers: f0 = 1 MHz.")
pic(s, FIG + "noise_curves.png", 0.5, 1.2, w=6.3, name="Fig noise curves backup")
caption(s, 0.5, 4.95, 6.3, "Three real channels (HV off): dots measured, lines = fit with σ = 2.3, 3.1, 4.0 mV")
numbered(s, 7.0, 1.25, 5.9, 2.6, [
    ("Baseline of every channel read from the chip's monitor output, in mV", ""),
    ("Threshold lowered in ~0.8 mV steps (~28 steps), HV off, 15 s per step: count each channel's noise hits", ""),
    ("Fit rate = f0 · exp(−d² / 2σ²), d = threshold − baseline, centre fixed at the baseline → σ and f0 (0.4–1.4 MHz)", "")],
    "measured at the comparator, directly in mV")
rows = [["Threshold above baseline", "σ = 3 mV", "σ = 4 mV"],
        ["9 mV", "~11 000 Hz", "~80 000 Hz"],
        ["12 mV", "~340 Hz", "~11 000 Hz"],
        ["15 mV", "~4 Hz", "~900 Hz"]]
plain_table(s, 7.0, 3.75, [2.4, 1.6, 1.6], rows, size=12, row_h=0.33, name="Rate example")
text(s, 0.5, 5.55, 12.3, 1.3, [
    dict(t="Result: σ for 1105 of 1152 channels, chip medians 2.5–3.7 mV; repeatable to ~1 % (same scan), a few % (whole detector twice)"),
    dict(t="σ explains the channels; the final files use the threshold where each channel's measured curve crosses R "
           "(HV-on scan, the detector adds ~1.3 mV). For well-behaved channels 50 Hz ≈ 4σ", c=GREY),
], size=13, space=4)
backups.append(s)


# ---------------------------------------------------------------- reorder: backup divider after summary
ids = list(sldIdLst)
div_id = ids[1]  # title, divider, then new slides
sldIdLst.remove(div_id)
ids = list(sldIdLst)
n_main = len(ids) - len(backups)
sldIdLst.insert(n_main, div_id)

for i, sl in enumerate(prs.slides):
    sl.part.partname = PackURI("/ppt/slides/tmp%d.xml" % (i + 1))
for i, sl in enumerate(prs.slides):
    sl.part.partname = PackURI("/ppt/slides/slide%d.xml" % (i + 1))
prs.core_properties.title = "P2 Detector Performance: Increasing the Gain"
prs.core_properties.author = "A. Kallitsopoulou"
prs.save(OUT)
print("saved", OUT, len(prs.slides), "slides")
