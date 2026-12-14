#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Weekly-meeting deck: "P2 Pre-production Chambers: Measurements and Analysis Pipeline" (det1-det5, Dec 2026).

Same IRFU template, fonts, colours and drawing helpers as the det2 and primaries decks (title slide, section
divider and Back Up divider taken from P2_Detector_Performance_Gain_2026-11-20.pptx).

Usage: python build_deck_overview.py det2_deck_helpers_src.py TEMPLATE_PPTX FIGDIR OUT_PPTX
Figures: make_figs_overview.py FIGDIR. Numbers: RERUN_STD_V1_20261207.md, DEFORM_det1_det5_20261208.md."""
import ast
import copy
import sys

from lxml import etree  # noqa: F401  (used by the helpers)
from PIL import Image  # noqa: F401
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE  # noqa: F401
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.opc.packuri import PackURI
from pptx.oxml.ns import qn  # noqa: F401
from pptx.util import Inches, Pt

BUILD, TEMPLATE, FIG, OUT = sys.argv[1:5]
FIG = FIG.rstrip('/') + '/'

# ---------------------------------------------------------------- the deck's helpers, verbatim from build.py
src = open(BUILD).read()
tree = ast.parse(src)
WANT = {'_bullet', '_nobullet', 'text', 'pic', 'box', 'arrow', 'caption', 'table', 'stat', '_cell_lines', 'style_chart',
        'plain_table', 'outline'}
CONST = {'RED', 'DARK', 'NAVY', 'TEAL', 'GREY', 'LIGHT', 'PALERED', 'PALENAVY', 'GREEN', 'WHITE', 'FONT', 'LINEGREY'}
code = []
for node in tree.body:
    if isinstance(node, ast.FunctionDef) and node.name in WANT:
        code.append(ast.get_source_segment(src, node))
    elif isinstance(node, ast.Assign) and any(getattr(t, 'id', None) in CONST for t in node.targets):
        code.append(ast.get_source_segment(src, node))
exec('\n\n'.join(code), globals())
AMBER = RGBColor(0xE8, 0xA3, 0x3D)
PALEGREEN = RGBColor(0xE6, 0xF2, 0xE8)
PALEAMBER = RGBColor(0xFB, 0xF0, 0xDE)

# ---------------------------------------------------------------- template: keep title + backup divider
prs = Presentation(TEMPLATE)
slides = list(prs.slides)
title_slide = slides[0]
find = lambda txt: next(s for s in slides if any(sh.has_text_frame and sh.text_frame.text.strip() == txt
                                                 for sh in s.shapes))
div_src = find('Detector Performance')
backup_div = find('Back Up')
ref = next(s for s in slides if s.shapes.title is not None and s.shapes.title.text.startswith('Summary'))
foot_xml = [copy.deepcopy(sh._element) for sh in ref.shapes
            if sh.is_placeholder and sh.placeholder_format.idx in (11, 12)]
div_layout = div_src.slide_layout
div_xml = [copy.deepcopy(sh._element) for sh in div_src.shapes]
LAYOUT = [l for l in prs.slide_layouts if l.name == 'Title and Content'][0]

sldIdLst = prs.slides._sldIdLst
for sldId, s in zip(list(sldIdLst), slides):
    if s is title_slide or s is backup_div:
        continue
    prs.part.drop_rel(sldId.rId)
    sldIdLst.remove(sldId)
backup_div.part.partname = PackURI('/ppt/slides/slide900.xml')
BACKUP = []


def new_slide(title, notes=None, backup=False):
    s = prs.slides.add_slide(LAYOUT)
    for ph in list(s.placeholders):
        if ph.placeholder_format.idx == 1:
            ph._element.getparent().remove(ph._element)
    s.shapes.title.text = title
    for x in foot_xml:
        s.shapes._spTree.append(copy.deepcopy(x))
    if notes:
        s.notes_slide.notes_text_frame.text = notes
    if backup:
        BACKUP.append(s)
    return s


def divider(label_text, notes=None):
    s = prs.slides.add_slide(div_layout)
    for ph in list(s.placeholders):
        ph._element.getparent().remove(ph._element)
    for x in div_xml:
        s.shapes._spTree.append(copy.deepcopy(x))
    for sh in s.shapes:
        if sh.has_text_frame and sh.text_frame.text.strip() == 'Detector Performance':
            r = sh.text_frame.paragraphs[0].runs
            r[0].text = label_text
            for extra in r[1:]:
                extra._r.getparent().remove(extra._r)
            sh.width = Inches(10.0)
    if notes:
        s.notes_slide.notes_text_frame.text = notes
    return s


def card(slide, x, y, w, h, head, body, fill=LIGHT, head_color=RED, size=13):
    """A tinted card: bold head line, then plain lines."""
    b = box(slide, x, y, w, h, '', fill=fill)
    tf = b.text_frame
    tf.vertical_anchor = MSO_ANCHOR.TOP
    tf.margin_left = tf.margin_right = Inches(0.15)
    tf.margin_top = Inches(0.1)
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.LEFT
    r = p.add_run(); r.text = head
    r.font.name = FONT; r.font.size = Pt(size + 1); r.font.bold = True; r.font.color.rgb = head_color
    for ln in body:
        p = tf.add_paragraph(); p.alignment = PP_ALIGN.LEFT
        p.space_before = Pt(4)
        runs = ln if isinstance(ln, list) else [(ln, {})]
        for rt, ro in runs:
            r = p.add_run(); r.text = rt
            r.font.name = FONT; r.font.size = Pt(ro.get('size', size))
            r.font.bold = ro.get('b', False); r.font.color.rgb = ro.get('c', DARK)
    return b


def keybox(slide, x, y, w, h, txt, size=15):
    """The one-line take-away at the bottom of a slide."""
    return box(slide, x, y, w, h, [[(txt, {'b': True, 'size': size, 'c': DARK})]], fill=PALENAVY,
               align=PP_ALIGN.LEFT)


def click_build(slide, pics):
    """Stack of frame pictures: the first is shown, each later one fades in on a click (PowerPoint animation).
    Frames are opaque, so a PDF export (no animation) shows the last, complete frame on top."""
    from lxml import etree as ET
    P = 'http://schemas.openxmlformats.org/presentationml/2006/main'
    ids = [p.shape_id for p in pics[1:]]
    n = [2]

    def nid():
        n[0] += 1
        return n[0]
    clicks = ''
    for sid in ids:
        a, b, c, d, e = nid(), nid(), nid(), nid(), nid()
        clicks += (f'<p:par><p:cTn id="{a}" fill="hold"><p:stCondLst><p:cond delay="indefinite"/></p:stCondLst>'
                   f'<p:childTnLst><p:par><p:cTn id="{b}" fill="hold"><p:stCondLst><p:cond delay="0"/></p:stCondLst>'
                   f'<p:childTnLst><p:par><p:cTn id="{c}" presetID="10" presetClass="entr" presetSubtype="0" '
                   f'fill="hold" nodeType="clickEffect"><p:stCondLst><p:cond delay="0"/></p:stCondLst><p:childTnLst>'
                   f'<p:set><p:cBhvr><p:cTn id="{d}" dur="1" fill="hold"><p:stCondLst><p:cond delay="0"/>'
                   f'</p:stCondLst></p:cTn><p:tgtEl><p:spTgt spid="{sid}"/></p:tgtEl><p:attrNameLst>'
                   f'<p:attrName>style.visibility</p:attrName></p:attrNameLst></p:cBhvr><p:to>'
                   f'<p:strVal val="visible"/></p:to></p:set>'
                   f'<p:animEffect transition="in" filter="fade"><p:cBhvr><p:cTn id="{e}" dur="400"/>'
                   f'<p:tgtEl><p:spTgt spid="{sid}"/></p:tgtEl></p:cBhvr></p:animEffect>'
                   f'</p:childTnLst></p:cTn></p:par></p:childTnLst></p:cTn></p:par></p:childTnLst></p:cTn></p:par>')
    xml = (f'<p:timing xmlns:p="{P}"><p:tnLst><p:par><p:cTn id="1" dur="indefinite" restart="never" nodeType="tmRoot">'
           f'<p:childTnLst><p:seq concurrent="1" nextAc="seek"><p:cTn id="2" dur="indefinite" nodeType="mainSeq">'
           f'<p:childTnLst>{clicks}</p:childTnLst></p:cTn><p:prevCondLst><p:cond evt="onPrev" delay="0"><p:tgtEl>'
           f'<p:sldTgt/></p:tgtEl></p:cond></p:prevCondLst><p:nextCondLst><p:cond evt="onNext" delay="0"><p:tgtEl>'
           f'<p:sldTgt/></p:tgtEl></p:cond></p:nextCondLst></p:seq></p:childTnLst></p:cTn></p:par></p:tnLst>'
           f'</p:timing>')
    el = ET.fromstring(xml)
    sld = slide._element
    ext = sld.find(f'{{{P}}}extLst')
    if ext is not None:
        ext.addprevious(el)
    else:
        sld.append(el)



from pptx.chart.data import CategoryChartData  # noqa: E402
from pptx.enum.chart import XL_CHART_TYPE, XL_LEGEND_POSITION, XL_LABEL_POSITION  # noqa: E402

DETC = {'det1': RGBColor(0x25, 0x7D, 0xE0), 'det2': RED, 'det3': GREY, 'det4': AMBER, 'det5': GREEN}
OK, PART, NO = PALEGREEN, PALEAMBER, PALERED


def side(slide, paras, x=8.75, y=1.3, w=4.15, h=5.0, size=14):
    return text(slide, x, y, w, h, paras, size=size, space=5)


def flow(slide, steps, x0, y, w, h, gap, fill=PALENAVY, size=12):
    """A row of boxes joined by arrows; steps = list of (head, sub)."""
    for i, (hd, sub) in enumerate(steps):
        x = x0 + i * (w + gap)
        box(slide, x, y, w, h, [[(hd, {'b': True, 'size': size + 1})], [(sub, {'size': size - 1})]], fill=fill)
        if i < len(steps) - 1:
            arrow(slide, x + w + 0.03, y + h / 2, x + w + gap - 0.03, y + h / 2)


# ================================================================ title
for sh in title_slide.shapes:
    if not sh.has_text_frame:
        continue
    tf = sh.text_frame
    old = tf.text.strip()

    def settext(new):
        runs = [r for p in tf.paragraphs for r in p.runs if r.text.strip()]
        keep = runs[-1] if runs else None
        for p in tf.paragraphs:
            for r in list(p.runs):
                if keep is None or r._r is not keep._r:
                    r._r.getparent().remove(r._r)
        if keep is not None:
            keep.text = new
    if 'R&D Final Phase' in old:
        settext('The Five Pre-production Chambers: What We Measured and How We Analyse It')
    elif 'November' in old:
        settext('14 December 2026')
title_slide.notes_slide.notes_text_frame.text = (
    'Starting point for the overview paper on the five pre-production chambers. For each chamber: which data we have, '
    'how they go through the analysis pipeline (one set of definitions for all of them since 7 Dec), the efficiency '
    'and the maps of drift gap, timing and gain that came out of it this week. Update 10 Dec: det4 bench series of 8-10 Dec '
    '(24 h long run, mesh and drift scans) added, and its waveforms through the maps chain (stages 43-50). Update 14 Dec: '
    'the run config now converts V to V/cm with each chamber\'s bench-measured gap (design 4 mm everywhere), all drift scans '
    're-run; det4 pillar search at low field (stage 62); mechanical / microscope checklist.')

# ================================================================ answer in one slide
s = new_slide('Five Chambers in One Slide',
              'Live-area efficiency, closest cluster within 20 mm of the M3 track, accidental subtraction applied, the same '
              'STD-v1 definitions for every chamber (7 Dec). Maps: stages 43-49 on the long runs (8 Dec). det4: 24 h long run of '
              '9-10 Dec on the P1 plane at det2\'s voltages (430/730 V), connectors 3-6, 8, 9.')
CH = [
    ('det1', '96.3 %', '24 h long run, both scans', 'Gap flat; the timing map is its gain gradient'),
    ('det2', '95.9 %', 'long run, both scans, waveforms', 'Gap 3.3 / 4.0 / 6-7 mm: the reference study'),
    ('det3', '88.8 %', 'drift scan only (dying chamber)', 'No long run: not a performance number'),
    ('det4', '98.7 %', '24 h long run, both scans, waveforms', 'Gap ~5.5 mm, thin zone; flat over 24 h'),
    ('det5', '96.6 %', 'long run, both scans, waveforms', 'Slow drift (6.0-6.75 mm on the bench) in a standard frame; dead 4 mm strip on two edges'),
]
for i, (d, e, have, msg) in enumerate(CH):
    x = 0.6 + i * 2.48
    box(s, x, 1.35, 2.3, 0.55, [[(d, {'b': True, 'size': 18, 'c': WHITE})]], fill=DETC[d])
    text(s, x, 1.98, 2.3, 0.7, [dict(t=e, bullet=False, b=True, c=DETC[d], size=32)], align=PP_ALIGN.CENTER)
    card(s, x, 2.8, 2.3, 2.75, 'Data', [have, [('Result', {'b': True, 'c': RED, 'size': 15})], msg],
         size=14)
keybox(s, 0.6, 5.85, 12.15, 0.65,
       'One set of definitions for all chambers: det1, det2, det5 at 96 %, det4 98.7 %. det3 still needs a clean bench run.')

# ================================================================ part 1: data
divider('1. What Was Measured')

s = new_slide('The Data Behind Each Chamber',
              'Bench = DREAM cosmic bench, Ar/iC4H10 95/5, M3 telescope. Green = usable, amber = usable with a caveat, '
              'red = missing or unusable. Waveforms = decoded_root kept (needed for drift-gap, timing and gain maps). '
              'Source: inventory of 7 Dec (detector_db/qa, LaCie Cosmic_Bench, mpgd26 report data); det4 row = 12-8-26 series '
              '(decoded_root of every sub-run kept on the DAQ PC, not fetched yet).')
rows = [['', 'Long run', 'Mesh scan', 'Drift scan', 'Waveforms', 'Fe55', 'SPS beam'],
        ['det1', '24 h, 415/615 V', '355-430 V', '465-965 V', 'long run (10/15 files)', 'VMM, Sep-Oct', 'MID, whole test'],
        ['det2', '7.6 h, 430/730 V', '340-420 V', '430-955 V', 'everything', 'DREAM, 7-18', '~1 day'],
        ['det3', 'none', 'taken while dying', '470-900 V', 'none', 'dead (7-18)', 'OUT, whole test'],
        ['det4', '24 h, 430/730 V', '340-420 V', '430-1000 V, zero field', 'all runs (DAQ PC)', 'none', '~2 days'],
        ['det5', '12 h, 420/820 V', '350-420 V, no plateau', '420-820 V', 'long run', 'none', '2D scan, then VMM']]
st = {(1, 1): OK, (1, 2): OK, (1, 3): OK, (1, 4): PART, (1, 5): PART, (1, 6): OK,
      (2, 1): PART, (2, 2): OK, (2, 3): OK, (2, 4): OK, (2, 5): OK, (2, 6): PART,
      (3, 1): NO, (3, 2): NO, (3, 3): PART, (3, 4): NO, (3, 5): NO, (3, 6): OK,
      (4, 1): OK, (4, 2): OK, (4, 3): OK, (4, 4): PART, (4, 5): NO, (4, 6): PART,
      (5, 1): OK, (5, 2): PART, (5, 3): OK, (5, 4): OK, (5, 5): NO, (5, 6): OK}
table(s, 0.6, 1.4, 12.15, [1.0, 1.95, 1.95, 1.65, 2.1, 1.6, 1.9], rows, size=13, row_h=0.62, fills=st)
keybox(s, 0.6, 5.55, 12.15, 0.85,
       'Complete bench sets for det1, det2, det4 and det5. det3 lacks a usable long run and scans; '
       'Fe55 on DREAM exists only for det2.', size=14)

s = new_slide('What Is Missing for the Overview Paper',
              'det4 measured on the bench 8-10 Dec (12-8-26 series). det3 next; it is alive on the VMM stand. '
              'A drift scan with a real zero-field point (dV = 0, mesh already at its setting) is what lets the chamber '
              'calibrate its own drift velocity: det1 7-19 does not have one.')
card(s, 0.6, 1.35, 3.85, 3.3, 'det4: measured 8-10 Dec', [
    '24 h long run at 430/730 V: 98.7 %, flat',
    'Mesh scan 340-420 V, drift scan 430-1000 V with a zero-field point',
    'Waveforms through the maps chain (10 Dec): section 5'], fill=PALEGREEN, head_color=GREEN, size=14)
card(s, 4.6, 1.35, 3.85, 3.3, 'det3: next', [
    'Same programme as det4',
    'Today only a 2 h initial run that lost 12 points while running, and a drift scan',
    'Check first that the drift HV holds (July autopsy: drift-foil decoupling)'], fill=PALEAMBER, head_color=AMBER, size=14)
card(s, 8.6, 1.35, 4.15, 3.3, 'For every chamber', [
    'Drift scan with a clean zero-field point and more statistics there',
    'Fe55 on DREAM: an electron scale for every chamber, not only det2 / det1 (VMM)',
    'Keep the waveforms of every run (needed for the maps)'], size=14)
keybox(s, 0.6, 4.95, 12.15, 0.85,
       'det4 done on the bench; with det3 re-measured, all five chambers go through one pipeline with one set of definitions.', size=14)

# ================================================================ part 2: pipeline
divider('2. The Analysis Pipeline')

s = new_slide('From Raw Data to an Efficiency',
              'Every run goes through the same chain. Run keys live in detector_db (p2db register-run); the stage numbers '
              'are the scripts in cosmic_bench_analysis/. std_* stages are the standard procedure, numbered stages are studies.')
flow(s, [('Decode', 'DREAM .fdf to\nwaveforms'), ('Hits', 'pedestal, CNS,\n5 sigma peaks'),
         ('Tracks', 'M3 telescope\nreconstruction'), ('Align', 'pad to M3 frame,\ntrimmed fit (34)'),
         ('Census', 'dead, noisy, shorted,\nflipped (std_census)'), ('Efficiency', 'closest cluster\nwithin 20 mm')],
     0.6, 1.5, 1.78, 1.25, 0.29, size=13)
flow(s, [('Accidentals', 'event mixing,\nsubtracted (34)'), ('Robustness', 'radius, plane z,\nactive area (12)'),
         ('Scans', 'efficiency vs mesh\nand drift (11, 16)'), ('QA summary', 'verdict against other\nchambers (std_qa)'),
         ('Database', 'p2db ingest-qa,\nsite rebuilt')],
     0.6, 3.25, 2.18, 1.25, 0.31, fill=PALEGREEN, size=13)
caption(s, 0.6, 4.6, 12.0, 'One driver: run_standard_qa.sh <run key>  (census first, defects accepted with p2db accept-defects, then the full run)',
        size=12)
keybox(s, 0.6, 5.55, 12.15, 0.85,
       'Defects come from the data (std_census), not from plots; a defect seen on two chambers through one FEU channel '
       'is the bench (std_bench_channels).', size=14)

s = new_slide('One Set of Definitions for Every Chamber (STD-v1)',
              'Validated on det2_long_repos (27 Nov, stage 37), applied to det1/det3/det4/det5 on 7 Dec. '
              'Old products kept in <run>/_pre_std_20261207/.')
for i, (h, b) in enumerate([
        ('Alignment', ['Trimmed pad to M3 fit (15 mm)', 'Plane z from the census fit: det1 710, det4 (July) 712 mm (nominal 702)']),
        ('Denominator', ['2 mm guard at dead tiles and the outer edge', 'Census defect list per chamber and cabling',
                         'Quote the excluded fraction too']),
        ('Numerator', ['Closest cluster (20 mm links) within 20 mm of the track (was 40 mm on the far plane)']),
        ('Accidentals', ['Event mixing: 0.6-1.4 % subtracted', 'No seed threshold'])]):
    card(s, 0.6 + i * 3.08, 1.35, 2.95, 3.0, h, b, size=13)
keybox(s, 0.6, 4.65, 12.15, 0.85,
       'Biggest single change: det5 +9 points. The old number counted 66 bench channels (FEU 6 even pin row) as misses.', size=14)
caption(s, 0.6, 5.65, 12.0, 'Pillar lattice (stage 41) searched on every long run: nothing above the noise ceiling on the far-plane '
        'runs; det1 shows the 2.60 mm row spacing of a 3.0 mm lattice at 4.5 sigma (ceiling 4.6).', size=12)

s = new_slide('From Pulse Shapes to Drift Gap, Timing and Gain',
              'Chain built on det2 (27 Nov audit), generalised this week: 44 --det, 49 --gap0 --water, 50 --drift-key. '
              'Needs waveforms of a long run plus a drift scan of the same chamber.')
flow(s, [('43 Waveforms', 'every hit and\ntrack-near pulse'), ('47 Pulse maps', 'drift time and\nspread per pad'),
         ('48 Pad pairs', 'absolute drift time\nfrom inclined tracks'), ('45 Track height', 'which surface\nmoves')],
     0.6, 1.5, 2.75, 1.25, 0.38, size=13)
flow(s, [('44 Drift scan', 'v_d and collection\nvs field, per region'), ('49 Decomposition', 'gap, gain, ion tail,\nlosses per class')],
     0.6, 3.2, 2.75, 1.25, 0.38, fill=PALEGREEN, size=13)
side(s, [dict(t='What each map is', head=True, size=16),
         dict(t='Gap: the drift time per pad converted with the measured v_d'),
         dict(t='Gain: amplitude divided by primary charge and collection'),
         dict(t='Ion tail S: the part of the pulse width not due to drift')], x=6.95, y=3.1, w=5.8, h=2.0, size=14)
keybox(s, 0.6, 5.55, 12.15, 0.85,
       'A timing map is three things at once (drift, ion tail, delay): only the cross-checks say which one it is.', size=14)

# ================================================================ part 3: efficiency
divider('3. Efficiency')

s = new_slide('Old and New Efficiency, Same Runs',
              'Live-area efficiency (%) before and after the STD-v1 re-run of 7 Dec; det2 was already on these '
              'definitions. det3: 2 h run during which the chamber lost 12 points. det4: charging up, 75 to 97 % over 10 h (July, '
              'far plane); new bar = det4_long3, 24 h of 9-10 Dec on P1 at 430/730 V, 102k tracks, 98.66 % after accidentals. '
              'Two of its 20 files had been combined with one FEU only on the DAQ PC (half the chamber silent 72 min each); '
              're-combined from the per-FEU hits before this number.')
cd = CategoryChartData()
cd.categories = ['det1', 'det2', 'det3', 'det4', 'det5']
cd.add_series('old definitions', (93.4, 95.9, 86.0, 88.3, 87.4))
cd.add_series('STD-v1 (7 Dec)', (96.3, 95.9, 88.8, 92.8, 96.6))
cd.add_series('det4 new run (10 Dec)', (None, None, None, 98.7, None))
gf = s.shapes.add_chart(XL_CHART_TYPE.COLUMN_CLUSTERED, Inches(0.6), Inches(1.3), Inches(7.6), Inches(4.6), cd)
ch = gf.chart
style_chart(ch, 13)
ch.has_legend = True; ch.legend.position = XL_LEGEND_POSITION.TOP; ch.legend.include_in_layout = False
va = ch.value_axis; va.minimum_scale = 80; va.maximum_scale = 100; va.major_unit = 5
va.major_gridlines.format.line.color.rgb = RGBColor(0xE6, 0xE6, 0xE6)
va.format.line.fill.background()
ch.category_axis.format.line.color.rgb = RGBColor(0xA6, 0xA6, 0xA6)
for ser, col in zip(ch.plots[0].series, (RGBColor(0xBF, 0xBF, 0xBF), RED, AMBER)):
    ser.format.fill.solid(); ser.format.fill.fore_color.rgb = col
pl = ch.plots[0]; pl.gap_width = 70; pl.has_data_labels = True
pl.data_labels.number_format = '0.0'; pl.data_labels.number_format_is_linked = False
pl.data_labels.position = XL_LABEL_POSITION.OUTSIDE_END; pl.data_labels.font.size = Pt(12)
side(s, [dict(t='Reading', head=True, size=16),
         dict(t='det1, det2, det5 agree at 96 % on the bench'),
         dict(t='det5 +9 pt: bench channels, not the chamber; the old "det5 has less gain" conclusion is void'),
         dict(t='det1 +2.9, det4 +4.5: alignment, guards, defect lists'),
         dict(t='det4 new run: 98.7 %, flat over 24 h; the July 92.8 % was charging up'),
         dict(t='Stage 12 passes 7/7 on every far-plane run and on det4')], x=8.55, y=1.4, w=4.2, h=4.6)

s = new_slide('Efficiency vs Mesh Voltage and Drift Field',
              'eff_reco per scan point, about 2-3k tracks per point (+-0.5 pt), no accidental subtraction (subtract ~1 %). '
              'Drift field = (V_drift - V_mesh) / the chamber\'s MEASURED gap: det1 4.2 mm (stage 50), det2 4.4 mm (nominal '
              'zone, stage 50), det4 5.6 mm (stage 50), det5 6.4 mm (stage 58: 6.0-6.75); det3 4 mm design (not measured). '
              'These are BENCH MEASUREMENTS (drift-scan fits); the design gap is 4.0 mm on every chamber and none is checked '
              'mechanically yet. Since 14 Dec the run config uses them and the stage-16 reports are re-run; before, every '
              'chamber used 4 mm, i.e. V/cm 40 % too high for det4 and 60 % for det5. det2 = 24 Nov; det1 = 19 Jul; det3 = 16 Jul; det5 = 8 Sep; '
              'det4 = 8-9 Dec (mesh scan with the drift 300 V above the mesh; drift scan at mesh 430 V from the zero-field point, '
              '38 %, which is off the axis).')
pic(s, FIG + 'scans.png', 0.5, 1.3, w=12.3, h=4.4)
keybox(s, 0.6, 5.85, 12.15, 0.65,
       'Drift plateaus at 96-97 % from ~500-600 V/cm; det4 at 97-99 % already from 45 V/cm; det5 still rising at 420 V mesh.', size=14)

s = new_slide('det4 at Low Drift Field: Why 97 % at 45 V/cm',
              'Stage-16 tables of the two drift scans at mesh 430 V (det2 24 Nov, det4 8 Dec), fields with the measured gaps '
              '(det2 4.4, det4 5.6 mm). Left: median hit amplitude divided by its value at dV 300-500 V. det2 numbers at '
              '57 / 114 / 170 V/cm: 0.53 / 0.75 / 0.78 of the plateau, 68 / 81 / 87 %; det4 at 45 / 89 / 134 V/cm: 0.65 / '
              '0.96 / 0.98, 97 / 98 / 99 %. det2 low-field loss = charge captured around the small pillars of its 3.0 mm '
              'lattice, dead area ~ 1/E below ~500 V/cm, not attachment and not a gain transient (stage 55). det4 lattice '
              'search (stage 41, det4_long3): 164 vertical no-hit tracks of 30,339 (0.54 %), no peak above the 4.6 sigma '
              'noise ceiling. 14 Dec: det4 DOES have the 3 mm lattice (stage 63, next slides) but its pillars capture far less '
              'charge than det2\'s. HV checked: both chambers used the same CAEN channels (mesh 1:0, drift 1:1), vmon = set value '
              'within 0.5 V at every low-field point. Time spread at the first point (45 / 57 V/cm) 260 ns on both: the drift is '
              'equally slow, det4 keeps the charge.')
pic(s, FIG + 'lowfield_det2_det4.png', 0.4, 1.25, w=8.1, h=2.92)
card(s, 0.6, 4.3, 3.9, 1.55, 'Measured', [
    'det4 keeps 96 % of its charge at 90 V/cm; det2 75 % at 114 V/cm and needs ~800 V/cm'], size=12)
card(s, 4.65, 4.3, 3.9, 1.55, 'More margin', [
    'det4 signal 1.2x det2 (thicker gap): a partial loss rarely drops a muon below threshold'], size=12)
card(s, 8.7, 1.3, 4.05, 2.85, 'The gas flow?', [
    'Flow does not change the field (E = dV / gap)',
    'It changes the gas: det4 is the driest (0.35 % water vs 0.6 %), its low-field drift is faster',
    'But det2 loss is pillar capture, not attachment: drier gas alone does not explain it'],
    fill=PALEAMBER, head_color=AMBER, size=12)
card(s, 8.7, 4.3, 4.05, 1.55, 'Pillars', [
    'Same 3 mm lattice as det2, but dead radius 0.08 mm at 200-400 V/cm against 0.51 mm (next slides)'], size=12)
keybox(s, 0.6, 6.05, 12.15, 0.55,
       'Same HV, same slow drift: det4 keeps the charge, at its pillars and away from them. Bench tests this week (slide after next).', size=13)

s = new_slide('How We Find the Pillars in the Lost Muons',
              'Stage 63 (63_pillar_fold_sensitivity.py fold --own-lattice). Each muon is projected from the M3 telescope onto the '
              'chamber (pad frame, pointing ~0.7 mm). Only near-vertical tracks (< 8 deg), interior, 2 mm guards, big pillars '
              '+-10 mm removed. The small pillars sit on a triangular lattice; every lattice cell is stacked onto one (positions '
              'modulo the lattice), with the pillar in the centre (blue cross). Colour = lost-muon fraction in that bin divided by '
              'the chamber average over the whole cell (1 = no structure). det2 on its stage-41 lattice (3.003 mm); det4 on its own '
              'fitted lattice (3.005 mm, rotated +0.25 deg from det2, stage 63 fitlattice on det4_long3). Same scans as before: '
              'det2 24 Nov (mesh 430 V), det4 8 Dec. The quantitative version is the Fourier sum over all lost muons ("lattice '
              'power"), which gives the pitch, the orientation and the position of the lattice without a drawing.')
pic(s, FIG + 'fold_own.png', 0.4, 1.3, w=12.4, h=3.15)
flow(s, [('Track position', 'M3 track on the board'), ('Stack the cells', 'all lattice cells onto one'),
         ('Pillars kill muons', 'a spot in the centre'), ('Fourier sum', 'pitch, angle, origin')], 0.6, 4.75, 2.85, 1.05, 0.25, size=12)
keybox(s, 0.6, 6.05, 12.15, 0.55,
       'det2 loses 2-3x the average right on top of its pillars at low field and low gain; det4 much less, with the same film.', size=13)

s = new_slide('det4 Has the Pillars, but They Barely Capture',
              'Left: lattice power S = sum over the three lattice directions of |F|^2/sigma^2 (F = Fourier sum of the lost-muon '
              'positions minus its expectation), det2 basis rotated and scaled to the best match, curve at the best rotation. det4 '
              'Dec (det4_long3, 30,426 vertical tracks, 164 lost): S 37.9 at 3.005 mm, +0.25 deg; Jul (det4_long2, far plane, '
              '13,363 tracks, 897 lost): S 47.2 at 3.005 mm, +0.35 deg; lattice origins of the two runs 0.8 mm apart (two '
              'alignments, five months). Single-trial p = 3e-14; dotted line = 1 % over the ~2,500 rotation/pitch trials. '
              'The stage-41 blind search missed it (it needs each direction above 4.6 sigma on its own; here 3.3-3.8). '
              'Middle and right: stage 42 on each chamber\'s own lattice, vertical tracks, hard dead disc + 0.7 mm pointing fitted '
              'to no-hit vs distance to the nearest pillar. det4: 0.34 mm below 200 V/cm (incl. the zero-field point), 0.08 at '
              '200-400, ~0 above; 0.61 mm at mesh 340 V, ~0 from 400 V. det2: 0.70 / 0.51 / 0.24-0.34; 0.70 at 340 V.')
pic(s, FIG + 'det4_pillars.png', 0.4, 1.25, w=12.5, h=3.62)
card(s, 0.6, 5.0, 3.9, 0.95, 'Found', ['3.005 mm, as det1/det2: same Saclay film'], size=12)
card(s, 4.65, 5.0, 3.9, 0.95, 'Low field', ['det4 0.08 mm vs det2 0.51 mm at 200-400 V/cm'],
     fill=PALEAMBER, head_color=AMBER, size=12)
card(s, 8.7, 5.0, 4.05, 0.95, 'Very low gain', ['Both capture (0.6-0.7 mm at 340 V)'],
     fill=PALERED, head_color=RED, size=12)
keybox(s, 0.6, 6.1, 12.15, 0.5, 'The pillars are there; det4 loses charge at them only when the signal margin is tiny.', size=13)

s = new_slide('Bench Tests on det4 This Week',
              'det4 is on the DREAM bench (P1, FEU 6/7) in gas. Each point 30-45 min gives ~2-3k tracks (+-0.5 pt). Fields on '
              'the 5.6 mm bench gap: dV 5 V = 9 V/cm. The flow and the overpressure of each chamber on the day of its scan are '
              'not recorded: write them down from now on (flowmeter, bubbler height).')
card(s, 0.6, 1.3, 5.95, 2.25, '1. Finer low-field scan', [
    'Mesh 430 V, dV = 0, 5, 10, 15, 20, 25, 35, 45 V (0-80 V/cm)',
    'Where does det4 lose its charge? It is 38 % at 0 and 97 % at 45 V/cm'], size=13)
card(s, 6.8, 1.3, 5.95, 2.25, '2. Same at lower gain', [
    'Mesh 380-390 V, same dV points',
    'If det4 then drops like det2, its margin (gap, gain) is the reason, not the gas or the pillars'],
    fill=PALEAMBER, head_color=AMBER, size=13)
card(s, 0.6, 3.7, 5.95, 2.25, '3. Gas flow / overpressure', [
    'Repeat 430/730 + 45 and 90 V/cm at half and double the flow',
    'Watch the drift time (stage 48) and the low-field efficiency: a gap that moves with the flow is an inflated chamber'],
    fill=PALEGREEN, head_color=GREEN, size=13)
card(s, 6.8, 3.7, 5.95, 2.25, '4. Charging', [
    'After a night with HV off, go straight to 90 V/cm, 10-min files for 2 h',
    'det4 in July charged up 75 -> 92 %: does the pillar loss fade with time?'],
    fill=PALENAVY, head_color=DETC['det1'], size=13)
keybox(s, 0.6, 6.05, 12.15, 0.55, 'Tests 1-3 take one day; they separate margin, gas and mechanics.', size=14)

# ================================================================ part 4: surfaces
divider('4. Efficiency and Timing Surfaces')

SURFNOTE = ('Per pad. Efficiency: tracks in the live area whose nearest pad is this one, closest cluster within 20 mm, '
            'pooled over 18 mm (stage-06 track list, STD-v1); grey = no live track. Timing: stage-19 timing surface, '
            'median time of max of the pad minus the chamber median, and its sigma (pads with >= 30 hits). '
            'Common colour scales on all chambers.')
SURF = [
    ('det1', 'det1: Efficiency and Timing Surfaces', ' det1_long5, 415/615 V, 98.8k tracks.', [
        ('Efficiency', '5-95 % of pads 88.5-99.1 %. The red islands are the 7 noisy pads: hits dropped, tracks kept (0.6 pt)'),
        ('Timing', 'pad medians rms 7.8 ns; the pattern is the gain gradient (ion tail), not the gap'),
        ('Time spread', 'median 20 ns per pad, uniform: the flattest chamber')]),
    ('det2', 'det2: Efficiency and Timing Surfaces', ' det2_long_repos, 430/730 V, 40.5k tracks.', [
        ('Efficiency', '5-95 % of pads 93.0-98.7 %. The low islands are the pads under the big insulation pillars'),
        ('Timing', 'pad medians rms 13.4 ns: the 6-7 mm ridge is +15 ns late, the thin centre early'),
        ('Time spread', 'median 24 ns, 35-40 ns on the ridge: the thick gap costs resolution')]),
    ('det4', 'det4: Efficiency and Timing Surfaces', ' det4_long3 (24 h, 9-10 Dec), 430/730 V, 102.4k tracks.', [
        ('Efficiency', '5-95 % of pads 96.7-99.5 %. The four low islands: the big insulation pillars (54-65 % per pad)'),
        ('Timing', 'pad medians rms 8.4 ns, in bands across the board: not decomposed yet (needs the waveforms)'),
        ('Time spread', 'median 24 ns per pad, the same as det2 at the same voltages and plane')]),
    ('det5', 'det5: Efficiency and Timing Surfaces', ' det5_long1, 420/820 V, 52.0k tracks.', [
        ('Efficiency', '85.1-99.4 % (5-95 %): weak chip-edge pads, the big pillars, and a low outer row (to check)'),
        ('Timing', 'pad medians rms 12.9 ns: late on the thick left side, early in the thin corner'),
        ('Time spread', 'median 32 ns per pad: the 6+ mm gap, 0.14-0.16 x the drift time')]),
]
for d, ttl, run, cards in SURF:
    s = new_slide(ttl, SURFNOTE + run)
    pic(s, FIG + f'surf_{d}.png', 0.5, 1.3, w=12.3, h=3.65)
    for i, (h, b) in enumerate(cards):
        card(s, 0.6 + i * 4.1, 5.1, 3.95, 1.35, h, [b], size=13)

s = new_slide('Two Things the Efficiency Maps Show',
              'Row 2: effect on the live-area efficiency if the det1 noisy pads are taken out of the denominator (same '
              'track lists); not applied to any number in this deck, a definition choice to make once for all chambers. '
              'Row 3: the loss at the 5 big insulation pillars of the mask (6.15 mm, Gerber; stage 27 category). The '
              'low pads under them are found by std_census (class "pillar": weak overall, normal response on tracks '
              '> r + 1 mm from the pillar), not from a hand list. Correction of 10 Dec: the 9 Dec version called pads '
              '327/631/635/954 bench channels and showed the efficiency without them; they are read through different FEU '
              'channels on different chambers, so they are not the bench, and they stay in the denominator.')
rows = [['', 'det1', 'det2', 'det4', 'det5'],
         ['Live-area efficiency (STD-v1, before accidentals)', '96.26 %', '95.92 %', '98.68 %', '96.56 %'],
         ['Without the noisy pads of the config', '96.87 %', 'none listed', 'none listed', 'none listed'],
         ['Loss at the big pillars (kept, stage 27)', '0.21 pt', '0.24 pt', '0.23 pt', '0.20 pt']]
table(s, 0.6, 1.35, 12.15, [4.15, 2.0, 2.0, 2.0, 2.0], rows, size=14, row_h=0.55)
card(s, 0.6, 3.85, 5.95, 1.85, 'Noisy pads (det1)', [
    'Their hits are dropped, their tracks stay in the denominator: 20 % efficient instead of 96 %',
    'Exclude them like dead pads (with the guard)?'], size=13)
card(s, 6.8, 3.85, 5.95, 1.85, 'Low pads under the big pillars: design', [
    'A 6 mm pillar sits on 4 pads: ~20 % near it, the chamber\'s normal response away from it (census class "pillar")',
    'Same on every board: kept in the denominator, not a defect'], size=13)
keybox(s, 0.6, 5.9, 12.15, 0.6, 'Only open choice: the det1 noisy pads (+0.6 pt). The big-pillar loss (0.2 pt) is the design and stays in.', size=14)

# ================================================================ read-out defects and crosstalk (added 10 Dec)
XTNOTE = ('Pad classes: std_census of the run (data only, no hand list). Attribution: std_bench_channels over 17 runs '
          '(_bench_dream/README.md, 10 Dec): bench = the same FEU channel is bad on >= 2 chambers; chamber = the same pad '
          'is bad through two FEU channels; open = seen on one chamber only. Crosstalk: stage 26 on the decoded '
          'waveforms (first 6 files, ~500 source pulses): neighbour value at the source-peak sample / source peak, for '
          'electronics neighbours of the same FEU whose pads are > 30 mm from the track (no real charge there).')
s = new_slide('Crosstalk, Dead and Shorted Pads: All Chambers', XTNOTE + ' det3: 2 h initial run, 748 of its 768 pads '
              'see no track, so its dead/short census is not meaningful.')
rows = [['', 'det1', 'det2', 'det3', 'det4', 'det5'],
        ['Run', 'long5 (19 Jul)', 'long_repos (25 Nov)', 'initial1 (16 Jul)', 'long3 (9 Dec)', 'long1 (9 Sep)'],
        ['Crosstalk ch +-1, +-2', '0.82 %', '0.85 %', '0.80 %', '0.85 %', '0.80 %'],
        ['Crosstalk ch +-3 / far', '0.12 / -0.09 %', '0.15 / -0.06 %', '0.10 / -0.07 %', '0.16 / -0.07 %', '0.09 / 0.00 %'],
        ['Dead pads', '1 (bench)\n+ connector 2', '45: 41 bench,\n2 both, 2 open', 'n/a', '1 (bench)', '50: 43 bench,\n7 open'],
        ['Shorted groups (pads)', '2 (4): chamber', '8 (21): 2 chamber,\n2 bench, 4 open', 'n/a', 'none', '8 (16): 2 bench,\n6 open'],
        ['Hot / noisy pads', '7: 3 bench, 4 open', '-', '1 (bench)', '-', '-'],
        ['Big-pillar pads (design)', '4', '3', '-', '4', '4']]
table(s, 0.6, 1.3, 12.15, [2.55, 1.92, 1.92, 1.92, 1.92, 1.92], rows, size=12, row_h=0.56)
keybox(s, 0.6, 5.95, 12.15, 0.6,
       'Crosstalk is 0.8-0.85 % to ch +-1/+-2 on every chamber: the DREAM read-out, not the chambers. det4 is clean; '
       'most det2/det5 dead pads are bench channels.', size=13)

for d, ttl, run, kb in [
        ('det1', 'det1: Two Chamber Shorts, One Connector Silent', 'det1_long5 19 Jul, 415/615 V. Connector 2 gives no '
         'signal in this run (census dead connector; outside the live area anyway). Shorted pairs 7:75/7:77 and '
         '7:320/7:322 = pads 754/756 and 1021/1023, also seen through FEU 4 (4:203/205, 4:448/450): chamber.',
         'Shorts: 2 pairs, chamber (the same pads short through two FEU channels). Crosstalk 0.82 %.'),
        ('det2', 'det2: Most Dead Pads Are the Bench', 'det2_long_repos 25 Nov, 430/730 V. Bench: FEU 6 DREAM connectors 4 '
         'and 7 (even pin row), bad on det2 and det5 since 8 Sep, healthy on det4 on 8 Dec. Chamber shorts: pads 140-143 '
         '(4-pad group, also through FEU 6 ch 304-307) and 332/334 (also ch 497/499). Open: 4 groups on FEU 7 '
         '(271-273, 338-340, 351-352, 353-355), seen on det2 only.',
         'Chamber: 2 short groups (6 pads). Bench: 41 dead + 2 short pairs + the c9-top half. 4 groups still open.'),
        ('det3', 'det3: Too Few Tracks to Judge the Pads', 'det3_initial1 16 Jul, 420/820 V, 2 h, the chamber lost 12 points '
         'while running. Only 20 of 768 wired pads have tracks through them; crosstalk needs no tracks on the neighbours.',
         'Crosstalk 0.80 %, like every chamber. Dead and shorted pads need a long run of det3.'),
        ('det4', 'det4: Clean Read-out', 'det4_long3 9-10 Dec, 430/730 V, connectors 3-6, 8, 9 (P1, det2\'s place and '
         'cables). The only dead channel, FEU 6 ch 153, is also bad on det5 through the same channel: bench. The FEU 6 '
         'connector 4 and 7 channels that are dead on det2/det5 respond normally on det4.',
         'No chamber defect: 1 bench channel, no shorts. Crosstalk 0.85 %, the same as det2 on the same cables.'),
        ('det5', 'det5: Bench Channels and Open Pairs', 'det5_long1 9 Sep, 420/820 V. Bench: the same FEU 6 connector 4/7 '
         'channels as det2, and the c8-top half read flipped (FEU 7 conn 8). Open: 6 shorted pairs (151/153, 167/169, '
         '176/178, 193/195, 240/242 on FEU 6; 280/282 on FEU 7) and 7 dead pads, seen on det5 only.',
         'Bench: 43 dead + 2 short pairs + the c8-top half. Open: 6 pairs and 7 pads (need a second read-out path).')]:
    s = new_slide(ttl, XTNOTE + ' ' + run, backup=False)
    pic(s, FIG + f'xtalk_{d}.png', 0.5, 1.2, w=12.3, h=4.88)
    keybox(s, 0.6, 6.15, 12.15, 0.5, kb, size=14)

# ================================================================ part 5: maps
divider('5. Drift Gap, Timing and Gain Maps')

MAPNOTE = ('Per pad, sliding 18 mm. Left: drift gap divided by the chamber median (common colour scale 0.8-1.25). '
           'Middle: intrinsic gain after removing primary charge and collection. Right: ion-tail term S = mean-pulse '
           'width not due to drift.')
s = new_slide('det2, the Reference: a Bent Chamber', MAPNOTE + ' det2_long_repos 25 Nov, 430/730 V. Ridge saturates the scale.')
pic(s, FIG + 'maps_det2.png', 0.5, 1.3, w=12.3, h=3.65)
for i, (h, b) in enumerate([('Gap', '3.3 mm centre, 4.0 mm over most, 6-7 mm ridge along the left side'),
                            ('Drift time', '118 ns in the nominal zone, two methods agree'),
                            ('Losses', 'thicker gap and more gain both reduce them (no-hit 3.2 %)')]):
    card(s, 0.6 + i * 4.1, 5.1, 3.95, 1.35, h, [b], size=13)

s = new_slide('det1: Flat Gap, Strong Gain Gradient', MAPNOTE + ' det1_long5 19 Jul, 415/615 V, 0.7 % water.')
pic(s, FIG + 'maps_det1.png', 0.5, 1.3, w=12.3, h=3.65)
for i, (h, b) in enumerate([('Gap map not confirmed', 'drift scan per region r = -0.11; pad pairs run the wrong way'),
                            ('It is the gain', 'ion tail follows gain: r = -0.78 (-0.90 within connectors)'),
                            ('Drift time', '109-116 ns: gap ~4.4-4.7 mm (wet), like the det2 nominal zone')]):
    card(s, 0.6 + i * 4.1, 5.1, 3.95, 1.35, h, [b], size=13)

s = new_slide('det5: a Real Gap Map, Absolute Scale Open', MAPNOTE + ' det5_long1 9 Sep, 420/820 V, 1.5 % water, T_ref 203 ns.')
pic(s, FIG + 'maps_det5.png', 0.5, 1.3, w=12.3, h=3.65)
for i, (h, b) in enumerate([('Confirmed', 'drift scan per region r = +0.79 (timing), +0.80 (amplitude)'),
                            ('Shape', 'thin corner, 0.72-0.85 of the median; the board side moves'),
                            ('Absolute', '6.0-6.75 mm (stage 58); map in ratios to its median')]):
    card(s, 0.6 + i * 4.1, 5.1, 3.95, 1.35, h, [b], size=13)

s = new_slide('det5: a Slow Drift in a Standard 4 mm Frame',
              'Stage 58 (28 Nov): det5 drift scan 8-9 Sep (mesh 420 V, dV 0-400 V) + three estimates of the drift time at '
              '420/820 V (165-180 ns). Dry gas, det2 gas, quencher-poor and CO2/N2/air-contaminated Ar/iC4H10 all fail at '
              '4 mm (best 4 mm fit predicts 102-111 ns against 165-180 ns). Frame (user, 14 Dec): det5 was bulked at CERN '
              '(~15 Jul) with the CERN mask, but its drift frame is the standard 4 mm one, as on every chamber (P2_Frame_V2.0: '
              '8.0 mm tall, drift foil on a ledge at 4.0 mm). The SPS logbook line of 28 Jul is about the HV connection, not '
              'the height. Bow: stage 23 timing surface, 1.1-2.0 mm dome on the 6.4 mm gap (17-31 %), gap largest in the '
              'middle. det4 (standard frame too) reads 5.6 mm on the bench. Inflation: a drift foil/window held at the edges '
              'bulges under the gas overpressure; the flow and overpressure on the scan days are not recorded. Q11 tentative.')
card(s, 0.6, 1.3, 5.95, 2.2, 'What the data say', [
    'Drift time 170 ns at 420/820 V: 1.45x det2 at nearly the same field',
    'Scan fit 6.0-6.75 mm; 4 mm fails for every gas we tried'], size=13)
card(s, 6.8, 1.3, 5.95, 2.2, 'What the frame says', [
    'Standard 4 mm frame, like every chamber',
    'So the extra 2 mm is not built in: it is a deformation or a gas we do not model'],
    fill=PALEGREEN, head_color=GREEN, size=13)
card(s, 0.6, 3.65, 5.95, 2.2, 'Candidate: inflation + bow', [
    'Dome: gap largest in the middle (1.1-2.0 mm), the shape of a foil pushed out by gas pressure',
    'det4 (5.6 mm) also thick, also standard frame'],
    fill=PALEAMBER, head_color=AMBER, size=13)
card(s, 6.8, 3.65, 5.95, 2.2, 'Test it on det4 now', [
    'Change the flow (half / double), re-measure the drift time: an inflated foil moves',
    'Height gauge on the window with gas on and off'],
    fill=PALENAVY, head_color=DETC['det1'], size=13)
keybox(s, 0.6, 6.0, 12.15, 0.55,
       'Standard frame + 6 mm drift time = the foil is not where the frame puts it. Flow test on det4, caliper on det5.', size=13)

s = new_slide('det5 Border Pads: a ~4 mm Dead Strip on Two Sides',
              'Stage 64 (64_edge_band.py det5_long1 det5_initial1 --ref det4_long3). Left: fraction of M3 tracks with ANY hit '
              'on the chamber (no cluster matching, no edge guard) vs the distance of the track from the outer edge of the pad '
              'tiles, split by side of the fan; det4 on the same plane P1 as the control. det5 bottom/right: 5 % up to 3 mm, '
              '29 % at 3-4.5, 86 % at 4.5-6, 95 % beyond (318-430 tracks per bin). Left side and det4 everywhere: > 93 % from '
              'the first bin. Right: tracks < 6 mm from the edge (2 mm guard) at every point of the det5 drift scan: 38-54 % '
              'from 520 to 820 V while the interior goes 90 -> 98 %; same over the mesh scan. Per-pad map: outer-row efficiency '
              '81 % (det1/det2/det4 95-98 %). The 4.6 mm marks of the CERN mask sit 18-21 mm from the pads on these two sides, '
              '43-138 mm on the left.')
pic(s, FIG + 'det5_edge_band.png', 0.5, 1.25, w=12.3, h=4.0)
card(s, 0.6, 5.3, 2.95, 0.7, 'Not statistics', ['300-400 tracks per mm bin'], size=11)
card(s, 3.7, 5.3, 2.95, 0.7, 'Not acceptance', ['det4, same plane: 88-97 %'], size=11)
card(s, 6.8, 5.3, 2.95, 0.7, 'Not the method', ['any hit, no matching'], size=11)
card(s, 9.9, 5.3, 2.85, 0.7, 'Not the field', ['flat over both scans'], fill=PALERED, head_color=RED, size=11)
keybox(s, 0.6, 6.15, 12.15, 0.5,
       'No charge reaches the outer ~4 mm of the pads on the bottom and right: mesh, coverlay or frame. Look with the microscope.', size=13)

s = new_slide('det4: a Thicker Gap with a Thin Zone', MAPNOTE + ' det4_long3 9-10 Dec, 430/730 V, 0.35 % water (stage 50), '
              'T_ref 144 ns (stage 48), gap scale --gap0 5.6. Connectors 3-6, 8, 9. Confirmation: pad-pair drift time per gap '
              'zone (stage 48) and the amplitude stretch of the drift scan per region (stage 44, r = +0.62). The per-region '
              'timing check of the drift scan needs a zero-field t0, and det4\'s zero-field point is too weak (38 %, 66 ADC).')
pic(s, FIG + 'maps_det4.png', 0.5, 1.3, w=12.3, h=3.65)
for i, (h, b) in enumerate([('Gap', 'median 5.5 mm (5-95 % 4.6-6.1); a thin zone at 0.85 of the median'),
                            ('Confirmed', 'pad pairs: 132 / 147 / 156 ns in thin / median / thick zones; amplitude r = +0.62'),
                            ('Gain', 'ln G spread 0.29; ion tail follows it weakly (r = -0.4): partly amplification gap')]):
    card(s, 0.6 + i * 4.1, 5.1, 3.95, 1.35, h, [b], size=13)

s = new_slide('Four Chambers Side by Side',
              'Long runs; time spread = single-pad s68 of the leading-edge time (includes the trigger). Gain spread = robust sd '
              'of ln G over pads (sliding 18 mm). Losses = tracks with no hit, before the efficiency definition.')
rows = [['', 'det1', 'det2', 'det4', 'det5'],
        ['Voltages (mesh / drift)', '415 / 615 V', '430 / 730 V', '430 / 730 V', '420 / 820 V'],
        ['Drift time (pad pairs)', '109-116 ns', '118 ns', '144 ns', '170 ns (160-185)'],
        ['Drift gap', '~4.4-4.7 mm, flat', '3.3 / 4.0 / 6-7 mm', '~5.5 mm, thin zone', '6.0-6.75 mm'],
        ['Time spread per pad', '18 ns', '21 ns', '21 ns', '29 ns'],
        ['Gain spread (ln G)', '0.34', '0.31', '0.29', '0.21'],
        ['What the timing map shows', 'gain (ion tail)', 'gap', 'gap', 'gap'],
        ['Losses driven by', 'angle, gain', 'angle, gap, gain', 'gain', 'gain']]
table(s, 0.6, 1.35, 12.15, [3.15, 2.25, 2.25, 2.25, 2.25], rows, size=14, row_h=0.52)
keybox(s, 0.6, 5.75, 12.15, 0.7,
       'Time spread scales with the drift time (0.14-0.17 x T_d) on all four: the gap sets the time resolution.', size=14)

# ================================================================ part 6: gas and amplification gap
divider('6. Gas and Amplification Gap, Chamber by Chamber')

s = new_slide('Water in the Gas: Each Chamber Saw Its Own',
              'Pad-pair drift time (stage 50) at every drift-scan point, plotted as 2D / kappa with kappa = 0.76 '
              '(wet-gas diffusion), fitted with the Magboltz Ar/iC4H10 95/5 + water family (gas_studies/water_scan), water '
              'and gap free. Zones: det2 nominal-gap pads; det1, det4 and det5 all pads. Second method: the median peak time vs '
              'field of the same scan (stage 57 part C for det1, stage 58 for det5, stage 44/50 closure for det2; det4: not '
              'available, its zero-field point is too weak). det4 range = kappa 0.67-0.85 (water 0.25-0.45 %, gap 6.5-5.0 mm), '
              'chi2 14.5/21 at kappa 0.76; dry gas chi2 33. det5 curve = stage-58 joint fit (scan + operating-point drift time, '
              '1.5 % water, 6.75 mm); its stage-50 fit alone has 5 points and gives 6-9 mm. x axis in volts on purpose: the '
              'field needs the gap, which is what the fit finds.')
pic(s, FIG + 'gas_fits.png', 0.4, 1.4, w=6.15, h=4.0)
rows = [['', 'det1 (19 Jul)', 'det2 (24 Nov)', 'det4 (8 Dec)', 'det5 (8 Sep)'],
        ['Water, pad pairs', '0.80 %\n(0.65-0.90)', '0.60 %\n(0.55-0.70)', '0.35 %\n(0.25-0.45)', '1.15 %\n(0.75-1.8)'],
        ['Water, peak times', '0.72 %\n(0.55-0.75)', '0.69-0.73 %', 'no clean\nzero field', '1.5 %\n(1.2-1.85)'],
        ['Drift gap', '4.2 mm\n(4.0-4.4)', '4.4 mm nominal\n(4.1-4.7)', '5.6 mm\n(5.0-6.5)', '6.0-6.75 mm\n(stage 58)'],
        ['Dry gas', 'excluded', 'excluded', 'excluded', 'excluded']]
table(s, 6.7, 1.35, 6.1, [1.3, 1.2, 1.25, 1.15, 1.2], rows, size=11, row_h=0.72)
keybox(s, 0.6, 5.85, 12.15, 0.7,
       'det4 is slower than det1/det2 at every field; more water would make it faster at high field, so it is a thicker gap. '
       'det5: twice the water, and a drift time 1.5-1.7x the 4 mm design (next slides).', size=13)

s = new_slide('Two Gaps, Two Ways to Change a Pulse',
              'Signal on a pad = primaries x avalanche gain x collection. The drift gap sets the primaries and when they arrive; the '
              'amplification gap (mesh to pad, ~150 um) sets the avalanche gain and how fast the ions leave. Both raise the '
              'amplitude, so the amplitude alone cannot tell them apart; the shape of the real pulses can (next two slides, '
              'all from recorded DREAM waveforms, no simulation). Same reading as the waveform slide of the det1 Fe55 deck '
              '(P2_Primaries_Gain_VMM_Threshold_2026-12-09).')
card(s, 0.6, 1.35, 5.95, 4.4, 'Drift gap (4-4.5 mm; det4 ~5.5, det5 6-6.75 mm)', [
    'More primaries: amplitude grows ~ gap',
    'Electrons arrive over a longer time (T_d = gap / v_d): pulse later and wider',
    'Same voltage over more gap = lower field: slower drift, and below ~500 V/cm more charge lost on the pillars',
    'Seen as: amplitude AND timing move together'],
    fill=PALERED, head_color=RED, size=15)
card(s, 6.8, 1.35, 5.95, 4.4, 'Amplification gap (~150 um)', [
    'Avalanche gain is exponential in the gap: a few um change the gain by tens of %',
    'Ions cross a thinner gap faster: pulse slightly earlier and narrower',
    'Arrival of the electrons unchanged',
    'Seen as: amplitude up, pulse a few ns shorter, no delay'],
    fill=PALENAVY, head_color=NAVY, size=15)
keybox(s, 0.6, 5.95, 12.15, 0.55,
       'Both make bigger pulses; a thicker drift gap makes them later and wider, a thinner amplification gap makes them shorter.', size=14)

s = new_slide('What the Drift Gap Does to the Pulse (DREAM)',
              'Each curve is an AVERAGE of real muon pulses (stage-43 waveforms of the long runs: leading pad of each event, '
              'within 4 mm of the track, 200-3000 ADC, not saturated). DREAM samples every 60 ns; the trigger fine time (10 ns) '
              'places each pulse in time. Each pulse is first scaled to its own peak (big pulses do not dominate); the average is '
              'then multiplied by the median peak (top) or scaled to 1 (bottom). Pads grouped by the stage-49 drift gap, only '
              'pads with |ln G| < 0.2 (same gain). det2: thin centre (x0.85 of the median gap) vs ridge (x1.59); det4: thin zone '
              '(x0.89) vs thicker (x1.10); det5: corner (x0.94) vs thicker (x1.06); det5 varies much less. Single-pulse examples in backup. Same as slide 12 of the Fe55 '
              'deck (det2 3.4 vs 6.4 mm: x1.58, +47 ns, +10 ns). Script: deck/make_figs_pulses.py.')
pic(s, FIG + 'pulses_avg_gap.png', 0.4, 1.3, w=9.6, h=4.55)
card(s, 10.15, 1.3, 2.6, 1.45, 'det2: ridge vs centre', ['x1.52; peak +50 ns, 16 ns wider'],
     fill=PALERED, head_color=RED, size=12)
card(s, 10.15, 2.85, 2.6, 1.45, 'det4: x1.10 vs x0.89', ['x1.36; peak +20 ns, 9 ns wider'],
     fill=PALEAMBER, head_color=AMBER, size=12)
card(s, 10.15, 4.4, 2.6, 1.45, 'det5: +-6 % gap', ['x1.21; peak +30 ns, 14 ns wider'],
     fill=PALEGREEN, head_color=GREEN, size=12)
keybox(s, 0.6, 6.05, 12.15, 0.5, 'A thicker drift gap: bigger, LATER and WIDER pulses.', size=15)

s = new_slide('What the Avalanche Gain Does to the Pulse (DREAM)',
              'Same averaging as the previous slide. Pads within 3 % of the median drift gap (same primaries), split into the '
              'lowest and highest 20 % of the intrinsic gain ln G (stage 49, amplitude corrected for the local primary charge). '
              'If the gain differs because the amplification gap differs, the high-gain pulse is shorter (ions cross a thinner '
              'gap faster): det1 shows it (peak -10 ns, FWHM -6 ns; the Fe55 deck slide 12: -9 / -5 ns with Fe55 gain groups), '
              'det2 about half (FWHM -4, peak unchanged), det4 less (FWHM -2, peak unchanged), det5 not at all: its high-gain pulses are later (+20 ns peak), the '
              'drift-gap signature, so det5 gain pattern goes with something on the drift side, not the amplification gap. '
              'Single-pulse examples in backup.')
pic(s, FIG + 'pulses_avg_gain.png', 0.4, 1.75, w=9.95, h=3.58)
card(s, 10.5, 1.3, 2.25, 1.1, 'det1', ['x1.88; 10 ns earlier, 6 ns narrower'], fill=PALENAVY, head_color=DETC['det1'], size=11)
card(s, 10.5, 2.5, 2.25, 1.1, 'det2', ['x1.56; 4 ns narrower'], fill=PALERED, head_color=RED, size=11)
card(s, 10.5, 3.7, 2.25, 1.1, 'det4', ['x1.88; same time, 2 ns narrower'], fill=PALEAMBER, head_color=AMBER, size=11)
card(s, 10.5, 4.9, 2.25, 1.1, 'det5', ['x1.26; 20 ns LATER'], fill=PALEGREEN, head_color=GREEN, size=11)
keybox(s, 0.6, 6.1, 12.15, 0.5,
       'Thinner amplification gap: bigger, slightly EARLIER and NARROWER. det1 fully, det2 and det4 partly, det5 not.', size=14)

s = new_slide('Real Pulses: A Thicker Drift Gap',
              'Stage-43 waveforms of the long runs, leading pad of each event, within 4 mm of the track, 200-3000 ADC, not '
              'saturated. Pads classed by the stage-49 drift gap relative to the chamber median, keeping only pads with '
              '|ln G| < 0.2 (same gain). Left: 4 single pulses per class near the class median amplitude. Right: mean of '
              'all pulses, each divided by its amplitude. Medians per class (det2 thin / nominal / ridge): amplitude '
              '924 / 1107 / 1402 ADC, 20 % time 266 / 270 / 292 ns, rise 157 / 158 / 168 ns, FWHM 289 / 292 / 301 ns. '
              'det5 (corner / median / thicker): 381 / 418 / 463 ADC, 292 / 299 / 309 ns, 178 / 182 / 187 ns, 313 / 318 / 324 ns. '
              'det4 (thin zone / median / thicker): 656 / 792 / 890 ADC, 278 / 285 / 291 ns, 166 / 170 / 173 ns, 300 / 304 / 308 ns. '
              'Script: cosmic_bench_analysis/deck/make_figs_pulses.py.', backup=True)
pic(s, FIG + 'pulses_gap.png', 0.4, 1.2, w=5.25, h=4.74)
card(s, 6.0, 1.35, 6.75, 2.05, 'More gap, more charge', [
    'Same gain: amplitude grows with the gap (more primary electrons)',
    'det2 ridge x1.59: 1400 vs 1100 ADC; det4 x1.10 vs x0.89: 890 vs 656 ADC'], fill=PALENAVY, head_color=NAVY, size=13)
card(s, 6.0, 3.55, 6.75, 2.3, 'More gap, later and longer', [
    'det2 ridge: +22 ns at 20 %, +10 ns rise, +9 ns FWHM',
    'det4 thin zone to thicker: +13 ns at 20 %, +6 ns rise, +8 ns FWHM',
    'det5 +-6 %: the same trend, 17 ns from corner to thick'], fill=PALERED, head_color=RED, size=13)
keybox(s, 0.6, 6.05, 12.15, 0.5,
       'The drift gap moves the arrival and stretches the leading edge: this is what the timing maps of det2, det4 and det5 see.', size=14)

s = new_slide('Real Pulses: Higher Gain at the Same Drift Gap',
              'Same selection; pads within 3 % of the median drift gap, split into the lowest and highest 20 % of ln G (stage 49, '
              'gain corrected for the primary charge). Medians low / high gain: det1 rise 163 / 157 ns, FWHM 296 / 290 ns, 20 % '
              'time 268 / 263 ns (d ln G 0.72); det2 160 / 157, 295 / 291, 272 / 271 (d ln G 0.70); det5 180 / 183, 316 / 319, '
              '295 / 302 (d ln G 0.34); det4 170 / 168, 304 / 302, 283 / 284 (d ln G 0.66). Tighter gap cut (2 %) gives the same: det1 -6 ns rise and FWHM, det5 rise +2, FWHM 0, '
              'arrival +8 ns (a delay, not a shape change; position-dependent delays: CLAUDE.md section 7).', backup=True)
pic(s, FIG + 'pulses_gain.png', 0.4, 1.75, w=9.5, h=3.58)
card(s, 10.05, 1.3, 2.7, 1.1, 'det1', ['-6 ns rise and FWHM: thinner amp. gap'],
     fill=PALENAVY, head_color=DETC['det1'], size=11)
card(s, 10.05, 2.5, 2.7, 1.1, 'det2', ['-3 to -4 ns: at most half amp. gap'],
     fill=PALERED, head_color=RED, size=11)
card(s, 10.05, 3.7, 2.7, 1.1, 'det4', ['-2.5 ns, same arrival: partly amp. gap'],
     fill=PALEAMBER, head_color=AMBER, size=11)
card(s, 10.05, 4.9, 2.7, 1.1, 'det5', ['not shorter: later, like a thicker drift gap'],
     fill=PALEGREEN, head_color=GREEN, size=11)
keybox(s, 0.6, 6.1, 12.15, 0.5,
       'Gain changes the amplitude on all four; it also shortens the pulse fully on det1, partly on det2 and det4.', size=14)

s = new_slide('Is the Gain Map an Amplification-Gap Map?',
              'Where the amplification gap is thinner the gain is higher and the ions cross faster, so the pulse gets '
              'shorter: S (stage 49) should fall by 33-43 ns per e-fold of gain if all of the gain map were gap '
              '(stage 54 on det2: ion transit 125 ns, 1 e-fold = 34.5 um). Measured slopes: 24 regions; det1 '
              '-36 +- 5 on 48 regions, -41 within connectors; det4 -13 +- 5, -16 within connectors (T_ref 144 ns, 0.35 % water); '
              'det5 +18 within connectors. det1 is a July run: '
              'det2 in July had a longer ion transit (190 ns), which would make the prediction larger and det1 share 0.5-0.8.')
pic(s, FIG + 'ampgap_test.png', 0.4, 1.3, w=6.4, h=4.5)
card(s, 7.1, 1.3, 5.65, 1.08, 'det1: yes, mostly', [
    '-42 +- 7 ns per e-fold: the full prediction. Share 0.5-1: gap rms ~7-13 um'],
    fill=PALENAVY, head_color=DETC['det1'], size=12)
card(s, 7.1, 2.48, 5.65, 1.08, 'det2: at most half', [
    '-16 +- 5 ns: share 0.4-0.5, gap rms ~6 um (5-8)'],
    fill=PALERED, head_color=RED, size=12)
card(s, 7.1, 3.66, 5.65, 1.08, 'det4: partly, like det2', [
    '-13 +- 5 ns: share 0.3-0.4, gap rms ~5 um (4-5.5)'],
    fill=PALEAMBER, head_color=AMBER, size=12)
card(s, 7.1, 4.84, 5.65, 1.08, 'det5: no', [
    '-3 +- 8 ns: share < 0.5 (2 sigma), best 0; gain varies without the gap'],
    fill=PALEGREEN, head_color=GREEN, size=12)
keybox(s, 0.6, 6.05, 12.15, 0.5,
       'Four chambers: the gain map is a different mix of amplification gap and something else on each.', size=14)

s = new_slide('What We Can Say About Each Chamber',
              'Sources: STD-v1 re-run (7 Dec), DEFORM_det1_det5_20261208.md (stages 43-50 on det1/det5), det2 audit '
              '(AUDIT_det2_deformation_20261127.md), stages 54, 57, 58; det4: stages 43-50 on det4_long3 / det4_initial3 (10 Dec). '
              'Efficiencies before the det1 noisy-pad decision. det4 surface: stage 45 track-height slope b = +0.2 to +0.4 '
              '(-0.5 = board moves, +0.5 = window moves), region fit chi2 136/22: tentative.')
rows = [['', 'det1 (Saclay bulk)', 'det2 (Saclay bulk)', 'det4 (Saclay bulk)', 'det5 (CERN bulk)'],
        ['Efficiency (bench)', '96.3 %', '95.9 %', '98.7 %', '96.6 %'],
        ['Drift gap', 'flat, ~4.2 mm', 'bent: 3.3 / 4.0 / 6-7 mm ridge', '~5.5 mm (5.0-6.5), thin zone 0.85', '6.0-6.75 mm, thin corner (0.72-0.85)'],
        ['Which surface moves', '-', 'board (mesh) side', 'window side? (tentative)', 'board (mesh) side'],
        ['Gas on the day', '0.7-0.8 % water', '0.6 % water', '0.35 % water', '1.2-1.5 % water'],
        ['Drift time / time spread', '109-116 / 18-20 ns', '118 / 21-24 ns', '144 / 21 ns', '170-205 / 29-32 ns'],
        ['Gain map', '2x gradient, mostly amp. gap', 'half amp. gap (~6 um)', 'partly amp. gap (~5 um)', 'not amp. gap'],
        ['Timing map shows', 'the gain (ion tail)', 'the drift gap', 'the drift gap', 'the drift gap'],
        ['Losses driven by', 'angle, gain', 'angle, gap, gain', 'gain (no-hit 0.7 %)', 'gain']]
table(s, 0.6, 1.35, 12.15, [2.35, 2.45, 2.45, 2.45, 2.45], rows, size=12, row_h=0.5)
keybox(s, 0.6, 6.0, 12.15, 0.5, 'Four different chambers underneath; det4, the thickest Saclay gap, loses the fewest muons.', size=14)

# ================================================================ gap: design vs bench, and what to measure
s = new_slide('Drift Gap: Design 4 mm, and What the Bench Measures',
              'Design gap 4.0 mm on every chamber (frame P2_Frame_V2.0: 8.0 mm tall, drift foil on a ledge at 4.0 mm). Bench '
              'value = drift-scan fit with the wet-gas Magboltz family (stage 50; det5 stage 58), together with the pad-pair '
              'drift time at the operating point (stage 48). Since 14 Dec the run config (p2_qa_config.MEASURED_DRIFT_GAP_MM) '
              'uses the bench value only to convert V into V/cm, and labels it a bench measurement. detector_db: Q18 (det4, '
              'tentative: design 4 mm, bench 5.6 mm, mechanical check pending), Q11 (det5: standard frame, tentative). Nominal 430/730 V is 682 V/cm '
              'on det2 and 536 V/cm on det4.')
rows = [['', 'Design', 'Bench measurement', 'Water fitted', 'Mechanical check'],
        ['det1', '4.0 mm', '4.2 mm, flat', '0.8 %', 'reference (frame height)'],
        ['det2', '4.0 mm', '4.4 mm (4.1-4.7); ridge 6-7, centre 3.7', '0.6 %', 'both faces along the ridge, gas on/off'],
        ['det3', '4.0 mm', 'not measured (2 h run)', '-', '-'],
        ['det4', '4.0 mm', '5.6 mm (5.0-6.5), thin zone 0.85', '0.35 %', 'frame + foil height; flatness, gas on/off'],
        ['det5', '4.0 mm', '6.4 mm (6.0-6.75), bow 17-31 %', '~1.5 %', 'window height gas on/off; edge strip'],]
table(s, 0.6, 1.35, 12.15, [1.2, 1.4, 4.0, 1.6, 3.95], rows, size=13, row_h=0.52)
card(s, 0.6, 4.65, 5.95, 1.25, 'Why a thicker gap and not the gas', [
    'det4 and det5 are slower than det1/det2 at EVERY field; water makes high-field drift faster, so it cannot fake a thick gap'],
    size=12)
card(s, 6.8, 4.65, 5.95, 1.25, 'What would overturn it', [
    'A 4.0 mm foil-to-board height on det4/det5: then the scan fits hide a gas effect we do not model'],
    fill=PALEAMBER, head_color=AMBER, size=12)
keybox(s, 0.6, 6.05, 12.15, 0.55, 'The bench gaps convert voltages into fields; the caliper decides what the gap is.', size=14)

s = new_slide('What to Check With a Microscope and a Caliper',
              'Full list with the data claims, coordinates and pad numbers: cosmic_bench_analysis/'
              'CHECKLIST_microscope_mechanical_20261214.md. Big pillars inside the live area sit on pads 327, 631, 635, 954. '
              'Chamber-side shorts (std_bench_channels): det1 pads 754/756 and 1021/1023; det2 332/334 and 140-143; det5 six '
              'pairs still open (one chamber only).')
card(s, 0.6, 1.3, 5.95, 2.45, 'Microscope (pillars)', [
    'Pitch: 3.0 mm (data, det1/det2) or 4.0 mm (Gerber, bulk sheets)?',
    'Diameter top and base (drawn 0.8 mm) and edge shape',
    'Film offset: big pillar vs its pad, data say (-2.1, +1.2) mm',
    'det4 against det2: size, shape, surface'], size=13)
card(s, 6.8, 1.3, 5.95, 2.45, 'Caliper / height gauge (frames)', [
    'Frame height, ledge height, foil-to-board on each side',
    'det4 now (gas on/off, two flows), det5 when opened, det1/det2 as reference',
    'Flatness of both faces, gas on and off (det4 now, det2 later)'],
    fill=PALEGREEN, head_color=GREEN, size=13)
card(s, 0.6, 3.9, 5.95, 2.0, 'Ohmmeter (connectors)', [
    'Chamber-side shorts on det1 and det2; det5 open pairs',
    'Solder bridges det2 connectors 2/3/8, open row connector 5'],
    fill=PALENAVY, head_color=DETC['det1'], size=13)
card(s, 6.8, 3.9, 5.95, 2.0, 'Order', [
    'det4 now (on the bench, in gas) -> any spare Saclay board -> det5 when opened -> det2 after the VMM stand'],
    fill=PALEAMBER, head_color=AMBER, size=13)
keybox(s, 0.6, 6.05, 12.15, 0.55, 'Each result goes into the detector database and closes a question (Q11, Q12, Q18, Q19).', size=14)

# ================================================================ summary
s = new_slide('Summary and Next Steps',
              'Documents: RERUN_STD_V1_20261207.md, DEFORM_det1_det5_20261208.md, HANDOFF_det2_deformation_20261127.md.')
card(s, 0.6, 1.35, 5.95, 3.4, 'Where we are', [
    'One pipeline and one set of definitions for all five chambers',
    'det1, det2, det5: 96 % on the bench; det4: 98.7 %; full scans and maps for all four',
    'det1 flat gap, det2 bent, det4 and det5 slow drift in standard 4 mm frames',
    'det4 has the 3 mm pillars, but they barely capture; det5 loses its outer 4 mm on two sides',
    'Water 0.35 % (det4), 0.6-0.8 % (det1, det2), 1.2-1.5 % (det5)',
    'Gain map = amplification gap only on det1',
    'Time resolution follows the drift time'], size=15)
card(s, 6.8, 1.35, 5.95, 3.4, 'Next', [
    'det4 on the bench: fine low-field scan, lower gain, two gas flows (drift time = inflation?)',
    'Microscope: det4 vs det2 pillars; det5 bottom/right edge strip',
    'det2 on the VMM stand (P2_MID) since 12 Dec: same-chamber DREAM vs VMM',
    'det3 bench run; drift scans with a clean zero-field point',
    'Fe55 on DREAM for an electron scale on every chamber'], fill=PALEGREEN, head_color=GREEN, size=15)
keybox(s, 0.6, 5.0, 12.15, 0.8, 'Then the overview paper: bench + beam for all five chambers on one footing.', size=15)

# ================================================================ backup
s = new_slide('Commands to Run a New Chamber', backup=True,
              notes='python = P2_basket_analysis/.venv/bin/python; run from cosmic_bench_analysis/.')
rows = [['Step', 'Command'],
        ['Register, QA', 'p2db register-run; run_standard_qa.sh <key> --census-only; p2db accept-defects; run_standard_qa.sh <key>'],
        ['Waveforms', '43_deformation_waveforms.py <long key>'],
        ['Pulse maps', '47_deform_pulse_maps.py <long key> --t-ref <T_d from 48>'],
        ['Alignment cache', '37_alignment_validation.py <long key>  (writes clusters_cc20.pkl for 45)'],
        ['Pad pairs', '48_deform_microtpc.py <long key>  and  --dt-scale=0.85'],
        ['Track height', '45_deform_local_z.py <long key>'],
        ['Drift scan', '44_deform_scan_regions.py --det <det>  (add a SETUPS entry)'],
        ['Decomposition', '49_deform_decomposition.py <long key> --scan-dir <44 out> --water <%> [--gap0 <mm>]']]
table(s, 0.6, 1.35, 12.15, [2.4, 9.75], rows, size=13, row_h=0.5)

s = new_slide('Why det5 Has No Absolute Gap Yet', backup=True,
              notes='Stage 58 fitted the 9-8 drift scan with the wet-gas family: 6.0-6.75 mm, T_d 170 ns. Stage 48 (pad pairs) '
                    'gives 183-207 ns; its dilution factor kappa assumes 0.5-0.75 % water.')
rows = [['Assumption', 'Drift time', 'Median gap'],
        ['Stage 58 scan fit (wet gas)', '170 ns', '6.0-6.75 mm'],
        ['T_ref 170 ns, v_d from the scan, dry anchor', '170 ns', '5.55 mm'],
        ['T_ref 203 ns (pad pairs), 1.5 % water', '203 ns', '7.68 mm']]
table(s, 0.6, 1.35, 8.0, [4.2, 1.8, 2.0], rows, size=14, row_h=0.55)
side(s, [dict(t='Why', head=True, size=16),
         dict(t='More water slows the drift: same time, thinner gap'),
         dict(t='The pad-pair dilution factor depends on the diffusion, which depends on the water'),
         dict(t='The zero-field point has 13 pulses above 300 ADC'),
         dict(t='Ratios between zones do not depend on any of this'),
         dict(t='Frame: board to window <= ~7.9 mm, so the 7.68 mm row is the edge; stage 58 is the answer')], x=8.9, y=1.35, w=3.85, h=4.6)

s = new_slide('det2 Pillar Shadow vs Drift Field, on the Measured Gap', backup=True,
              notes='Stage 42 on the 24 Nov det2 scans, lattice of stage 41 (3.0 mm), vertical tracks; r_eff = hard dead disc + '
                    'Gaussian pointing fitted to the 3-bin no-hit profile. Grey: 27 Nov, fields on 4 mm; red: 14 Dec, fields on '
                    'the bench-measured 4.4 mm (each point is the centre of a 200 V/cm bin, so the same voltages move to lower '
                    'fields and re-bin). r_eff: 0.70 (< 200 V/cm), 0.51, 0.34, 0.29, 0.26, 0.24 mm; nominal 430/730 = 682 V/cm, '
                    '0.18 mm. The last 4 mm bin (1200-1400 V/cm, 0.28 mm) no longer exists: the scan ends at ~1200 V/cm.')
pic(s, FIG + 'shadow_vs_field_det2.png', 0.5, 1.3, w=7.8, h=4.5)
side(s, [dict(t='What changes', head=True, size=16),
         dict(t='Fields 10 % lower for det2; the shadow vs field curve keeps its shape'),
         dict(t='0.70 mm below 200 V/cm, 0.24-0.26 mm at 800-1200 V/cm'),
         dict(t='The small rise above 1200 V/cm of the 4 mm version is gone (out of range)'),
         dict(t='det4 and det5 fields move by 40 and 60 %')], x=8.6, y=1.35, w=4.15, h=4.5)

# ---------------------------------------------------------------- order: main, backup divider, backups
order = [sid for sid in list(sldIdLst)]
bd = next(i for i in order if prs.part.related_part(i.rId) is backup_div.part)
order.remove(bd)
bk = [i for i in order if prs.part.related_part(i.rId) in [b.part for b in BACKUP]]
for i in bk:
    order.remove(i)
for i in list(sldIdLst):
    sldIdLst.remove(i)
for i in order + [bd] + bk:
    sldIdLst.append(i)
prs.save(OUT)
print('saved', OUT, len(prs.slides), 'slides')
