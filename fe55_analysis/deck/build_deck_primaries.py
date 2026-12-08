#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Weekly-meeting deck: "Primaries, Gain and the VMM Threshold" (det1, Fe55-calibrated; P2 Weekly Meeting, Dec 2026).

Same IRFU template, fonts, colours and drawing helpers as P2_Detector_Performance_Gain_2026-11-20.pptx: the title
slide, the section divider and the Back Up divider are taken from that deck, every other slide is new.

Usage: python build_deck.py BUILD_PY TEMPLATE_PPTX FIGDIR OUT_PPTX   (python-pptx 1.0.x)
"""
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
WANT = {'_bullet', '_nobullet', 'text', 'pic', 'box', 'arrow', 'caption', 'table', 'stat', '_cell_lines',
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


def frames(slide, stem, n, x, y, w, h):
    click_build(slide, [pic(slide, FIG + f'{stem}_{k}.png', x, y, w=w, h=h) for k in range(1, n + 1)])



# Usage: python build_deck_primaries.py BUILD_PY TEMPLATE_PPTX FIGDIR OUT_PPTX
# Figures: fe55_analysis/deck/make_figs_primaries.py FIGDIR (+ cartoon_charge_6.png copied from the det2 deck).

SIM = 'Simulation: charge model (p2_charge_mc), det1 board, stand angles, scaled to the Fe55 measurement'


def sim_tag(slide, y=6.62):
    caption(slide, 0.6, y, 12.0, SIM, size=10)


def side(slide, paras, x=8.75, y=1.3, w=4.15, h=5.0, size=14):
    return text(slide, x, y, w, h, paras, size=size, space=5)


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
        settext('Primaries, Gain and the VMM Threshold: What Fe55 Tells Us')
    elif 'November' in old:
        settext('Wednesday, 9 December 2026')
title_slide.notes_slide.notes_text_frame.text = (
    'Question of last week: would more primary electrons (or more gain) close the gap between the DREAM and the VMM '
    'efficiency? Fe55 gives us an electron ruler on det1 through the VMM. With it we put the muon signal and both '
    'thresholds in electrons, and we look at which muons a change of primaries or of gain would bring back.')

# ================================================================ answer in one slide
s = new_slide('The Answer in One Slide',
              'det1 at P2_OUT on the VMM stand, runs 268-388 (430/730 V), Fe55 9 Sep (420/750 V) and 7 Oct (410/750 V), '
              'same VMM gain setting 3 mV/fC. Efficiency numbers = threshold part only (1 - share of muons whose largest '
              'pad stays below threshold), from the charge model scaled to the measured electron scale.')
stat(s, 0.7, 1.35, 3.9, '~17 e', 'typical muon on its pad (median);\nbut 1 muon in 6 gives < 5 e', color=NAVY)
stat(s, 4.75, 1.35, 3.9, '3.6 e', 'VMM threshold, median det1 channel\n(68 % of channels: 2.6-5.3 e)', color=RED)
stat(s, 8.8, 1.35, 3.9, '? e', 'DREAM threshold: not yet calibrated\nin electrons (what is needed: slide 9)', color=GREY)
for i, (h, b) in enumerate([
        ('Lost muons sit over the pillars',
         'Of the 8.9 % of muons below the VMM threshold, 7.5 % cross within 0.65 mm of a pillar centre: the pillar '
         'takes part of their charge.'),
        ('More primaries: helps, then saturates',
         'x1.5 primaries: 91.1 to 94.8 %; x2: 96.1 %. Muons that lose all their charge to the pillar stay lost.'),
        ('Measured: more gain, fewer lost',
         'det1 pads with 1.3x the median avalanche gain lose 6.8 % of the muons, pads with 0.74x lose 13.5 % (same '
         'electronics, same settings).'),
        ('What moves the shadow: gap and board',
         'Drift gap 6 mm: 96.9 %. New board: 96.8 %. Both: 99.3 %. They change how much charge the pillar takes.')]):
    card(s, 0.6 + i * 3.08, 3.3, 2.95, 3.25, h, [b], size=13)

# ================================================================ part 1
divider('1. Counting Electrons With Fe55')

s = new_slide('How Many Electrons a Muon Makes',
              'Model chain (p2_charge_mc), one step switched on at a time, same simulated tracks: Poisson clusters at '
              '3.0 /mm along the path (stand angles, median 8.4 deg), cluster sizes from the Ar table (Fischle et al.: '
              '66 % single electrons, 1/n^2 tail cut at 300); 12 mm pads; drift 0.036 mm/ns and shaper 180 ns (pulse '
              'height in units of one electron arriving at once, the Fe55 unit); pillars 0.8 mm on 3.0 mm, dead radius '
              '0.65 mm; Polya theta 0.5 and 15 % track-to-track gain spread. PDG argon: ~94 electrons/cm in total, i.e. '
              '~38 on average in 4 mm; our table gives a mean of 31 (the mean is set by rare large clusters, the median '
              'is not). Bottom row: measured, recorded muons only (silent ones not included).')
pic(s, FIG + 'electron_chain.png', 0.3, 1.25, w=8.4, h=4.4)
side(s, [dict(t='What the muon leaves in the gas', head=True, size=16),
         dict(t='~12 clusters in 4 mm, mostly 1-2 electrons each'),
         dict(t='Median 24 electrons; 1 muon in 6 below 15'),
         dict(t='What reaches the pad signal', head=True, size=16),
         dict(t='Nearly all on one 12 mm pad'),
         dict(t='Arriving over ~110 ns costs 3 % of the pulse height'),
         dict(t='Pillars take ~4 electrons (median), all of them for some tracks'),
         dict(t='Model 19 (8-36), measured 17 (8-38)', b=True)], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'A muon has the primaries we expect. Fe55: 225 electrons in one point; a muon: '
       '~24 electrons spread along 4 mm.')

s = new_slide('17 Electrons Against 3.6: Why Muons Are Still Lost',
              'Left: Fe55 7 Oct (410/750 V, 1 mV/fC, VMM 4-13), each channel scaled to its own photopeak = 225 e '
              '(5.9 keV / W 26 eV); muons: stand runs 268-388, largest in-time hit near the track, measured pedestal '
              'subtracted, pdo compression corrected, each pad converted with its own Fe55 peak (9 Sep map), 420 -> 430 V '
              'with 3.1 %/V. Recorded muons below the median threshold line are on channels with a lower threshold. '
              'Right: all tested muons, silent ones (no hit above threshold) counted at zero.')
pic(s, FIG + 'fe55_vs_muon.png', 0.3, 1.3, w=12.7, h=4.5)
keybox(s, 0.6, 5.95, 12.1, 0.62, '17 e is the typical muon, not every muon: the spread is wide. 1 muon in 6 gives '
       'less than 5 e, and 11 % never pass the threshold.')

s = new_slide('The Threshold in Electrons, Step by Step',
              'x_channels.csv (edge of the noise spike per channel and configuration), pedestal_direct.csv (test pulser, '
              '29 Nov), Fe55 map gainmap_150423 (9 Sep, 3 mV/fC, 420/750 V). Linearity: pdo response measured with the '
              'test pulser (0.98 / 0.94 / 0.90 at 300 / 500 / 700 ADC). 420 -> 430 V: gain slope 0.031 /V (range '
              '0.024-0.040, i.e. x1.27-1.49). Example: the det1 channel at the median, VMM 14 ch 1, REF (gain 4.5 mV/fC).')
table(s, 0.45, 1.3, 7.6, [0.4, 4.6, 2.6], [
    ['', 'Step (example channel: VMM 14, ch 1)', 'Value'],
    ['1', 'Threshold edge (noise spike edge)', '64.9 ADC'],
    ['2', 'minus the pedestal (test pulser, 29 Nov)', '- 47.4 = 17.5 ADC'],
    ['3', 'to the Fe55 gain setting: x 3 / 4.5 mV/fC', '11.7 ADC'],
    ['4', 'Fe55 photopeak of the pad - pedestal 40', '529 - 40 = 489 ADC'],
    ['5', 'x pdo linearity, x gain 420 -> 430 V (1.36)', '713 ADC = 225 e'],
    ['6', 'one electron', '713 / 225 = 3.17 ADC'],
    ['7', [('threshold = 11.7 / 3.17', {'b': True})], [('3.7 electrons', {'b': True})]],
    ['', 'same pad, median muon: 59.8 / 3.17', '19 electrons'],
], size=12, row_h=0.47, first_col_bold=False)
pic(s, FIG + 'thr_hist.png', 8.25, 1.3, w=4.7, h=3.6)
caption(s, 8.3, 4.9, 4.6, 'All det1 channels (REF): median 3.6 e', size=12)
keybox(s, 0.6, 5.85, 12.1, 0.75, 'Threshold [e] = (edge - pedestal) x 3/gain  /  [ (Fe55 peak - 40) x linearity x '
       'gain(430 V)/gain(420 V) / 225 ]', size=14)

s = new_slide('Checking the Ruler, Pad by Pad',
              '191 pads with >= 30 found muons and a valid Fe55 peak (9 Sep, 3 mV/fC, 420 V). Muon median / Fe55 '
              'peak 0.101 (IQR 0.092-0.112) at 430 vs 420 V; at equal voltage 0.068-0.079 = 15-18 e for slopes 0.024-'
              '0.040 /V; the 7 Oct chamber medians give 11-15 e. Not corrected: det1 gain change Sep -> Nov, chip and '
              'cable (~10 % each).')
pic(s, FIG + 'pad_scatter.png', 0.4, 1.3, w=5.8, h=4.6)
side(s, [dict(t='What the plot shows', head=True, size=16),
         dict(t='One dot per pad: its Fe55 peak and its typical muon, both in ADC'),
         dict(t='Pads with more gain give bigger Fe55 peaks AND bigger muons'),
         dict(t='Shuffle the pads and the trend disappears (r 0.65 -> 0.07)'),
         dict(t='What it tells us', head=True, size=16),
         dict(t='The Fe55 map converts each pad, not only the chamber average'),
         dict(t='Muon = 0.10 x Fe55 peak; the muons ran at 430 V (x1.36 gain): 0.10 x 225 / 1.36 = 17 e'),
         dict(t='The remaining scatter: muon statistics and Sep -> Nov gain changes')], x=6.6, w=6.3, h=4.6)
keybox(s, 0.6, 6.05, 12.1, 0.6, 'The muon follows the Fe55 gain map pad by pad: the electron ruler works.', size=14)

s = new_slide('What Fe55 Gives as a Calibration',
              'All numbers in electrons in this deck come from the Fe55 peak of each pad. Fe55 photons give 225 e in one '
              'point: a self-triggered run sees them ~100 % and has no reference count, so it cannot measure the muon '
              'efficiency itself. Its use is the scale.')
for i, (h, b) in enumerate([
        ('1. Signals in electrons',
         ['Muon signal / (Fe55 peak / 225) = electrons the muon is worth on its pad.',
          'Measured 17 e, expected 19 e: the muons are not short of primaries.']),
        ('2. Thresholds in electrons',
         ['Each channel\'s threshold in the same unit: 2.6-5.3 e.',
          'Shows which channels lose most, and how far a muon is from its threshold.']),
        ('3. Anchors the simulation',
         ['The model counts electrons; Fe55 fixes its scale (x0.90) without a free fit.',
          'Its predictions for more primaries, gap or gain become numbers (Parts 2-3), checked on the 7 stand settings.']),
        ('4. Compares electronics',
         ['Two read-outs with an Fe55 in the SAME configuration get thresholds in the same unit.',
          'That is the missing piece for DREAM (next slide).'])]):
    card(s, 0.6 + i * 3.08, 1.35, 2.95, 3.3, h, b, size=13)
box(s, 0.6, 4.85, 12.1, 1.15, [
    [('Does the large Fe55 charge itself say that more primaries help?  ', {'b': True, 'size': 14, 'c': NAVY}),
     ('Only that the VMM sees everything far above its threshold (Fe55 ~100 %). The efficiency is decided by the muons '
      'near the threshold, which Fe55 never produces. The calibration tells how many electrons those muons have and '
      'how many more they need: that is Part 2.', {'size': 13})]], fill=PALENAVY, align=PP_ALIGN.LEFT)
caption(s, 0.6, 6.15, 12.1, 'Better calibration, next time: one Fe55 run on the stand chamber at the REF settings, same '
        'day as a muon run; and an Fe55 rate-vs-threshold (or vs mesh) scan, which reads the threshold in electrons '
        'directly from where the photopeak and escape peak are cut, without the pdo linearity.', size=12)

s = new_slide('What Is Needed to Put DREAM in Electrons',
              'July DREAM Fe55 on det2: self-trigger configuration P2SelfTrigger.cfg on FEU 3, register 1 0x0904, pulse '
              'rise 183 ns; muon runs: CosmicTb_P2.cfg on FEU 6/7, register 1 0x081F, rise 159 ns; both 200 fC range. '
              'Muon / Fe55 there = 0.45-0.73 against 0.10 on the VMM and in the model. The figures of this deck draw a '
              '"near-zero threshold" at 2.5 % of the median muon as an illustration only.')
for i, (h, b, have) in enumerate([
        ('A. DREAM threshold in ADC, per channel',
         ['Hit-finder threshold = n sigma of each channel\'s pedestal noise.'],
         [('Have it: pedestals and noise are in the per-FEU hits_root.', {'c': GREEN, 'b': True})]),
        ('B. DREAM ADC per electron, per pad',
         ['An Fe55 run on the chamber read with the MUON configuration (CosmicTb_P2.cfg, same FEU, registers and '
          'shaping).'],
         [('Missing: the July Fe55 used another configuration and is 5-8x off.', {'c': RED, 'b': True})]),
        ('C. Or a bridge through the muons',
         ['Same chamber and pads read by DREAM and by the VMM: median muon in DREAM ADC = 17 e from the VMM scale. '
          'Assumes both shapers see the same share of the muon pulse.'],
         [('Possible with existing data, with that assumption.', {'c': NAVY, 'b': True})])]):
    card(s, 0.6 + i * 4.1, 1.35, 3.95, 3.4, h, b + [have], size=13)
keybox(s, 0.6, 5.05, 12.1, 0.62, 'DREAM threshold [e] = A / B. Until B exists, no number for DREAM in electrons.')
caption(s, 0.6, 5.85, 12.1, 'What does not depend on it: the DREAM bench efficiency is measured directly (det1 '
        '96.3 %, STD-v1), and the VMM numbers of this deck.', size=12)

# ================================================================ part 2: measured gain test
divider('2. The Measured Gain Test')

s = new_slide('Two Different Things Called "Gain"',
              'Amplitude scaling with the amplification gap: d lnG / d gap = -0.033 to -0.040 per um (Magboltz, Penning '
              'r ~ 0.4, stage 57, 150 um gap). Pulse shape: ion transit of the amplification gap ~130 ns at 430 V (stage '
              '54); drift time 118 ns for 4.4 mm (det2, stage 48/51). The mesh voltage acts like the amplification gap '
              '(avalanche gain). In this deck "gain" alone always means the avalanche gain.')
table(s, 0.45, 1.3, 12.4, [2.3, 3.6, 3.6, 2.9], [
    ['', 'Amplification gap (mesh to pads, nominal 150 um)', 'Drift gap (cathode to mesh, nominal 4 mm)',
     'Electronics gain (mV/fC)'],
    ['What changes', 'Size of the avalanche of each electron', 'Number of primary electrons of a muon',
     'Volts per unit of charge'],
    ['Amplitude', 'Up, steeply: ~3.5 % per um thinner', 'Up, about in proportion to the gap', 'Up'],
    ['Pulse shape', [('Slightly SHORTER', {'b': True}), (': ions cross a thinner gap faster', {})],
     [('LONGER and LATER', {'b': True}), (': electrons arrive over a longer time', {})], 'Unchanged'],
    ['Noise', 'Unchanged', 'Unchanged', 'Up as well'],
    ['VMM threshold in electrons', 'Lower', 'Same, but more electrons above it', 'About the same'],
    ['Name in this deck', [('avalanche gain', {'b': True})], [('primaries', {'b': True})],
     [('electronics gain', {'b': True})]],
], size=13, row_h=0.58)
keybox(s, 0.6, 5.65, 12.1, 0.62, 'Amplitude alone cannot tell them apart. The pulse shape can: thinner amplification '
       'gap = shorter pulse, thicker drift gap = longer pulse.', size=14)

s = new_slide('What Each One Does to the Pulse (DREAM)',
              'Left: det1_long5 (19-20 Jul, 415/615 V), track-matched hits on the pads of the lowest and highest quarter '
              'of the Fe55 peak (9 Sep map). Right: det2_long_repos (24-25 Nov, 430/730 V), pads of the thinnest and '
              'thickest drift-gap class of stage 49 (dry-gas mm scale). Average pulse on a 10 ns grid (60 ns samples + '
              'trigger fine time). The det1 pulse-shape test (DEFORM_det1_det5_20261208.md): shape vs gain -42 ns per '
              'e-fold, pure amplification gap -33 to -43: det1\'s gain map is the amplification gap (det2: about half; '
              'det5: none).')
pic(s, FIG + 'waveforms_two_gaps.png', 0.3, 1.2, w=8.6, h=4.75)
box(s, 9.05, 4.05, 3.95, 1.85, [[('Each curve is an AVERAGE of thousands of muon pulses ', {'b': True, 'size': 11}),
    ('(det1: 5343 and 5180 pulses; det2: 10523 and 3953). DREAM samples every 60 ns; the trigger fine time (10 ns) places '
     'each pulse in time, so the average is drawn on a 10 ns grid. Each pulse is first scaled to its own peak (big pulses '
     'do not dominate); the average is then multiplied by the median peak (top) or scaled to 1 (bottom).',
     {'size': 11})]], fill=LIGHT, align=PP_ALIGN.LEFT)
side(s, [dict(t='det1, left: amplification gap', head=True, size=15),
         dict(t='High-gain pads: x1.42 bigger'),
         dict(t='Pulse slightly shorter: peak 9 ns earlier, 5 ns narrower'),
         dict(t='= thinner amplification gap, ~15 um less than on the low-gain pads (of 150 um)'),
         dict(t='det2, right: drift gap', head=True, size=15),
         dict(t='6.4 mm pads: x1.58 bigger'),
         dict(t='Pulse longer: peak 47 ns later, 10 ns wider'),
         dict(t='= more primaries, arriving over a longer time')], x=9.05, y=1.2, w=3.95, h=2.8, size=12)
keybox(s, 0.6, 6.05, 12.1, 0.6, 'The det1 pad-to-pad gain of the next slides is the amplification gap, not the drift '
       'gap.', size=14)

s = new_slide('Pads With More Avalanche Gain Lose Fewer Muons',
              'det1 on the VMM stand, REF settings (gain 4.5 mV/fC), runs 268-388, 9336 tested muons on 194 pads. Gas gain '
              'of each pad = its Fe55 photopeak (9 Sep, 420 V, corrected to 430 V), relative to the median pad. Pads '
              'sorted into 4 groups of equal muon count. Lost = silent (no hit above threshold near the track). The same plot with '
              'the simulation on top: backup.')
pic(s, FIG + 'gain_map.png', 0.3, 1.25, w=5.6, h=4.6)
pic(s, FIG + 'silent_vs_gain.png', 6.1, 1.25, w=6.9, h=4.6)
keybox(s, 0.6, 6.0, 12.1, 0.62, 'Same chamber, same electronics, same settings: pads with ~1.7x more avalanche gain lose '
       'half as many muons (13.5 -> 6.8 %).')

s = new_slide('Is It Really the Gain?',
              'Left: the same 9336 muons sorted by the electronic threshold of their channel (edge - pedestal, ADC, '
              'gain-3 units) and by the avalanche gain of their pad. Right: inside each VMM chip, pads split at the chip\'s '
              'median gain. Error bars: binomial.')
pic(s, FIG + 'adc_vs_gain.png', 0.3, 1.25, w=7.9, h=3.6)
pic(s, FIG + 'per_chip.png', 8.35, 1.25, w=4.7, h=3.6)
side(s, [dict(t='The electronic threshold alone: no trend', head=True, size=15),
         dict(t='Channels with a higher threshold in ADC do not lose more: the threshold spread is small next to the '
                'gain spread'),
         dict(t='The avalanche gain: a clear trend, in every chip', head=True, size=15),
         dict(t='So it is not one bad chip or one region of the chamber')], x=0.5, y=4.95, w=12.3, h=1.1, size=13)
keybox(s, 0.6, 6.15, 12.1, 0.55, 'What counts is the signal compared with the threshold: more avalanche gain = more signal '
       '= fewer muons lost.', size=14)

s = new_slide('The DREAM Control: Same Pads, Lower Threshold',
              'DREAM: det1_long5 (19-20 Jul, 415/615 V), stage-59 per-track table: every M3 track >= 2 mm inside the live '
              'area, largest in-time pad amplitude within 22 mm, DREAM hit flag. Same 192 pads as the VMM stand (2 pads '
              'excluded that read nothing on the DREAM bench in July: bench channels), grouped with the same Fe55 gain '
              'boundaries. Raised threshold: one common ADC cut at 0.22 x the median found muon = the det1 VMM threshold '
              'relative to its median muon (3.65 / 16.9 e).')
pic(s, FIG + 'dream_control.png', 0.3, 1.2, w=12.7, h=4.05)
side(s, [dict(t='If the low-gain pads were simply worse pads, DREAM would lose more there too. ', b=True),
         dict(t='DREAM as recorded: almost flat (2.9 -> 1.8 %). The same DREAM muons with a VMM-level threshold: the trend '
                'appears (8.8 -> 5.1 %), and it grows steadily as the threshold is raised.')],
     x=0.5, y=5.3, w=12.3, h=0.8, size=13)
keybox(s, 0.6, 6.2, 12.1, 0.5, 'The gain effect comes from the threshold, not from the pads.', size=14)

s = new_slide('Gain or Primaries: What This Proves',
              'The Fe55 peak is always 225 primary electrons; its height changes from pad to pad only through the gas '
              'gain (amplification gap, mesh). So this test varies the gain, not the primaries.')
box(s, 0.6, 1.35, 12.1, 0.85, [[('signal on the pad  =  primary electrons  x  avalanche gain          lost if  signal < VMM '
                                  'threshold', {'b': True, 'size': 18, 'c': NAVY})]], fill=PALENAVY)
for i, (h, b) in enumerate([
        ('What we varied',
         ['The avalanche gain: pad to pad on det1, a factor ~1.7 between the lowest and the highest group.',
          'Not the primaries: every muon crosses the same 4 mm of the same gas.']),
        ('What it proves',
         ['A bigger signal against the same VMM threshold recovers muons: 13.5 -> 6.8 %.',
          'DREAM on the same pads is nearly flat: it is the threshold, not the pads.']),
        ('What it says about primaries',
         ['More primaries also make the signal bigger, so they act on the same muons.',
          'Simulation: x1.5 primaries 94.8 %, x1.5 gain 93.9 %. A direct test needs a muon run with more '
          'primaries: a thicker gap with the same pillars, or another gas.'])]):
    card(s, 0.6 + i * 4.1, 2.45, 3.95, 3.0, h, b, size=13)
caption(s, 0.6, 5.65, 12.1, 'Size: the raised-threshold DREAM data give about half the VMM spread (3.7 vs 6.7 points '
        'between the extreme groups). Likely reason: the gain map is from September, the DREAM muons from July (det1 '
        'repaired on 19 Jul) and the VMM muons from November; a gain pattern that changed blurs the grouping.', size=12)

# ================================================================ part A
divider('3. What More Primaries Would Do')

s = new_slide('Which Muons Are Small?',
              'Each dot = one simulated muon: its largest-pad signal against the distance of its track (mid-gap point) '
              'from the nearest pillar centre. det1 board: 0.8 mm pillars on a 3.0 mm triangular lattice; dead radius '
              '0.65 mm (pillar 0.4 + 0.25 mm measured on det2). Track angles of the stand (median 8 deg).')
pic(s, FIG + 'anatomy.png', 0.5, 1.25, w=12.3, h=4.6)
sim_tag(s, y=5.85)
keybox(s, 0.6, 6.15, 12.1, 0.62, 'Between pillars a muon gives 10-40 electrons: far above both thresholds. '
       'Over a pillar the pillar eats the charge: a few electrons, or none.', size=14)

s = new_slide('Where the Muons Are Lost',
              'Share of muons below threshold in bins of distance from the pillar centre. Grey band: the dead radius '
              '(0.65 mm). Right: VMM threshold only.')
pic(s, FIG + 'loss_vs_d.png', 0.4, 1.25, w=12.5, h=4.8)
sim_tag(s, y=6.0)
keybox(s, 0.6, 6.3, 12.1, 0.55, 'All losses are within ~0.7 mm of a pillar. More primaries narrow the ring; '
       'the centre stays lost. A thicker gap lowers the centre too.', size=14)

s = new_slide('The Same Thing as a Map',
              'The loss against distance of the previous slide, painted on the pillar lattice (rotational symmetry '
              'assumed). Lost % under each map = whole cell.')
pic(s, FIG + 'maps.png', 0.35, 1.3, w=12.6, h=3.4)
sim_tag(s, y=4.75)
for i, (h, b) in enumerate([('near-zero threshold', 'Only the core of each pillar: 2.1 %'),
                            ('VMM today', 'A wide ring around each pillar: 8.9 %'),
                            ('x2 primaries', 'The ring shrinks, the core stays: 3.9 %'),
                            ('6 mm gap', 'Core and ring both fade: 3.1 %'),
                            ('new board', 'Fewer, smaller pillars: 3.2 %')]):
    card(s, 0.45 + i * 2.5, 5.1, 2.35, 1.5, h, [b], size=13)

s = new_slide('Why "Steep First, Then Slow"',
              'Lost muons at the VMM threshold, split by where the track crosses: over a pillar (< 0.65 mm from its '
              'centre), on its rim (0.65-1.25 mm), between pillars (> 1.25 mm). Numbers in numbers.txt of the figure '
              'folder.')
pic(s, FIG + 'classes_primaries.png', 0.3, 1.3, w=8.3, h=4.4)
side(s, [dict(t='Three kinds of lost muons', head=True, size=16),
         dict(t=[('Between pillars ', {'b': True, 'c': RGBColor(0x25, 0x7d, 0xe0)}), ('(blue): just a few clusters', {})]),
         dict(t=[('Pillar rim ', {'b': True, 'c': RGBColor(0xf4, 0x72, 0x30)}), ('(orange): part of the charge on the pillar', {})]),
         dict(t=[('Over a pillar ', {'b': True}), ('(black): most or all of the charge on the pillar', {})]),
         dict(t='More primaries', head=True, size=16),
         dict(t='Blue and orange are gone by x1.5 (1.4 to 0.1 %)'),
         dict(t='Black shrinks slowly, 7.5 to 5.1 to 3.9 %: twice a tiny signal is still tiny, twice zero is zero')],
     h=4.6)
sim_tag(s, y=5.75)
keybox(s, 0.6, 6.1, 12.1, 0.62, 'The first 50 % more primaries bring back 3.7 points; the next 50 % only 1.3.')

s = new_slide('Why a Thicker Gap Beats More Primaries',
              'Tracks within 0.3 mm of a pillar centre: charge of the largest pad with the pillar / without it (same '
              'simulated tracks). Sideways spread of a track = gap x tan(angle) + diffusion (0.133 mm/sqrt(mm)): '
              '4 mm: 0.59 + 0.27 mm, 6 mm: 0.89 + 0.33 mm at the stand median 8.4 deg; P2 electrons (13 deg): 0.92 / '
              '1.39 mm.')
pic(s, FIG + 'footprint.png', 0.3, 1.3, w=8.0, h=4.3)
side(s, [dict(t='A tilted track spreads its electrons', head=True, size=16),
         dict(t='Sideways spread = gap x tilt + diffusion'),
         dict(t='4 mm: ~0.9 mm; 6 mm: ~1.2 mm, against a 1.3 mm dead disc'),
         dict(t='Tracks right over a pillar', head=True, size=16),
         dict(t='4 mm: 55 % keep almost nothing (< 5 % of their charge)'),
         dict(t='x1.5 primaries, 4 mm: still 52 %, same geometry'),
         dict(t='6 mm: 19 %, the charge spills past the pillar'),
         dict(t='So 6 mm (x1.5 electrons) gives 96.9 %, x1.5 primaries in 4 mm 94.8 %', b=True)], h=4.6)
sim_tag(s, y=5.75)
keybox(s, 0.6, 6.1, 12.1, 0.62, 'More primaries add charge; a thicker gap also moves it out of the pillar\'s reach.')

s = new_slide('A Gas With 10 % More Primaries',
              'Share of muons below a given signal / threshold ratio, for today, +10 % and +50 % primary clusters. '
              'Only the muons between 0.91 and 1.0 of their threshold cross it with +10 %.')
pic(s, FIG + 'near_thr.png', 0.3, 1.3, w=8.0, h=4.3)
side(s, [dict(t='What +10 % moves', head=True, size=16),
         dict(t='Only muons that were within 10 % below their threshold'),
         dict(t='That is 1.2 points: 91.1 to 92.3 %'),
         dict(t='What it costs', head=True, size=16),
         dict(t='A new gas also changes gain, drift speed, diffusion, sparks and ageing'),
         dict(t='Every chamber measured so far would need to be measured again')], h=4.4)
sim_tag(s, y=5.75)
keybox(s, 0.6, 6.1, 12.1, 0.62, 'A gas change for primaries alone is not worth it: ~1 point per 10 % more primaries.')

# ================================================================ part B
divider('4. What More Gain Would Do')

s = new_slide('More Gain = a Lower Threshold in Electrons',
              'Points: the seven stand settings of det1 (gains 3 / 4.5 / 6, thresholds R2 / R10 / R50 / REF), '
              'silent / (silent + found) on Fe55-matched pads, against the median threshold of the setting in '
              'electrons. Curves: model, thresholds of every channel scaled by 1 / gain factor.')
pic(s, FIG + 'eff_thr.png', 0.3, 1.3, w=8.3, h=4.4)
side(s, [dict(t='The threshold is set by noise', head=True, size=16),
         dict(t='In ADC it cannot go lower; the avalanche gain decides how many electrons that is'),
         dict(t='The data agree', head=True, size=16),
         dict(t='7 stand settings, 3.4-4.9 e: 90.5 down to 86 %'),
         dict(t='The model runs through them (0.5-2 points above)'),
         dict(t='Gain x1.5: 93.9 %; x2: 95.1 %', b=True),
         dict(t='Mesh is at 430 V, its maximum: this lever is not available', c=GREY)], h=4.6)
keybox(s, 0.6, 6.1, 12.1, 0.62, 'Measured and simulated agree: each electron less of threshold is worth about two points.')

s = new_slide('What Gain Brings Back, and What It Cannot',
              'Lost muons by class against the threshold in electrons (model). At a near-zero threshold 2.2 % remain, '
              'all over a pillar: tracks that give no charge.')
pic(s, FIG + 'classes_gain.png', 0.3, 1.3, w=8.3, h=4.4)
side(s, [dict(t='Like more primaries', head=True, size=16),
         dict(t='Blue and orange go first'),
         dict(t='Black falls slowly'),
         dict(t='The floor', head=True, size=16),
         dict(t='At a near-zero threshold 2.2 % are still lost: their charge all landed on a pillar'),
         dict(t='No threshold, gain or electronics can see them'),
         dict(t='Only the board (pillars) or the gap moves this floor', b=True)], h=4.6)
sim_tag(s, y=5.75)
keybox(s, 0.6, 6.1, 12.1, 0.62, 'Gain and primaries chase the same muons. The pillar floor is set by geometry.')

s = new_slide('Same Factor 1.5: Primaries Beat Gain',
              'Share of muons below a given signal / threshold ratio: today, every signal x1.5 (gain), and x1.5 '
              'primary clusters (more electrons, relatively smaller fluctuations).')
pic(s, FIG + 'same_factor.png', 0.3, 1.3, w=8.3, h=4.3)
side(s, [dict(t='Gain x1.5', head=True, size=16),
         dict(t='Every signal grows by 1.5: a 2-electron muon becomes 3'),
         dict(t='The muons with only 1-2 clusters stay small'),
         dict(t='Primaries x1.5', head=True, size=16),
         dict(t='More clusters per track: fewer muons with only 1-2'),
         dict(t='Below threshold: 6.1 % (gain) vs 5.2 % (primaries)', b=True)], h=4.4)
sim_tag(s, y=5.75)
keybox(s, 0.6, 6.1, 12.1, 0.62, 'More electrons per track also means fewer unlucky tracks; more gain does not.')

# ================================================================ summary
s = new_slide('Summary: Every Lever on One Axis',
              'Threshold part of the efficiency (model, det1 thresholds in electrons, stand angles). The stand adds '
              '~1-2 points of its own losses; the bench a ~2 % zero-signal floor. Stage 60 stays the reference for '
              'design numbers (P2 angles, both pillar-scaling rules).')
pic(s, FIG + 'levers.png', 0.3, 1.25, w=8.2, h=4.6)
side(s, [dict(t='What we learned', head=True, size=16),
         dict(t='Muons carry the expected number of primaries: ~17 e on the pad'),
         dict(t='The VMM loses the muons whose charge the pillars took'),
         dict(t='More primaries or gain: +1 to +5 points, then a floor'),
         dict(t='Pillars and drift gap move the floor', b=True),
         dict(t='Next', head=True, size=16),
         dict(t='One Fe55 + muon run on the stand chamber, same day and settings'),
         dict(t='Record the cabling of every Fe55 run')], h=4.7)
keybox(s, 0.6, 6.1, 12.1, 0.62, 'For the VMM, the board (pillars) and the drift gap are the levers, not the gas.')

# ================================================================ backup
s = new_slide('How the Electron Scale Is Made', backup=True,
              notes='fe55_analysis/fe55_muon_primaries.py, STUDY_fe55_muon_primaries_20261207.md')
table(s, 0.6, 1.35, 12.1, [3.2, 5.6, 3.3], [
    ['Step', 'How', 'Uncertainty'],
    ['Fe55 charge', '5.9 keV / 26 eV = 225 primary electrons, one point', '~3 %'],
    ['Fe55 pedestal, linearity', 'Ar escape line at 0.49 of the photopeak; 1 vs 3 mV/fC ratio 3.0-3.1', 'pedestal 35-45 ADC'],
    ['Fe55 per pad', '9 Sep, 420/750 V, 3 mV/fC; pdo compression corrected; 576 valid pads', '3 % per pad'],
    ['Muon per pad', 'stand runs 268-388, 430/730 V, measured pedestals, largest pad near the track', 'median of ~100 / pad'],
    ['420 -> 430 V', 'gain slope 0.024-0.040 per V (det1 July, det2 Fe55, det2 Nov)', 'x0.91-1.07'],
    ['Not corrected', 'det1 gain change Sep -> Nov; different VMM chips and cable on the two benches', '~10 % each'],
    ['Result', 'muon 17 e (11-18), model 18.8 e; VMM thresholds 2.6-5.3 e (DREAM: not calibrated)', ''],
], size=12, row_h=0.52)
keybox(s, 0.6, 6.0, 12.1, 0.6, 'The July DREAM Fe55 cannot be used this way: its muon/Fe55 ratio is 5-8x too high '
       '(other configuration and FEU).', size=13)

s = new_slide('The Gain Test With the Simulation on Top', backup=True,
              notes='p2_charge_mc, det1 board, stand angles. Each simulated muon is compared with the VMM threshold of a '
                    'muon of that gain group, converted to electrons with that pad\'s Fe55 peak.')
pic(s, FIG + 'silent_vs_gain_model.png', 0.4, 1.3, w=6.6, h=4.8)
side(s, [dict(t='What the simulation is', head=True, size=16),
         dict(t='A muon crossing 4 mm of gas: clusters, diffusion, pillars, avalanche, shaper (next slide)'),
         dict(t='It counts electrons, so it can be compared with the thresholds in electrons from Fe55'),
         dict(t='Why it is on this plot', head=True, size=16),
         dict(t='To check that the size of the measured trend is what a threshold effect gives, with nothing tuned to '
                'this plot'),
         dict(t='It is not needed for the measurement itself')], x=7.3, w=5.6, h=4.8)

s = new_slide('The Simulation Used Here', backup=True,
              notes='Same model as the new-board slides of the det2 deck (stage 60). Here: det1 board, stand angles, '
                    'the measured det1 thresholds in electrons, amplitudes x 0.90 so that its median equals the measured '
                    '16.9 e.')
pic(s, FIG + 'cartoon_charge_6.png', 0.4, 1.3, w=7.6, h=5.0)
side(s, [dict(t='Taken from measurements', head=True, size=16),
         dict(t='Pillar lattice 3.0 mm, dead radius 0.65 mm (det2)'),
         dict(t='Drift gap 4 mm, wet-gas diffusion'),
         dict(t='Track angles of the stand, det1 thresholds in electrons'),
         dict(t='Electron scale from Fe55 (x0.90)'),
         dict(t='Assumed', head=True, size=16),
         dict(t='3.0 primary clusters per mm (Ar/iC4H10 95/5)'),
         dict(t='Cluster-size table of argon, avalanche fluctuations')], x=8.4, w=4.5, h=5.0)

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
