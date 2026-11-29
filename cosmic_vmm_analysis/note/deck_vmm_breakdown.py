#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Weekly-meeting deck "VMM Cosmic Stand: Where the Missing Muons Go" (weekly meeting of 2 Dec 2026).

Test-by-test, pedagogical account of the det2 VMM-vs-DREAM audit (AUDIT_det2_vmm_missed_muons_20261129.md, measured
pedestals of 29 Nov) and the stage-60 outlook. Built on the IRFU template of the 18/20 Nov deck: its title slide,
section divider and "Back Up" divider are kept, every other slide is dropped, the drawing helpers are taken verbatim
from the deck's build.py.

Usage: python deck_vmm_breakdown.py BUILD_PY TEMPLATE_PPTX FIGDIR OUT_PPTX
  (python with python-pptx 1.0.x); FIGDIR from deck_vmm_breakdown_figs.py
"""
import ast
import copy
import json
import sys

from lxml import etree  # noqa: F401  (used by the helpers)
from PIL import Image   # noqa: F401  (used by the helper pic())
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE  # noqa: F401
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn  # noqa: F401
from pptx.util import Inches, Pt

BUILD, TEMPLATE, FIG, OUT = sys.argv[1:5]
FIG = FIG.rstrip('/') + '/'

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
PALEAMBER = RGBColor(0xFC, 0xF1, 0xE0)
PALEGREEN = RGBColor(0xE6, 0xF2, 0xE8)
SLATE = RGBColor(0x5B, 0x67, 0x70)
PURPLE = RGBColor(0x8E, 0x44, 0xAD)

NUM = json.load(open(FIG + 'deck_numbers.json'))
BUD = NUM['budget']

prs = Presentation(TEMPLATE)
slides = list(prs.slides)
title_slide = slides[0]
LAYOUT = [l for l in prs.slide_layouts if l.name == 'Title and Content'][0]
ref = next(s for s in slides if s.shapes.title is not None and s.shapes.title.text.startswith('Summary and Next'))
foot_xml = [copy.deepcopy(sh._element) for sh in ref.shapes
            if sh.is_placeholder and sh.placeholder_format.idx in (11, 12)]


def _find_div(label):
    return next(s for s in slides if any(sh.has_text_frame and sh.text_frame.text.strip() == label
                                         for sh in s.shapes))


div_src = _find_div('Detector Performance')
backup_div = _find_div('Back Up')
MAIN, BACKUP = [], []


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
    (BACKUP if backup else MAIN).append(s)
    return s


def divider(label_text, notes=None):
    s = prs.slides.add_slide(div_src.slide_layout)
    for ph in list(s.placeholders):
        ph._element.getparent().remove(ph._element)
    for sh in div_src.shapes:
        s.shapes._spTree.append(copy.deepcopy(sh._element))
    for sh in s.shapes:
        if sh.has_text_frame and sh.text_frame.text.strip() == 'Detector Performance':
            r = sh.text_frame.paragraphs[0].runs
            r[0].text = label_text
            for extra in r[1:]:
                extra._r.getparent().remove(extra._r)
            sh.width = Inches(11.0)
    if notes:
        s.notes_slide.notes_text_frame.text = notes
    MAIN.append(s)
    return s


def card(slide, x, y, w, h, big, head, body, color=NAVY, fill=LIGHT):
    box(slide, x, y, w, h, '', fill=fill)
    text(slide, x + 0.15, y + 0.1, w - 0.3, 0.6, [dict(t=big, bullet=False, b=True, c=color, size=26)])
    text(slide, x + 0.15, y + 0.72, w - 0.3, 0.4, [dict(t=head, bullet=False, b=True, c=DARK, size=14)])
    text(slide, x + 0.15, y + 1.08, w - 0.3, h - 1.15, [dict(t=body, bullet=False, c=DARK, size=12)])


def takeaway(slide, y, t, x=0.6, w=12.1):
    box(slide, x, y, w, 0.5, [[(t, {'b': True, 'c': RED, 'size': 15})]], fill=PALERED, align=PP_ALIGN.LEFT)


def plain_note(slide, y, t, x=0.6, w=12.1):
    text(slide, x, y, w, 0.5, [dict(t='→ ' + t, bullet=False, b=True, c=DARK, size=15)])


def steps(slide, k, n, x=10.4):
    tb = slide.shapes.add_textbox(Inches(x), Inches(1.0), Inches(2.5), Inches(0.3))
    p = tb.text_frame.paragraphs[0]; p.alignment = PP_ALIGN.RIGHT
    for j in range(1, n + 1):
        r = p.add_run(); r.text = f' {j} '
        r.font.name = FONT; r.font.size = Pt(13)
        r.font.bold = (j == k); r.font.color.rgb = RED if j == k else RGBColor(0xBF, 0xBF, 0xBF)


# ------------------------------------------------------------------ title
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
    if old.startswith('P2 Micromegas'):
        settext('VMM Cosmic Stand: Where the Missing Muons Go')
    elif 'November 2026' in old:
        settext('Wednesday, 2 December 2026')
title_slide.notes_slide.notes_text_frame.text = (
    'Update after the DREAM bench studies of det2 (24-27 Nov) and the VMM audit (28-29 Nov). One chamber, two read-outs: '
    'we use DREAM to explain, test by test, every muon the VMM stand misses. Write-up: '
    'cosmic_vmm_analysis/AUDIT_det2_vmm_missed_muons_20261129.md; CERN page "det2 with VMM and with DREAM".')

# ------------------------------------------------------------------ 2. where we left it
s = new_slide('Where We Left It on 20 November',
              'det2 = P2_2 = P2_MID on the stand (19-22 Nov). Efficiency here = muons expected on a live pad for which '
              'det2 records any hit 140-310 ns after the scintillators (1 - silent). REF + gain 3 + gain 6 configurations, '
              '49,482 tagged muons; gain 9 left out. DREAM: det2_long_repos 25 Nov, 430/730 V, connectors 3-5, any hit '
              'anywhere in the event, same angle mix as the stand.')
stat(s, 0.6, 1.45, 3.7, '86.2 %', 'det2 on the VMM stand:\nmuons that leave a hit', color=DARK)
stat(s, 4.6, 1.45, 3.7, '95.9 %', 'the same chamber on the DREAM\nbench, same pads, same voltages', color=DARK)
stat(s, 8.6, 1.45, 4.2, '13.8 %', 'of the muons leave no hit at all\non the VMM stand ("silent")', color=DARK)
text(s, 0.6, 3.25, 12.1, 2.6, [
    dict(t='What we knew on 20 November', head=True, size=16),
    dict(t='The VMM settings (gain 3 → 9 mV/fC, noise rate 2 → 50 Hz per channel) move the efficiency by a few points at most'),
    dict(t='Read-out losses, dead time and sparks together: 0.55 points'),
    dict(t='Part of the silent muons is a threshold tail, but 8–10 points looked like "no signal at all" and were not explained'),
    dict(t='The question for today', head=True, size=16),
    dict(t=[('Is the VMM itself losing muons, or can every missing muon be explained by the chamber and the threshold?',
             {'b': True})]),
], size=15, space=5)
plain_note(s, 6.1, 'Method: take the same chamber, read it with DREAM, and explain the VMM losses one test at a time')

# ------------------------------------------------------------------ 3. the idea
s = new_slide('The Idea: One Chamber, Two Read-outs',
              'det2 sat at P2_MID on the VMM stand until 23 Nov (weekend runs 268-388, 19-22 Nov, plus the 3-5 Nov '
              'threshold scan). It went to the DREAM bench on 24 Nov: alignment and drift/HV scans 24 Nov, long run 25 Nov, '
              'both at 430/730 V like the stand. Pulse heights of the two electronics are compared in units of the LOCAL '
              'median muon signal (median of the found DREAM muons within 14 mm of the pad), because the gain of det2 '
              'varies by 33 % rms over connectors 3-5. The DREAM spectrum is re-weighted to the stand track angles.')
outline(s, 0.6, 1.45, 5.4, 2.55, [
    [('VMM cosmic stand', {'b': True, 'size': 18})],
    [('det2 at P2_MID, 19–22 Nov', {'size': 14})],
    [('49,482 muons tagged by the two other chambers', {'size': 14})],
    [('one threshold per channel, set just above its noise', {'size': 14})],
    [('→ we only know: hit or no hit', {'size': 14, 'b': True})]])
arrow(s, 6.15, 2.72, 7.1, 2.72, color=DARK, width=2.5)
text(s, 6.0, 2.05, 1.3, 0.5, [dict(t='23 Nov', bullet=False, size=12, c=GREY)], align=PP_ALIGN.CENTER)
outline(s, 7.3, 1.45, 5.4, 2.55, [
    [('DREAM cosmic bench', {'b': True, 'size': 18})],
    [('det2, 24–25 Nov, same voltages 430 / 730 V', {'size': 14})],
    [('13,711 tracks on the same connectors 3–5', {'size': 14})],
    [('records every pad down to 2.5 % of the typical signal', {'size': 14})],
    [('→ we see the full signal of every muon', {'size': 14, 'b': True})]])
text(s, 0.6, 4.3, 12.1, 1.7, [
    dict(t='The trick', head=True, size=16),
    dict(t='DREAM tells us how big the signal of each muon is, and where it crossed the chamber'),
    dict(t='Cut the DREAM signals at the VMM threshold → the losses the VMM should have, if it adds nothing of its own'),
    dict(t='Signals are compared as a fraction of the typical (median) muon signal of each pad: the gain changes across det2'),
], size=15, space=5)
plain_note(s, 6.1, 'Whatever the VMM loses beyond this prediction is a loss of the VMM system itself')

# ------------------------------------------------------------------ 4. test 1: the spectrum
s = new_slide('Test 1: The Signal of det2, Seen by DREAM',
              'DREAM long run of det2 (25 Nov, 430/730 V), tracks >= 2 mm inside the live area on connectors 3-5, '
              're-weighted to the stand track angles. Signal = largest pad anywhere in the event, divided by the median '
              'muon signal of the chamber (1142 ADC). "No signal" = no DREAM hit anywhere (below 28 ADC = 2.5 % of the median, '
              'the DREAM 5 sigma rule). VMM threshold 0.140 of the median (pedestals measured 29 Nov).')
pic(s, FIG + 'f01_spectrum.png', 0.4, 1.3, w=8.1, name='Fig spectrum')
text(s, 8.7, 1.3, 4.2, 4.6, [
    dict(t='How to read it', head=True, size=16),
    dict(t='Each muon: how big its signal is, compared with a typical muon (1 = typical)'),
    dict(t=[('Grey: ', {'b': True, 'c': SLATE}), ('no signal at all, DREAM misses them too: ~4 %', {})]),
    dict(t=[('Orange: ', {'b': True, 'c': RGBColor(0xB9, 0x78, 0x1A)}),
            ('small signals between the two thresholds: DREAM keeps them, the VMM does not: ~6 %', {})]),
    dict(t=[('Blue: ', {'b': True, 'c': NAVY}), ('recorded by both', {})]),
    dict(t='Signals vary a lot from muon to muon (Landau): a few % are far below the typical one', c=GREY),
], size=14, space=6)
takeaway(s, 6.15, 'Most of the VMM loss is already visible in DREAM: it is the low end of the chamber\'s own signal')

# ------------------------------------------------------------------ 5. test 2: the threshold
s = new_slide('Test 2: How High Is the VMM Threshold, Really?',
              'Pedestal run 29 Nov (pulser on every third channel, neighbours read out at the pulse time, two pulse '
              'amplitudes, intercept = pedestal of each channel; VMM 8-13 = the chips that read det2). Threshold edge of '
              'every channel from its own noise spike. Threshold / median recorded muon = 0.140 (0.131-0.150 for +-1.5 ADC '
              'of pedestal). Curve: DREAM data of det2 cut at one chamber-wide threshold, stand angle mix. With each '
              'channel\'s own threshold and the local gain of its pad the prediction is 10.3 % (4.1 + 6.2): channels on '
              'low-gain pads sit relatively higher.')
pic(s, FIG + 'f02_loss_vs_threshold.png', 0.4, 1.3, w=6.9, name='Fig loss vs threshold')
text(s, 7.5, 1.3, 5.4, 4.7, [
    dict(t='Measured on 29 Nov', head=True, size=16),
    dict(t='Test pulser on the stand: the zero level (pedestal) of every VMM channel that read det2'),
    dict(t=[('VMM threshold = ', {}), ('14 % of the typical muon signal', {'b': True}), (' (13–15 %)', {})]),
    dict(t='DREAM records down to 2.5 %'),
    dict(t='Earlier we had to assume the pedestal: 11 % (20 Nov) or 17 % (28 Nov)'),
    dict(t='What the curve says', head=True, size=16),
    dict(t='Every +0.01 of threshold costs ~0.5 point of efficiency'),
    dict(t='Cut at 14 %, DREAM would lose 9–10 % of the muons instead of ~4 %'),
    dict(t='The thresholds already sit on the noise; a higher VMM gain does not help (20 Nov)', c=GREY),
], size=14, space=5)
takeaway(s, 6.15, 'The threshold alone explains 6 of the 13.8 points')

# ------------------------------------------------------------------ 5b. every setting on the curve
HP = NUM['hist_points']
KP = NUM['kscan_pooled']
s = new_slide('Every Setting We Tried, on the Same Curve',
              'Curve: for every stand muon (REF, bad channels excluded) the DREAM probability that its signal is below the '
              'threshold of its channel, all thresholds shifted together; x = median threshold / median recorded muon '
              'signal (REF = 0.140 with the pedestals measured on 29 Nov). Grey diamonds: global scan 3-5 Nov (runs '
              '181-230), thresholds = REF shifted by (K + 12) x 0.8 mV (no trims then: indicative), clean pads (no masked, dead or '
              'blind pad within the probe radius); K = -4 ... -12 pooled (open diamond, horizontal bar = range of thresholds): '
              'flat below the noise onset, while live P2_MID pads drop from 372 (K 0) to 358 (K -4) ... 308 (K -12) and 279 (K -16) '
              '(wk2/summary.txt result 5; K -14 and -16 have < 150 muons and are left out). '
              'REF: 4 masked MID channels. Teal / '
              'amber: weekend configurations 19-22 Nov, silent share with the six bad channels excluded, x from the median '
              'threshold of each configuration relative to REF. Points sit 1-3 points above the curve: chain, time window '
              'and the unattributed 1.6.')
pic(s, FIG + 'f13_history.png', 0.4, 1.3, w=7.9, name='Fig history')
text(s, 8.5, 1.3, 4.4, 4.7, [
    dict(t='How to read it', head=True, size=16),
    dict(t='Same curve as before, with every VMM setting of the campaign at its real threshold'),
    dict(t='What the campaign did', head=True, size=16),
    dict(t=f'3–5 Nov, one threshold per chip: {HP["K0"][1]:.1f} % silent at the noise onset'),
    dict(t=f'Lower global thresholds: {KP["silent"]:.1f} % on the pads still live, but the noisiest channels must be '
           f'masked: {KP["masked"][0]}–{KP["masked"][1]} of 384 pads off'),
    dict(t=f'13 Nov, one threshold per channel: the same low threshold (14 % of the signal) with only 4 pads masked: '
           f'{HP["REF"][1]:.1f} % silent'),
    dict(t='19–22 Nov: gain 3 / 6 and more noise stay at 12–15 %; gain 9 raises the threshold: 22–23 %'),
], size=14, space=5)
takeaway(s, 6.15, 'Per-channel thresholds reach the noise limit (~14 % of the signal) without switching pads off')

# ------------------------------------------------------------------ 6. test 3: pillar shadow
c0, c1, c2 = NUM['cell_0_0.5'], NUM['cell_0.5_1.0'], NUM['cell_1.0_99']
s = new_slide('Test 3: Small Signals Near the Pillars',
              'All 40,625 DREAM tracks of the long run (all connectors) folded into one cell of the MEASURED small-pillar '
              'lattice (3.0 mm triangular, stage 41; not the 4 mm of the drawing) and drawn back on a 9 x 7 mm window. '
              'Dashed circles: drawn pillar diameter 0.8 mm. Lost = largest pad within 22 mm below the threshold. '
              f'Area shares and losses: < 0.5 mm from a pillar {c0["area"]:.0f} % of the area, {c0["dream"]:.0f} % / '
              f'{c0["vmm"]:.0f} %; 0.5-1 mm {c1["area"]:.0f} %, {c1["dream"]:.1f} / {c1["vmm"]:.1f} %; > 1 mm {c2["area"]:.0f} %, '
              f'{c2["dream"]:.1f} / {c2["vmm"]:.1f} % (DREAM / VMM threshold). Median signal {c0["median"]:.0f} / '
              f'{c1["median"]:.0f} / {c2["median"]:.0f} ADC.')
pic(s, FIG + 'f03_pillar_cell.png', 0.4, 1.3, w=8.4, name='Fig pillar cell')
text(s, 8.95, 1.3, 3.95, 4.7, [
    dict(t='How to read it', head=True, size=16),
    dict(t='Every DREAM muon placed where it crossed, inside the 3 mm pattern of the small pillars (circles)'),
    dict(t='Dark = many muons lost'),
    dict(t='What it shows', head=True, size=16),
    dict(t=f'On a pillar: {c0["dream"]:.0f} % lost by DREAM, {c0["vmm"]:.0f} % at the VMM threshold'),
    dict(t=f'In a ring out to 1 mm (30 % of the area) the signal is weaker: {c1["dream"]:.1f} → {c1["vmm"]:.0f} %'),
    dict(t=f'Far from pillars: {c2["dream"]:.1f} → {c2["vmm"]:.1f} %'),
], size=14, space=5)
takeaway(s, 6.15, 'At the VMM threshold the pillar shadow is twice as wide: about half of the 6 threshold points')

# ------------------------------------------------------------------ 7. test 4: gap and gain
s = new_slide('Test 4: Far from the Pillars: Drift Gap and Gain',
              'Maps: connectors 3-5 (the stand\'s read-out area). Drift gap per pad from stage 49 (pad-pair drift time, '
              'x 1.11 to the wet-gas scale; ratios between zones are solid, the absolute mm are +-7 %); gain per pad = '
              'exp(lnG) of stage 49 (amplitude corrected for primary charge and collection). Bars: DREAM tracks more than '
              '1 mm from any small pillar on connectors 3-5, fraction below the VMM threshold (0.14 of the chamber '
              'median), split by the gap and gain of the pad under the track (gain terciles).')
pic(s, FIG + 'f04_gap_gain_maps.png', 0.5, 1.25, w=7.6, name='Fig gap gain maps')
pic(s, FIG + 'f05_tail_bars.png', 0.7, 3.85, h=2.2, name='Fig tail bars')
text(s, 8.95, 1.3, 3.95, 4.7, [
    dict(t='What it shows', head=True, size=16),
    dict(t='Far from the pillars, a few % of the muons still give a small signal: few primary electrons'),
    dict(t='Thin drift gap → fewer electrons → more small signals (8 % against 3–5 %)'),
    dict(t='Low gain → the same electrons give a smaller pulse (7 % against 3 %)'),
    dict(t='det2: gap 3.3–5 mm, gain ±33 % over the stand\'s area', c=GREY),
    dict(t='Bars: muons more than 1 mm from any pillar, share below the VMM threshold', c=GREY),
], size=14, space=5)
takeaway(s, 6.15, 'The other half of the threshold loss: a thin gap and low gain push signals under the VMM threshold')

# ------------------------------------------------------------------ 8. test 5: threshold scan
s = new_slide('Test 5: Threshold Scan, Predicted by DREAM',
              'Global threshold scan 3-5 Nov (runs 181-230, K = -12 ... +64 DAC; thresholds = REF thresholds shifted by '
              '(K + 12) x 0.8 mV), pads without masked, dead or blind neighbours. Prediction: for every stand muon, the '
              'DREAM probability that its signal is below the threshold of its predicted channel at that setting, in its '
              'angle class. Points at +29 and +42 mV scatter by 4-6 points (single 3-4 h runs).')
pic(s, FIG + 'f07_kscan.png', 0.4, 1.3, w=7.2, name='Fig kscan')
text(s, 7.8, 1.3, 5.1, 4.7, [
    dict(t='The test', head=True, size=16),
    dict(t='Early November we raised the VMM thresholds step by step, up to +60 mV'),
    dict(t='For each step: cut the DREAM signals of det2 at the same thresholds → predicted loss (orange)'),
    dict(t='Result', head=True, size=16),
    dict(t='The stand follows the prediction from 11 % to 39 % silent'),
    dict(t='No free parameter: only the measured thresholds and the DREAM data'),
], size=14, space=6)
takeaway(s, 6.15, 'The VMM loses muons exactly like a threshold on the chamber\'s own signal')

# ------------------------------------------------------------------ 9. test 6: pad maps
s = new_slide('Test 6: The Same Picture, Pad by Pad',
              f'Pads with >= 30 stand muons ({NUM["pads_n"]} pads), gain 3 / 4.5 / 6 configurations. Left: silent share '
              'on the stand; right: DREAM prediction at the measured threshold of each channel. Red outline: VMM 10 '
              'channels 29, 43, 59, 60, 62 and VMM 11 channel 48 (40-62 % silent, predicted 8-15 %); DREAM sees these '
              'pads normally; 10:29/43/60/62 are bad again with det5 on the same hybrid (read-out side). White outline: '
              'other pads > 3 sigma above the prediction: 9:56 on a big pillar, 9:17 and 9:49 shorted in pairs, 9:27 '
              '"dead-noisy" on the bench, 11:60, 13:44. Together 12 pads = 1.1 points (0.9 the six VMM channels).')
pic(s, FIG + 'f06_pad_maps.png', 0.4, 1.3, w=8.6, name='Fig pad maps')
text(s, 9.15, 1.3, 3.75, 4.7, [
    dict(t='What it shows', head=True, size=16),
    dict(t='Same level and same large-scale pattern on both maps'),
    dict(t=[('Red: ', {'b': True, 'c': RED}), ('6 VMM channels lose half of their muons; DREAM sees these pads '
                                             'normally, and 4 of them fail again with det5', {})]),
    dict(t=[('→ read-out side (chip 10 or its card): 0.9 point', {'b': True})]),
    dict(t=[('White: ', {'b': True}), ('6 chamber pads (big pillar, shorted pairs): 0.2 point', {})]),
], size=14, space=6)
takeaway(s, 6.15, 'Apart from 12 pads, the VMM loses muons where DREAM says the chamber is weak')

# ------------------------------------------------------------------ 10. test 7: angle
s = new_slide('Test 7: Why the VMM Loss Looks Flat in Angle',
              'Stand muons (gain <= 6, bad channels excluded) by track angle (tan theta bins 0.05 wide, mid-points). '
              'Grey: DREAM misses them too (largest pad anywhere < 28 ADC). Orange: DREAM data cut at the measured VMM '
              'threshold of the predicted channel. On 20-22 Nov we argued "silent is flat in angle, so it is not a '
              'geometric hole": that holds at DREAM\'s threshold, not at the VMM\'s.')
pic(s, FIG + 'f08_angle.png', 0.4, 1.3, w=7.2, name='Fig angle')
text(s, 7.8, 1.3, 5.1, 4.7, [
    dict(t='What it shows', head=True, size=16),
    dict(t='DREAM at its own threshold: inclined muons are lost 4× less (they cross the pillar shadow only partly)'),
    dict(t='At the VMM threshold the loss hardly falls: the weak ring around the pillars is hit at any angle'),
    dict(t='The stand follows the orange curve, ~2 points above it at every angle'),
    dict(t='P2 electrons hit the wheels at 8–18° (median 13°)', c=GREY),
], size=14, space=6)
takeaway(s, 6.15, 'Correction to 20 Nov: "flat in angle" does not exclude the pillars at the VMM threshold')

# ------------------------------------------------------------------ 11. test 8: the chain, one test per slide
ELEC = 'Test 8: The Electronics Chain, Step by Step'


def elec_slide(k, notes, fig, head, question, how, result, take, figw=7.4):
    s_ = new_slide(ELEC, notes)
    steps(s_, k, 6)
    pic(s_, FIG + fig, 0.4, 1.45, w=figw, h=4.5, name='Fig ' + fig)
    text(s_, figw + 0.6, 1.3, 12.9 - figw - 0.6, 4.75, [
        dict(t=f'{k}. {head}', head=True, size=17),
        dict(t='The question', head=True, size=14, c=DARK),
        dict(t=question),
        dict(t='How we test it', head=True, size=14, c=DARK),
        dict(t=how),
        dict(t='Result', head=True, size=14, c=DARK),
        dict(t=result, b=True),
    ], size=14, space=5)
    takeaway(s_, 6.15, take)
    return s_


elec_slide(1, 'gain <= 6 configurations, bad channels excluded. Time since the previous hit of the predicted channel (any '
           'hit, from the stand data stream). Muons with the chip hit < 1 us or the channel < 10 us before: 0.5 % of the '
           'muons, 36 % silent against 12.8 % -> 0.12 point.',
           'e1_deadtime.png', 'Dead time',
           'After a hit, a VMM channel needs a short time to be ready again. Does a muon arriving just after another hit get lost?',
           'Sort the muons by the time since their channel last fired, and count the silent ones in each group.',
           'Within 10 µs of a previous hit 2 muons in 3 are lost, but only 0.2 % of the muons arrive that soon (0.5 % with the chip within 1 µs): 0.12 point.',
           'Dead time is real but rare: 0.12 point')
elec_slide(2, 'Scintillator logic channels on VMM 0: 0:40 = coincidence of 0:41, 0:44, 0:45 (constant height, '
           'asynchronous to the VMM clock). Whenever 0:40 is recorded, each single is missing in 0.11 % (387,133 '
           'coincidences, 121 runs, 98 h). Test pulses on one channel per chip (19 Nov) gave 0.15 %.',
           'e2_scint.png', 'Hits lost in the read-out',
           'Can a hit be lost between the chip and the disk (buffers, links, the DAQ)?',
           'The scintillator pulses also enter the VMM: three single paddles and their coincidence. Every time the '
           'coincidence is recorded, the three singles must be there too.',
           'A single is missing 0.11 % of the time (387,000 coincidences): 0.11 point.',
           'The read-out chain loses about 1 hit in 1000', figw=8.1)
elec_slide(3, 'Found muons: in-time hit within 14.4 mm. Silent muons: no hit 140-310 ns after the scintillators; share '
           'with a hit near the prediction 1 us before / after the window, against the same share for the other muons '
           '(chance level). Excess x 13 % silent = 0.5 point.',
           'e3_window.png', 'Hits outside the time window', 
           'A hit counts only 140–310 ns after the scintillators. Does the chamber sometimes fire, but too early or too late?',
           'Left: when the found muons fire. Right: how many silent muons have a hit near the track just before or just '
           'after the window, compared with chance.',
           'A few more than chance, mostly late: 0.5 point.',
           'The time window costs 0.5 point; a wider window would recover part of it', figw=8.1)
elec_slide(4, 'Hits of pads within 14.4 mm of the prediction, -3.2 ... +3.2 ms around each of the 6,841 silent muons '
           '(58 runs), folded on the 92.16 us read-out frame. Within +-1 us of a frame multiple: 186 hits for 165 '
           'expected (+21 +- 13, 0.3 % of the silent muons) -> < 0.05 point.',
           'e4_wrongtime.png', 'Hits with a wrong time stamp',
           'Could the hit be recorded, but with a wrong time (for example one read-out frame off), so it falls outside the window?',
           'Look up to 3 ms around every silent muon for hits near the track, and fold their times on the 92 µs '
           'read-out frame. Wrong time stamps would pile up at the frame edges (red).',
           'No pile-up: 186 hits where 165 are expected by chance. Less than 0.05 point.',
           'Hits are not recorded at the wrong time')
elec_slide(5, 'iseg NHR log every 5 s (P2_MID only chamber on that supply), mesh 430.00 V median; events = current step '
           '+0.1 uA or 1 V, 9 per hour. Muons within 10 s after or 5 s before an event (3.4 % of the muons): 12.9 % silent, '
           'as the rest.',
           'e5_hv.png', 'High-voltage events',
           'The mesh current shows spikes (about 9 per hour). Is the chamber blind for a while around them?',
           'Compare the muons that arrive within 10 s of a spike with all the others.',
           'Exactly the same silent share (12.9 %): 0.0 point.',
           'High-voltage spikes do not cost muons', figw=8.1)
elec_slide(6, 'Silent share against the phase of the muon within the 92.16 us BCID frame, 16 bins. P2_MID flat (chi2/ndf '
           '1.3). P2_IN not flat (chi2/ndf 6.2), carried by chip 6 (and 5, 7): side finding, backup.',
           'e6_phase.png', 'Read-out frame phase',
           'The VMM reads out in frames of 92 µs. Is a muon lost more often at some moment of the frame?',
           'Sort the muons by their time within the frame and count the silent ones.',
           'Flat for det2. The test does see a problem when there is one: det3 (P2_IN) varies with the phase.',
           'det2 does not depend on the read-out phase')

# ------------------------------------------------------------------ 11. test 8: the chain
s = new_slide('Test 8: The Electronics Chain, All Together',
              'Dead time: muons with the chip hit < 1 us or the channel < 10 us before (0.5 % of the muons, 36 % silent). '
              'Read-out chain: scintillator logic pulses on VMM 0 (constant height, random clock phase): when the 3-fold '
              'coincidence 0:40 is recorded, each single-paddle pulse is missing in 0.11 % (387k coincidences, 121 runs). '
              'Wrong time: pads near the prediction within +-3.2 ms, folded on the 92.16 us frame: 186 hits for 165 '
              'expected. HV: iseg 5 s log, muons within 10 s after / 5 s before a current spike: 12.9 % silent as the rest. '
              'Time window: hits near the prediction but outside 140-310 ns. BCID frame phase: P2_MID flat (chi2/ndf 1.3).')
W_, H_, G_ = 3.85, 2.05, 0.3
cards = [('0.12', 'Dead time', 'muon right after another hit on the same channel or chip', NAVY),
         ('0.11', 'Hit lost in the read-out', 'test with the scintillator pulses, which arrive at random clock phase', NAVY),
         ('0.5', 'Hit outside the time window', 'the chamber fired, but early or late', NAVY),
         ('< 0.05', 'Hit with a wrong time stamp', 'searched over ±3 ms around every silent muon', SLATE),
         ('0.0', 'High-voltage events', 'muons just before or after a current spike lose the same', SLATE),
         ('flat', 'Read-out phase', 'silent share the same at every phase of the read-out frame', SLATE)]
for i, (big, head, body, c) in enumerate(cards):
    x = 0.6 + (i % 3) * (W_ + G_)
    y = 1.35 + (i // 3) * (H_ + G_)
    card(s, x, y, W_, H_, big if big == 'flat' else big + ' point', head, body, color=c)
takeaway(s, 6.15, 'All together 0.7 point: the chain itself is not where the muons go')

# ------------------------------------------------------------------ 12. test 9: det5
s = new_slide('Test 9: Another Chamber at the Same Place: det5',
              'det5 at P2_MID 23-24 Nov (runs 391-406, 12,430 muons), read by the same VMM 8-13 with the measured '
              'pedestals; its DREAM spectrum from det5_long1 (9 Sep; thick gap 6-6.75 mm, CERN pillars, 2 % DREAM loss). '
              'Its stand signal is half of det2\'s in VMM units, so the same thresholds sit at 0.32 of its median. '
              'Connectors 3-4: 38 pads more than 4 sigma above the prediction carry 5 points (contacts on det5\'s connector '
              'card: the loss stayed with det5 in the read-out swap of 24 Nov).')
pic(s, FIG + 'f09_det5.png', 0.4, 1.3, w=6.7, name='Fig det5')
text(s, 7.4, 1.3, 5.5, 4.7, [
    dict(t='The control', head=True, size=16),
    dict(t='Same position, same VMM chips, a chamber with a different signal spectrum'),
    dict(t='Result', head=True, size=16),
    dict(t='Connector 5: 2.6 ± 0.6 points above the prediction, like det2'),
    dict(t='Connectors 3–4: 11 points above: 38 pads with bad contacts on det5\'s own connector card (they moved '
           'with det5 in the read-out swap)'),
    dict(t='Without those pads det5 follows its own DREAM spectrum', c=GREY),
], size=14, space=6)
takeaway(s, 6.15, 'The prediction works for a second chamber; both leave ~2 points at P2_MID')

# ------------------------------------------------------------------ 13. the breakdown
s = new_slide('The Breakdown: From 100 % to 86.2 %',
              'det2 at P2_MID, REF + gain 3 + gain 6 configurations, 49,482 muons, 13.8 % silent. Budget with the '
              'pedestals measured on 29 Nov (det2_audit_breakdown.py, breakdown/summary.txt). The chamber term in the '
              'bench angle mix: small pillars 1.9, big pillars 0.45, zero-signal floor 1.2, hit only far from the track '
              '0.8. The threshold term splits roughly into the pillar soft edge (~half) and the low tail far from '
              'pillars (~half), from the stage-59 anatomy.')
pic(s, FIG + 'f10_waterfall.png', 0.5, 1.25, w=8.6, name='Fig waterfall')
text(s, 9.3, 1.3, 3.6, 4.8, [
    dict(t='The chamber', head=True, size=16),
    dict(t='4.1 + 6.2 = 10.3 points: the signal of det2 read at the VMM threshold'),
    dict(t='Electronics', head=True, size=16),
    dict(t='6 bad channels 0.9, chain + timing 0.7'),
    dict(t='Not attributed', head=True, size=16),
    dict(t='1.6 points (1.1–2.1), see next slides'),
], size=14, space=5)
takeaway(s, 6.15, 'Three quarters of the loss is det2\'s own signal; the VMM adds its threshold and a few bad channels')

# ------------------------------------------------------------------ 14. the table
s = new_slide('What Each Part Is, and How We Know',
              'Points = percent of the tested muons of det2 on the stand. Ranges: threshold term for the pedestal '
              '+-1.5 ADC; not attributed 1.1-2.1 for the same range. With the 24 Nov DREAM spectrum as reference instead '
              'of 25 Nov, the not-attributed part would be ~4 points (det2 itself changed between the two days).')
rows = [['part', 'points', 'what it is', 'how we know'],
        ['chamber', '4.1', 'muons with no signal: small and big pillars, a no-signal floor', 'DREAM misses them too'],
        ['VMM threshold', '6.2', 'small signals between 2.5 % and 14 % of the typical signal: pillar edges, thin '
         'gap, low gain', 'DREAM spectrum cut at the measured thresholds; threshold scan'],
        ['12 pads', '1.1', '6 VMM channels on chip 10 / 11 (0.9) and 6 chamber pads (0.2)', 'pad map; the same '
         'channels fail with det5'],
        ['chain and timing', '0.7', 'dead time 0.12, read-out 0.11, early / late hits 0.5', 'scintillator pulses, '
         'time stamps, HV log'],
        ['not attributed', '1.6', 'uniform: same at every angle, chip and pad', 'what remains (1.1–2.1)'],
        [[('total silent', {'b': True})], [('13.8', {'b': True})], '', '']]
plain_table(s, 0.6, 1.4, [2.1, 1.0, 5.2, 3.8], rows, size=13, row_h=0.62)
takeaway(s, 6.15, 'Every term is measured on the stand or with the same chamber on DREAM, none is fitted')

# ------------------------------------------------------------------ 15. the leftover
s = new_slide('The 1.6 Points Left Over',
              'det2: not attributed 1.6 (1.1-2.1 for the pedestal range). det5 connector 5: silent - predicted = '
              '+2.6 +- 0.6. det2 on the DREAM bench: at identical voltages the 25 Nov run loses ~2-2.5 points more at the '
              'VMM threshold than the 24 Nov alignment run (median signal 11 % lower). P2_MID is the only chamber on the '
              'iseg NHR supply.')
pic(s, FIG + 'f11_leftover.png', 0.4, 1.3, w=6.8, name='Fig leftover')
text(s, 7.5, 1.3, 5.4, 4.7, [
    dict(t='What we know about it', head=True, size=16),
    dict(t='The same at every angle, on every chip and pad: no single cause stands out'),
    dict(t='det5 at the same position leaves 2.6 points too'),
    dict(t='det2 itself changed by 2–2.5 points between two days on the DREAM bench at the same voltages'),
    dict(t='So it is not a measured loss of the VMM', b=True),
    dict(t='What would decide', head=True, size=16),
    dict(t='Next DREAM run of det2 with a hygrometer: which day is the usual state'),
    dict(t='Swap the HV channels of P2_MID and P2_OUT, with a chamber of known DREAM spectrum at P2_MID'),
], size=14, space=5)
takeaway(s, 6.15, 'The leftover is smaller than det2\'s own day-to-day change: no evidence of a VMM loss of its own')

# ------------------------------------------------------------------ 16. outlook
s = new_slide('What This Means for the VMM Efficiency',
              'Stage 60 (60_vmm_design_study.py, STUDY_vmm_efficiency_outlook_20261129.md): model of the det2 charge '
              'spectrum fitted on the DREAM data, scored with the stand thresholds (measured pedestals) and the stand angle '
              'mix; ranges = two model variants x two pillar-scaling rules. Constraints: mesh 430 V is the maximum, '
              'thresholds at the noise baseline, small pillars >= 0.5 mm drawn, pitch <= 4.11 mm (the mesh detached on '
              'the 4.91 and 5.93 mm zones of the V3B test mask). P2 electrons (8-18 deg): 87.5 / 88.7 / 93.1-93.9 / '
              '94.5-94.7 %. Time resolution 22 -> 30 ns for the 6 mm gap.')
pic(s, FIG + 'f12_roadmap.png', 0.4, 1.3, w=7.9, name='Fig roadmap')
text(s, 8.55, 1.3, 4.35, 4.7, [
    dict(t='What is fixed', head=True, size=16),
    dict(t='VMM thresholds are at the noise; more VMM gain does not help'),
    dict(t='Mesh voltage: 430 V is the maximum'),
    dict(t='What can still move', head=True, size=16),
    dict(t='Read-out fixes: +1.3 points'),
    dict(t='Small pillars 0.5 mm on a 4.11 mm pitch: +5–6 points'),
    dict(t='Drift gap 6 mm: +1–1.5 points, time resolution 22 → 30 ns', c=DARK),
], size=14, space=5)
takeaway(s, 6.15, 'The VMM is not the main limit: the next gains are in the board (pillars) and the drift gap')

# ------------------------------------------------------------------ 17. summary
s = new_slide('Summary and Next Steps',
              'All numbers: det2 at P2_MID, 430/730 V, gain <= 6 configurations, pedestals measured 29 Nov; DREAM long run '
              '25 Nov. Audit: cosmic_vmm_analysis/AUDIT_det2_vmm_missed_muons_20261129.md; outlook: '
              'cosmic_bench_analysis/STUDY_vmm_efficiency_outlook_20261129.md.')
text(s, 0.6, 1.3, 7.2, 5.3, [
    dict(t='What we understand now', head=True, size=16),
    dict(t='Same chamber, two read-outs: DREAM explains 10.3 of the 13.8 silent points of det2 on the VMM stand'),
    dict(t='4.1 points are the chamber (DREAM misses them too); 6.2 are the VMM threshold at 14 % of the typical signal'),
    dict(t='The small signals come from the pillar edges (3 mm lattice) and from thin-gap / low-gain zones'),
    dict(t='The VMM adds 6 bad channels (0.9) and 0.7 point of dead time, read-out and timing'),
    dict(t='1.6 points are not attributed: smaller than the chamber\'s own day-to-day change'),
    dict(t='"Flat in angle, so not pillars" was wrong at the VMM threshold'),
], size=14, space=5)
text(s, 8.1, 1.3, 4.8, 5.3, [
    dict(t='Next steps', head=True, size=16),
    dict(t='Look at the hybrid / card of VMM 10 (6 channels)'),
    dict(t='DREAM run of det2 with a hygrometer reading: which state is usual'),
    dict(t='HV-channel swap P2_MID ↔ P2_OUT for the ~2-point leftover'),
    dict(t='P2_IN chip 6: losses follow the read-out frame (backup)'),
    dict(t='For discussion', head=True, size=16),
    dict(t='Next board: small pillars 0.5 mm on 4.11 mm, and the drift gap', b=True),
], size=14, space=5)

# ------------------------------------------------------------------ backups
s = new_slide('Backup – Signal Spectra: VMM Stand and DREAM', 'Survival curves (share of muons above a signal) in units '
              'of the local median DREAM signal of the predicted pad; VMM amplitudes converted with k = 0.0274 VMM units '
              'per DREAM ADC (matched on the upper quantiles). DREAM re-weighted to the stand angles. Above 0.55 of the '
              'median the two agree to 1-2 points (47.7 against 48.6 % above the local median).', backup=True)
pic(s, FIG + 'b01_survival.png', 0.4, 1.3, w=7.4, name='Fig survival')
text(s, 8.0, 1.3, 4.9, 4.7, [
    dict(t='How to read it', head=True, size=16),
    dict(t='Share of muons whose signal is above a given value, VMM and DREAM, same chamber'),
    dict(t='Above ~0.5 of the typical signal the two read-outs see the same muons'),
    dict(t='Below, the VMM curve leaves the DREAM curve exactly where its thresholds are'),
], size=14, space=6)

s = new_slide('Backup – How the Pedestal Was Measured (29 Nov)',
              'Stand, 29 Nov 16:16-16:41 (~/trim_work/pedestal_20261129.sh + retry script). LV on, chips 2-19 with the '
              'weekend configuration files (REF, gain 3, gain 6), thresholds +40 DAC, neighbour read-out on, test pulse on '
              'every third channel (3 phases), two amplitudes (sdp10 80 and 160), 2 s per capture; also with all six HV '
              'channels at 200 V. Analysis det2_audit_pedestal_run.py, products vmm_stand_audit_20261129/pedestal/.',
              backup=True)
rows = [['', 'result'],
        ['method', 'pulse one channel, read its neighbours at the pulse time; their ADC at zero pulse = pedestal'],
        ['statistics', '~22,000 samples per channel and amplitude; every pulse seen'],
        ['VMM 8–13 (det2)', 'pedestal 1.1 ADC below the earlier estimate (not 4.5): threshold 0.140 of the signal'],
        ['chambers at 200 V', 'pedestal +0.2 ADC: belongs to the chip, not to the detector'],
        ['stability', 'VMM 2 / 3: +0.6 / +0.8 ADC in 13 days; quoted ±1.5 ADC'],
        ['why it matters', '3 ADC of pedestal = 1 point of silent muons'],
        ['VMM 6 (P2_IN)', 'pedestal 64 ADC against 39 expected: the chip whose losses follow the read-out frame']]
plain_table(s, 0.6, 1.4, [2.6, 9.5], rows, size=13, row_h=0.55)

s = new_slide('Backup – Silent Share per Configuration (det2)', 'breakdown/summary.txt section 3: measured silent share '
              'and DREAM prediction at the measured thresholds (bad channels excluded). Gain 9 loses 1.6-4.3 points more '
              'than its thresholds predict: late hits and busy channels (19-20 Nov handoffs).', backup=True)
rows = [['configuration', 'muons', 'silent [%]', 'DREAM misses [%]', 'predicted [%]', 'difference'],
        ['gain 3, R = 2 Hz', '5,834', '13.8', '4.1', '10.9', '+2.9'],
        ['gain 3, R = 10 Hz', '6,079', '12.8', '4.1', '10.3', '+2.6'],
        ['gain 3, R = 50 Hz', '6,072', '12.1', '4.1', '9.9', '+2.2'],
        ['gain 4.5, REF', '14,089', '12.3', '4.1', '10.1', '+2.1'],
        ['gain 6, R = 2 Hz', '4,855', '15.1', '4.1', '12.1', '+3.0'],
        ['gain 6, R = 10 Hz', '5,839', '13.2', '4.1', '10.0', '+3.2'],
        ['gain 6, R = 50 Hz', '5,674', '12.7', '4.1', '9.5', '+3.2'],
        ['gain 9, R = 10 Hz', '10,453', '22.8', '4.1', '16.9', '+5.9']]
plain_table(s, 0.6, 1.4, [2.6, 1.4, 1.6, 2.1, 1.8, 1.6], rows, size=13, row_h=0.5, grey_rows=(8,))
text(s, 0.6, 6.0, 12.1, 0.5, [dict(t='Difference = silent − predicted, before the 12 pads, the chain terms (0.7) and '
                                     'the window are taken out; the budget of the main slides is on all muons',
                                   bullet=False, c=GREY, size=12)])

s = new_slide('Backup – Side Findings', 'Section 8 of the audit. P2_IN chip 6: silent 7.8-12.8 % against the phase '
              'within the 92.16 us frame (chi2/ndf 6.2 over 16 bins), chips 5 and 7 too; P2_MID and P2_OUT flat. bscan '
              'configurations: 50 % / 19 % of the P2_MID muons are far. VMM 9 ch 19-63 blind before the sl 1 bit of 13 '
              'Nov. Bench: 13 dead-but-noisy pads of connector 3 and the dead pin row of connector 5 are bench channels.',
              backup=True)
rows = [['finding', 'consequence'],
        ['P2_IN (det3) loses muons in step with the read-out frame, carried by chip 6 (and 5, 7)',
         '≥ 2 points of P2_IN\'s silent share: to follow up'],
        ['bscan_hvon10 / 50 configurations put 19–50 % of the P2_MID muons "far"', 'use only their silent share'],
        ['VMM 9 channels 19–63 were blind before the 13 Nov firmware bit', 'the low band in the early-November maps'],
        ['The bench\'s "dead" pads of det2 (connector 3 top, connector 5 pin row) are normal on the stand',
         'bench cabling, not the board']]
plain_table(s, 0.6, 1.4, [7.4, 4.7], rows, size=13, row_h=0.75)

# ------------------------------------------------------------------ order: title, main, Back Up, backups; drop the rest
lst = prs.slides._sldIdLst
by_el = {id(s_._element): sid for s_, sid in zip(prs.slides, list(lst))}
keep = [title_slide] + MAIN + [backup_div] + BACKUP
keep_ids = [by_el[id(s_._element)] for s_ in keep]
for sid in list(lst):
    if sid not in keep_ids:
        prs.part.drop_rel(sid.rId)
    lst.remove(sid)
for sid in keep_ids:
    lst.append(sid)
prs.save(OUT)
print('saved', OUT, len(keep), 'slides;', len(MAIN), 'main,', len(BACKUP), 'backup')
