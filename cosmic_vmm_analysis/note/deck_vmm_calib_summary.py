#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Weekly-meeting deck: "The VMM Cosmic Stand: Calibration and Efficiency Limits" (summary, 16 Dec 2026).

Same IRFU template, fonts, colours and drawing helpers as P2_Detector_Performance_Gain_2026-11-20.pptx (title slide,
section divider and Back Up divider kept from it, everything else new).

Usage: python deck_vmm_calib_summary.py BUILD_PY TEMPLATE_PPTX FIGDIR OUT_PPTX   (python-pptx 1.0.x)
Figures: deck_vmm_calib_summary_figs.py FIGDIR, plus four figures copied from earlier decks (REUSE below).
"""
import ast
import copy
import os
import shutil
import sys

from lxml import etree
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
WM = os.path.dirname(os.path.abspath(OUT))
REUSE = {
    'waterfall.png': WM + '/.build_P2_VMM_Stand_Breakdown/figs/f10_waterfall.png',
    'loss_vs_thr.png': WM + '/.build_P2_VMM_Stand_Breakdown/figs/f02_loss_vs_threshold.png',
    'roadmap.png': WM + '/.build_P2_VMM_Stand_Breakdown/figs/f12_roadmap.png',
    'silent_vs_gain.png': WM + '/.build_primaries_gain/figs/silent_vs_gain.png',
}
for k, v in REUSE.items():
    shutil.copy(v, FIG + k)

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
    return box(slide, x, y, w, h, [[(txt, {'b': True, 'size': size, 'c': DARK})]], fill=PALENAVY,
               align=PP_ALIGN.LEFT)


def click_groups(slide, groups):
    """Each group (list of shapes) fades in on one click, in order. Shapes not in a group are always visible.
    A PDF export (no animation) shows everything."""
    P = 'http://schemas.openxmlformats.org/presentationml/2006/main'
    n = [2]

    def nid():
        n[0] += 1
        return n[0]

    def effect(sid, node):
        c, d, e = nid(), nid(), nid()
        return (f'<p:par><p:cTn id="{c}" presetID="10" presetClass="entr" presetSubtype="0" fill="hold" '
                f'nodeType="{node}"><p:stCondLst><p:cond delay="0"/></p:stCondLst><p:childTnLst>'
                f'<p:set><p:cBhvr><p:cTn id="{d}" dur="1" fill="hold"><p:stCondLst><p:cond delay="0"/>'
                f'</p:stCondLst></p:cTn><p:tgtEl><p:spTgt spid="{sid}"/></p:tgtEl><p:attrNameLst>'
                f'<p:attrName>style.visibility</p:attrName></p:attrNameLst></p:cBhvr><p:to>'
                f'<p:strVal val="visible"/></p:to></p:set>'
                f'<p:animEffect transition="in" filter="fade"><p:cBhvr><p:cTn id="{e}" dur="400"/>'
                f'<p:tgtEl><p:spTgt spid="{sid}"/></p:tgtEl></p:cBhvr></p:animEffect>'
                f'</p:childTnLst></p:cTn></p:par>')
    clicks = ''
    for g in groups:
        a, b = nid(), nid()
        inner = ''.join(effect(sh.shape_id, 'clickEffect' if i == 0 else 'withEffect') for i, sh in enumerate(g))
        clicks += (f'<p:par><p:cTn id="{a}" fill="hold"><p:stCondLst><p:cond delay="indefinite"/></p:stCondLst>'
                   f'<p:childTnLst><p:par><p:cTn id="{b}" fill="hold"><p:stCondLst><p:cond delay="0"/></p:stCondLst>'
                   f'<p:childTnLst>{inner}</p:childTnLst></p:cTn></p:par></p:childTnLst></p:cTn></p:par>')
    xml = (f'<p:timing xmlns:p="{P}"><p:tnLst><p:par><p:cTn id="1" dur="indefinite" restart="never" nodeType="tmRoot">'
           f'<p:childTnLst><p:seq concurrent="1" nextAc="seek"><p:cTn id="2" dur="indefinite" nodeType="mainSeq">'
           f'<p:childTnLst>{clicks}</p:childTnLst></p:cTn><p:prevCondLst><p:cond evt="onPrev" delay="0"><p:tgtEl>'
           f'<p:sldTgt/></p:tgtEl></p:cond></p:prevCondLst><p:nextCondLst><p:cond evt="onNext" delay="0"><p:tgtEl>'
           f'<p:sldTgt/></p:tgtEl></p:cond></p:nextCondLst></p:seq></p:childTnLst></p:cTn></p:par></p:tnLst>'
           f'</p:timing>')
    el = etree.fromstring(xml)
    sld = slide._element
    ext = sld.find(f'{{{P}}}extLst')
    if ext is not None:
        ext.addprevious(el)
    else:
        sld.append(el)


def frames(slide, stem, n, x, y, w, h, extra=None):
    """Stack of opaque frame pictures; frame k+1 fades in on click k. extra: {frame_index: [shapes]} shown with it."""
    pics = [pic(slide, FIG + f'{stem}_{k}.png', x, y, w=w, h=h) for k in range(1, n + 1)]
    groups = []
    for k, p in enumerate(pics[1:], start=2):
        groups.append([p] + list((extra or {}).get(k, [])))
    return pics, groups


def side(slide, paras, x=8.75, y=1.3, w=4.15, h=5.0, size=14):
    return text(slide, x, y, w, h, paras, size=size, space=5)


def hide_until(slide, groups):
    click_groups(slide, groups)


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
        settext('The VMM Cosmic Stand: Calibration and Efficiency Limits')
    elif 'November' in old:
        settext('Wednesday, 16 December 2026')
title_slide.notes_slide.notes_text_frame.text = (
    'Summary of the VMM stand work of November and December: how we calibrate the chips (what we measure, which files '
    'are written, what the chip is configured with), and whether the efficiency we see is the limit of the '
    'electronics. Numbers: det2 audit of 29 Nov (pedestals measured), stage 60 outlook, drift-400 test of 1 Dec, '
    'calibration re-check of 1 Dec and the v3 trim test of 14 Dec.')

# ================================================================ answer in one slide
s = new_slide('The Answer in One Slide',
              'det2 at P2_MID, weekend 19-22 Nov, REF configuration (gain 4.5 mV/fC, 200 ns, trims v1_hvm), compared '
              'with det2 on the DREAM bench (25 Nov) muon by muon. Pedestals measured 29 Nov. Ladder: stage 60 '
              '(STUDY_vmm_efficiency_outlook_20261129.md).')
stat(s, 0.7, 1.35, 3.9, '86.2 %', 'det2 on the VMM stand\n(DREAM bench: 95.9 %)', color=NAVY)
stat(s, 4.75, 1.35, 3.9, '6.2 pts', 'lost to the threshold:\nthe biggest single term', color=RED)
stat(s, 8.8, 1.35, 3.9, '~1.3 pts', 'to win from read-out repairs\n(+~1 from lower thresholds)', color=GREY)
for i, (h, b) in enumerate([
        ('Calibration: done and repeatable',
         'Every channel at the same distance above its own baseline, loud ones lifted to < 50 noise hits/s. '
         'Baselines stable; pedestals measured.'),
        ('The limit is signal over noise',
         'The threshold is set by the noise. Muons smaller than ~0.14 of a typical muon are lost. Measured: pads '
         'with more avalanche gain lose half as many.'),
        ('Every electronics knob tried',
         'Threshold 3 mV lower: ~1 point. More VMM gain: noise grows too. Re-trim: same answer. Drift 830 V: no '
         'gain.'),
        ('What would move it',
         'More charge on the pad (new board, thicker gap): up to ~94-95 %. Or less noise: the one test not yet '
         'done.')]):
    card(s, 0.6 + i * 3.08, 3.3, 2.95, 3.25, h, [b], size=13)

# ================================================================ part 1
import json as _json
NUMS = _json.load(open(FIG + 'calib_numbers.json'))
NUMS = _json.load(open(FIG + 'calib_numbers.json'))
TN = _json.load(open(FIG + 'teach_numbers.json'))
LN = _json.load(open(FIG + 'link_numbers.json'))
divider('1. How a VMM Channel Sees a Muon')

s = new_slide('A Real Muon Pulse and the VMM Threshold',
              f'Real waveforms: det2 on the DREAM bench, long run of 25 Nov (430/730 V), stage-43 table, pad '
              f'{NUMS["dream_pad"]} (a pad of median gain, {NUMS["dream_n"]} muons crossing it, track within 8 mm). '
              f'Typical muon of this pad = median of its found muons = {NUMS["dream_pad_median"]:.0f} ADC (chamber '
              f'median of the pads: {NUMS["dream_chamber_median"]:.0f}). The VMM line is drawn at 0.140 x that median = '
              f'{NUMS["dream_vmm_thr"]:.0f} ADC: the VMM threshold, measured on the stand in units of the muon signal '
              '(next slide). The DREAM and VMM chains have different gains, so only this ratio carries over, never a '
              'mV or ADC value. Click: VMM threshold, then a small real muon of the same pad.')
pics, groups = frames(s, 'dream', 3, 0.3, 1.25, 8.3, 4.6)
side(s, [dict(t='What we see', head=True, size=16),
         dict(t='DREAM records the whole pulse (32 samples of 60 ns)'),
         dict(t='DREAM keeps a hit above 28 ADC: 2.5 % of a typical muon'),
         dict(t='The VMM threshold sits at 14 % of a typical muon'),
         dict(t='What it means', head=True, size=16),
         dict(t='Muons between the two lines are seen by DREAM and lost by the VMM'),
         dict(t='On det2 that is 6.2 % of all muons')], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The VMM threshold is not set in mV on the muon: it is measured as a fraction of '
       'the typical muon signal, 0.14.')
click_groups(s, groups)

s = new_slide('What Makes a Channel Fire?',
              'Each channel has a comparator: it compares two voltages, all the time. Channel output = baseline + noise + '
              'signal. Threshold voltage = chip DAC (sdt, common to 64 channels) minus the trim of the channel (sd). The '
              'comparator decides inside the chip; the monitor is only our voltmeter on these voltages. Levels: VMM 8 ch 3, '
              '13 Nov, before trims. Pulses drawn as a cartoon.')
bx1 = box(s, 0.5, 1.3, 2.9, 1.0, [[('Chip threshold: sdt', {'b': True, 'size': 14, 'c': RED})],
                                 [('one voltage for 64 channels', {'size': 12})]], fill=LIGHT)
bx2 = box(s, 3.9, 1.3, 2.6, 1.0, [[('minus trim: sd', {'b': True, 'size': 14, 'c': RED})],
                                 [('0-31 steps, per channel', {'size': 12})]], fill=LIGHT)
bx3 = box(s, 7.0, 1.3, 2.6, 1.0, [[('Comparator', {'b': True, 'size': 14, 'c': NAVY})],
                                 [('output above threshold?', {'size': 12})]], fill=PALENAVY)
bx4 = box(s, 10.1, 1.3, 2.6, 1.0, [[('Yes: a hit', {'b': True, 'size': 14, 'c': NAVY})],
                                  [('channel, time, pulse height', {'size': 12})]], fill=PALENAVY)
for xa, xb in ((3.42, 3.88), (6.52, 6.98), (9.62, 10.08)):
    arrow(s, xa, 1.8, xb, 1.8, color=DARK)
pic(s, FIG + 'fires.png', 0.5, 2.4, w=12.2)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The channel fires when its output passes the threshold voltage. Next: how we set that voltage.')

s = new_slide('From the Numbers We Write to a Voltage',
              f'Measured on VMM 8, 13 Nov, with the monitor (sdtcal, trimcurve). Inside the chip: a 10-bit DAC makes the common '
              f'voltage from sdt, a 5-bit trim DAC subtracts a little for each channel. Threshold = {LN["v0"]:.1f} + {LN["per_sdt"]:.3f} x '
              f'sdt - {-LN["per_trim"]:.3f} x trim (VMM 8). Other chips: 0.73-0.81 mV per count, 0.97-1.25 mV per step. The example is '
              'computed; read back for ch 3 on the 13 Nov map: 188 mV with sdt 213 and no trim.')
pic(s, FIG + 'dac.png', 0.4, 1.2, w=9.0)
side(s, [dict(t='Two converters in the chip', head=True, size=16),
         dict(t='sdt: a number from 0 to 1023, turned into one voltage for the 64 channels'),
         dict(t='trim (sd): 0 to 31, takes a little off for one channel'),
         dict(t='How we know the scale', head=True, size=16),
         dict(t='We write a number, read the voltage with the monitor, and repeat'),
         dict(t='Both are straight lines')], x=9.6, w=3.4, h=4.6)
box(s, 0.6, 4.8, 8.7, 0.95, [[('Threshold [mV] = 20 + 0.79 x sdt − 1.15 x trim', {'b': True, 'size': 17, 'c': RED})],
                            [('Example: sdt 213, trim 0 → 189 mV (the monitor reads 188)', {'size': 14, 'c': DARK})]], fill=LIGHT)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'To set a threshold 1 mV higher: about 1 count more on sdt. This is how every mV in this talk is set.')

divider('2. The REF Calibration, Step by Step')

s = new_slide('The REF Calibration in Five Steps',
              'Code: DAQ_Control_VMM_Beam/vmm_monitor_tool/ (vmm_monitor.cpp, vmm_monitor_scan.py map/equalize/refine, '
              'vmm_trim.py, fastscan/fast_ratescan.py, noise_ratefit.py, fastscan/ref_retrim.py, noise_probe.py). Work '
              'folder on the DAQ box: ~/trim_work/ (outputs ~/trim_work/out/<date>/). Steps 1-2 were done once on 13 Nov '
              '(v1); a re-calibration (v3, 14 Dec) repeats steps 3-5 starting from v1. Click through the steps.')
steps = [
    ('1  Map', 'baseline + threshold of\nevery channel (monitor)', '9 min'),
    ('2  Equalise', 'trims: every channel at the\nsame mV above its baseline', '2 x 10 min (a new map each)'),
    ('3  Noise-rate scan', 'chip threshold stepped,\nnoise counted per channel', '~35 min, HV 200 V'),
    ('4  Raise the loud ones', 'channels > 50 hits/s\nraised by a few trim steps', 'seconds'),
    ('5  60 s check', 'at operating HV: bursting\nchannels masked -> _hvm', '~2 min'),
]
sh_groups = []
X0, Y0, BW, BH, GAP = 0.45, 1.45, 2.35, 2.0, 0.17
for i, (h, b, tm) in enumerate(steps):
    x = X0 + i * (BW + GAP)
    bx = box(s, x, Y0, BW, BH, [[(h, {'b': True, 'size': 14, 'c': RED})], [(b, {'size': 12})],
                                [(tm, {'size': 12, 'c': GREY})]], fill=LIGHT)
    grp = [bx]
    if i > 0:
        grp.insert(0, arrow(s, x - GAP + 0.01, Y0 + BH / 2, x - 0.01, Y0 + BH / 2, color=DARK))
    sh_groups.append(grp)
cfg = box(s, 0.45, 3.85, 12.3, 0.85, [[('6  GUI "Configure chip"', {'b': True, 'size': 14, 'c': NAVY})],
                                      [('p2basket_sc_config.py  -b config_base/p2b-config-cern-base.yaml  -e '
                                        'config_ext/<the _hvm file>   ->   the 20 chips are written; every run copies '
                                        'the ext file into its run folder', {'size': 12})]], fill=PALENAVY)
a6 = arrow(s, 12.2, Y0 + BH + 0.02, 12.2, 3.83, color=DARK)
sh_groups.append([a6, cfg])
text(s, 0.5, 4.85, 12.3, 1.0, [
    dict(t='About 1 h 10 min in all. Steps 1-2 use only voltages (where is each channel?), step 3 measures the noise (how '
           'much does it move?), step 4 puts the two together.', size=13, bullet=False, c=DARK)])
click_groups(s, sh_groups[1:])

s = new_slide('Step 1: Read Every Channel',
              'Map of 13 Nov, HV off, file of the wk2 point K = -18 (no trims). The monitor output of the VMM is '
              'digitised by the ADC on the hybrid; our tool vmm_monitor calls MeasureVmmChannel of the slow-control '
              'library (smx 0 = baseline, smx 1 = threshold incl. trim). 1 mV steps, reproducible to 0.4 mV rms. '
              'Scales measured the same way: sdtcal (threshold DAC read back vs sdt) and trimcurve (threshold vs trim '
              '0..31 on a few channels per chip).')
pic(s, FIG + 'eq_1.png', 0.3, 1.25, w=8.3, h=4.6)
side(s, [dict(t='Read from every channel (mV)', head=True, size=16),
         dict(t='its baseline: the output with no signal'),
         dict(t='its threshold voltage: the level the output must pass to fire'),
         dict(t='No noise in this plot: the map shows levels only'),
         dict(t='Three settings and their scale', head=True, size=16),
         dict(t=[('sdt', {'b': True}), (': chip threshold, 0.73-0.81 mV per count', {})]),
         dict(t=[('sd', {'b': True}), (' (trim): lowers one channel, 0-31 steps of 0.97-1.25 mV', {})]),
         dict(t=[('sm', {'b': True}), (' (mask): one channel off', {})]),
         dict(t='Before trims: 9-29 mV above the baseline on this chip', b=True)], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'One chip threshold, 64 different baselines: the distances differ, 9 to 29 mV. We want them equal. '
       'Equal to what?')

s = new_slide('Which Level? Why About 20 mV',
              'Level = threshold above baseline of the median channel of the chip. November scan (3-5 Nov, adaptive_thr_scan.py): sdt of '
              'all chips lowered point by point; channels above the limit masked; a chip that would need more than 20 masked channels '
              'stops there. Lowest point K = -18; VMM 8: sdt 213, 18 masked channels, median distance 20 mV. Plot: test of 13 Nov on '
              'the equalised and tuned chips (15 chips, 960 channels, HV off), lowered 4 x 4 counts: 274 / 498 / 688 / 781 channels above 50 Hz. '
              'Other chips 14-21 mV, VMM 6 27-28 mV.')
pic(s, FIG + 'why20.png', 0.3, 1.25, w=8.4)
side(s, [dict(t='How the level was chosen', head=True, size=16),
         dict(t='3-5 Nov: lower each chip step by step'),
         dict(t='Too noisy channels get masked'),
         dict(t='Stop when a chip would need more than 20 masks (of 64)'),
         dict(t='VMM 8 stopped at 20 mV. Each chip has its own level, 15-21 mV'),
         dict(t='Could we go lower?', head=True, size=16),
         dict(t='Tested after trimming: 3 mV lower, and 3 channels out of 10 are too noisy')], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, '20 mV is not a round number we like: it is where the noise stopped us. The next step puts every '
       'channel there.')

s = new_slide('Step 2: Equalise, on Three Channels',
              f'VMM 8, 13 Nov, three real channels. Lift: {NUMS["eq_info"]["sdt_change"]} counts x 0.792 mV = '
              f'{TN["eq_lift"]:.1f} mV. One trim step = {TN["eq_step"]:.2f} mV, so 31 steps can lower a channel by at most '
              f'{31 * TN["eq_step"]:.0f} mV. Trims: lowest channel 12 (kept spare), others 12 + (d - d_lowest) / step. Third '
              'frame = computed. Measured afterwards: ch 41 / 3 / 2 at 20 / 17 / 21 mV, and 21 / 21 / 20 mV after the second '
              'pass (refine). 20 mV is the median of the chip before trims, i.e. the level of the K = -18 point of the cosmic '
              'threshold scan. Click: lift, then trim.')
pics, groups = frames(s, 'three', 3, 0.3, 1.25, 8.3, 4.565)
side(s, [dict(t='How low does a trim go?', head=True, size=16),
         dict(t='1.15 mV per step, 31 steps: at most 36 mV'),
         dict(t='Who sets the meeting point?', head=True, size=16),
         dict(t='The lowest channel: nobody can be pushed up, so the others come down to it'),
         dict(t='It keeps 12 steps in reserve, to be raised later if it is noisy'),
         dict(t='Why lift the chip first?', head=True, size=16),
         dict(t='So that everybody lands at the 20 mV of before, not at 9'),
         dict(t='20 mV: the level of the last slide')], h=4.65, size=13)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Equalise only needs the distances in mV. Whether 20 mV is enough for each channel\'s noise '
       'is asked next, in step 3.')
click_groups(s, groups)

s = new_slide('Step 2: Equalise, the Whole Chip',
              f'VMM {NUMS["eq_chip"]}, 13 Nov, HV off (maps map_Km18_i5_unmasked -> map_eq12_unmasked -> '
              'map_eq12r_unmasked, fetched from the old DAQ box). Equalise (vmm_monitor_scan.py equalize, headroom 12): '
              f'trims {NUMS["eq_info"]["trim_min"]}-{NUMS["eq_info"]["trim_max"]}, sdt +{NUMS["eq_info"]["sdt_change"]} '
              f'counts. Refine = the same on a new map taken with the trims, sdt unchanged. Channels whose baseline is '
              'outside 120-220 mV or more than 15 mV off the chip are left out of the calculation and get the median '
              'trim. Click: after equalise, after refine.')
pics, groups = frames(s, 'eq', 3, 0.3, 1.25, 8.3, 4.6)
side(s, [dict(t='What to look at', head=True, size=16),
         dict(t='Before: the grey lines have different lengths, 9 to 29 mV'),
         dict(t='After: all about the same length, 20 mV'),
         dict(t='Bottom: the trims that did it, 12 to 29'),
         dict(t='The red marks still go up and down: they follow the blue ones'),
         dict(t='Two clicks = two passes. Why two? Next slide')], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Equalised = the threshold follows the baseline of each channel, at a fixed distance.', size=14)
click_groups(s, groups)

s = new_slide('Step 2: What "Spread" Means, and Why a Second Pass',
              f'VMM 8, maps of 13 Nov. Spread = standard deviation of the 64 distances. {LN["spread"][0]:.1f} -> {LN["spread"][1]:.1f} -> '
              f'{LN["spread"][2]:.1f} mV. Trim step really obtained, per channel, from the two maps: mean {LN["step_mean"]:.2f}, rms '
              f'{LN["step_rms"]:.2f}, from {LN["step_min"]:.2f} to {LN["step_max"]:.2f} mV; with ~20 steps, 0.1 mV per step gives 2 mV. This '
              'explains the 2.1 mV. What is left after the second pass is the rounding to whole steps and the 1 mV steps of the monitor. '
              'Click: after equalise, after the second pass.')
pics, groups = frames(s, 'spread', 3, 0.3, 1.2, 8.0, 4.667)
side(s, [dict(t='Spread', head=True, size=16),
         dict(t='How different the 64 distances are. Not the noise!'),
         dict(t='Why the first pass misses', head=True, size=16),
         dict(t='We assume 1.15 mV per step. Really it goes from 0.84 to 1.31, depending on the channel'),
         dict(t='Example: channel 3', head=True, size=16),
         dict(t='22 steps: we expect 25 mV down, we get 28. It lands at 17, not 20'),
         dict(t='New map, we see it, take 3 steps back (19): it lands at 21')], h=4.7, size=13)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Second pass = read the levels again and correct the few mV that are left, channel by channel.')
click_groups(s, groups)

s = new_slide('Step 2: The Same on All 18 Chips',
              '13 Nov maps, HV off, all detector chips 2-19, channels with a normal baseline (outliers > 15 mV from the '
              'chip median left out). The spare 12 steps (~14 mV) are what lets a loud channel be raised later without '
              'masking it.')
pic(s, FIG + 'eq_allchips.png', 0.3, 1.3, w=8.6, h=4.4)
side(s, [dict(t='One bar = one chip', head=True, size=16),
         dict(t='Height: how different the 64 distances are. Zero = all equal'),
         dict(t=f'Spread inside a chip: {NUMS["spread_before_med"]:.1f} -> {NUMS["spread_refine_med"]:.1f} mV rms '
                '(median chip)'),
         dict(t='Masked channels: 276 -> 1'),
         dict(t='114 blind channels (VMM 4/7/9) recovered with one bit (sl 1)'),
         dict(t='What stays', head=True, size=16),
         dict(t='Each chip keeps its own level (15-21 mV above the baseline; VMM 6: 28)')], x=9.0, w=3.9, h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'After equalise and refine a chip behaves like one channel: one sdt moves all 64 '
       'together.')

s = new_slide('Why Equalise? Now One Number Moves All 64',
              'Measured distances of VMM 8 (13 Nov maps, before trims and after the second pass); the lowering by 6 and 10 mV is '
              'computed. Noise zone drawn at 12 mV: there a channel with sigma 3-4 mV gives hundreds to thousands of hits per second. '
              'sdt of VMM 8: 213 before trims, 244 after equalise (the trims pull down, so the chip voltage goes up by 31 counts = '
              '24.6 mV), moved +4 to -24 counts during the noise scan, then put back. Click: 6 mV lower, 10 mV lower.')
pics, groups = frames(s, 'oneknob', 3, 0.3, 1.2, 9.2, 3.636)
side(s, [dict(t='When is sdt decided?', head=True, size=16),
         dict(t='Level scan: 213'),
         dict(t='Equalise: 244, to make room for the trims'),
         dict(t='Noise scan: moved on purpose, then put back'),
         dict(t='What equalise gives us', head=True, size=16),
         dict(t='Before: some channels are in the noise while others are far away'),
         dict(t='After: they all arrive together')], x=9.7, w=3.35, h=4.6, size=13)
text(s, 0.5, 4.95, 9.0, 0.8, [dict(t='Trims make the 64 channels equal. After that we only touch sdt, and we always know how far '
                                  'every channel is from its baseline.', bullet=False, size=15, c=DARK)])
keybox(s, 0.6, 5.95, 12.1, 0.62, 'This is what makes step 3 possible: lower one number, and listen to the noise of 64 channels at once.')
click_groups(s, groups)

s = new_slide('Step 3: How We Measure the Noise of One Channel',
              f'VMM 8 channel {TN["sig_ch"]}, noise-rate scan of 14 Dec, HV 200 V, 15 s per point. Model: for Gaussian noise the '
              'rate of upward crossings is R(d) = f0 exp(-d^2 / 2 sigma^2). f0 only moves the curve up and down, sigma sets '
              f'how fast it falls. Fit: sigma {TN["sig"]:.2f} mV, f0 {TN["f0"]/1e3:.0f} kHz. The dashed curves use the same f0. '
              'Assumes that the noise is centred on the monitor baseline. Left panel is a cartoon. Click: the fit.')
pics, groups = frames(s, 'sigma', 2, 0.3, 1.2, 9.3, 3.98)
side(s, [dict(t='The idea', head=True, size=16),
         dict(t='We cannot look at the noise: the VMM only tells us "crossed" or "not crossed"'),
         dict(t='So we count crossings while moving the threshold away'),
         dict(t='Sigma', head=True, size=16),
         dict(t='Small noise: the count dies quickly. Large noise: it dies slowly'),
         dict(t='Dashed lines: not fits, the same formula with a wrong sigma, to compare')], x=9.75, w=3.3, h=4.6)
text(s, 0.5, 5.25, 9.0, 0.6, [dict(t='Sigma = the typical size of the noise wiggle around the baseline.', bullet=False,
                                  size=15, c=DARK)])
keybox(s, 0.6, 5.95, 12.1, 0.62, f'This channel: sigma = {TN["sig"]:.1f} mV. Next: the formula behind the red curve.')
click_groups(s, groups)

s = new_slide('Step 3: From the Counts to Sigma',
              f'VMM 8 channel 14, 14 Dec, HV 200 V. R = f0 exp(-d^2 / 2 sigma^2), so ln R = ln f0 - d^2 / (2 sigma^2): a straight line '
              f'against d^2 with slope -1 / (2 sigma^2). The fit uses all the points (noise_ratefit.py). Two points read on the line: '
              f'{LN["two"][1]:.0f} hits/s at 8 mV and {LN["two"][3]:.0f} at 16 mV; (256 - 64) / (2 x ln(16510 / 18.9)) = 14.2 mV^2, sigma = '
              f'{LN["two"][4]:.2f} mV. Assumes Gaussian noise centred on the monitor baseline.')
pic(s, FIG + 'line.png', 0.3, 1.25, w=7.5)
box(s, 8.0, 1.3, 4.95, 1.15, [[('R = f₀ · exp( − d² / 2σ² )', {'b': True, 'size': 21, 'c': RED})],
                             [('rate of Gaussian noise above a threshold', {'size': 12, 'c': GREY})]], fill=LIGHT)
side(s, [dict(t='R: noise hits per second (we count)'),
         dict(t='d: threshold above baseline (we set)'),
         dict(t='f₀: the rate at d = 0, only moves the line up or down'),
         dict(t='σ: the noise, gives the slope'),
         dict(t='With two points', head=True, size=16),
         dict(t='σ² = (16² − 8²) / (2 · ln(16510 / 19)) = 14.2'),
         dict(t='σ = √14.2 = 3.8 mV', b=True)], x=8.0, y=2.6, w=5.0, h=3.2)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Plotted against d² the points fall on a straight line: the noise is Gaussian, and the slope is sigma.')

s = new_slide('Step 3: The Same Scan Gives All 64 Channels',
              f'VMM 8, 14 Dec, HV 200 V on all six channels (mesh = drift: no gas gain, no muons). fast_ratescan.py: '
              f'{NUMS["scan_points"]} points from sdt {NUMS["scan_offsets"][0]:+d} to {NUMS["scan_offsets"][1]:+d} counts around REF, 15 s '
              'each, all chips together, ~35 min in all, no DAQ run. Above 10 kHz a channel is masked for the rest of the scan, so the curves stop '
              'near 10^4.')
pic(s, FIG + 'scan8.png', 0.3, 1.25, w=8.5)
side(s, [dict(t='How it runs', head=True, size=16),
         dict(t='Trims stay fixed, only sdt moves: 29 steps of 0.8 mV'),
         dict(t='15 s of counting at each step'),
         dict(t='One line per channel, one sigma per line'),
         dict(t='What we see', head=True, size=16),
         dict(t='Same distance, very different noise'),
         dict(t='At 12.5 mV some channels are silent, others give thousands of hits per second')], x=9.0, w=3.95, h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Equalise made the distances equal. It did not make the channels equally quiet: that is what we measure here.')

s = new_slide('Step 3: One Sigma per Channel',
              f'VMM 8, 14 Dec, HV 200 V: sigma from the fit of each channel\'s own curve ({TN["all64_n"]} of 64 channels; x = '
              f'too few points). Median {TN["all64_sig_med"]:.1f} mV, 10-90 % of the channels {TN["all64_sig"][0]:.1f}-'
              f'{TN["all64_sig"][1]:.1f} mV. Threshold / sigma: median {TN["all64_ratio"][1]:.1f}, lowest tenth below '
              f'{TN["all64_ratio"][0]:.1f}. Caution: the fit assumes the noise is centred on the monitor baseline; where it is '
              'not (some channels with very small sigma, e.g. 0-2), the sigma is not reliable.')
pic(s, FIG + 'noise64.png', 0.3, 1.3, w=8.9)
side(s, [dict(t='The same fit, 64 times', head=True, size=16),
         dict(t='Each blue bar comes from one curve of the scan of the last slide'),
         dict(t='Equal distance is not equal noise', head=True, size=16),
         dict(t='All thresholds sit at ~20 mV, but the noise goes from 2 to 4 mV'),
         dict(t='Quiet channel: 10 sigma. Noisy channel: below 5 sigma'),
         dict(t='The noisy ones are the candidates for step 4')], x=9.3, w=3.7, h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The map gives the distance (red), the scan gives the noise (blue). We need both to judge '
       'a channel.')

s = new_slide('Step 3: The Noise on All Chips',
              'Fit of each curve: rate = f0 exp(-d^2 / 2 sigma^2), centre fixed at the monitor baseline (noise_ratefit.py). '
              'Shown already on 18 Nov (backup "How sigma Is Measured", HV off). Repeat of the same scan: sigma agrees to '
              '~1 % per channel. About 150 channels have their noise centre 4-9 mV below the monitor reading, where this '
              'fit gives a too small sigma: thresholds are therefore read off the measured curve, not computed from '
              'sigma.')
pic(s, FIG + 'sigma_chips.png', 0.3, 1.3, w=8.6, h=4.4)
side(s, [dict(t='What we get', head=True, size=16),
         dict(t='sigma of every channel: chip medians 2.4-4.1 mV at HV 200 V'),
         dict(t='HV at 200 V adds ~7 % (1 Dec)'),
         dict(t='Used for', head=True, size=16),
         dict(t='Understanding the channels; the threshold choice uses the measured curve itself')],
     x=9.0, w=3.9, h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The noise is ~3 mV on every chip: that is the ruler the threshold is set against.')

s = new_slide('Step 3: Distance and Noise Together',
              f'VMM 8 channel 14 again. 50 hits/s is reached at {TN["d50"]:.1f} mV; REF puts the channel at '
              f'{TN["dref"]} mV. Lower setting tried on the weekend of 19-22 Nov (every channel at its own 50 hits/s point): det2 '
              'median threshold 17.5 -> 14.3 mV, silent muons 13.8 +- 0.4 % (6068 muons) -> 12.6 +- 0.7 % (2600 muons), '
              'statistical errors. Source: calib/gain_scan_eff.csv. Click: REF and the 50 Hz limit.')
pics, groups = frames(s, 'low', 2, 0.3, 1.25, 8.3, 4.565)
side(s, [dict(t='How to read it', head=True, size=16),
         dict(t=f'One sigma closer to the baseline: {TN["one_sigma_factor"]:.0f}x more noise hits'),
         dict(t='Limit: 50 noise hits/s per channel'),
         dict(t='Is there room?', head=True, size=16),
         dict(t='Here ~5 mV. A loud channel: none, it must go up (step 4)'),
         dict(t='We tried it: each channel at its own limit, ~3 mV lower on average'),
         dict(t='Silent muons 13.8 -> 12.6 % (+-0.8): about 1 point')], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The noise sets the floor. REF is a few mV above it, and going down to it wins only '
       'about 1 point.')
click_groups(s, groups)

s = new_slide('Step 4: Which Channels Are Too Loud?',
              f'14 Dec, today\'s stand, HV 200 V on all six channels (mesh = drift: no gas gain, no muons, but the '
              f'chambers are biased). fast_ratescan.py: start from v1, {NUMS["scan_points"]} points from sdt '
              f'{NUMS["scan_offsets"][0]:+d} to {NUMS["scan_offsets"][1]:+d} counts around the REF level, VMM-only writes '
              '(4 s), 15 s capture per point, all chips together, no DAQ run. A channel above 10 kHz is masked for the '
              'rest of the scan (protects the read-out), so curves stop near 10^4. Distance of a channel at a point = '
              'its distance in the start map + (sdt shift x mV per count).')
pics, groups = frames(s, 'scan', 2, 0.3, 1.25, 8.0, 4.6)
side(s, [dict(t='A loud chip: VMM 14', head=True, size=16),
         dict(t='Same curves as before, another chip'),
         dict(t='Dots: where each channel sits, ~15 mV'),
         dict(t='Limit: 50 noise hits/s'),
         dict(t='The decision', head=True, size=16),
         dict(t='Dot below the line: leave it'),
         dict(t='Dot above (red): follow its own curve to the right until it is below 50'),
         dict(t='That distance gives the trim steps to take back')], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The map says where the channel sits, the curve says how loud it is there: 43 channels of this chip '
       'have to go up.')
click_groups(s, groups)

s = new_slide('Step 4: Raise Only the Loud Channels',
              f'ref_retrim.py on the 14 Dec scan: refine (at least 8 spare steps) from the start map, then every channel '
              'whose measured rate at its REF position is above 50 Hz is raised by the fewest trim steps that bring it '
              'below (rate read off its own curve). _hvm: channels above 10 kHz even at the highest threshold of the scan '
              f'are masked: {", ".join(f"VMM {c} ch {v}" for c, l in NUMS["masks_hvm"].items() for v in l)}. v1 was made '
              'with HV off on the old DAQ PC; at HV 200 V on today\'s stand some chips '
              'were loud.')
pic(s, FIG + 'raise_chips.png', 0.3, 1.25, w=8.6, h=4.6)
side(s, [dict(t='The REF recipe', head=True, size=16),
         dict(t='Keep the chip level and the equal distance'),
         dict(t='Lift only what is too noisy, 1.15 mV per step'),
         dict(t='Mask only bursting channels'),
         dict(t='14 Dec (v3)', head=True, size=16),
         dict(t=f'{NUMS["raised_total"]} of 1152 channels raised, 5 masked'),
         dict(t='Noise of the stand at 200 V: chips at 10^4-10^5 hits/s back to ~10^3')], x=9.0, w=3.9, h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'REF = every channel at the same distance above its baseline, except the loud ones, '
       'lifted just enough.')

s = new_slide('Step 5: Check, Then Configure',
              '60 s capture at the operating HV (420/720, 430/730, 430/730 V) with each file, without a DAQ run '
              '(noise_probe.py), 14 Dec. Pass = the stand data rate stays far below the DAQ limit. Then GUI "Configure '
              'chip" with the _hvm file.')
pic(s, FIG + 'v3gate.png', 0.4, 1.3, w=6.0, h=4.3)
side(s, [dict(t='The gate before any run', head=True, size=16),
         dict(t='Total noise of all chips with HV at the operating point'),
         dict(t='v1 on today\'s stand: 651 kHz'),
         dict(t='v3: 9.8 kHz (PASS)'),
         dict(t='Then', head=True, size=16),
         dict(t='Configure chip with v3_hvm; every run keeps a copy of the file'),
         dict(t='v3 vs v1 cosmic runs (alternating) since 14 Dec 11:46')], x=6.8, w=6.0, h=4.5)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Re-calibrate after any change of chips, PC, cards, gain or HV condition: '
       'the baselines stay, the noise does not.', size=14)

s = new_slide('What Each Step Writes, and Where',
              'Paths on the DAQ box dedippcy245 (13 Nov: old box dedippce185). config_ext = '
              '/local/p2/p2testbench/TestBenchCERN/config_ext/ (this folder IS the GUI drop-down). File names: '
              'p2b-config-cern-ext_gain<g>_peaktime200_opt_cosmic_<tag>.txt.')
table(s, 0.45, 1.3, 12.4, [2.4, 3.6, 6.4], [
    ['Step', 'Tool', 'Writes'],
    ['1 Map', 'vmm_monitor_scan.py map', '~/trim_work/out/.../map_*.json (baseline, threshold, sdt, trims of every '
                                         'channel)'],
    ['2 Equalise', 'vmm_monitor_scan.py equalize / refine', 'eq_*.json (trim table) -> vmm_trim.py apply-table -> '
                                                           'config_ext/..._eq*.txt'],
    ['3 Noise scan', 'fastscan/fast_ratescan.py --hv 200', '~/trim_work/out/<date>/hv200/point_NN.json, map_start/end.json; '
                                                         'fit_hv200.json (noise_ratefit.py)'],
    ['4 Raise', 'fastscan/ref_retrim.py', 'config_ext/..._trimmed_Km18_v<N>.txt + .report.json'],
    ['5 Check', 'noise_probe.py', 'config_ext/..._v<N>_hvm.txt (= step 4 + burst masks)'],
    ['Pedestal', 'pedestal_measure.py (test pulser)', '/local/p2/data/pedestal_tests/<date>/summary.json + maps'],
    ['Each run', 'daq_control.py', 'run folder: run_config.json + a copy of the applied ext file'],
], size=12, row_h=0.56)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The chip cannot be read back: what is in it = the base YAML + the last ext file '
       'applied. That is why every run keeps a copy.', size=14)

s = new_slide('What Is Inside an Exception File',
              'Real lines from ..._trimmed_Km18_v3_hvm.txt (14 Dec, 1545 lines). Grammar: Sys s Bec b Hyb h Vmm v Reg <register> '
              'Field <field> <value>. Chip number = 2 x hybrid + vmm. Only lines that differ from the base YAML are '
              'listed. The trim is written bit-reversed (the chip wants it that way; vmm_trim.py does it and writes the '
              'real trim in the comment).')
lines = [
    ('Sys 0 Bec 0 Hyb 0 Vmm 0 Reg bank1spi2   Field sdt  6', 'global threshold, high part'),
    ('Sys 0 Bec 0 Hyb 0 Vmm 0 Reg bank1spi1   Field sdt 44', 'global threshold, low part:  sdt = 64 x 6 + 44'),
    ('Sys 0 Bec 0 Hyb 1 Vmm 0 Reg channel[01] Field sd 25   # trim 19', 'trim of one channel (25 = 19 bit-reversed)'),
    ('Sys 0 Bec 0 Hyb 5 Vmm 0 Reg channel[22] Field sm  1', 'mask: channel off (VMM 10 ch 22 bursts with HV on)'),
    ('Sys 0 Bec 0 Hyb 2 Vmm 0 Reg channel[36] Field sl   1', 'per-channel bit: cures the blind blocks (VMM 4/7/9)'),
]
y = 1.45
for ln, what in lines:
    box(s, 0.5, y, 7.3, 0.55, [[(ln, {'size': 12, 'c': DARK})]], fill=LIGHT, align=PP_ALIGN.LEFT,
        shape=MSO_SHAPE.RECTANGLE)
    text(s, 7.95, y + 0.05, 5.0, 0.5, [dict(t=what, bullet=False, size=13)])
    y += 0.7
for tbx in s.shapes:
    for p in (tbx.text_frame.paragraphs if tbx.has_text_frame else []):
        for r in p.runs:
            if r.text.startswith('Sys 0'):
                r.font.name = 'Courier New'
text(s, 0.5, 5.0, 12.3, 0.8, [dict(t='v3_hvm: 2 sdt lines per chip + one trim per channel (1152) + sl bits + masks + gain (sg) and peaking '
                                     'time (st) per chip; lines starting with # are comments (old masks kept for the record).', size=13, bullet=False, c=GREY)])
keybox(s, 0.6, 5.95, 12.1, 0.62, 'One text file per configuration, readable by eye: the configuration of the stand is '
       'its file name plus that file.', size=14)

s = new_slide('Calibration History of the Stand',
              'v1 = trimmed_Km18_v1(_hvm), 13-16 Nov, HV off, old PC, det2 on VMM 8-13. Used for every REF run since. '
              'v2 = built 10 Dec from the 1 Dec 200 V scan (det5 at MID), never run (det5 was taken off the stand). '
              'v3 = 14 Dec, 200 V scan with det2 back at MID (layout of before 23 Nov), same REF recipe, v1_hvm burst '
              'masks carried over (20 masks). Gate = 60 s of noise at the operating HV before any run.')
ev = [('13 Nov', 'Trims work', 'v1: equalised, 276 -> 1 mask; blind blocks cured (sl 1)'),
      ('16 Nov', 'Fast noise scan', 'noise curve of every channel, all chips in 35 min'),
      ('17-18 Nov', 'HV on, 4 gains', 'files at gain 3 / 4.5 / 6 / 9, noise 50 / 10 / 2 Hz'),
      ('29 Nov', 'Pedestal measured', 'test pulser, all chips; threshold = 0.14 of a muon'),
      ('1 Dec', 'Re-check', 'baselines unchanged; noise +7 % with HV at 200 V'),
      ('14 Dec', 'v3 for the new layout', 'noise gate: 651 kHz (v1) -> 9.8 kHz (v3)')]
grp = []
for i, (d, h, b) in enumerate(ev):
    x = 0.45 + i * 2.1
    dot = box(s, x + 0.85, 1.55, 0.25, 0.25, '', fill=RED if i == 5 else NAVY, shape=MSO_SHAPE.OVAL)
    dt = text(s, x, 1.15, 2.0, 0.4, [dict(t=d, bullet=False, b=True, size=14, c=RED if i == 5 else NAVY)],
              align=PP_ALIGN.CENTER)
    cd = card(s, x, 2.0, 1.95, 1.75, h, [b], size=12)
    grp.append([dot, dt, cd])
ln = s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(0.6), Inches(1.675), Inches(12.9), Inches(1.675))
ln.line.color.rgb = GREY
ln.line.width = Pt(1.5)
s.shapes._spTree.remove(ln._element)
s.shapes._spTree.insert(2, ln._element)
pic(s, FIG + 'v3gate.png', 0.5, 3.85, h=2.0)
text(s, 3.8, 4.1, 9.0, 1.4, [
    dict(t='Now running: 49-min REF runs alternating v3 / v1 (A-B-A-B), 14 Dec 11:46 to 15 Dec 12:00, det2 at '
           'P2_MID. Question: does a calibration made for this layout change the silent share?', size=13),
    dict(t='Result to be added for the meeting.', size=13, b=True, c=RED)])
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The method is stable. A layout change (another chamber on a chip) needs a new '
       'scan: v1 was 65x noisier in today\'s layout.', size=14)
click_groups(s, grp[1:])

divider('3. The Threshold on a Muon')

s = new_slide('How We See the Threshold in the Data',
              'VMM 8 channel 40, all recorded hits with the HV on, weekend of 19-22 Nov. Red: REF (gain 4.5), 21 mV above baseline, wall '
              'centre 70 ADC. Blue: gain 6 file, 35 mV, 91 ADC. The wall is made of noise hits that just pass the threshold. The curves are '
              'read back from the audit figure (calib/fig_spectra.png), good to ~1 ADC. The blue file also has another VMM gain; the chip compares '
              'voltages after the gain, so the wall only follows the mV. Click: higher threshold.')
pics, groups = frames(s, 'wall', 2, 0.3, 1.25, 8.4, 4.368)
side(s, [dict(t='What the chip writes', head=True, size=16),
         dict(t='For every hit: the pulse height, a number in ADC'),
         dict(t='We make a histogram of one channel'),
         dict(t='What we see', head=True, size=16),
         dict(t='Nothing at the left: below the threshold no hit exists'),
         dict(t='Then a wall: noise hits that just pass. The wall IS the threshold, in ADC'),
         dict(t='Set the threshold higher: the wall moves right')], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, '"Smallest recorded pulse" = the position of this wall.')
click_groups(s, groups)

s = new_slide('Do the mV and the ADC Tell the Same Story?',
              f'det2 at P2_MID, 13 configurations of 17-22 Nov (4 gains, 3 noise targets each, plus REF); each point is the '
              f'median over the ~380 channels. Straight line through the points: {TN["slope"]:.2f} ADC per mV, '
              f'{TN["intercept"]:.1f} ADC at 0 mV. Channel by channel the audit of 29 Nov found 1.11 ADC per mV, so quote '
              '1.1-1.2 (17 mV -> 19-20 ADC). The pedestal point is the test-pulser run of 29 Nov and is not used in the line.')
pic(s, FIG + 'rulers.png', 0.3, 1.25, w=8.5)
side(s, [dict(t='One threshold, two rulers', head=True, size=16),
         dict(t='mV: what we set with sdt and trim'),
         dict(t='ADC: where the wall is (last slide)'),
         dict(t='What the plot says', head=True, size=16),
         dict(t='Each point: one configuration, the threshold we set and the wall we found'),
         dict(t='1 mV higher, wall 1.1-1.2 ADC higher. REF: 17 mV is ~20 ADC above zero'),
         dict(t='At 0 mV the line points to 44 ADC: the same as the zero (pedestal) found with the test pulser')], x=9.0, w=3.95, h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Two independent measurements give the same threshold: we know where it is.')

s = new_slide('The Pedestal: Measured, Not Assumed',
              'Test-pulser run of 29 Nov on the stand, all chips 2-19, gains 3 / 4.5 / 6, HV off and HV at 200 V. '
              'Pedestal = neighbour read-out at the test pulse extrapolated to zero amplitude. Chip 6 (P2_IN) is the '
              'odd one (also lost frames). One command for colleagues: vmm_monitor_tool/pedestal_measure.py '
              '(docs/HOWTO_PEDESTAL_NOISE.md), ~25 min, LV on, HV off.')
pic(s, FIG + 'pedestal.png', 0.3, 1.3, w=8.2, h=4.4)
side(s, [dict(t='Why it matters', head=True, size=16),
         dict(t='The pedestal is the zero of the pulse height'),
         dict(t='3 ADC of pedestal = 1 point of silent muons'),
         dict(t='What we found', head=True, size=16),
         dict(t='38-52 ADC by chip, +-5 by channel'),
         dict(t='The old estimate was 1.1 ADC too high (not 4.5)'),
         dict(t='Stable: < 1 ADC in 13 days, +0.2 ADC with HV at 200 V')], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Now we have the zero and the wall: the difference is the threshold. Next: compare it with a muon.')

s = new_slide('How We Know the VMM Threshold Is 0.14 of a Muon',
              f'det2 at P2_MID, REF (gain 4.5, trims v1_hvm), weekend 19-22 Nov, {NUMS["n_ch"]} channels of VMM 8-13; '
              'medians over the channels. Edge: centre of the noise spike in each channel\'s spectrum of all hits (real '
              'muon hits switch on within +-1 ADC of it). Pedestal: test-pulser run of 29 Nov, same gain, per channel. '
              'Muon: median recorded pulse height of the muons on that channel, pedestal subtracted. Range 0.131-0.150 = '
              'pedestal +-1.5 ADC. Sources: AUDIT_det2_vmm_missed_muons_20261129.md sec. 2 and 11, calib/x_channels.csv, '
              'pedestal/pedestal_direct.csv.')
table(s, 0.45, 1.3, 8.2, [0.4, 5.2, 2.6], [
    ['', 'Step (all in the VMM\'s own units)', 'Value (median)'],
    ['1', 'Set on the chip: threshold above the baseline (monitor, mV)', f'{NUMS["set_mV"]:.0f} mV'],
    ['2', 'Where the wall is in the pulse height', f'{NUMS["edge_adc"]:.1f} ADC'],
    ['3', 'minus the pedestal (measured with the test pulser)', f'- {NUMS["ped_adc"]:.1f} ADC'],
    ['4', [('= threshold above zero signal', {'b': True})], [(f'{NUMS["thr_adc"]:.1f} ADC', {'b': True})]],
    ['5', 'Typical recorded muon, same channels, minus pedestal', f'{NUMS["muon_adc"]:.0f} ADC'],
    ['6', [('threshold / typical muon', {'b': True})],
     [(f'{NUMS["thr_adc"]:.1f} / {NUMS["muon_adc"]:.0f} = 0.14', {'b': True, 'c': RED})]],
], size=13, row_h=0.55, first_col_bold=True)
side(s, [dict(t='How to read it', head=True, size=16),
         dict(t='Steps 2-4: the smallest pulse we record, counted from the true zero'),
         dict(t='Step 1 in ADC: 17 x 1.2 = 20. It agrees with the 21 of step 4'),
         dict(t='Why a ratio', head=True, size=16),
         dict(t='It does not depend on the gain of the chain: the same 0.14 is drawn on the DREAM pulse'),
         dict(t='The pedestal matters: 3 ADC = 1 point of silent muons')], x=8.9, y=1.3, w=4.0, h=4.5)
keybox(s, 0.6, 5.95, 12.1, 0.62, '21 ADC for the threshold, 148 ADC for a typical muon: 0.14. This is the red line on the pulse of '
       'slide 4.')

TN = _json.load(open(FIG + 'teach_numbers.json'))

# ================================================================ part 4
divider('4. What Limits the Efficiency')

s = new_slide('Where det2\'s Missing Muons Go',
              'det2 at P2_MID, REF, weekend 19-22 Nov; DREAM reference run 25 Nov. Chamber = muons DREAM misses too. '
              'Threshold = muons DREAM sees but whose pulse is below the VMM threshold (0.14 of the median signal). '
              'Bad pads = VMM 10 ch 29/43/59/60/62 and 11:48 (read-out side). Not attributed: smaller than det2\'s '
              'own day-to-day change on the bench (2-2.5 points).')
pic(s, FIG + 'waterfall.png', 0.3, 1.25, w=8.4, h=4.6)
side(s, [dict(t='What we can fix', head=True, size=16),
         dict(t='Bad pads + time window: ~1.3 points'),
         dict(t='What we cannot fix in the electronics', head=True, size=16),
         dict(t='Chamber (4.1): DREAM loses them too'),
         dict(t='Threshold (6.2): set by the noise'),
         dict(t='Not yet understood', head=True, size=16),
         dict(t='1.6 points: below the day-to-day spread')], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The VMM chain itself loses little (dead time, read-out, window: 0.7). The '
       'threshold is the big term.')

s = new_slide('The Threshold Loss Grows Steadily',
              'det2 on the DREAM bench (25 Nov): for each muon the largest pad signal, cut at a threshold. The '
              'threshold is in units of the typical (median) muon signal of the pad. DREAM cuts at ~0.025, the VMM at '
              '0.14 (0.13-0.15 by gain and channel).')
pic(s, FIG + 'loss_vs_thr.png', 0.3, 1.25, w=8.0, h=4.6)
side(s, [dict(t='How to read it', head=True, size=16),
         dict(t='Same chamber, same muons: only the threshold changes'),
         dict(t='DREAM loses 4.3 %, the VMM threshold 9.3 %'),
         dict(t='No step, no plateau: every bit of threshold costs muons'),
         dict(t='So the question is', head=True, size=16),
         dict(t='Can the threshold go lower compared with the signal?')], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Lowering the threshold by 0.01 of a typical muon would win ~0.4 point.')

s = new_slide('Signal Over Noise Is What Counts',
              'Cartoon: muon pulse heights (with a low tail from tracks over a pillar) and the noise, in units of '
              'today\'s typical muon. The threshold is always ~4 sigma of the noise. Electronics gain x2 multiplies '
              'signal and noise; more charge from the chamber moves only the signal. Click twice.')
pics, groups = frames(s, 'sn', 3, 0.3, 1.25, 8.3, 4.6)
side(s, [dict(t='Today', head=True, size=16),
         dict(t='The threshold sits 4 noise sigmas up'),
         dict(t='More electronics gain', head=True, size=16),
         dict(t='Everything is twice bigger, the threshold too: nothing changes'),
         dict(t='More charge from the chamber', head=True, size=16),
         dict(t='Muons grow, the noise does not: fewer lost'),
         dict(t='Tracks over a pillar stay lost: they have almost no charge')], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Only a better signal-to-noise ratio helps: more charge on the pad, or less noise.')
click_groups(s, groups)

s = new_slide('Measured: More VMM Gain Does Not Help',
              'Gain scan 17-22 Nov, P2_MID, HV at the operating point. Each gain calibrated the same way (noise rate per '
              'channel). Threshold in charge = distance above the baseline / gain. The real gain is the nominal one '
              '(muon pulse heights x1.8-2.2 at 6 vs 3, x2.8-3.2 at 9 vs 3). At 12 and 16 mV/fC the chips oscillate.')
pic(s, FIG + 'gainscan.png', 0.3, 1.3, w=8.6, h=4.4)
side(s, [dict(t='3 / 4.5 / 6 mV/fC', head=True, size=16),
         dict(t='The noise grows with the gain'),
         dict(t='Same threshold in charge (3.2-4.4 fC)'),
         dict(t='Same loss (12.4-14.5 %)'),
         dict(t='9 mV/fC', head=True, size=16),
         dict(t='Noise grows faster than the gain: 1.5x more charge needed'),
         dict(t='Loss gets worse (22-25 %)')], x=9.0, w=3.9, h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The VMM gain is the knob of slide "signal over noise", frame 2: it does not move '
       'the threshold in charge.')

s = new_slide('Measured: More Avalanche Gain Does Help',
              'det1 at P2_OUT, stand runs 268-388; avalanche gain of each pad from the Fe55 map of 9 Sep (VMM); 4 groups '
              'of pads, ~2300 muons each, same chips, same settings. The difference holds within every chip (4.5 +- '
              '1.0 points). Control: the same pads on the DREAM bench lose 2.9 -> 1.8 %, nearly flat.')
pic(s, FIG + 'silent_vs_gain.png', 0.3, 1.3, w=7.2, h=4.5)
side(s, [dict(t='The test', head=True, size=16),
         dict(t='Same chamber, same electronics, same threshold'),
         dict(t='Only the avalanche gain of the pad changes (the chamber is not uniform)'),
         dict(t='The result', head=True, size=16),
         dict(t='Pads with 1.3x the gain lose half as many muons: 13.5 -> 6.8 %'),
         dict(t='On DREAM (low threshold) the same pads hardly differ')], x=7.9, w=5.0, h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'This is frame 3 of the cartoon, measured: more charge on the pad, fewer silent '
       'muons.')

s = new_slide('Every Knob We Turned',
              'Lower threshold: weekend grid 19-22 Nov, noise targets 50 / 10 / 2 Hz and global scan K. VMM gain: '
              'previous slide. Mesh: capped at 430 V (sparks, mesh detachment risk). Drift: drift-400 test, 830 V '
              'runs 425-451 vs 730 V runs 452-465 the same week, funnel analysis on lxplus. Re-trim: v1 vs v3 '
              'running (A-B-A-B).')
plain_table(s, 0.45, 1.35, [2.6, 3.4, 2.0], [
    ['Knob', 'What happened', 'Verdict'],
    ['Lower threshold', 'every channel at its 50 hits/s point, ~3 mV lower: silent 13.8 -> 12.6 % (+-0.8)', [('~1 pt', {'c': AMBER, 'b': True})]],
    ['VMM gain', 'noise grows with it (and faster at 9 mV/fC)', [('no gain', {'c': RED, 'b': True})]],
    ['Mesh voltage', '430 V is the maximum we accept', [('blocked', {'c': RED, 'b': True})]],
    ['Drift field 830 V', 'IN and OUT unchanged, MID 2.3 points worse', [('no gain', {'c': RED, 'b': True})]],
    ['Re-calibration', 'baselines unchanged; v3 for the new layout', [('running', {'c': AMBER, 'b': True})]],
    ['Bad read-out pads', 'VMM 10 (hybrid H5) + 11:48', [('+1.1 pts', {'c': GREEN, 'b': True})]],
], size=12, row_h=0.6)
pic(s, FIG + 'drift830.png', 8.75, 1.3, w=4.2, h=3.4)
caption(s, 8.8, 4.7, 4.1, 'Drift 830 V vs 730 V, same week (1 Dec)', size=11)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'What is left on the electronics side: about 1 point from the read-out repairs, at most '
       '~1 from lower thresholds.')

s = new_slide('How Far Can We Go',
              'Stage 60 (60_vmm_design_study.py): the charge model fitted on det2 bench data, the stand thresholds '
              '(0.14 of the signal), stand angles. Ranges = two model variants x two pillar-scaling rules. Ceiling: '
              'the bench zero-signal floor (~2 %) + ~2.2 points on the stand side. det5 (CERN board, 6.4 mm) is the '
              'out-of-sample check.')
pic(s, FIG + 'roadmap.png', 0.3, 1.3, w=8.6, h=4.3)
side(s, [dict(t='Electronics side', head=True, size=16),
         dict(t='Repairs: 86.2 -> 87.5 %'),
         dict(t='Chamber side', head=True, size=16),
         dict(t='Smaller pillars: less charge lost at the pillar'),
         dict(t='Thicker gap: more primaries, spread past the pillar'),
         dict(t='Together: ~94.5 %')], x=9.0, w=3.9, h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Beyond 87.5 % the gain must come from the chamber: more charge reaching the pad.')

s = new_slide('Have We Reached the Limit of the Electronics?',
              'Wording: "limit" = with the noise we have today. The noise floor itself (VMM + pad capacitance + '
              'cables + pickup) has not been taken apart.')
card(s, 0.6, 1.35, 5.95, 3.0, 'Yes, for every setting we can turn', [
    'Thresholds a few mV above the noise floor; going down to it: ~1 point',
    'VMM gain, re-trims, drift field: no gain (measured)',
    'The loss follows the signal size (measured gain test)',
    'Left: ~1.3 points of read-out repairs'], fill=PALEGREEN, head_color=GREEN, size=14)
card(s, 6.75, 1.35, 5.95, 3.0, 'Not proven: the noise itself', [
    'Is the 3 mV noise the VMM + pad capacitance (a real limit) or pickup, grounding, cables (fixable)?',
    'Noise grows faster than the gain: not explained',
    '1.6 points not attributed (det5: 2.6)'], fill=PALEAMBER, head_color=AMBER, size=14)
text(s, 0.6, 4.55, 12.1, 1.2, [
    dict(t='If the noise could be halved, the threshold would drop from 0.14 to ~0.07 of a muon: from the curve of '
           'the threshold slide, that is ~3 points.', size=14, bullet=False)])
keybox(s, 0.6, 5.95, 12.1, 0.62, 'At today\'s noise we are within 1-2 points of the limit of the electronics. The noise is the last '
       'thing to test.')

s = new_slide('Open Points and Next Actions',
              'Order = what can change the conclusion first. Noise scans need only LV and a cable unplugged; no HV.')
table(s, 0.45, 1.3, 12.4, [0.5, 4.6, 4.8, 2.5], [
    ['', 'Action', 'What it decides', 'Needs'],
    ['1', 'Noise scan with the detector cable unplugged, and at the lowest gain',
     'Is the noise the chip + cable (limit) or the chamber / pickup (fixable)?', '~1 h on the stand, HV off'],
    ['2', 'Result of the v3 / v1 A-B-A-B runs (to 15 Dec 12:00)',
     'Does a calibration for this layout change the silent share? Make v3 the REF?', 'analysis on lxplus'],
    ['3', 'DREAM run of det2 the same week as the stand runs', 'The 1.6 points left: a VMM loss or the chamber\'s day?',
     'det2 back on the bench'],
    ['4', 'MID-OUT HV-channel swap', 'Is P2_MID worse because of the position or the chamber?', '1 day of runs'],
    ['5', 'Repair VMM 10 channels (hybrid H5), check P2_IN chip 6', '+1.1 points, the only measured fix',
     'hybrid / adapter'],
    ['6', 'Calibration as one command (p2-vmm-threshold-calibration)', 'Same recipe for every new chamber and layout',
     'porting, planned 1 Dec'],
], size=12, row_h=0.6, first_col_bold=True)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Point 1 is the one that can turn "we are at the limit" into "there is still room '
       'in the electronics".', size=14)

# ================================================================ backup
s = new_slide('Variant: Every Channel at the Same Noise Rate', backup=True,
              notes='Target mode (target50 files), NOT the REF recipe: each channel placed where its own noise is 50 hits/s (median 12.5 mV above baseline, ~4.7 mV below REF). Used for the gain-scan files of 17-18 Nov. 16 Nov, HV off, gain 4.5. Pass 1/2: thresholds placed from the baseline map (1 mV monitor steps -> '
                    'a factor ~5 in rate). rate_tune.py: closed loop on a 60 s capture, step per channel from its own '
                    'curve. One iteration converges; the 11-19 channels above 100 Hz change from capture to capture.')
pic(s, FIG + 'ratetune.png', 0.4, 1.3, w=7.6, h=4.5)
side(s, [dict(t='Why', head=True, size=16),
         dict(t='The monitor reads the baseline in 1 mV steps'),
         dict(t='1 mV is a factor ~5 in noise rate at 50 Hz'),
         dict(t='So the last step uses the counted noise of each channel'),
         dict(t='Result', head=True, size=16),
         dict(t='Worst 1 % of channels: 1365 -> 102 hits/s')], x=8.3, w=4.6, h=4.6)

s = new_slide('The VMM at P2 Rates', backup=True,
              notes='cosmic_vmm_analysis/NOTE_vmm_rate_capability_P2_20261129.md.')
text(s, 0.6, 1.35, 12.1, 4.5, [
    dict(t='Dead time per channel: ~250 ns conversion + read-out; busy ~0.3-1 us with our 200 ns peaking. No chip-wide '
           'dead time in continuous mode.'),
    dict(t='At P2\'s ~20 kHz per pad: ~1 % loss (0.6-2 %).'),
    dict(t='The real limit is the FEC Gigabit Ethernet: 20.8 Mhits/s per FEC; one chamber at 20 kHz on every pad = '
           '25.6 Mhits/s.'),
    dict(t='On the cosmic stand the rates are tiny: dead time + chain + window cost 0.7 points (det2 audit), and the '
           'scintillator test pulse loses 0.11 % per hit.'),
    dict(t='The "10 us / 1 us dead-time" cuts of the audit are look-back windows, not VMM dead times.')], size=15)

s = new_slide('Where Everything Is', backup=True)
table(s, 0.45, 1.3, 12.4, [3.0, 9.4], [
    ['What', 'Where'],
    ['Calibration code', 'DAQ_Control_VMM_Beam/vmm_monitor_tool/ (fastscan/, tests/); box copy ~/trim_work/'],
    ['How-tos', 'docs/HOWTO_PEDESTAL_NOISE.md (+ _MANUAL), docs/PER_CHANNEL_THRESHOLDS.md, '
                'docs/HANDOFF_FAST_RATESCAN.md, docs/PLAN_P2_VMM_THRESHOLD_CALIBRATION.md'],
    ['Chip configuration', '/local/p2/p2testbench/TestBenchCERN/config_base/p2b-config-cern-base.yaml + config_ext/*.txt'],
    ['REF file today', 'p2b-config-cern-ext_gain4.5_peaktime200_opt_cosmic_trimmed_Km18_v1_hvm.txt (v3: ..._v3_hvm.txt)'],
    ['Scan outputs', '~/trim_work/out/<campaign>/ (maps, point_NN.json, fit_*.json, logs)'],
    ['Pedestals', '/local/p2/data/pedestal_tests/ (reference_20261129); analysis copy '
                  'Analysis/det2/vmm_stand_audit_20261129/pedestal/'],
    ['Stand analysis', 'P2_basket_analysis/cosmic_vmm_analysis/ (AUDIT_det2_vmm_missed_muons_20261129.md, '
                       'det2_audit_*.py); lxplus analysis_lxplus/'],
    ['This deck', 'cosmic_vmm_analysis/note/deck_vmm_calib_summary{,_figs}.py'],
], size=12, row_h=0.52)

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
