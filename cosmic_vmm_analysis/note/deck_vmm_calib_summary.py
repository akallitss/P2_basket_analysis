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
              f'sdt - {-LN["per_trim"]:.3f} x trim (VMM 8). Other chips: 0.73-0.81 mV per count, 0.97-1.25 mV per step. sdt = chip threshold setting, not a standard deviation. The example is '
              'computed; read back for ch 3 on the 13 Nov map: 188 mV with sdt 213 and no trim.')
pic(s, FIG + 'dac.png', 0.4, 1.2, w=9.0)
side(s, [dict(t='A real measurement', head=True, size=16),
         dict(t='We write a number, the monitor reads the voltage. VMM 8, 13 Nov'),
         dict(t='Only voltages: no hits are counted, so noise plays no role here'),
         dict(t='Why these ranges', head=True, size=16),
         dict(t='sdt goes up to 1023. We measured 100 to 500, well around where we work'),
         dict(t='Trim has 5 bits: 31 is the last value that exists')], x=9.6, w=3.4, h=4.6)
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

s = new_slide('Which Level? Where the 20 mV Comes From',
              'VMM 8, level scan of 3-5 Nov (runs 187-225, cosmic configuration, HV on, no trims). At each sdt a 2 min probe counts every '
              'channel; those above 50 hits/s are masked; a chip that would need more than 20 masks goes back to its last good sdt. VMM 8: '
              '229: 0, 225: 2, 223: 3, 221: 3, 219: 4, 217: 9, 215: 12, 213: 18; 211 needed more than 20. First channels to go: 34 and 41, '
              f'which the map shows at 11 and 9 mV. Conversion: 20.2 + 0.792 x 213 = {LN["v213"]:.0f} mV; median baseline {LN["base8"]:.1f} mV; '
              'median distance on the map 20 mV. Other chips: 12-21 mV after equalise (VMM 6: 28); on 7 of the 18 the scan ended before the 20-mask limit. Click: the conversion to mV.')
pics, groups = frames(s, 'level', 2, 0.3, 1.2, 9.5, 3.984)
side(s, [dict(t='The decision is made in sdt', head=True, size=16),
         dict(t='Lower sdt = lower threshold = more channels hear the noise'),
         dict(t='We stop at 213: the next step needs more than 20 masks'),
         dict(t='Then we translate', head=True, size=16),
         dict(t='sdt 213 is 189 mV (last plots of part 1)'),
         dict(t='The baseline is 169 mV'),
         dict(t='189 − 169 = 20 mV', b=True)], x=9.95, w=3.1, h=4.6)
text(s, 0.5, 5.25, 9.2, 0.65, [dict(t='The first two to get noisy, channels 34 and 41, are the two closest to their baseline (11 and 9 mV). '
                                   'A few bad distances stop the whole chip.', bullet=False, size=14, c=DARK)])
keybox(s, 0.6, 5.95, 12.1, 0.62, '20 mV = the lowest level this chip could work at. So we want every channel 20 mV above its OWN baseline.')
click_groups(s, groups)

s = new_slide('Step 2: Why Do We Lift the Whole Chip First?',
              'VMM 8, 13 Nov. Left: measured distances at sdt 213, no trims (9, 20, 29 mV). Right: the same plus 11 mV, computed. '
              'A trim step lowers the threshold of one channel by 1.15 mV; there is no setting that raises one channel alone. '
              'Click: lift by 11 mV.')
pics, groups = frames(s, 'why', 2, 0.3, 1.2, 9.4, 3.79)
side(s, [dict(t='We have two knobs', head=True, size=16),
         dict(t=[('trim', {'b': True}), (': one channel, only DOWN', {})]),
         dict(t=[('sdt', {'b': True}), (': up or down, but all 64 together', {})]),
         dict(t='So', head=True, size=16),
         dict(t='The lowest channel can only go up with sdt, and it takes everybody with it'),
         dict(t='Then each of the others comes down with its own trim'),
         dict(t='Minimum lift: 20 \u2212 9 = 11 mV', b=True)], x=9.8, w=3.25, h=4.0, size=14)
text(s, 0.5, 5.08, 12.2, 0.8, [dict(t='We lift 14 mV more than this minimum, 25 in all. Why? After 11 mV, ch 41 has trim 0: if it turns out noisy, it '
                                   'cannot be raised. With 14 mV more, every channel keeps 12 trim steps it can give back later.',
                                   bullet=False, size=14, c=DARK)])
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Lift = 11 mV (so the lowest channel gets there) + 14 mV (spare, for noisy channels) = 25 mV.')
click_groups(s, groups)

s = new_slide('One Recipe, but Each Chip Gets Its Own Numbers',
              'Same for all chips: gain 4.5 mV/fC, peaking 200 ns, noisy = more than 50 hits/s, at most 20 noisy channels, 12 spare trim '
              'steps. Values of 13 Nov (eq_Km18_h12.json). Lift = level + 12 x trim step - lowest channel, divided by the mV per sdt count and '
              'rounded: VMM 8 24.8 mV = 31, VMM 17 19.3 mV = 26, VMM 6 23.4 mV = 29 counts. Level scan of 3-5 Nov: all chips go down in the same '
              'sdt offsets from their own start value, the last one is -18. 11 chips were held earlier by the 20-channel limit; on the other 7 (VMM 2, 4, 5, '
              '6, 7, 9, 14) the scan ended first. VMM 6 had only 2 noisy channels there, so its 27 mV is not its noise limit.')
text(s, 0.5, 1.2, 5.3, 4.6, [
    dict(t='The same for every chip: the rules', head=True, size=16),
    dict(t='Noisy channel = more than 50 hits/s'),
    dict(t='Lower sdt until 20 channels are noisy, or the scan ends'),
    dict(t='Level = the typical (median) distance at that sdt'),
    dict(t='Keep 12 trim steps in reserve'),
    dict(t='Same gain (4.5 mV/fC) and peaking time (200 ns)'),
    dict(t='Its own for each chip: the numbers', head=True, size=16),
    dict(t='Level, lift and sdt: from its own baselines and noise'),
    dict(t='mV per count: every chip is built slightly differently, so we measure it'),
    dict(t='And 64 trims, one per channel')], size=14, space=5)
table(s, 6.0, 1.3, 6.9, [3.6, 1.1, 1.1, 1.1], [
    ['', 'VMM 8', 'VMM 17', 'VMM 6'],
    ['sdt where the scan stopped', '213', '203', '212'],
    ['Level to keep (median) [mV]', '20', '14', '27'],
    ['Lowest channel [mV]', '9', '7', '18'],
    ['Needed: level \u2212 lowest [mV]', '11', '7', '9'],
    ['Spare: 12 trim steps [mV]', '14', '12', '14'],
    ['Lift = needed + spare [mV]', '25', '19', '23'],
    ['1 sdt count [mV]', '0.79', '0.74', '0.81'],
    ['Lift in sdt counts', '31', '26', '29'],
    [[('New sdt', {'b': True})], [('244', {'b': True})], [('229', {'b': True})], [('241', {'b': True})]],
], size=13, row_h=0.385, first_col_bold=True)
text(s, 6.0, 5.2, 6.9, 0.65, [dict(t='VMM 6 is high because the scan ended before it got noisy (2 noisy channels): it may have room to go lower.',
                                  bullet=False, size=13, c=DARK)])
keybox(s, 0.6, 5.95, 12.1, 0.62, 'We do not give every chip the same threshold: we give every chip the same rules. Next: VMM 8, channel by channel.')

s = new_slide('Step 2: Equalise, on Three Channels',
              f'VMM 8, 13 Nov, three real channels. Level 1 = measured on the monitor at sdt 213 without trims; levels 2 and 3 = computed. Lift: {NUMS["eq_info"]["sdt_change"]} counts x 0.792 mV = '
              f'{TN["eq_lift"]:.1f} mV. One trim step = {TN["eq_step"]:.2f} mV, so 31 steps can lower a channel by at most '
              f'{31 * TN["eq_step"]:.0f} mV. Trims: lowest channel 12 (kept spare), others 12 + (d - d_lowest) / step. Third '
              'frame = computed. Lift from the tool: (20 - (9 - 12 x 1.15)) / 0.792 = 31.3, rounded to 31 sdt counts. Measured afterwards: ch 41 / 3 / 2 at 20 / 17 / 21 mV, and 21 / 21 / 20 mV after the second '
              'pass (refine). 20 mV is the median of the chip before trims, i.e. the level of the K = -18 point of the cosmic '
              'threshold scan. Click: lift, then trim.')
pics, groups = frames(s, 'three', 3, 0.3, 1.25, 8.3, 4.565)
side(s, [dict(t='1. Start', head=True, size=16),
         dict(t='sdt 213, no trims'),
         dict(t='2. Lift everybody by 25 mV', head=True, size=16),
         dict(t='11 mV needed + 14 mV spare'),
         dict(t='In sdt: 25 / 0.79 = 31 counts, 213 -> 244'),
         dict(t='3. Trim each one down to 20 mV', head=True, size=16),
         dict(t='ch 41 uses only the 12 spare steps'),
         dict(t='ch 3 and ch 2 started higher, so they need more: 22 and 29'),
         dict(t='The trim stops at 31 steps (36 mV)')], h=4.65, size=14)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Equalise only needs the distances in mV. Whether 20 mV is enough for each channel\'s noise '
       'is asked next, in step 3.')
click_groups(s, groups)

s = new_slide('Step 2: Read Again, Correct What Is Left',
              f'VMM 8, maps of 13 Nov. Every histogram: 64 values of threshold - baseline, both read with the monitor. Spread = how wide '
              f'the histogram is (rms): {LN["spread"][0]:.1f} -> {LN["spread"][1]:.1f} -> {LN["spread"][2]:.1f} mV. The first pass assumes '
              f'1.15 mV per trim step; the step really obtained goes from {LN["step_min"]:.2f} to {LN["step_max"]:.2f} mV depending on the channel '
              f'(rms {LN["step_rms"]:.2f}), and over ~20 steps that is 2 mV. Correction (refine): new trim = old trim + (distance - 20) / 1.15, '
              'rounded; sdt stays at 244. Table: real values of three channels. The rest is rounding to whole steps and the 1 mV reading. '
              'Click: after the first trims, after the correction.')
pics, groups = frames(s, 'spread', 3, 0.3, 1.2, 7.2, 4.2)
text(s, 7.75, 1.2, 5.3, 1.75, [dict(t='Why are we not at 20 after the first trims?', head=True, size=16),
         dict(t='We counted 1.15 mV for every trim step. Each channel has its own step, 0.84 to 1.31 mV'),
         dict(t='So we read all levels again and fix what is left')], size=14, space=4)
table(s, 7.75, 3.0, 5.25, [1.75, 1.15, 1.15, 1.2], [
    ['', 'ch 3', 'ch 32', 'ch 2'],
    ['First trim', '22', '15', '29'],
    ['Read again', '17 mV', '24 mV', '21 mV'],
    ['Off by', '−3 mV', '+4 mV', '+1 mV'],
    ['Correction', '3 steps less', '3 steps more', '1 step more'],
    ['Read again', [('21 mV', {'b': True})], [('19 mV', {'b': True})], [('20 mV', {'b': True})]],
], size=12, row_h=0.42, first_col_bold=True)
text(s, 0.5, 5.45, 12.0, 0.45, [dict(t='Too low: take trim steps away. Too high: add some. The chip sdt is not touched.', bullet=False, size=14, c=DARK)])
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Read, correct, read again: the 64 distances go from 9-29 mV to 18-22 mV.')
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
         dict(t='Each chip keeps its own level (12-21 mV above the baseline; VMM 6: 28)')], x=9.0, w=3.9, h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'It works the same on every chip: each one now has 64 nearly equal distances. What do we gain from that?')

s = new_slide('Why Equalise? One sdt Now Moves All 64 Together',
              'Measured distances of VMM 8 (13 Nov maps, no trims / after the correction); the lowering by 6 and 10 mV is computed with '
              'threshold = 20.2 + 0.792 x sdt - 1.15 x trim: the trim term does not change, so every channel moves by the same mV. No noise '
              'limit is drawn: the distance where a channel reaches 50 hits/s is its own (VMM 8, scan of 14 Dec: 5 to 21 mV, median 14). In the noise scan sdt moves +4 to -24 '
              'counts and is then put back. Click: 6 mV lower.')
pics, groups = frames(s, 'oneknob', 2, 0.3, 1.15, 9.2, 3.636)
side(s, [dict(t='Why they move together', head=True, size=16),
         dict(t='The trims are now fixed. Only sdt changes, and it is the same for all 64'),
         dict(t='8 counts less = 6 mV less, on every channel'),
         dict(t='What equalise changed', head=True, size=16),
         dict(t='Moving together was always true. Now they also START at the same distance'),
         dict(t='Equal distance is not yet equally quiet: each channel has its own noise')], x=9.7, w=3.35, h=4.6, size=13)
box(s, 0.6, 4.9, 8.8, 0.9, [[('Threshold = 20 + 0.79 x ', {'size': 17, 'b': True, 'c': DARK}), ('sdt', {'size': 17, 'b': True, 'c': RED}),
                            (' − 1.15 x trim', {'size': 17, 'b': True, 'c': DARK})],
                           [('red: one number, moves all 64.   trim: 64 numbers, fixed since step 2', {'size': 13, 'c': DARK})]], fill=LIGHT)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Equal distance: yes. Equally quiet? That we have to measure: lower sdt, count the noise of all 64 at once (step 3).')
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
         dict(t='Dots = measured counts; a line joins the dots of one channel'),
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

s = new_slide('Step 3: Is 20 mV Far Enough From the Noise?',
              f'VMM 8 channel 14 again, sigma {TN["sig"]:.2f} mV from the fit. {TN["dref"]} / {TN["sig"]:.2f} = {TN["dref"] / TN["sig"]:.1f} sigma, '
              f'counted from the baseline. 50 hits/s is reached at {TN["d50"]:.1f} mV. From 19.2 mV up no hit was counted in 15 s. sdt was lowered only '
              'for the scan and is put back afterwards: the level stays at 20 mV. Going down to the 50 hits/s point on every channel was tried on 19-22 Nov: '
              'see "Every Knob We Turned". Click: our threshold and the limit.')
pics, groups = frames(s, 'low', 2, 0.3, 1.25, 8.3, 4.565)
side(s, [dict(t='Where we are', head=True, size=16),
         dict(t=f'Noise of this channel: sigma = {TN["sig"]:.1f} mV'),
         dict(t=f'Threshold: {TN["dref"]} mV above the baseline = {TN["dref"] / TN["sig"]:.1f} x sigma'),
         dict(t='What we accept', head=True, size=16),
         dict(t='At most 50 noise hits/s per channel'),
         dict(t=f'This channel reaches that at {TN["d50"]:.0f} mV: 20 mV is safe'),
         dict(t='What we do not do', head=True, size=16),
         dict(t='We do not go down to 50 hits/s. The scan is only a measurement: sdt goes back, the level stays 20 mV')], h=4.65, size=14)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'This channel is quiet enough at 20 mV. Is that true for all 64? (step 4)')
click_groups(s, groups)

s = new_slide('Step 4: Who Is Still Too Loud at 20 mV?',
              'VMM 8, scan of 14 Dec, HV 200 V. Left: the same curves as on "The Same Scan Gives All 64 Channels"; dot = where the channel sits after '
              f'equalise, read on its own measured curve (dots at the bottom: no noise hit). Right: ch 26, trim {LN["raise26"][5]} -> {LN["raise26"][6]}: '
              f'{LN["raise26"][0]:.1f} mV, {LN["raise26"][1]:.0f} hits/s -> {LN["raise26"][3]:.1f} mV, {LN["raise26"][4]:.0f} hits/s. ch 35 needs 1 step. '
              'ref_retrim.py takes the fewest steps that bring the measured rate below 50 hits/s. Click: the raise of ch 26.')
pics, groups = frames(s, 'loud8', 2, 0.3, 1.2, 9.4, 3.942)
side(s, [dict(t='Same chip, same curves', head=True, size=16),
         dict(t='Dot = where each channel sits now'),
         dict(t='Below 50: nothing to do (62 channels)'),
         dict(t='Above 50: raise this channel only', head=True, size=16),
         dict(t='Take back trim steps, one by one, until it is below 50'),
         dict(t='These are the 12 spare steps of step 2')], x=9.8, w=3.25, h=4.0, size=14)
text(s, 0.5, 5.2, 12.2, 0.65, [dict(t='Why not raise sdt instead? It would push all 64 channels up, and lose small muons on 62 quiet channels to calm 2 loud ones.',
                                   bullet=False, size=14, c=DARK)])
keybox(s, 0.6, 5.95, 12.1, 0.62, 'A few loud channels no longer decide for the whole chip: they go up alone, the others stay at 20 mV.')
click_groups(s, groups)

s = new_slide('Step 4: The Same on All Chips',
              f'ref_retrim.py on the 14 Dec scan (HV 200 V). Noise of a chip = sum over its channels, each read on its own measured curve; before = all at the chip level, after = loud ones raised, 5 masked. Largest raise: 13 steps '
              f'(VMM 4 ch 47). Lowest trim left in the new file: 3, so no channel ran out of steps. Masked (above 10 kHz even at the highest threshold of '
              f'the scan): {", ".join(f"VMM {c} ch {v}" for c, l in NUMS["masks_hvm"].items() for v in l)}.')
pic(s, FIG + 'raise_chips.png', 0.3, 1.25, w=8.6, h=4.6)
side(s, [dict(t='How many had to go up?', head=True, size=16),
         dict(t=f'{NUMS["raised_total"]} of 1152. Very different by chip: 2 on VMM 8, 43 on VMM 14'),
         dict(t='When do we mask?', head=True, size=16),
         dict(t='When all trim steps are taken back (trim 0) and it is still above 50. This never happened'),
         dict(t='Or when it bursts: above 10 000 hits/s even at the highest threshold of the scan. 5 channels'),
         dict(t='Result', head=True, size=16),
         dict(t='The loudest chips come back to about 1000 hits/s')], x=9.0, w=3.95, h=4.6, size=14)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The final setting: every channel at its chip\'s level, except the loud ones, lifted just enough.')

CA = NUMS['ch_after']
s = new_slide('Step 5: Check at the Working Voltage',
              f'Left: noise of every channel with the final setting at HV 200 V, read on its own measured curve of the 14 Dec scan '
              f'({CA["n"]} channels, 5 masked). Sum {CA["total"] / 1e3:.1f} kHz, median {CA["median"]:.1f}, 90 % below {CA["p90"]:.0f} hits/s. '
              'Right: 60 s count with the HV at the operating point (420/720, 430/730, 430/730 V), all chips together, 14 Dec (noise_probe.py): '
              '9.8 kHz. The difference also contains real particles; it is not split. The higher voltage does not make the electronics quieter. What the '
              'calibration does to the muons: "Every Knob We Turned".')
pic(s, FIG + 'final_noise.png', 0.35, 1.3, w=6.7)
text(s, 7.3, 1.25, 5.6, 4.6, [dict(t='What we have now (at 200 V)', head=True, size=16),
         dict(t='Every channel is below 50 hits/s'),
         dict(t=f'All channels together: {CA["total"] / 1e3:.1f} kHz'),
         dict(t='Why check again?', head=True, size=16),
         dict(t='At 200 V the chamber does not amplify. In a run it does: a channel could start to burst'),
         dict(t='So we put the working voltage (420-430 V on the mesh) and count for 60 s'),
         dict(t='Result', head=True, size=16),
         dict(t=f'9.8 kHz, about {9800 / CA["n"]:.0f} hits/s per channel', b=True),
         dict(t='A little more than at 200 V: the voltage does not make the chips quieter. The total stays small, so no channel is bursting')],
     size=14, space=5)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The calibration holds at the working voltage. Now we write it to the chips and take data.')

s = new_slide('What Each Step Writes, and Where', backup=True, notes=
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

s = new_slide('What Is Inside an Exception File', backup=True, notes=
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

divider('3. The Threshold on a Muon')

s = new_slide('Where Is Our Threshold, in ADC?',
              'VMM 8 channel 40, all recorded hits with the HV on, REF setting (gain 4.5), weekend of 19-22 Nov. The wall is made of noise hits that just pass '
              f'the threshold; its centre is at {LN["wall40"][0]:.1f} ADC. Zero signal (pedestal) of the same channel: {LN["wall40"][1]:.1f} ADC, test-pulser run of '
              f'29 Nov. Difference {LN["wall40"][2]:.1f} ADC. The curve is read back from the audit figure (calib/fig_spectra.png), good to ~1 ADC. This '
              'channel is set at 21 mV; mV and ADC are not the same number in general (next slide: 1.1-1.2 ADC per mV on average, less on this '
              'channel). Click: zero signal.')
pics, groups = frames(s, 'wall', 2, 0.3, 1.25, 8.4, 4.368)
side(s, [dict(t='Why ADC?', head=True, size=16),
         dict(t='We set the threshold in mV, but the chip writes a muon in ADC. To compare them we need one scale'),
         dict(t='The wall', head=True, size=16),
         dict(t='Below the threshold nothing is recorded. Just above it: noise hits. So the wall IS the threshold'),
         dict(t='The zero', head=True, size=16),
         dict(t='The ADC does not start at 0: no signal reads 49 here (next slide: how we know)'),
         dict(t='70 \u2212 49 = 21 ADC above zero', b=True, c=RED)], x=8.95, w=4.0, h=4.65, size=14)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'On this channel the threshold is 21 ADC above zero signal. The 70 we see in the data. How do we know the 49?')
click_groups(s, groups)

PU = LN['puls40']
s = new_slide('How We Find the Zero: the Test Pulser',
              f'Pulser run of 29 Nov on the stand, gain 4.5, HV off, VMM 8 (pedestal_measure.py does the same today). Internal test pulse (st 1) on every third '
              f'channel, ~10.8 kHz, 2 s; neighbour read-out on (sng 1); chip thresholds +40 sdt counts so that noise does not fire channels. Three runs, so that '
              f'every channel is a neighbour. Left: ch 39 pulsed at setting 80, {PU["n"]} read-outs of ch 40. Right: averages over both neighbours (39 and 41 pulsed) at 80 '
              f'and 160: {PU["m80"]:.1f} and {PU["m160"]:.1f}; straight line to 0: {PU["ped"]:.1f} ADC. With the chambers at 200 V: 49.7. '
              'Neighbour read-out is OFF in cosmic runs. Click: the two pulse sizes.')
pics, groups = frames(s, 'puls40', 2, 0.3, 1.2, 9.4, 3.79)
side(s, [dict(t='The problem', head=True, size=16),
         dict(t='A channel with no signal does not fire, so it writes nothing'),
         dict(t='The trick: neighbour read-out', head=True, size=16),
         dict(t='When a channel fires, the chip can also read the two next to it'),
         dict(t='We pulse ch 39: ch 40 is read with no pulse of its own')], x=9.8, w=3.25, h=4.0, size=14)
text(s, 0.5, 5.05, 12.2, 0.85, [dict(t='A little of the pulse leaks to the neighbour (52, then 55 ADC for a twice bigger pulse). The straight line removes it: 49 with no '
                                   'pulse. Only ADC values are used here: no mV, no formula. Used for this test only, not in cosmic runs.', bullet=False, size=14, c=DARK)])
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Channel 40: wall 70 (from the data) \u2212 zero 49 (from the pulser) = 21 ADC. And the other channels, and the mV?')
click_groups(s, groups)

s = new_slide('All of det2: Do the mV and the ADC Agree?',
              f'det2 at P2_MID, 13 configurations of 17-22 Nov (4 gains, 3 noise targets each, plus REF = our setting); each point is the '
              f'median over the ~380 channels. Straight line through the points: {TN["slope"]:.2f} ADC per mV, '
              f'{TN["intercept"]:.1f} ADC at 0 mV. Channel by channel the audit of 29 Nov found 1.11 ADC per mV, so quote '
              '1.1-1.2 (17 mV -> 19-20 ADC). Zero = test-pulser run of 29 Nov, not used in the line. 17 mV = median of the six chips of det2, whose levels go '
              f'from 14 to 20 mV. Wall {NUMS["edge_adc"]:.1f}, zero {NUMS["ped_adc"]:.1f}; the median of the differences channel by channel is {NUMS["thr_adc"]:.1f} ADC.')
pic(s, FIG + 'rulers.png', 0.3, 1.25, w=8.5)
side(s, [dict(t='One point = the typical channel', head=True, size=16),
         dict(t='of ~380 channels, at one setting'),
         dict(t='From the data (ADC)', head=True, size=16),
         dict(t='Our setting (star): wall at 64, zero at 44'),
         dict(t='About 21 ADC above zero, the same as channel 40', b=True, c=RED),
         dict(t='From what we set (mV)', head=True, size=16),
         dict(t='Our setting: 17 mV, the middle of the 6 chips'),
         dict(t='The line: 1 mV = 1.2 ADC, so 17 x 1.2 = 20 ADC'),
         dict(t='The 1.2 is measured here, not taken from the design of the electronics')], x=9.0, w=3.95, h=4.6, size=14)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Two independent ways, one answer: the threshold is about 21 ADC above zero. And how big is a muon?')

s = new_slide('How Big Is a Muon Compared With the Threshold?',
              f'det2 at P2_MID, REF runs of 19-22 Nov: largest pad of every muon found at the predicted place, minus the pedestal of its channel '
              f'({NUMS["mu_n"]} muons, median {NUMS["mu_med"]:.0f} ADC; plot cut at 600). The {NUMS["muon_adc"]:.0f} ADC is the median over the '
              f'channels of the channel medians, the same way as the {NUMS["thr_adc"]:.1f} ADC of the threshold. Channels have slightly different thresholds, so a '
              'few entries lie below the red line. Muons below threshold are not in the plot: the VMM never recorded them. All steps of the 0.14 in the '
              'backup "The 0.14 in Numbers"; range 0.131-0.150.')
pic(s, FIG + 'muon_adc.png', 0.3, 1.25, w=8.5)
side(s, [dict(t='The same scale as before', head=True, size=16),
         dict(t='ADC, with zero signal now at 0'),
         dict(t='Two numbers', head=True, size=16),
         dict(t=f'Threshold: {NUMS["thr_adc"]:.0f} ADC (last slides)'),
         dict(t=f'Typical muon: {NUMS["muon_adc"]:.0f} ADC'),
         dict(t=f'{NUMS["thr_adc"]:.0f} / {NUMS["muon_adc"]:.0f} = 0.14', b=True, c=RED),
         dict(t='What it means', head=True, size=16),
         dict(t='A muon smaller than 14 % of a typical one is lost. This is the red line of slide 4')], x=9.0, w=3.95, h=4.6, size=14)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The threshold is 0.14 of a typical muon. How many muons are smaller than that? (part 4)')

s = new_slide('The 0.14 in Numbers', backup=True, notes=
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

s = new_slide('The Threshold Loss Grows Steadily', backup=True, notes=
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

s = new_slide('Signal Over Noise Is What Counts', backup=True, notes=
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

s = new_slide('Measured: More VMM Gain Does Not Help', backup=True, notes=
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

s = new_slide('Measured: More Avalanche Gain Does Help', backup=True, notes=
              'det1 at P2_OUT, stand runs 268-388; avalanche gain of each pad from the Fe55 map of 9 Sep (VMM); 4 groups '
              'of pads, ~2300 muons each, same chips, same settings. The difference holds within every chip (4.5 +- '
              '1.0 points). Control: the same pads on the DREAM bench lose 2.9 -> 1.8 %, nearly flat.')
pic(s, FIG + 'silent_vs_gain.png', 0.3, 1.3, w=7.2, h=4.5)
side(s, [dict(t='The test', head=True, size=16),
         dict(t='Same chamber, same electronics, same threshold'),
         dict(t='Only the avalanche gain of the pad changes (the chamber is not uniform)'),
         dict(t='The result', head=True, size=16),
         dict(t='From the lowest to the highest gain group, 1.7x: the loss halves, 13.5 -> 6.8 %'),
         dict(t='On DREAM (low threshold) the same pads hardly differ')], x=7.9, w=5.0, h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'This is frame 3 of the cartoon, measured: more charge on the pad, fewer silent '
       'muons.')

s = new_slide('Every Knob We Turned', backup=True, notes=
              'Lower threshold: weekend grid 19-22 Nov, noise targets 50 / 10 / 2 Hz and global scan K. VMM gain: '
              'previous slide. Mesh: capped at 430 V (sparks, mesh detachment risk). Drift: drift-400 test, 830 V '
              'runs 425-451 vs 730 V runs 452-465 the same week, funnel analysis on lxplus. Re-trim: v1 vs v3, '
              'runs 466-494, 14-15 Dec.')
plain_table(s, 0.45, 1.35, [2.6, 3.4, 2.0], [
    ['Knob', 'What happened', 'Verdict'],
    ['Lower threshold', 'every channel at its 50 hits/s point, ~3 mV lower: silent 13.8 -> 12.6 % (+-0.8)', [('~1 pt', {'c': AMBER, 'b': True})]],
    ['VMM gain', 'noise grows with it (and faster at 9 mV/fC)', [('no gain', {'c': RED, 'b': True})]],
    ['Mesh voltage', '430 V is the maximum we accept', [('blocked', {'c': RED, 'b': True})]],
    ['Drift field 830 V', 'IN and OUT unchanged, MID 2.3 points worse', [('no gain', {'c': RED, 'b': True})]],
    ['Re-calibration', 'noise 66x lower, muons lost unchanged (P2_MID 16.9 -> 16.5 %, +-0.6)', [('no gain', {'c': RED, 'b': True})]],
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

s = new_slide('Have We Reached the Limit of the Electronics?', backup=True, notes=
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

s = new_slide('Open Points and Next Actions', backup=True, notes=
              'Order = what can change the conclusion first. Noise scans need only LV and a cable unplugged; no HV.')
table(s, 0.45, 1.3, 12.4, [0.5, 4.6, 4.8, 2.5], [
    ['', 'Action', 'What it decides', 'Needs'],
    ['1', 'Noise scan with the detector cable unplugged, and at the lowest gain',
     'Is the noise the chip + cable (limit) or the chamber / pickup (fixable)?', '~1 h on the stand, HV off'],
    ['2', 'P2_OUT loses ~45 % of the muons since mid-December (8.5 % in November), with the old and the new file',
     'Hardware: connectors, gas or HV cables?', 'check on the stand'],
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

s = new_slide('The Pedestal: Measured, Not Assumed', backup=True,
              notes=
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
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The zero of the pulse height is measured on every chip. The threshold = the wall minus this zero.')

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
prs.core_properties.title = 'The VMM Cosmic Stand: Calibration and Efficiency Limits'
prs.save(OUT)
print('saved', OUT, len(prs.slides), 'slides')
