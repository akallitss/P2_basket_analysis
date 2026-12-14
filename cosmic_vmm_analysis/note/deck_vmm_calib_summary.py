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
stat(s, 8.8, 1.35, 3.9, '~1.3 pts', 'all that is left to win\non the electronics side', color=GREY)
for i, (h, b) in enumerate([
        ('Calibration: done and repeatable',
         'Every channel sits at the same noise rate (50 hits/s) above its own baseline. Baselines did not move in '
         '2 weeks; pedestals are measured, not assumed.'),
        ('The limit is signal over noise',
         'The threshold is set by the noise. Muons smaller than ~0.14 of a typical muon are lost. Measured: pads '
         'with more avalanche gain lose half as many.'),
        ('Every electronics knob tried',
         'Lower threshold: noise floods. More VMM gain: noise grows too. Re-trim: same answer. Drift 830 V: no '
         'gain.'),
        ('What would move it',
         'More charge on the pad (new board, thicker gap): up to ~94-95 %. Or less noise: the one test not yet '
         'done.')]):
    card(s, 0.6 + i * 3.08, 3.3, 2.95, 3.25, h, [b], size=13)

# ================================================================ part 1
divider('1. How a VMM Channel Sees a Muon')

s = new_slide('One Channel: Baseline, Noise, Threshold',
              'Cartoon. Typical numbers from the 16 Nov noise scan: baseline ~165 mV, noise sigma ~3 mV, threshold '
              '~12.5 mV above the baseline (median channel at 50 noise hits/s). The pulse shape is a 200 ns '
              'peaking-time shaper. Click: threshold, a normal muon, a small muon.')
pics, groups = frames(s, 'chan', 4, 0.3, 1.25, 8.3, 4.6)
side(s, [dict(t='What the chip does', head=True, size=16),
         dict(t='The channel output sits at a baseline, with noise on top'),
         dict(t='A hit is written when the output crosses the threshold'),
         dict(t='The threshold has to sit above the noise, or the chip records noise all the time'),
         dict(t='What we lose', head=True, size=16),
         dict(t='A muon whose pulse stays below the threshold leaves no hit: a silent muon')], h=4.6)
kb = keybox(s, 0.6, 5.95, 12.1, 0.62, 'The threshold is a compromise between noise (too low) and lost small muons '
            '(too high).')
click_groups(s, groups)

s = new_slide('Why the Threshold Cannot Go Lower',
              'Measured, not a model: 16 Nov fast scan (HV off), one channel of VMM 3 picked as typical (its 50 Hz point '
              'is at 13.1 mV, chamber median 12.5 mV). Every point is a 15 s count of noise hits at one threshold. '
              'Click: the threshold we choose.')
pics, groups = frames(s, 'noise', 2, 0.3, 1.25, 8.0, 4.6)
side(s, [dict(t='How to read it', head=True, size=16),
         dict(t='Move the threshold away from the baseline: the noise rate falls very fast'),
         dict(t='We place each channel where it gives 50 noise hits per second'),
         dict(t='Why so steep', head=True, size=16),
         dict(t='The noise is Gaussian: 3 mV is one sigma'),
         dict(t='One sigma lower = ~20x more noise hits, on every channel')], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The noise fixes the threshold: ~12 mV above the baseline, i.e. about 4 sigma of '
       'the noise.')
click_groups(s, groups)

s = new_slide('64 Channels, One Chip Threshold: Why We Need Trims',
              'Measured baselines and noise of 14 channels of VMM 3 (16 Nov map). Before 13 Nov the stand ran with one '
              'threshold per chip and 276 masked channels. Trims: measured 0.97-1.25 mV per step, 31 steps (~33 mV); '
              'sdt: 0.73-0.81 mV per count. Click: the same channels with trims.')
pics, groups = frames(s, 'trim', 2, 0.3, 1.25, 8.0, 4.6)
side(s, [dict(t='Three knobs in the chip', head=True, size=16),
         dict(t=[('sdt', {'b': True}), (': one threshold per chip (0.77 mV per count)', {})]),
         dict(t=[('sd', {'b': True}), (' (trim): lowers one channel, 0-31 steps of ~1.1 mV', {})]),
         dict(t=[('sm', {'b': True}), (' (mask): switches one channel off', {})]),
         dict(t='Why trims', head=True, size=16),
         dict(t='Baselines differ by several mV from channel to channel'),
         dict(t='Without trims: some channels are noisy, others deaf'),
         dict(t='With trims: spread 3.8 mV -> 0.7 mV rms; masks 276 -> 1')], h=4.6)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'Trims put every channel at the same distance from its own noise, so no channel has '
       'to be masked.')
click_groups(s, groups)

# ================================================================ part 2
divider('2. The Calibration, Step by Step')

s = new_slide('Five Steps, Then Configure the Chip',
              'Code: DAQ_Control_VMM_Beam/vmm_monitor_tool/ (vmm_monitor.cpp + build.sh, vmm_monitor_scan.py, '
              'vmm_trim.py, fastscan/fast_ratescan.py, noise_ratefit.py, ref_retrim.py, noise_probe.py). '
              'Work folder on the DAQ box: ~/trim_work/ (outputs in ~/trim_work/out/<date>/). About 1-1.5 h in all. '
              'Rule: calibrate with all six HV channels at 200 V (chambers biased, no gain). Click through the steps.')
steps = [
    ('1  Read the baselines', 'vmm_monitor (our C++ tool,\nchip monitor output)', '~9 min'),
    ('2  Equalise', 'trims: every channel at the\nsame mV above its baseline', 'minutes'),
    ('3  Noise-rate scan', 'fast_ratescan.py, HV at 200 V:\n29 thresholds, 15 s each', '~35 min'),
    ('4  Target', 'each channel where its noise\n= 50 hits/s -> new ext file', 'seconds'),
    ('5  Check at operating HV', '60 s capture: bursting\nchannels masked -> _hvm file', '~2 min'),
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
text(s, 0.5, 4.75, 12.3, 0.6, [
    dict(t='What changes a calibration: a new chip or hybrid, another gain or peaking time, a different chamber on the '
           'chip (layout change), new firmware. What does not: time alone (baselines stable to 0.0 +- 1 mV over 2 '
           'weeks, 1 Dec check).', size=13, bullet=False, c=GREY)])
plain_table(s, 0.5, 4.55 + 0.75, [2.9, 2.6, 2.2, 2.4, 2.2], [
    ['Every channel, after it', 'baseline', 'noise sigma', 'threshold', 'trim / mask'],
    ['typical (16 Nov)', '~165 mV (1 mV steps)', '2.5-3.7 mV', '12.5 mV above baseline', '0-31 / 1 mask'],
], size=12, row_h=0.36)
click_groups(s, sh_groups[1:])

s = new_slide('What Each Step Writes, and Where',
              'Paths on the DAQ box dedippcy245. config_ext = /local/p2/p2testbench/TestBenchCERN/config_ext/ (this '
              'folder IS the GUI drop-down: a file dropped there appears within seconds). File names: '
              'p2b-config-cern-ext_gain<g>_peaktime200_opt_cosmic_<tag>.txt.')
table(s, 0.45, 1.3, 12.4, [2.6, 3.6, 6.2], [
    ['Step', 'Tool', 'Writes'],
    ['1 Baselines', 'vmm_monitor_scan.py map', '~/trim_work/out/<date>/map_start.json, map_end.json (baseline and '
                                              'threshold of every channel, mV)'],
    ['2 Equalise', 'vmm_monitor_scan.py equalize / refine', 'config_ext/..._eq*.txt (trims only)'],
    ['3 Noise scan', 'fastscan/fast_ratescan.py --hv 200', '~/trim_work/out/<date>/point_NN.json (counts per channel '
                                                         'per point), run.log, fit_*.json (noise_ratefit.py)'],
    ['4 Target', 'fastscan/ref_retrim.py (REF recipe)', 'config_ext/..._trimmed_Km18_v<N>.txt: sdt per chip + sd trim '
                                                       'per channel + masks'],
    ['5 Check', 'noise_probe.py / cosmics_prep.py', 'config_ext/..._v<N>_hvm.txt (= step 4 + masks of channels that '
                                                    'burst with HV on)'],
    ['Pedestal', 'pedestal_measure.py (test pulser)', '/local/p2/data/pedestal_tests/<date>/summary.json + maps; '
                                                       'reference_20261129 (gain 3 / 4.5 / 6, HV 0 and 200 V)'],
    ['Each run', 'daq_control.py', 'run folder: run_config.json + a copy of the applied ext file'],
], size=12, row_h=0.56)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'The chip cannot be read back: what is in it = the base YAML + the last ext file '
       'applied. That is why every run keeps a copy.', size=14)

s = new_slide('What Is Inside an Exception File',
              'Real lines from ..._target50_p2_rt3.txt (16 Nov). Grammar: Sys s Bec b Hyb h Vmm v Reg <register> '
              'Field <field> <value>. Chip number = 2 x hybrid + vmm. Only lines that differ from the base YAML are '
              'listed. The trim is written bit-reversed (the chip wants it that way; vmm_trim.py does it and writes the '
              'real trim in the comment).')
lines = [
    ('Sys 0 Bec 0 Hyb 0 Vmm 0 Reg bank1spi2   Field sdt  6', 'global threshold, high part'),
    ('Sys 0 Bec 0 Hyb 0 Vmm 0 Reg bank1spi1   Field sdt 44', 'global threshold, low part:  sdt = 64 x 6 + 44'),
    ('Sys 0 Bec 0 Hyb 1 Vmm 0 Reg channel[00] Field sd  5   # trim 20', 'trim of one channel (5 = 20 bit-reversed)'),
    ('Sys 0 Bec 0 Hyb 0 Vmm 1 Reg channel[20] Field sm  0', 'mask bit of one channel (1 = off)'),
    ('Sys 0 Bec 0 Hyb 2 Vmm 0 Reg channel[36] Field sl  1', 'per-channel bit: cures the blind blocks (VMM 4/7/9)'),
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
text(s, 0.5, 5.0, 12.3, 0.8, [dict(t='A REF file has ~1400 such lines: 20 chips x (sdt) + ~1150 trims + masks + gain '
                                     '(sg) and peaking time (st) of each chip.', size=13, bullet=False, c=GREY)])
keybox(s, 0.6, 5.95, 12.1, 0.62, 'One text file per configuration, readable by eye: the configuration of the stand is '
       'its file name plus that file.', size=14)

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
keybox(s, 0.6, 5.95, 12.1, 0.62, 'With the measured pedestal the threshold sits at 0.14 of the typical muon signal '
       '(0.13-0.15).')

s = new_slide('Calibration History of the Stand',
              'v1 = trimmed_Km18_v1(_hvm), 13-16 Nov, HV off, old PC, det2 on VMM 8-13. Used for every REF run since. '
              'v2 = built 10 Dec from the 1 Dec 200 V scan (det5 at MID), never run (det5 was taken off the stand). '
              'v3 = 14 Dec, 200 V scan with det2 back at MID (layout of before 23 Nov), same REF recipe, v1_hvm burst '
              'masks carried over (20 masks). Gate = 60 s of noise at the operating HV before any run.')
ev = [('13 Nov', 'Trims work', 'v1: equalised, 276 -> 1 mask; blind blocks cured (sl 1)'),
      ('16 Nov', 'Fast noise scan', 'all chips in 35 min; every channel at 50 Hz'),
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

# ================================================================ part 3
divider('3. What Limits the Efficiency')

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
    ['Lower threshold', 'already at the noise baseline; lower = channels flood or must be masked', [('blocked', {'c': RED, 'b': True})]],
    ['VMM gain', 'noise grows with it (and faster at 9 mV/fC)', [('no gain', {'c': RED, 'b': True})]],
    ['Mesh voltage', '430 V is the maximum we accept', [('blocked', {'c': RED, 'b': True})]],
    ['Drift field 830 V', 'IN and OUT unchanged, MID 2.3 points worse', [('no gain', {'c': RED, 'b': True})]],
    ['Re-calibration', 'baselines unchanged; v3 for the new layout', [('running', {'c': AMBER, 'b': True})]],
    ['Bad read-out pads', 'VMM 10 (hybrid H5) + 11:48', [('+1.1 pts', {'c': GREEN, 'b': True})]],
], size=12, row_h=0.6)
pic(s, FIG + 'drift830.png', 8.75, 1.3, w=4.2, h=3.4)
caption(s, 8.8, 4.7, 4.1, 'Drift 830 V vs 730 V, same week (1 Dec)', size=11)
keybox(s, 0.6, 5.95, 12.1, 0.62, 'No operating setting of the electronics left that wins muons; only the read-out '
       'repairs (~1 point).')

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
    'Thresholds sit on the noise, every channel calibrated',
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
keybox(s, 0.6, 5.95, 12.1, 0.62, 'At today\'s noise we are at the limit of the electronics. The noise is the last '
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
s = new_slide('Tuning on the Measured Rate', backup=True,
              notes='16 Nov, HV off, gain 4.5. Pass 1/2: thresholds placed from the baseline map (1 mV monitor steps -> '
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
