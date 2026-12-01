#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pedagogical weekly-meeting deck: "Understanding the det2 efficiency" (P2 Weekly Meeting, Dec 2026).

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
        settext('det2 Efficiency: Where the Muons Go, How to Get Them Back')
    elif 'November' in old:
        settext('Wednesday, 2 December 2026')
title_slide.notes_slide.notes_text_frame.text = (
    'Goal of this talk: show, in simple terms, that we understand where det2 loses muons on the DREAM cosmic bench '
    'and on the VMM stand, which effects matter (pillars, drift gap, gain, threshold), and what we can still improve. '
    'It closes the det2 studies of 24-29 Nov and hands over to the VMM / board-design discussion.')

# ================================================================ the story in one slide
s = new_slide('The Story in One Slide',
              'DREAM: det2_long_repos (25 Nov, 430/730 V, 40,530 muons), live-area efficiency 95.9 %. VMM: cosmic stand, '
              'P2_MID, 19-22 Nov, 49,482 tagged muons, 13.8 % silent. Reachable: stage 60 with the possible steps only '
              '(mesh stays at 430 V, thresholds stay at the noise floor).')
stat(s, 0.7, 1.45, 3.9, '96 %', 'det2 on the DREAM cosmic bench\n(muons with a hit)', color=NAVY)
stat(s, 4.75, 1.45, 3.9, '86 %', 'the same det2 on the VMM stand', color=RED)
stat(s, 8.8, 1.45, 3.9, '~93–95 %', 'reachable with the VMM\nwith a new board', color=GREEN)
for i, (h, b) in enumerate([
        ('We know where every lost muon goes',
         'Pillars that hold the mesh, a drift gap that is not the same everywhere, gain that varies along the '
         'chamber, and the electronics threshold. Each one is measured, not guessed.'),
        ('The VMM loses more because its threshold is higher',
         'Same chamber, same muons: the VMM needs 14 % of a typical signal, DREAM only 2.5 %. The small signals '
         'are cut. There is no hidden VMM problem.'),
        ('The biggest lever is the board itself',
         'Smaller pillars further apart, and possibly a thicker drift gap. Mesh voltage and VMM thresholds are '
         'already at their limits.')]):
    card(s, 0.7 + i * 4.05, 3.35, 3.85, 2.95, h, [b], size=14)

# ================================================================ part 1
divider('1. How We Measure the Efficiency')

s = new_slide('The Cosmic Bench: Did det2 See the Muon?',
              'M3 tracker: two planes above and two below. Efficiency = closest CC-20 cluster within 20 mm of the track, '
              'with the event-mixing accidental subtraction (0.9 %). Live area: trimmed pad-to-M3 alignment, 2 mm guard '
              'at dead pads and at the outer edge; connectors 1 and 10 are not read (the bench reads 8 of 10). '
              '322 of 1280 pads are outside the denominator.')
pic(s, FIG + 'bench.png', 0.5, 1.35, w=6.6, h=5.3)
text(s, 7.4, 1.4, 5.4, 5.3, [
    dict(t='The recipe', head=True, size=17),
    dict(t='A cosmic muon crosses a tracker (M3) above and below det2'),
    dict(t='The tracker tells us where the muon crossed det2'),
    dict(t='Did det2 give a signal within 20 mm of that point?'),
    dict(t='Efficiency = muons with a hit / all muons', b=True),
    dict(t='Fair counting', head=True, size=17),
    dict(t='Only muons crossing a working part of det2 count (dead pads and unread connectors are left out)'),
    dict(t='Random hits that happen to be nearby are subtracted (0.9 %)'),
    dict(t='Data', head=True, size=17),
    dict(t='25 Nov, 7.6 hours, 40 530 muons, mesh 430 V, drift 730 V', c=GREY),
], size=15, space=5)

s = new_slide('How a Micromegas Sees a Muon',
              'Drawing not to scale (the amplification gap is ~30x thinner than drawn). Primary clusters: fitted '
              'n_c = 2.84 /mm (stage 60 model). Drift time across the nominal zone 118 ns at 430/730 V (stages 48, 51).')
pic(s, FIG + 'micromegas.png', 0.4, 1.35, w=7.6, h=4.9)
text(s, 8.2, 1.4, 4.7, 5.0, [
    dict(t='Four things to remember', head=True, size=17),
    dict(t=[('Few electrons: ', {'b': True}), ('a muon leaves only ~12 small clusters in 4 mm, so the signal size '
                                              'changes a lot from one muon to the next', {})]),
    dict(t=[('Drift: ', {'b': True}), ('the electrons need ~120 ns to reach the mesh; a thicker gap means more '
                                       'electrons but a slower signal', {})]),
    dict(t=[('Avalanche: ', {'b': True}), ('only under the mesh, between the pillars; above a pillar there is '
                                           'no amplification', {})]),
    dict(t=[('A hit ', {'b': True}), ('= signal above the electronics threshold', {})]),
], size=15, space=8)
keybox(s, 0.6, 6.15, 12.1, 0.55, 'Anything that makes the signal smaller can push a muon below the threshold: '
                                 'that is how we lose muons.')

# ================================================================ part 2
divider('2. Where the Muons Go')

s = new_slide('96 % Found: Where Do the Other 4 % Go?',
              'Stage 59 budget, all connectors, DREAM hit rule (no hit pad within 22 mm: 3.97 %). Small pillars = '
              'excess near the measured 3 mm lattice; weak signal = no pad above threshold far from any pillar '
              '(Landau low tail plus a ~2 % floor of zero-signal tracks whose origin is open); elsewhere = a pad fired '
              'somewhere else in the event (mostly tracker pointing / second particle); big pillars = inside the '
              'fitted big-pillar discs.')
pic(s, FIG + 'budget_dream.png', 0.5, 1.4, w=7.4, h=3.9)
text(s, 8.2, 1.4, 4.7, 5.0, [
    dict(t='The 4 % lost, in four groups', head=True, size=17),
    dict(t=[('Small pillars 1.6: ', {'b': True, 'c': RED}), ('the muon crossed right above a pillar', {})]),
    dict(t=[('Weak signal 1.3: ', {'b': True, 'c': AMBER}), ('far from pillars, too few electrons (and a small '
                                                             'zero-signal group we still do not understand)', {})]),
    dict(t=[('Elsewhere 0.9: ', {'b': True, 'c': GREY}), ('det2 fired, but far from the predicted point: '
                                                         'mostly the tracker, not det2', {})]),
    dict(t=[('Big pillars 0.2: ', {'b': True, 'c': GREY}), ('the 5 large supports', {})]),
], size=15, space=8)
keybox(s, 0.6, 5.75, 12.1, 0.8, 'The largest single loss is the small pillars. The next slides show why, and why '
                                'it matters even more for the VMM.')

s = new_slide('Loss 1: The Pillars Cast a Shadow',
              'Schematic. Pillars: 0.8 mm drawn diameter, Saclay mask. The P2 signal electrons hit the wheels at a median '
              '13 deg (8-18 deg, CLAUDE.md section 10); vertical cosmics are the worst case for the shadow.')
pic(s, FIG + 'shadow.png', 0.6, 1.35, w=12.1, h=4.15)
text(s, 0.7, 5.55, 12.0, 1.3, [
    dict(t='Pillars (0.8 mm) hold the mesh. Electrons that drift onto a pillar get no avalanche: they are lost.'),
    dict(t='A vertical muon right above a pillar loses everything. An inclined muon spreads its electrons over ~1 mm '
           'and loses only part: a smaller signal, which DREAM still sees but a higher threshold may not.'),
], size=15, space=4)

s = new_slide('The Pillars Were Not Where the Drawing Said',
              'Stage 41: 2D Fourier of the positions of vertical no-hit tracks over all wavelengths and directions '
              '(40,680 trials, noise ceiling 4.6 sigma): 2.60 mm row spacing in three directions 60 deg apart, 9-10 '
              'sigma = triangular lattice of pitch 3.003 mm; the Gerber 4 mm lattice has no power. Same lattice and '
              'phase on the 24 Nov series and on det1 (same Saclay film); absent on det5 (CERN bulk). Microscope check '
              'still pending.')
pic(s, FIG + 'lattice.png', 0.5, 1.35, w=6.6, h=4.6)
text(s, 7.4, 1.4, 5.5, 4.7, [
    dict(t='How we found out', head=True, size=17),
    dict(t='Tests on the drawn pattern (every 4 mm) showed no shadow at all'),
    dict(t='So we asked the data, without any drawing: "is there any repeating pattern in where muons are '
           'missed?"'),
    dict(t='Answer: yes, a pattern every 3.0 mm, in three directions, very clearly (10 σ)'),
    dict(t='The same pattern is on det1 (same mask film), and absent on det5 (CERN-made)'),
    dict(t='Lesson', head=True, size=17),
    dict(t='Measure the geometry from the data first; a test on the wrong pattern only rules out that pattern'),
], size=15, space=6)
keybox(s, 0.6, 6.15, 12.1, 0.55, 'Pillars every 3 mm instead of 4 mm: they cover 6.5 % of the area instead of '
                                 '3.6 %.')

s = new_slide('The Shadow Is Deepest for Vertical Muons',
              'Stage 41 folded maps, det2_long_repos, interior tracks, measured 3.0 mm lattice (pad frame). Vertical: '
              '27 % no hit within 0.25 mm of a pillar centre against 1.5 % far away. Integrated over this run: 1.7-2.2 '
              'points. Profile vs angle in backup.')
pic(s, FIG + 'folded_nohit.png', 0.5, 1.3, w=12.3, h=3.9)
text(s, 0.7, 5.3, 12.0, 1.5, [
    dict(t='Each map: all muons folded onto one pillar (centre of the map). Red = muons with no hit.'),
    dict(t=[('Vertical muons: ', {'b': True}), ('27 % lost right above a pillar, 1.5 % far away. ', {}),
            ('Inclined (≥ 16°): ', {'b': True}), ('the shadow almost disappears.', {})]),
    dict(t='P2 electrons arrive at ~13°: our vertical cosmics are the pessimistic case.', c=GREY),
], size=15, space=4)

s = new_slide('Stronger Drift Field, Smaller Shadow',
              'Stage 42 on the 24 Nov drift scan (mesh 430 V): vertical-track shadow (no-hit near minus far, '
              'r_eff fit with 0.72 mm pointing). The dead radius moves with the signal margin: 0.70 mm at low field or '
              'gain, 0.23 mm at 800-1200 V/cm, 0.18-0.33 mm at the nominal point depending on the day. Drift at 830 V: '
              '+0.9 (fit) to +1.8 (single points) at a VMM-like threshold on the bench; not tested on the VMM stand.')
pic(s, FIG + 'field.png', 0.5, 1.35, w=6.9, h=4.6)
text(s, 7.7, 1.4, 5.2, 4.8, [
    dict(t='Why', head=True, size=17),
    dict(t='Near a pillar the electrons have to find their way to a mesh hole; a stronger drift field pushes them '
           'through'),
    dict(t='The "dead" ring around each pillar shrinks from 0.7 mm to 0.23 mm'),
    dict(t='The same voltages on two days gave 1.6 or 3.3 points: the shadow depth also depends on the day '
           '(gas, charging)'),
    dict(t='What it gives', head=True, size=17),
    dict(t='Drift electrode 730 → 830 V: +1 to +2 points on the bench'),
    dict(t='Free to try; not yet tested on the VMM stand', c=GREY),
], size=15, space=6)

s = new_slide('The Chamber Is Not Uniform',
              'Stage 49 per-pad decomposition, det2_long_repos. Drift gap from the pulse-to-pulse time spread, the '
              'micro-TPC pad pairs and the mean-pulse width, converted with the drift velocity measured in the chamber '
              '(0.6 % water, factor 1.11 on the dry-gas scale). Gain = amplitude divided by the primary charge and the '
              'local collection. Full maps in backup.')
pic(s, FIG + 'maps.png', 0.5, 1.3, w=12.3, h=4.4)
text(s, 0.7, 5.8, 12.0, 1.1, [
    dict(t=[('Drift gap: ', {'b': True}), ('~4.4 mm over most of det2, 3.7 mm in the centre, up to ~7 mm along a ridge '
                                           'on the left. Both faces moved apart.', {})]),
    dict(t=[('Gain: ', {'b': True}), ('± 30 % from place to place; about half of it from the 0.13 mm amplification '
                                      'gap varying by only ~6 µm.', {})]),
], size=15, space=4)

GAPNOTE = ('Source: AUDIT_det2_deformation_20261127.md sections 2-3, 8, 12; stages 44, 47, 48, 49, 51. ')
s = new_slide('How We Measured the Drift Gap: The Idea',
              GAPNOTE + 'Methods 1-3 use the 25 Nov long run (430/730 V, waveforms); methods 4-5 the 24 Nov drift-voltage '
              'scan (mesh 430 V, drift 430-955 V, 30 min per point, hit level).')
pic(s, FIG + 'gm_idea.png', 0.5, 1.4, w=5.2, h=4.4)
text(s, 6.0, 1.4, 6.9, 4.7, [
    dict(t='The idea', head=True, size=17),
    dict(t='Electrons need time to cross the drift gap: the thicker the gap, the longer they need'),
    dict(t='So if we can read that drift time from the muon signals, we know the gap'),
    dict(t='Five independent ways to read it', head=True, size=17),
    dict(t=[('1  ', {'b': True, 'c': RED}), ('The shape of the average pulse', {})]),
    dict(t=[('2  ', {'b': True, 'c': RED}), ('How spread out the arrival times are', {})]),
    dict(t=[('3  ', {'b': True, 'c': RED}), ('Two pads under one inclined muon', {})]),
    dict(t=[('4  ', {'b': True, 'c': RED}), ('How the signal time changes with the drift voltage', {})]),
    dict(t=[('5  ', {'b': True, 'c': RED}), ('How the signal size changes with the drift voltage', {})]),
], size=15, space=5)
keybox(s, 0.6, 6.15, 12.1, 0.55, 'Five different signals, two different runs: if they all agree, the map is real.')

def why(slide, lines, y=4.55, h=1.62):
    """'Why it works' box: the physics in plain words."""
    return card(slide, 0.6, y, 12.1, h, 'Why it works', lines, fill=PALENAVY, head_color=NAVY, size=14)


s = new_slide('Method 1: The Shape of the Average Pulse',
              GAPNOTE + 'Stage 47: mean pulse per region (sum of waveforms / sum of amplitudes on a 10 ns grid using '
              'the trigger fine time). Model: M(t) = box(T_d) (x) SER(t - t0), SER = ion tail (x) shaper, identical for '
              'every electron on a pad. Since SER is not known well enough, two places are compared: '
              'box(T_ref) (x) M_pad = box(T_pad) (x) M_ref, fit of T_pad, a free delay dt0 and a scale; T_ref = 125 ns '
              '(input). Ridge: 189 ns, dt0 -1.4 ns, residual 0.09 % of the peak; dt0 robust sd 5.4 ns over pads. Blind '
              'cross-check: variances add under convolution, T^2 = T_ref^2 + 12 (Var_pad - Var_ref). Weak point: a longer '
              'ion tail also widens the pulse, so the large-scale level of the final map comes from method 2. Left: '
              'drawing (CR-RC3-like single-electron pulse), not data. Right: per-pad drift time (stage 49 sl_T_fit).')
pic(s, FIG + 'gm_sum.png', 0.4, 1.25, w=6.6, h=3.2)
pic(s, FIG + 'gm_map_T.png', 7.2, 1.25, w=5.6, h=3.0)
caption(s, 7.2, 4.2, 5.6, 'Measured: drift time per pad from the average pulse', size=12)
why(s, ['Every electron that reaches the mesh makes the same small pulse. A muon pulse is the sum of these small '
        'pulses, arriving one after the other for as long as electrons keep arriving: the drift time.',
        'Thicker gap: they keep arriving longer, so the pulse is stretched, but it still starts at the same time. '
        'A cable delay would move the pulse, not stretch it.'])
keybox(s, 0.6, 6.27, 12.1, 0.46, 'Gives: the drift time everywhere, compared with the normal zone.', size=14)

s = new_slide('Method 2: How Spread Out the Arrival Times Are',
              GAPNOTE + 'Stage 47/49: per pulse, t_l20 = time where the leading edge crosses 20 % of its own amplitude '
              '(no walk). s68 = half the 16-84 % range, per pad after removing each pad\'s median (delays drop out), on '
              'single-pad events only (no other pad > 100 ADC within 25 mm: charge sharing would add a micro-TPC shift). '
              'T_s = T_ref x s68_pad / s68_ref, s68_ref = 21.0 ns (k = 0.168). Scaling: t_i - t0 = (z_i / gap) T_d with '
              'z_i / gap uniform, so the arrival pattern is one random pattern stretched by T_d; k is set by the cluster '
              'statistics (~12 clusters). Checked: k constant to 4 % for T_d 104-334 ns over 20 drift fields (stage 51); '
              'gap classes 0.94 / 1 / 1.17 / 1.54 vs T ratios 0.89 / 1 / 1.16 / 1.48. Extra jitter: noise < 1-2 ns, '
              'trigger < 0.5 ns, diffusion a few ns. This spread is the chamber time resolution.')
pic(s, FIG + 'gm_spread.png', 0.6, 1.25, w=4.4, h=3.2)
pic(s, FIG + 'gm_map_s.png', 6.6, 1.25, w=6.1, h=3.0)
caption(s, 6.6, 4.2, 6.1, 'Measured: spread of arrival times per pad (muons on a single pad)', size=12)
why(s, ['Each muon drops its few electron clusters at random heights. When a cluster is born near the mesh, the signal '
        'starts early; when they are all high up, it starts late. So the start time jumps from muon to muon.',
        'In a thicker gap it is the same random game over a longer distance: the jump grows with the drift time '
        '(16 % of it). Cables and electronics are the same for every muon, so they add no jumping.'])
keybox(s, 0.6, 6.27, 12.1, 0.46, 'Gives: a second, independent drift-time map; it matches method 1.', size=14)

s = new_slide('Method 3: Two Pads Under One Inclined Muon',
              GAPNOTE + 'Stage 48 ("micro-TPC"): two-pad events, peak-time difference vs the M3 slope along the pair; the '
              'antisymmetrised difference D is the drift part (a fixed delay cancels). The plateau needs a dilution '
              'factor from the model (diffusion, threshold): with wet-gas diffusion the nominal zone is 118 +- 3 ns '
              '(129 with dry-gas diffusion). Inclined two-pad fraction: 19.4 % in the ridge vs 8.1 % nominal.')
pic(s, FIG + 'gm_twopads.png', 0.5, 1.25, w=5.4, h=3.2)
pic(s, FIG + 'microtpc_left.png', 6.6, 1.25, w=5.6, h=3.0)
caption(s, 6.6, 4.2, 5.6, 'Measured: time difference of the two pads vs the track slope', size=12)
why(s, ['Electrons fall straight down. When a tilted muon crosses the border between two pads, the top of its track '
        'is above one pad and the bottom above the other. The electrons from the top fall the whole gap, so that pad '
        'fires later: by about half the drift time.',
        'The tracker tells us which way the muon leans, so we know which pad must be late. Lean the other way and '
        'the sign flips; a cable delay cannot do that.'])
keybox(s, 0.6, 6.27, 12.1, 0.46, 'Gives: the drift time in nanoseconds, not just relative: 118 ns in the normal zone.',
       size=14)

s = new_slide('Method 4: Signal Time vs Drift Voltage',
              GAPNOTE + 'Stage 44: 24 Nov drift scan, median peak time of the leading pad (A >= 300 ADC) per region '
              '(reg24) minus the zero-drift-field time t0 of that region (430/430 point: only charge made near the mesh, '
              't0 offsets rms 4.6 ns, so no electronics delay). Zones here: thin = reg24 12/13/16, normal = 11/17/20/22/23, '
              'ridge = 2/4; ratios averaged above 600 V/cm. Stage 44 converts with Magboltz to 3.3 / 4.0 / 5.8-6.1 mm.')
pic(s, FIG + 'gm_peak.png', 0.4, 1.25, w=6.2, h=3.2)
text(s, 6.9, 1.3, 6.0, 3.2, [
    dict(t='What we did', head=True, size=16),
    dict(t='Lowered the drift voltage step by step (24 Nov): the electrons drift slower and the signal peak '
           'comes later'),
    dict(t='"Time zero" of each zone: the run with no drift field, where only charge made at the mesh is seen'),
    dict(t='What we see', head=True, size=16),
    dict(t='A thicker zone is always delayed more, by the same factor at every field'),
], size=14, space=5)
why(s, ['Think of cars on roads of different lengths. Lower the speed limit and every car arrives later, but the car '
        'on the longest road loses the most time, always in proportion to its road. The road is the gap; the speed '
        'is the drift speed, set by the field.',
        'So the ratio of the delays is the ratio of the gaps, whatever the speed.'])
keybox(s, 0.6, 6.27, 12.1, 0.46, 'Gives: gap ratios from another run and another signal: ridge × 1.35, centre × 0.86.',
       size=14)

s = new_slide('Method 5: Signal Size vs Drift Voltage',
              GAPNOTE + 'Stage 44: median amplitude of the leading pad per reg24 region along the 24 Nov drift scan, '
              'normalised to its own maximum (3-point running mean); zones as for method 4. Stretch factors from the '
              'stage-44 collapse fit (audit section 3): 0.81-0.88 thin centre, 1.35-1.52 ridge; 0.85 / 1.45 used here. '
              'The low-field amplitude loss is charge captured at the small pillars and the mesh (stage 55): it depends '
              'on the local field E = V / gap only.')
pic(s, FIG + 'gm_amp.png', 0.6, 1.25, w=11.8, h=3.2)
why(s, ['The electrons need a strong enough push to get through the mesh; with a weak push some are lost, so the '
        'signal is small. The push is the field = voltage ÷ gap: the same voltage pushes less in a thicker gap.',
        'So a zone 1.45 times thicker needs 1.45 times more volts for the same signal: the same curve, stretched. '
        'Undo the stretch and the curves fall on top of each other.'])
keybox(s, 0.6, 6.27, 12.1, 0.46, 'Gives: gap ratios from the signal size alone, no timing at all: ridge × 1.35–1.52, '
                                 'centre × 0.81–0.88.', size=14)

s = new_slide('Putting It Together: From Time to Millimetres',
              GAPNOTE + 'Stage 49: per-region gap from the pulse shape (methods 1+2, 25 Nov) vs methods 4 and 5 (24 Nov): '
              'slope 1.02, offset -0.06 mm, rms 0.28 mm, r = 0.92 (dry-gas mm scale on this plot). Drift velocity: the '
              'chamber\'s own drift scan, anchored at 750 V/cm; with the operating-point drift time (118 ns, methods 2 '
              'and 3) it gives 0.6 % water (0.55-0.70) and a factor 1.11 (1.04-1.19) on the dry-gas millimetres. '
              'Thick zone: amplitude 1.68x, two-pad fraction 19.4 % vs 8.1 % (model: 14.6 % for 7 mm, 7.7 % for slow '
              'drift in 4 mm). Map stable 24 vs 25 Nov (r = 0.97). Thin centre 0.4 +- 0.2 mm thinner (16 estimators).')
pic(s, FIG + 'consistency_left.png', 0.5, 1.3, w=5.4, h=4.3)
caption(s, 0.5, 5.6, 5.4, 'Gap per region: methods 1–2 against 4 and 5', size=12)
card(s, 6.2, 1.35, 6.6, 2.15, 'From time to millimetres', [
    [('gap = drift time × drift speed', {'b': True})],
    'The drift speed is measured in det2 itself (the drift-voltage scan). The gas holds a little water (~0.6 %), '
    'so electrons drift faster than in dry gas.',
    [('Normal zone: 118 ns → 4.4 mm (4.1–4.7 mm)', {'b': True, 'c': NAVY})]], size=14)
card(s, 6.2, 3.65, 6.6, 1.9, 'Thicker gap, or just slower electrons?', [
    'Where the gap is thick the signal is 1.7× larger, and inclined muons fire two pads twice as often '
    '(19 % vs 8 %): there is more gas, not slower gas.'], size=14)
keybox(s, 0.6, 6.05, 12.1, 0.65, 'All five agree within 0.3 mm. Normal zone 4.4 mm, centre ~3.7 mm (least certain), '
                                 'ridge ~7 mm. The ratios are solid; the millimetres are known to about ±7 %.', size=14)

s = new_slide('Loss 2: Thicker Gap, Fewer Losses, but Slower',
              'Stage 49 gap classes (3.4 / 4.0 / 4.8 / 6.3 mm on the dry-gas scale, x 1.11). DREAM = no hit near the '
              'track (the 96 % rule; stage 60 part A; until 1 Dec this panel showed the no-hit-in-event share 3.8 / 3.4 / '
              '2.4 / 0.9). VMM column = bench data cut at x = 0.140 of the median signal (stage 60). Time resolution: single-pad '
              'spread, 0.16 x drift time. Stage 52: +1 mm of gap removes 40-50 % of the lost muons and costs ~5 ns.')
pic(s, FIG + 'gap_effects.png', 0.4, 1.3, w=12.5, h=4.1)
text(s, 0.7, 5.5, 7.2, 1.4, [
    dict(t='More gap = more electrons = bigger signal = fewer muons lost'),
    dict(t='But the electrons take longer to arrive: the timing gets worse'),
], size=15, space=4)
keybox(s, 8.0, 5.5, 4.7, 1.0, '+1 mm of gap: about half of the lost muons come back, and the timing gets ~5 ns '
                              'worse', size=14)

s = new_slide('Efficiency vs Drift Gap, Measured on det2',
              'Stage 61 (61_gap_floor_study.py, 1 Dec), det2 long run 25 Nov 430/730 V, 40,513 tracks >= 2 mm inside '
              'the live area. Local gap = stage-49 map x 1.11 (true mm). DREAM = no hit near the track (96 % rule, before '
              'the 0.9 % accidental subtraction); VMM = signal of the pad nearest the track below 0.140 of the chamber '
              'median (measured pedestals). Lines: logistic fit in ln(gap), gain lnG, tan(theta) and distance to the '
              'measured 3 mm pillar lattice, drawn at the median gain over the bench mix of angles and pillar positions; '
              'band = 68 % of the fit uncertainty. Slopes: d logit / d ln(gap) = -1.23 +- 0.17 (DREAM), -1.55 +- 0.12 '
              '(VMM). The dot spread around the line is mostly gain (e.g. the 3.75-4.0 mm bin has a lower gain). Right: '
              'stage-49 pads (955), 21 % below 4 mm; 23 % of the muons.')
pic(s, FIG + 'eff_vs_gap.png', 0.4, 1.25, w=12.5, h=4.43)
text(s, 0.7, 5.72, 12.0, 0.5, [
    dict(t='Dots: measured. Line: the same, with the gain differences removed (same gain everywhere).', c=GREY),
], size=14, space=2)
keybox(s, 0.6, 6.2, 12.1, 0.55, 'Thin spots lose more, thick spots less, and twice as much at the VMM threshold. '
                                'One pad in five is thinner than 4 mm.', size=14)

s = new_slide('What If No Spot Were Thinner Than 4 mm?',
              'Stage 61. Every track below 4.0 mm moved to 4.0 mm, everything else kept (gain, angle, pillars, same 300 V '
              'drift voltage, so the field there drops from ~805 to 750 V/cm). Signal: x gap x collection(E) (stage 49 '
              'collection curve). Time: drift time = gap / v_d(E) with v_d measured in det2, time resolution = 0.166 x '
              'drift time (stage 52, 10-15 deg). Losses: the fit of the previous slide (68 %: DREAM whole chamber '
              '0.07-0.10, VMM 0.20-0.24 points). Stage-60 simulation, VMM stand thresholds: det2 10.31 -> 10.07-10.08 % '
              '(+0.23), P2 electrons +0.35-0.51; on the new board +0.05-0.2 (stand), +0.2 (P2). Drift time of the thin '
              'pads 106 -> 111 ns (118 ns scale).')
caption(s, 0.6, 1.2, 12.1, 'In the 21 % of det2 that is thinner than 4 mm (3.7 mm on average):', size=14)
pic(s, FIG + 'gap_floor.png', 0.9, 1.6, w=11.4, h=3.27)
card(s, 0.6, 4.92, 5.95, 1.22, 'Whole chamber', [
    'Muons lost: 0.1 point fewer with DREAM, 0.2 fewer with the VMM (0.4 fewer for P2 electrons, simulation)'], size=13)
card(s, 6.75, 4.92, 5.95, 1.22, 'Variation over the chamber (5–95 % of pads)', [
    'Signal 0.79–1.53 → 0.90–1.53 of the median; time resolution 18.5–30 → 19.8–30 ns. The 7 mm ridge sets the spread.'],
     size=13)
keybox(s, 0.6, 6.22, 12.1, 0.66, 'A 4 mm floor helps the thin spots (signal +9 %, 1 point fewer lost with the VMM, timing +0.8 ns), '
                                'but det2 as a whole gains only ~0.2 point.', size=14)

s = new_slide('Loss 3: Low-Gain Spots Lose More Muons',
              'Stage 59, connectors 3-5, pads split in three equal groups of the stage-49 intrinsic gain (lnG). VMM-like '
              'threshold = x 0.15 of the median signal. Gain uniformity at the same average gain: +0.1-0.2 points in '
              'the model, 0.5 in the data (stage 60).')
pic(s, FIG + 'gain_effect.png', 0.5, 1.35, w=6.6, h=4.7)
text(s, 7.4, 1.4, 5.5, 4.8, [
    dict(t='What we see', head=True, size=17),
    dict(t='The lowest-gain third of the pads loses about twice as many muons as the highest-gain third'),
    dict(t='The difference is much larger at the VMM threshold (14 % vs 6.5 %)'),
    dict(t='What it means', head=True, size=17),
    dict(t='What matters most is the average signal compared with the threshold'),
    dict(t='Making the gain perfectly uniform at the same average helps only a little (+0.1 to +0.5 points)'),
    dict(t='A flat board still matters: thin spots and the spark limit at 430 V', c=GREY),
], size=15, space=6)

# ================================================================ part 3
divider('3. From DREAM to VMM')

s = new_slide('Same Chamber, Two Thresholds',
              'Stage 59: per-track largest pad amplitude within 22 mm, det2_long_repos, connectors 3-5 (13,711 '
              'tracks), in units of the chamber median (1142 ADC). DREAM hit rule = 28 ADC = 2.5 %. VMM threshold at '
              'P2_MID with the pedestals measured on 29 Nov: 0.140 of the median (0.131-0.150).')
pic(s, FIG + 'threshold.png', 0.5, 1.35, w=7.4, h=4.4)
text(s, 8.2, 1.4, 4.7, 4.6, [
    dict(t='How to read it', head=True, size=17),
    dict(t='Each muon gives a different signal; this is how many muons give each size'),
    dict(t='Everything left of the line is not recorded'),
    dict(t=[('DREAM ', {'b': True, 'c': NAVY}), ('records signals down to 2.5 % of a typical muon', {})]),
    dict(t=[('The VMM ', {'b': True, 'c': RED}), ('needs 14 %, because its threshold already sits at its own '
                                                  'noise; it cannot go lower', {})]),
], size=15, space=6)
keybox(s, 0.6, 5.95, 12.1, 0.7, 'The small signals between 2.5 % and 14 % are ~6 % of all muons: lost by the VMM, '
                                'kept by DREAM.')

s = new_slide('The VMM Stand: 13.8 % Lost, Explained Piece by Piece',
              'VMM audit 29 Nov (section 11, measured pedestals): REF, gain 3 and gain 6 configurations, 49,482 tagged '
              'muons, det2 at P2_MID (connectors 3-5). DREAM reference: the 25 Nov long run, re-weighted to the stand '
              'angles, pulse heights in units of the local median signal. Pieces are rounded. det2 changed by 2-2.5 '
              'points between 24 and 25 Nov at identical voltages, so the 1.6 is not a measured VMM loss.')
pic(s, FIG + 'vmm_stack.png', 0.5, 1.35, w=7.3, h=4.7)
text(s, 8.1, 1.4, 4.8, 4.9, [
    dict(t='What we did', head=True, size=17),
    dict(t='Took det2\'s own DREAM signals and cut them at the threshold of each VMM channel'),
    dict(t='This alone predicts 10.3 of the 13.8 % lost'),
    dict(t='The rest', head=True, size=17),
    dict(t='1.1: six bad VMM channels (read-out side, five on one chip)'),
    dict(t='0.7: dead time, read-out chain, timing window'),
    dict(t='1.6: not yet explained, smaller than det2\'s own change from one day to the next', c=GREY),
], size=15, space=6)
keybox(s, 0.6, 6.15, 12.1, 0.55, 'The VMM has no hidden loss: it reads the same chamber at a higher threshold.')

s = new_slide('Who Are the Muons the VMM Loses?',
              'Stage 59 anatomy, connectors 3-5: tracks DREAM keeps and a threshold at x = 0.15 loses (5.9 % of the '
              'tracks), against all tracks. Distance to the measured 3 mm lattice; gain thirds and gap class from stage 49.')
pic(s, FIG + 'who.png', 0.5, 1.35, w=6.8, h=4.6)
text(s, 7.6, 1.4, 5.3, 4.8, [
    dict(t='The extra losses are mostly near pillars', head=True, size=17),
    dict(t='69 % of them crossed within 1 mm of a pillar (40 % of all muons do)'),
    dict(t='These are the inclined muons of the shadow picture: part of the charge is lost on the pillar, the rest '
           'is too small for the VMM'),
    dict(t='Low-gain pads come second'),
    dict(t='So the pillars cost twice', head=True, size=17),
    dict(t='Once as "no signal at all", and again as small signals cut by the VMM threshold'),
], size=15, space=6)
keybox(s, 0.6, 6.15, 12.1, 0.55, 'Smaller pillars help the VMM much more than they help DREAM.')

# ================================================================ part 4
divider('4. What Can We Improve?')

s = new_slide('The Levers: What They Give, What They Cost',
              'Stage 60 (STUDY_vmm_efficiency_outlook_20261129): charge model fitted on det2, scored on the VMM stand '
              'thresholds; P2 electron angles (median 13 deg). Ranges = two model variants x two pillar-scaling rules. '
              'Pillar constraint: 0.5 mm is the smallest the shop makes; on the V3B_final test mask the mesh detached on '
              'the 4.91 and 5.93 mm patterns, so 4.11 mm is the largest feasible pitch.')
G, Gr, Am = PALEGREEN, None, PALEAMBER
rows = [['Lever', 'Gain (VMM)', 'Cost / risk', 'Status'],
        ['Fix 6 bad VMM channels, wider time window', '+1.3 pts', 'none', 'to do on the stand'],
        ['New board: 0.5 mm pillars every 4.11 mm', '+5 to +6 pts', 'mesh must stay flat over a full board',
         'test board exists (V3B)'],
        ['Thicker drift gap 4.4 → 6 mm', '+1.5 pts', 'timing 22 → 30 ns', 'design choice'],
        ['Drift electrode 730 → 830 V', '+1 to +2 pts (bench)', 'none known', 'to test on the stand'],
        ['Flatter board (uniform gain)', '+0.1 to +0.5 pts', 'mechanics', 'minor'],
        ['No spot thinner than 4 mm', '+0.2 to +0.4 pts', 'mechanics (frame, spacers)', 'minor'],
        [[('Higher mesh voltage', {'b': True, 'c': GREY})], [('blocked', {'c': GREY})],
         [('430 V is the limit (sparks)', {'c': GREY})], [('not possible', {'c': GREY})]],
        [[('Lower VMM thresholds', {'b': True, 'c': GREY})], [('blocked', {'c': GREY})],
         [('already at the noise floor', {'c': GREY})], [('not possible', {'c': GREY})]]]
fills = {(2, j): G for j in range(4)}
table(s, 0.6, 1.4, 12.1, [4.3, 2.2, 3.4, 2.2], rows, size=14, row_h=0.5, fills=fills)
keybox(s, 0.6, 6.15, 12.1, 0.55, 'The board (pillar pattern, drift gap) is the only big lever left.')

s = new_slide('Roadmap: From 86 % to ~94 %',
              'Stage 60, steps cumulative, at 430 V and today\'s thresholds, stand angle mix. For P2 electrons: 87.5 / '
              '88.7 / 93.1-93.9 / 94.5-94.7 %. Ceiling ~95 %: the bench 2 % zero-signal floor (origin unknown) plus ~2 '
              'points on the stand side (bad pads 0.2, dead time / chain 0.23, window 0.2, not attributed 1.6). '
              'Ionisation of 119 MeV electrons (+15 % clusters) not included: +0.2-0.6 on the new board.')
pic(s, FIG + 'roadmap.png', 0.5, 1.35, w=7.6, h=4.6)
text(s, 8.3, 1.4, 4.6, 4.9, [
    dict(t='Step by step', head=True, size=17),
    dict(t='Read-out fixes: +1.3, no cost'),
    dict(t=[('New board: +5 to +6. ', {'b': True}), ('This is the big step', {})]),
    dict(t='Thicker gap: +1.5 more, but the timing goes from 22 to 30 ns'),
    dict(t='For P2', head=True, size=17),
    dict(t='Electrons at ~13° and with a bit more ionisation do slightly better than cosmics (+0.5 to +1)'),
    dict(t='Ceiling ~95 % today, set by things we do not yet understand (next slide)', c=GREY),
], size=15, space=6)

s = new_slide('The Simulation Behind the New-Board Number',
              'p2_charge_mc.py (stage 60). Per muon: Poisson number of clusters along the path in the local gap '
              '(n_c fitted 2.84 /mm, variant B 2.78), cluster sizes from the Ar table of Fischle et al. (1/n^2 tail); '
              'transverse diffusion 0.133 mm/sqrt(mm) (Magboltz, 0.6 % water); electrons within r_d = 0.4 + 0.27 mm of '
              'a pillar centre of the measured 3.0 mm lattice are lost, a soft ring outside multiplies the gain by '
              '1 - 0.40 exp(-(r - r_d)/0.25 mm); Polya per electron (theta 0.70); track gain exp(lnG + N(0, 0.20)) with '
              'lnG of the stage-49 map; 12 mm pads at a random offset; pad pulse = arrival-time histogram (x) 130 ns ion '
              'box (x) CR-RC^3 (180 ns DREAM / 200 ns VMM), amplitude = peak of the largest pad. Bench-only terms: '
              'tracker pointing 0.45 mm, 2.1 % zero-signal tracks, and either 4.9 % partial-charge tracks (A) or a 5 % '
              '2 mm pointing tail (B). ~1 s per 100k tracks. Fit: 150 cells (5 thresholds x 5 pillar distances x 5 '
              'angles, plus medians), chi2 315 (A) / 377 (B). Click 5 times: one step per click (the PDF shows the '
              'last frame). Not a full Garfield/Geant4 simulation: a fast model that must first reproduce det2; only '
              'then are the pillars changed. Comparison with the pad-pair simulation of method 3: backup "Two '
              'Simulations, Two Jobs".')
frames(s, 'cartoon_charge', 6, 0.5, 1.15, 12.3, 4.4)
card(s, 0.6, 5.58, 5.95, 1.22, 'Taken from measurements or known physics', [
    'Gas properties (argon table, Magboltz with 0.6 % water); det2\'s gap and gain maps and pillar positions; '
    'pulse shape; muon angles'], size=12)
card(s, 6.75, 5.58, 5.95, 1.22, 'Tuned on det2 bench data (9 numbers)', [
    'Clusters per mm, dead zone around a pillar (0.67 mm) and a weaker ring, avalanche spread, gain spread, '
    'tracker pointing, rare low-signal muons (versions A, B)'], size=12, head_color=NAVY)

s = new_slide('New Board: How We Estimate the +5 to +6 Points',
              'Stage 60 (60_vmm_design_study.py, p2_charge_mc.py; STUDY_vmm_efficiency_outlook_20261129 section 3). '
              'Simulation: Poisson clusters (Ar cluster sizes, 2.8 /mm fitted), wet-gas transverse diffusion, measured '
              '3.0 mm lattice with a dead disc (0.67 mm radius around the 0.85 mm grown pillar) and a soft ring (40 % '
              'over 0.27 mm), Polya gain per electron, per-track gap and gain from stage 49, 12 mm pads, ion tail and '
              'CR-RC^3 shaper. Fitted on 40,381 det2 tracks in 150 cells (threshold x pillar distance x angle). Two '
              'variants of the low-signal tail (A: partial-charge tracks, B: pointing tail). Scoring: each of the 48,442 '
              'stand muons carries its channel threshold in units of the chamber median; calibration offset +0.8 / '
              '+1.2 points so that today = the audit prediction 10.31 %. VMM-side terms after the fixes: 2.2 points. '
              'Pillar rules for a 0.5 mm pillar: const = same dead-ring width, prop = dead radius scales with diameter.')
steps = [('1  Simulate det2, muon by muon (previous slide)',
          'Electron clusters along the track, drift and spread, lost if they land near a pillar, avalanche that '
          'fluctuates, local gap and gain from the det2 maps'),
         ('2  Tune it on det2 bench data',
          'Lost muons at 5 thresholds × 5 distances to a pillar × 5 angles. It finds a dead zone of ~0.67 mm radius '
          'around each pillar'),
         ('3  Check it on what was not tuned',
          'Drift-gap zones, gain thirds, and det5 (CERN pillars, 6.4 mm gap): within ~0.5 point (backup)'),
         ('4  Swap only the pillar pattern',
          'Cut every simulated muon at the threshold of a real VMM channel (48 000 stand muons), add the fixed VMM '
          'losses (2.2 points)')]
for i, (h, b) in enumerate(steps):
    card(s, 0.6, 1.35 + i * 1.18, 6.6, 1.08, h, [b], size=13)
pic(s, FIG + 'newboard_lattice.png', 7.45, 1.4, w=5.4, h=3.32)
text(s, 7.5, 4.85, 5.3, 1.2, [
    dict(t='Half as many pillars, each covering less than half the area: 5× less pillar area'),
], size=14, space=2)
keybox(s, 0.6, 6.15, 12.1, 0.6, 'Result on the VMM stand: 87.5 → 92.7–93.8 %. The range: two versions of the '
                                'simulation, and whether the dead ring shrinks with the pillar.', size=14)

s = new_slide('New Board: Where the Points Come From',
              'Stage 60 pillar grid at a uniform 4.4 mm gap, stand angles, both model variants and both pillar rules '
              '(results.json design_*/pillar_grid; today and the new board from the roadmap on the det2 gap map). '
              'Efficiency = 100 - chamber share - 2.2 VMM-side points (after the read-out fixes). The no-pillar bar is '
              'the limit set by the low-signal tail far from pillars, the 2 % zero-signal muons and the big pillars.')
pic(s, FIG + 'newboard_steps.png', 0.4, 1.3, w=7.6, h=4.32)
text(s, 8.25, 1.35, 4.65, 4.7, [
    dict(t='One change at a time', head=True, size=17),
    dict(t=[('Smaller pillars: ', {'b': True}), ('each shadows less, +4 to +5.6', {})]),
    dict(t=[('Further apart: ', {'b': True}), ('half as many pillars, +3.4', {})]),
    dict(t=[('Both: ', {'b': True}), ('+5.2 to +6.3. ', {}), ('Most of the pillar loss is gone', {})]),
    dict(t='Why a range', head=True, size=17),
    dict(t='For a smaller pillar we do not know if the dead ring around it shrinks too: it needs the real pillar '
           'size (microscope) or the V3B board on the bench'),
], size=14, space=6)
keybox(s, 0.6, 6.15, 12.1, 0.6, 'Both changes count; the smaller diameter gives the most, and also carries the '
                                'uncertainty.', size=14)

s = new_slide('What We Are Still Missing',
              'Open points from the 27-29 Nov audits and stage 60 section 4.')
cards = [
    ('1.6 points on the VMM stand', ['Not explained yet. det5 shows +2.6 at the same place: position, HV supply, '
                                     'chips or the day?'], 'Test: det2 at another stand position'),
    ('2 % zero-signal muons', ['On the bench: is it the tracker or the chamber? If tracker, the ceiling is ~98 %.'],
     'Test: tracker quality of those muons'),
    ('2 points from day to day', ['Same voltages, different day, different losses. Water in the gas (~0.6 %)?'],
     'Test: hygrometer, long flush'),
    ('True pillar size', ['The data say 3 mm pitch; the real diameter is not measured yet.'],
     'Test: microscope on a det1-det4 board'),
    ('Does 4.11 mm hold a full board?', ['The mesh came off at 4.91 and 5.93 mm on the test mask.'],
     'Test: V3B board on the cosmic bench'),
    ('Drift field on the VMM stand', ['830 V helped on the bench; never tried with the VMM.'],
     'Test: one REF run at 430 / 830 V'),
]
for i, (h, b, t) in enumerate(cards):
    x = 0.6 + (i % 3) * 4.08
    y = 1.4 + (i // 3) * 2.55
    card(s, x, y, 3.9, 2.35, h, b + [[(t, {'b': True, 'c': NAVY})]], size=14)

s = new_slide('Summary',
              'Numbers: DREAM 25 Nov long run (430/730 V, connectors 2-9); VMM stand 19-22 Nov at P2_MID; roadmap from '
              'stage 60. All pillar numbers on the measured 3 mm lattice.')
text(s, 0.7, 1.4, 7.4, 5.3, [
    dict(t='What we understand', head=True, size=17),
    dict(t='det2 finds 96 % of the muons on the DREAM bench; we know where the other 4 % go'),
    dict(t='Biggest loss: the small pillars, which sit every 3 mm, not 4 mm as drawn'),
    dict(t='The drift gap (3.7 to 7 mm) and the gain (± 30 %) vary along the chamber; thin and low-gain spots '
           'lose more'),
    dict(t='The VMM loses 13.8 % because its threshold is higher: the same chamber, read with a coarser ruler'),
    dict(t='What we can do', head=True, size=17),
    dict(t='Now: fix 6 VMM channels, try drift 830 V'),
    dict(t='Next board: 0.5 mm pillars every 4.11 mm (+5 to +6 points)'),
    dict(t='Decide: 6 mm drift gap (+1.5 points) against 8 ns of timing'),
], size=15, space=6)
stat(s, 8.6, 1.5, 4.2, '86 → ~93 %', 'with the VMM, with a new board\n(~94 % with a 6 mm gap)', color=GREEN)
card(s, 8.6, 3.45, 4.1, 2.6, 'For discussion', [
    'Is 30 ns timing acceptable for a 6 mm gap?',
    'Who checks the pillars with a microscope, and when can the V3B board go on the bench?'], size=14)

# ================================================================ backup
s = new_slide('Backup – How the Numbers Were Made',
              'Rules in P2_basket_analysis/CLAUDE.md sections 1-8 and 11.', backup=True)
rows = [['Item', 'Choice'],
        ['DREAM reference run', 'p2_det2_long_run_430_repositioned_11-25-26 (25 Nov), 430 / 730 V, 7.6 h, M3 χ² < 5'],
        ['Efficiency', 'closest CC-20 cluster within 20 mm; accidentals (event mixing, 0.9 %) subtracted'],
        ['Live area', 'trimmed pad→M3 alignment (scale 1.000), 2 mm guard at dead pads and outer edge; '
                      '322 of 1280 pads outside (connectors 1, 10 not read)'],
        ['Pillars', 'measured 3.003 mm triangular lattice (stage 41), not the 4 mm Gerber; big pillars fitted'],
        ['Drift gap / gain', 'stage 49 per pad; mm × 1.11 (measured drift velocity, 0.6 % water)'],
        ['VMM stand', 'runs 268-388 (19-22 Nov), P2_MID, 49 482 tagged muons; pedestals measured 29 Nov'],
        ['Design numbers', 'stage 60 charge model, P2 angle sample (median 13°), ranges over 2 variants × 2 rules'],
        ['Gap ≥ 4 mm study', 'stage 61: fit of the losses vs gap, gain, angle, pillar distance (25 Nov tracks), and the '
                             'stage 60 simulation with every gap below 4 mm set to 4 mm']]
table(s, 0.6, 1.45, 12.1, [3.0, 9.1], rows, size=13, row_h=0.56)

s = new_slide('Backup – Shadow Profile vs Track Angle',
              'Stage 41, det2_long_repos, interior tracks; no-hit share vs distance to the nearest point of the '
              'measured 3 mm lattice. Hard dead disc + Gaussian pointing fit to the vertical profile: r_eff 0.30 mm, '
              'pointing 0.40 mm, floor 1.5 %.', backup=True)
pic(s, FIG + 'profile.png', 0.5, 1.4, w=7.4, h=5.0)
text(s, 8.2, 1.5, 4.7, 4.8, [
    dict(t='Reading', head=True, size=17),
    dict(t='Muons with no hit vs their distance to the nearest pillar (measured 3 mm lattice)'),
    dict(t='Vertical: 27 % lost right above a pillar, 1.5 % far away'),
    dict(t='Above 16°: flat, the charge is spread over more than a pillar'),
    dict(t='Fit (vertical)', head=True, size=17),
    dict(t='Dead disc 0.30 mm radius, pointing 0.40 mm, floor 1.5 %'),
    dict(t='Over this run: 1.7–2.2 points lost to the small pillars', b=True),
], size=15, space=6)

s = new_slide('Backup – Muons Lost vs Threshold, by Group',
              'Stage 59 spectra.png: lost share vs threshold (in units of the chamber median) split by angle, pillar '
              'distance, drift gap, gain, pad boundary, day, and the 24 Nov mesh scan.', backup=True)
pic(s, FIG + 'spectra.png', 0.5, 1.25, w=12.3, h=5.55)

s = new_slide('Backup – Deformation Maps (Stage 49)',
              'det2_long_repos, per pad, sliding 18 mm. Drift gap on the dry-gas scale (×1.11 for the measured drift '
              'velocity). The amplification-gap map is the all-gap upper limit; about half of the gain variance is gap '
              '(stage 54/57).', backup=True)
pic(s, FIG + 'deformation_maps.png', 0.4, 1.3, w=12.5, h=5.5)

s = new_slide('Backup – Drift Gap: Five Measurements',
              'AUDIT_det2_deformation_20261127.md section 3 (table) and section 8 (water). Micro-TPC values with the '
              'wet-gas diffusion (stage 48 --dt-scale=0.85, as in the main slides); with the dry-gas diffusion of the '
              'model they are 9 % higher (113 / 129 / 174 ns; this table showed those until 1 Dec). '
              'Measured v_d / dry Magboltz [um/ns]: 26.1/40.6 at 250 V/cm, 33.5/35.2 at 500, 31.2/31.2 at 750 '
              '(anchor). Thin centre over 16 estimators: 0.87-0.98 of the nominal drift time.', backup=True)
rows = [['Method', 'Uses', 'Thin centre', 'Normal zone', 'Thick ridge'],
        ['1  Mean pulse shape (stretched pulse)', '25 Nov waveforms', '107–120 ns', '125 ns (ref.)', '170–203 ns'],
        ['2  Spread of arrival times', 'single-pad muons', '113–123 ns', '125 ns (ref.)', '159–212 ns'],
        ['3  Two pads, inclined muon (micro-TPC)', 'waveforms + tracker slope', '102 ± 7 ns', '118 ± 3 ns (absolute)',
         '166 ± 5 ns'],
        ['4  Peak time vs drift field', '24 Nov drift scan', '3.3 mm', '4.0 mm (assumed)', '5.8–6.1 mm'],
        ['5  Stretch of amplitude vs drift voltage', '24 Nov drift scan', '0.81–0.88 ×', '1', '1.35–1.52 ×']]
table(s, 0.6, 1.4, 12.1, [4.0, 2.6, 1.7, 2.1, 1.7], rows, size=13, row_h=0.55)
text(s, 0.6, 4.95, 12.1, 1.9, [
    dict(t='Methods 1 and 2 give times relative to the normal zone; method 3 gives the absolute scale'),
    dict(t='Drift speed from det2\'s own drift scan: the dry-gas table is right above 600 V/cm and too fast below → '
           '~0.6 % water in the gas; millimetres × 1.11 (1.04–1.19) compared with dry gas'),
    dict(t='Result: normal zone 4.4 mm (4.1–4.7), centre ~3.7 mm (least certain: 0.4 ± 0.2 mm thinner), '
           'ridge ~7 mm; same map on 24 and 25 Nov (r = 0.97)'),
], size=14, space=5)

s = new_slide('Backup – Two Simulations, Two Jobs',
              'p2_charge_mc.py (stage 60) and p2_deform_model.py simulate_pair (stage 48). They were written for '
              'different questions and share no code. Neither is a full Garfield/Geant4 simulation of the chamber.',
              backup=True)
rows = [['', 'Charge simulation (new board)', 'Pad-pair simulation (method 3)'],
        ['Question', 'How many muons fall below a threshold, for a given pillar pattern?',
         'By how much does the blur shrink the delay between two pads?'],
        ['Looks at', 'the SIZE of the signal on the largest pad', 'the TIME of the signal on two neighbouring pads'],
        ['Pillars', 'yes: the main ingredient', 'no: not needed for a time difference'],
        ['Electron clusters', 'argon table; number per mm tuned on det2', 'Garfield (HEED) for our gas'],
        ['Drift', 'sideways spread (wet gas)', 'drift speed and spread from Magboltz'],
        ['Pulse', 'peak height of the summed pulse', 'full pulse read every 60 ns, like DREAM'],
        ['Tuned on det2', '9 numbers, on the measured losses', 'nothing tuned; pulse shape and size from det2 data'],
        ['Result', 'lost share at any threshold → +5 to +6 points', 'κ = 0.82–0.91 → drift time 118 ns']]
table(s, 0.6, 1.4, 12.1, [2.3, 4.9, 4.9], rows, size=13, row_h=0.5)
keybox(s, 0.6, 6.15, 12.1, 0.6, 'Same chamber, two simple models for two different questions: one counts '
                                'electrons, the other times them.', size=14)

s = new_slide('Backup – Method 3 in Numbers (1): What We Compute',
              'Stage 48 (48_deform_microtpc.py --dt-scale=0.85), det2_long_repos. Pairs: adjacent pads under a track, '
              'both pulses > 120 ADC and not saturated, track within 3 mm of the shared edge; A = larger pulse. Times: '
              'peak time (t_pk); 20 % leading edge and charge centroid give the same within 1 ns in the normal zone. '
              'D > 0 at every slope: the charge at larger tracker z arrives later, i.e. the drift electrode is on top. '
              'Dilution factor from p2_deform_model.simulate_pair with the same selection, SER fitted to the mean pulse, '
              'Magboltz v_d, transverse diffusion x 0.85 (0.5-0.75 % water).', backup=True)
pic(s, FIG + 'mtpc_geom.png', 0.4, 1.35, w=6.0, h=4.0)
card(s, 6.6, 1.35, 6.2, 4.0, 'The calculation', [
    [('Select: ', {'b': True}), ('muons firing two neighbouring pads A and B, both above 120 ADC, track within 3 mm '
                                  'of their border: 3 228 pairs', {})],
    [('Measure: ', {'b': True}), ('Δt = t(B) − t(A), and the track slope s from A towards B (tracker)', {})],
    [('Ideal: ', {'b': True}), ('the charge over B starts on average at ¾ g, over A at ¼ g, so B is late by '
                                 '(¾ − ¼) g / v = ½ T_d', {})],
    [('Cancel delays: ', {'b': True}), ('D = ½ [ Δt (leaning one way) − Δt (leaning the other way) ]. A cable '
                                        'delay has the same sign both ways and drops out', {})],
    [('Real pads: ', {'b': True}), ('diffusion (~0.2 mm) and the threshold blur the split: plateau D = κ · ½ T_d, '
                                     'κ = 0.82–0.91 from a simulation of the same selection (next slides)', {})]], size=13)
keybox(s, 0.6, 6.3, 12.1, 0.5, 'Only time differences inside one event, signed by the tracker: no pulse model, no '
                               'cable delay.', size=14)

s = new_slide('Backup – Method 3 (2): The Pad-Pair Simulation',
              'p2_deform_model.simulate_pair, called by stage 48 toy_curve() with the data selection; parameters in the '
              'notes of the next slide. Click 4 times: one step per click (the PDF shows the last frame). The cartoon '
              'uses a few electrons and a generic pulse for clarity; the simulation uses thousands of muons per slope.',
              backup=True)
frames(s, 'cartoon_pair', 5, 0.5, 1.15, 12.3, 4.4)
text(s, 0.6, 5.65, 12.1, 0.5, [
    dict(t='Repeated for thousands of muons at each slope, with the same cuts as the data (both pads > 120 ADC) → the '
           'simulated curve D(slope) for a known drift time', c=GREY),
], size=13, space=2)
keybox(s, 0.6, 6.2, 12.1, 0.55, 'Not the simulation of the new board: this one only times the electrons, it has no '
                                'pillars (see "Two Simulations").', size=14)

s = new_slide('Backup – Method 3 in Numbers (3): The κ Factor',
              'p2_deform_model.simulate_pair, called by stage 48 toy_curve() with the data selection. Clusters: HEED '
              '(garfield_inputs/heed_clusters.csv.gz, Ar/iC4H10 95/5), Poisson along the track, uniform in height; track '
              'position uniform within +-6 mm of the border. Drift: Magboltz dry v_d(E) at E = 300 V / gap, longitudinal '
              'and transverse diffusion, transverse x 0.85 (Magboltz with 0.5-0.75 % water). Single-electron response '
              'fitted to the det2 mean pulse (ion box 278 ns, shaper peaking 174 ns, electron fraction 0.6), Polya '
              'theta = 1, 32 samples of 60 ns with a random trigger phase, 12 ADC noise, amplitude scale set to the data '
              'median of central tracks (1157 ADC). Cuts: both pads > 120 ADC, larger pad < 3800 ADC. Nominal zone T_d '
              '(t_pk / t_l20 / t_cen): wet 118 / 119 / 118 ns, dry 129 / 128 / 126 ns, two other pulse responses (228 ns '
              'shaper) 114-120 ns.', backup=True)
pic(s, FIG + 'kappa.png', 0.4, 1.3, w=6.0, h=4.15)
card(s, 6.6, 1.3, 6.2, 1.75, 'Reading the plot', [
    'κ = how much of the ideal delay ½ T_d survives, from the pad-pair simulation (previous slide)',
    'The two curves: the SAME simulation, run with two amounts of sideways spread of the electrons'], size=13)
text(s, 6.6, 3.25, 6.2, 2.0, [
    dict(t=[('Why κ < 1: ', {'b': True}), ('electrons spread sideways, so part of the top charge lands on the '
                                          '"early" pad, and the peak time follows where most of the charge is', {})]),
    dict(t=[('What matters: ', {'b': True}), ('the sideways spread. Dry gas: 129 ns instead of 118. Other pulse '
                                              'shapes: 114–120 ns', {})]),
], size=13, space=4)
keybox(s, 0.6, 6.2, 12.1, 0.55, 'κ is a geometric correction: the simulation only has to get the sideways spread of '
                                'the electrons right.', size=14)

s = new_slide('Backup – Method 3 in Numbers (4): Time to Gap',
              'Stage 48 drift_time_by_zone.csv (t_pk; t_l20 and t_cen within 1-8 ns), zones from the preliminary per-pad '
              'gap (< 3.6, 3.6-4.4, > 5.5 mm dry scale; the 4.4-5.5 zone gives 128 +- 6 ns). Fit: least-squares scale of '
              'the simulated D(|s|) for |s| > 0.10. mm: gap = T_d x v_d(E) with v_d from the det2 drift scan, anchored at '
              '750 V/cm and scaled by the water fit (x 1.11 on the dry-gas mm, 1.04-1.19); the local field is 300 V / gap, '
              'so v_d is lower in the thin zone (higher field) and higher in the ridge. With dry-gas diffusion: 113 / 129 '
              '/ 174 ns.', backup=True)
pic(s, FIG + 'mtpc_fit.png', 0.4, 1.3, w=6.5, h=4.3)
rows = [['Zone', 'T_d fitted', 'drift speed', 'gap'],
        ['thin centre', '102 ± 7 ns', '35 µm/ns', '3.6 mm'],
        ['normal zone', '118 ± 3 ns', '37 µm/ns', '4.4 mm'],
        ['thick ridge', '166 ± 5 ns', '40 µm/ns', '6.6 mm']]
table(s, 7.1, 1.35, 5.7, [1.7, 1.5, 1.4, 1.1], rows, size=13, row_h=0.48)
text(s, 7.1, 3.4, 5.7, 2.6, [
    dict(t=[('Fit: ', {'b': True}), ('the simulated curve of each zone is scaled to the data (slopes > 0.1); the '
                                     'scale gives T_d', {})]),
    dict(t=[('Example, normal zone: ', {'b': True}), ('plateau ≈ 52 ns, κ ≈ 0.88 → T_d ≈ 2 × 52 / 0.88 ≈ 118 ns; '
                                                       '× 37 µm/ns = 4.4 mm', {})]),
    dict(t=[('Drift speed: ', {'b': True}), ('measured in det2 (drift scan); ~0.6 % water makes it ~18 % faster than '
                                             'dry gas at 750 V/cm', {})]),
], size=13, space=5)
keybox(s, 0.6, 6.15, 12.1, 0.6, 'Absolute scale ±7 %: it depends on the diffusion assumed for κ (dry gas would give '
                                '129 ns). Ratios between zones are solid.', size=14)

s = new_slide('Backup – Roadmap Numbers', 'STUDY_vmm_efficiency_outlook_20261129.md section 1.', backup=True)
rows = [['Step (cumulative, 430 V, today\'s thresholds)', 'Stand angles', 'P2 electrons', 'σt (P2 angles)'],
        ['det2 today (measured)', '86.2 %', '87.4–87.6 %', '22 ns'],
        ['+ 6 bad VMM channels fixed, wider window', '87.5', '88.6–88.8', '22'],
        ['+ new board: 0.5 mm pillars, 4.11 mm hex, same gap', '92.7–93.8', '93.1–93.9', '22'],
        ['+ drift gap 4.4 → 6 mm (same field)', '94.3–94.6', '94.5–94.7', '30'],
        [[('not possible: + mesh +10 V', {'c': GREY, 'b': True})], [('94.5–94.9', {'c': GREY})],
         [('94.8–94.9', {'c': GREY})], [('30', {'c': GREY})]],
        [[('not possible: + VMM thresholds 25 % lower', {'c': GREY, 'b': True})], [('94.5–94.9', {'c': GREY})],
         [('94.7–94.9', {'c': GREY})], [('30', {'c': GREY})]]]
table(s, 0.6, 1.45, 12.1, [5.5, 2.2, 2.2, 2.2], rows, size=14, row_h=0.55)
text(s, 0.6, 5.5, 12.1, 1.2, [
    dict(t='Other levers (P2 electrons): pillars 0.5 mm on hex 3.47 mm 92.8–93.7; CERN 0.5 mm on 2 mm square '
           '90.0–92.4; det2 0.8 mm on 3 mm 88.8 %. 0.6 mm instead of 0.5 on 4.11 mm costs ~0.5 point.', c=GREY),
    dict(t='Check: det5 (CERN bulk, 6.4 mm gap, not fitted) at x = 0.11 / 0.14 / 0.25: data 2.9 / 3.4 / 6.1 %, '
           'model 2.9–3.4 / 3.3–4.0 / 5.8–7.1 %.', c=GREY),
], size=13, space=4)

s = new_slide('Backup – The Simulation Checked Against Data',
              'Stage 60 validate(): det2_long_repos tracks outside the big pillars; (A) = variant part (fit chi2 315 for '
              '150 cells), (B) = variant tail (377). Gap zones and gain thirds are not fitted as such. Known misfit: far '
              'from pillars the simulated spectrum is narrower than data between 20 and 50 % of the median. det5: '
              'det5 long run, connectors near the tracks, 6.4 mm gap, CERN 0.5 mm pillars on a 2 mm square grid.',
              backup=True)
pic(s, FIG + 'model_checks.png', 0.4, 1.3, w=12.5, h=4.0)
text(s, 0.6, 5.4, 12.1, 1.4, [
    dict(t='(A) and (B): two versions of the simulation that treat the rare low-signal muons differently'),
    dict(t='det5, never used in the tuning (CERN pillars 0.5 mm every 2 mm, 6.4 mm gap), lost at 11 / 14 / 25 % of '
           'the typical signal: data 2.9 / 3.4 / 6.1 %, simulation 2.9–3.4 / 3.3–4.0 / 5.8–7.1 %'),
], size=14, space=5)

# ---------------------------------------------------------------- move the Back Up divider before the backup slides
ids = list(sldIdLst)
bd = next(i for i in ids if prs.part.related_part(i.rId) is backup_div.part)
first_b = next(i for i in ids if prs.part.related_part(i.rId) is BACKUP[0].part)
sldIdLst.remove(bd)
sldIdLst.insert(list(sldIdLst).index(first_b), bd)
prs.save(OUT)
print('wrote', OUT, len(prs.slides), 'slides')
