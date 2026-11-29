#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Section "det2 against its own DREAM data: the budget" of the note "Where do the missed muons go?" (29 Nov 2026).

Reads breakdown/results.json (+ results_det5.json) of det2_audit_breakdown.py and inserts, IN PLACE and idempotently
(markers <!-- det2audit:* -->):
  * an update callout at the top,
  * a correction callout under the headings of sections 6 and 8 (their conclusions "8-10 points not explained" and
    "threshold at 11 % of the signal" are superseded; the sections themselves are left as they were),
  * a new section before "Open points" (which, with References, moves one number up) with the budget, the comparison
    by angle and the link to the full page,
  * a rewritten open point about P2_MID and about "the no-signal muons", and the note's `updated` date.
The full explanation is the separate page 2026-11-29-det2-with-vmm-and-with-dream-where-the-missed-muons-go.html.

Usage: det2_audit_section.py RESULTS_DIR --note NOTE_HTML [--out FRAGMENT.html]
"""
import argparse
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stand_tests as ST  # noqa: E402

PAGE = '2026-11-29-det2-with-vmm-and-with-dream-where-the-missed-muons-go.html'


def p1(x, d=1):
    return f'{100 * x:.{d}f}'


def bar(bud, tot):
    """stacked horizontal bar of the budget (inline SVG, currentColor text)."""
    cols = ['var(--a-det)', 'var(--a-thr)', 'var(--a-pad)', 'var(--a-small)', 'var(--a-small)', 'var(--a-small)', 'var(--a-small)',
            'var(--a-rest)']
    W, x0 = 720.0, 10.0
    sc = (W - 2 * x0) / tot
    s = [f'<svg viewBox="0 0 {W:.0f} 86" role="img" aria-label="budget of the silent muons of det2 on the VMM stand">']
    x = x0
    for b, c in zip(bud, cols):
        w = b['value'] * sc
        s.append(f'<rect x="{x:.1f}" y="8" width="{max(w - 1, 0):.1f}" height="30" fill="{c}"><title>{b["label"]}: {p1(b["value"], 2)} %</title></rect>')
        if w > 34:
            s.append(f'<text x="{x + w / 2:.1f}" y="28" text-anchor="middle" fill="#fff" font-weight="700">{p1(b["value"])}</text>')
        x += w
    leg = [('var(--a-det)', 'chamber: nothing for DREAM either'), ('var(--a-thr)', 'VMM threshold on the low tail'),
           ('var(--a-pad)', 'pads far above prediction'), ('var(--a-small)', 'dead time, chain, HV, window'), ('var(--a-rest)', 'not attributed')]
    for i, (c, t) in enumerate(leg):
        x, y = x0 + 240 * (i % 3), 52 + 18 * (i // 3)
        s.append(f'<rect x="{x:.1f}" y="{y}" width="10" height="10" fill="{c}"/><text x="{x + 14:.1f}" y="{y + 9}">{t}</text>')
    s.append('</svg>')
    return '\n'.join(s)


def section(R, R5):
    bud = R['budget'][:-1]
    tot = R['budget'][-1]['value']
    v = {b['label'].split(':')[0].split('(')[0].strip(): b['value'] for b in bud}
    b0, b1, bpad = bud[0]['value'], bud[1]['value'], bud[2]['value']
    small = sum(b['value'] for b in bud[3:7])
    rest = bud[7]['value']
    var = {b['label']: b for b in R['budget_variants']}
    lo = min(b['rest'] for b in R['budget_variants'] if b['label'].startswith('measured'))
    hi = max(b['rest'] for b in R['budget_variants'] if b['label'].startswith('measured'))
    cal = R['calibrations']
    k0 = next(iter(cal))
    T = R['by_tan'][:7]
    rows = ''.join(f'<tr><td>{t["tan"].strip("(]").replace(", ", " – ")}</td><td>{t["silent"]:.1f} ± {t["err"]:.1f}</td>'
                   f'<td>{t["pred_DREAM0"]:.1f}</td><td>{t["pred"]:.1f} ± {t["dream_err"]:.1f}</td></tr>' for t in T)
    ks = R.get('kscan', [])
    krow = ''.join(f'<tr><td>{k["K"]:+d}</td>'.replace('+0<', '0<') + f'<td>{p1(k["silent"])} ± {p1(k["err"])}</td><td>{p1(k["pred"])}</td></tr>' for k in ks
                   if k['K'] in (-12, 0, 12, 24, 40, 64))
    g5 = R5['groups']['connector 5 (chips 12, 13), all pads'] if R5 else None
    sc = R.get('scint', {})
    style = """<style>
  :root { --a-det:#5b6b7b; --a-thr:#d98a1f; --a-pad:#8e44ad; --a-small:#9aa5b1; --a-rest:#d9534f; }
  @media (prefers-color-scheme: dark) { :root { --a-det:#8291a0; --a-thr:#e0962f; --a-pad:#a569c4; --a-small:#6f7b87; --a-rest:#e06b66; } }
  .a2fig svg { width: 100%; height: auto; max-width: 760px; display: block; }
  .a2fig text { font-size: 11px; fill: currentColor; }
  .a2tab td, .a2tab th { text-align: center; }
</style>"""
    frag = f"""{style}
<h2>11. det2 against its own DREAM data: the budget of the silent muons (29 Nov)</h2>
<p>det2 left the stand on 23 Nov and was measured on the DREAM cosmic bench on 24-25 Nov, with a tracker that points to
0.7 mm and with every waveform recorded. That gives what the stand could not: the pulse height each muon really left in
this chamber, down to 2.5 % of the median signal. Cutting that spectrum at the VMM threshold of each channel predicts the
silent share of the stand muon by muon. The full step-by-step explanation, with all the plots, is on a separate page:
<a href="{PAGE}"><b>det2 with VMM and with DREAM: where the missed muons go</b></a>.</p>
<div class="a2fig">{bar(bud, tot)}</div>
<p class="faint">P2_MID = det2, weekend 19-22 Nov, REF and the gain-3 and gain-6 settings, {R['mid_classes_g6']['n']:,} tested muons;
{p1(tot)} % of them leave no hit in the chamber.</p>
<div class="tablewrap"><table class="a2tab">
<tr><th style="text-align:left">share of the tested muons</th><th>points</th><th style="text-align:left">basis</th></tr>
<tr><td style="text-align:left">the chamber: DREAM sees nothing either</td><td><b>{p1(b0)}</b></td><td style="text-align:left">small pillars on the measured 3 mm lattice, big pillars, zero-signal floor (bench, 25 Nov, stand angles)</td></tr>
<tr><td style="text-align:left">VMM threshold on det2's low-amplitude tail</td><td><b>{p1(b1)}</b></td><td style="text-align:left">threshold at {cal[k0]['x']:.2f} of the median recorded muon signal (DREAM: 0.025); half pillar soft edge, half low charge tail</td></tr>
<tr><td style="text-align:left">pads far above the prediction</td><td><b>{p1(bpad)}</b></td><td style="text-align:left">{p1(R['bad_excess']['excess_six'])} on VMM 10 ch 29, 43, 59, 60, 62 and 11:48 (four of them bad again with det5: read-out side); one pad on a big pillar, two shorted pads</td></tr>
<tr><td style="text-align:left">dead time, read-out chain, HV, time window</td><td>{p1(small)}</td><td style="text-align:left">chain loss measured with the scintillator logic pulses: {100 * sc.get('mean_loss', 0):.2f} % per hit</td></tr>
<tr><td style="text-align:left">not attributed</td><td>{p1(rest)}</td><td style="text-align:left">{100 * lo:+.1f} … {100 * hi:+.1f} for the uncertainty of the pdo pedestal (± 1.5 ADC, measured 29 Nov) alone; uniform in angle, chip and pad</td></tr>
</table></div>
<p><b>By track angle</b> (bad channels excluded). The stand's silent share is nearly flat in angle; so is the DREAM loss
once the threshold is at {100 * cal[k0]['x']:.0f} % of the signal, because the soft ring around the pillars (out to 1 mm on a 3 mm lattice)
hardly fades with angle. "Flat in angle, so not the pillars" (section 5d) does not hold at this threshold.</p>
<div class="tablewrap"><table class="a2tab">
<tr><th>tan θ</th><th>stand: silent [%]</th><th>DREAM at its own threshold [%]</th><th>DREAM cut at the VMM threshold [%]</th></tr>
{rows}</table></div>
<p><b>Against the threshold</b> (scan of 3-5 Nov, pads without masked or blind neighbours):</p>
<div class="tablewrap"><table class="a2tab">
<tr><th>K [DAC]</th><th>stand: silent [%]</th><th>predicted from the DREAM spectrum [%]</th></tr>
{krow}</table></div>
<p><b>What this answers.</b> The VMM loses muons mostly through its threshold, plus a handful of bad channels: about
{p1(b0 + b1, 0)} of the {p1(tot)} points are det2's own signal spectrum, read at 2.5 % (DREAM) or at {100 * cal[k0]['x']:.0f} % (VMM) of the
median signal. {p1(rest)} points are left over, evenly spread.{f" det5 at the same position, read by the same chips, has a leftover of the same size: connector 5 silent {p1(g5['silent'])} ± {p1(g5['err'])} % against {p1(g5['pred'])} % predicted." if g5 else ""}
The pedestal of chips 8-13 was measured with the test pulser on 29 Nov (± 1.5 ADC; it was the largest uncertainty before).
The limit now: det2 itself changed by 2.5 points at this threshold between 24 and 25 Nov on the bench at identical voltages,
so a leftover of 1-2 points is not yet a measured VMM loss; a common excess of about 2 points at P2_MID is possible.</p>"""
    return frag


UPDATE = ('<div class="callout ok"><b>Update 29 Nov: det2 against its own DREAM data.</b> Section 11 and the page '
          f'<a href="{PAGE}">det2 with VMM and with DREAM</a>: with the DREAM bench data of det2 (24-25 Nov) the silent muons of '
          'P2_MID are accounted for, except about 1.6 points: the chamber itself, the VMM threshold cutting the low tail of its '
          'pulse-height spectrum, six bad VMM channels, and under one point of dead time and timing. With the pedestal measured '
          'on 29 Nov the threshold sits at 14 % of the median muon signal (not 11 %, not 17 %); the "8-10 points that leave no '
          'signal and are not explained" of sections 5d-6 are that tail. '
          'Every test of the stand, one card each with its size in points: <a href="#tests-at-a-glance">every test at a glance</a>, just below.</div>')
CORR6 = ('<div class="callout warn"><b>Correction, 29 Nov.</b> The conclusion below (8-10 points of P2_MID leave no signal '
         'and are not explained) is superseded by section 11: with det2\'s spectrum measured on the DREAM bench, those muons '
         'are the low-amplitude tail below the VMM threshold (pillar soft edge and low charge tail). The numbers of this '
         'section are left as they were.</div>')
CORR8 = ('<div class="callout warn"><b>Correction, 29 Nov.</b> The signal-to-threshold ratios below take the threshold edge '
         'as 40 + 1.07 x dist_mV ADC. Measured (edge of every channel, pulser-triggered pedestals), the edge is about 5 ADC '
         'higher (REF: 63.5 ADC, not 58) on a pedestal measured with the test pulser on 29 Nov (40 to 51 ADC by chip): the '
         'P2_MID threshold is at 0.14 of the median muon signal at gain 3, 4.5 and 6 (S/T = 7, not 9). '
         'See section 11.</div>')
OPEN = ("<li><b>P2_MID's silent share</b>: accounted for with det2's DREAM data (section 11) except about 1.6 points, "
        "and det5 at the same position has a similar leftover: is it the P2_MID position (the only chamber on the iseg "
        "HV supply), the chips, or the chamber's day-to-day state? A DREAM run of det2 with a hygrometer reading, and "
        "the HV-channel swap of MID and OUT, would tell. Also left: VMM 10 channels 29 / 43 / 59 / 60 / 62, and the "
        "frame-phase dependence of P2_IN chip 6 (whose measured pedestal is also 25 ADC off its lever value).</li>")

OPEN3 = ("<li><b>The no-signal muons</b> (8-10 points of P2_MID): answered in section 11. DREAM records them on det2: they "
         "are the low-amplitude tail of its spectrum (pillar soft edge and low charge tail) below the VMM threshold.</li>")


TESTS_HEAD = ('<h2 id="tests-at-a-glance">Every test at a glance (29 Nov)</h2>'
              '<p>Many things were tested on this stand to find where the missed muons of P2_MID go: the read-out, dead time, '
              'crosstalk, the time window, the HV, the electronics gain, swapping the read-out, and finally det2\'s own DREAM data. '
              'Here each test has one card, in the same format, with its size in points of the silent share. The numbered '
              'sections below have the details.</p>')


def insert_html(doc, frag, tests=None):
    # remove a previous insertion exactly (re-running reproduces the same file)
    doc = re.sub(r'\n<!-- det2audit:(c6|c8) -->.*?<!-- det2audit:(c6end|c8end) -->', '', doc, flags=re.S)
    doc = re.sub(r'<!-- det2audit:(begin|top|tests) -->.*?<!-- det2audit:(end|topend|testsend) -->\n', '', doc, flags=re.S)
    if tests:
        k = doc.index('<h2>1. The set-up and the words</h2>')
        doc = doc[:k] + '<!-- det2audit:tests -->\n' + tests + '\n<!-- det2audit:testsend -->\n' + doc[k:]
    doc = re.sub(r'<!-- det2audit:open --><li>.*?</li>', lambda m: '<!-- det2audit:open -->' + OPEN, doc, count=1, flags=re.S)
    if '<!-- det2audit:open -->' not in doc:
        doc = doc.replace('<h2>12. References</h2>', '<h2>13. References</h2>').replace(
            '<h2>11. Open points</h2>', '<h2>12. Open points</h2>')
        doc = re.sub(r"(<!-- swap:open2 -->)?<li><b>P2_MID's extra silent share</b>.*?</li>", '<!-- det2audit:open -->' + OPEN, doc,
                     count=1, flags=re.S)
    doc = re.sub(r'(<!-- det2audit:open3 -->)?<li><b>The no-signal muons</b>.*?</li>', lambda m: '<!-- det2audit:open3 -->' + OPEN3,
                 doc, count=1, flags=re.S)
    doc = re.sub(r'<meta name="updated" content="[0-9-]+">', '<meta name="updated" content="2026-11-29">', doc, count=1)
    i = doc.index('<h2>12. Open points</h2>')
    doc = doc[:i] + '<!-- det2audit:begin -->\n' + frag + '\n<!-- det2audit:end -->\n' + doc[i:]
    for head, mark, txt in (('<h2>6. So where does the inefficiency arise?</h2>', 'c6', CORR6),
                            ('<h2>8. Checking that nothing is mixed up: four tests</h2>', 'c8', CORR8)):
        j = doc.index(head) + len(head)
        doc = doc[:j] + f'\n<!-- det2audit:{mark} -->\n' + txt + f'\n<!-- det2audit:{mark}end -->' + doc[j:]
    j = doc.index('<p class="faint">Data: lab cosmic stand')
    return doc[:j] + '<!-- det2audit:top -->\n' + UPDATE + '\n<!-- det2audit:topend -->\n' + doc[j:]


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('results_dir')
    ap.add_argument('--note', default=None)
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    R = json.load(open(os.path.join(a.results_dir, 'results.json')))
    p5 = os.path.join(a.results_dir, 'results_det5.json')
    R5 = json.load(open(p5)) if os.path.exists(p5) else None
    frag = section(R, R5)
    pp = os.path.join(a.results_dir, '..', 'pedestal', 'pedestal_card.json')
    tests = ST.fragment(R, json.load(open(pp)) if os.path.exists(pp) else None, heading=TESTS_HEAD, R5=R5)
    if a.out:
        open(a.out, 'w').write(frag)
        print('fragment', a.out, len(frag))
    if a.note:
        doc = insert_html(open(a.note).read(), frag, tests)
        open(a.note, 'w').write(doc)
        print('inserted into', a.note)
