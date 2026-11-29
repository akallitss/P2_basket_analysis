#!/usr/bin/env python3
# -*- coding: utf-8 -*-
""""Every test at a glance": one card per test of the VMM cosmic stand, same format for all (29 Nov 2026).

Each card says, in plain words, what was tested and how, gives the few numbers that decide it (share of the muons
concerned, silent share with and without the effect) and the effect in POINTS of P2_MID's silent share (one point =
one per cent of the tested muons), with one small two- or three-bar figure. A summary chart puts every effect on one
axis. Used by note/det2_vmm_audit_page.py (det2 page, section "cross-checks") and note/det2_audit_section.py (stand
note, section "every test at a glance").

Input: breakdown/results.json of det2_audit_breakdown.py (+ optional ../pedestal/pedestal_summary.json of the
pulser pedestal run). Numbers that are not in results.json (read-out swap, crosstalk, sample sizes of the stand note)
are in FIXED below with their source. Standard library only.

    stand_tests.py RESULTS_DIR --out FRAGMENT.html      # writes the fragment alone (for a look)
"""
import argparse
import html
import json
import os

# not in results.json: (value, source)
FIXED = dict(
    # read-out swap of 24 Nov (HANDOFF_swap_20261127.md section 2a, funnel, REF)
    swap=dict(det5_before=17.3, det5_after=17.0, det1_before=8.0, det1_after=8.0, err=0.4),
    # crosstalk in muon data (stand note section 5d) and tag windows rejected for it (section 5c)
    xtalk=dict(medium=1.0, saturated=24.0, rejected_mid=7.9),
    edge_share=8.7,          # % of the muons predicted 5-15 mm from the edge of the read-out area (edge_pred bins)
    edge_points=0.2,
    xd=2.5,                  # DREAM hit rule, % of the median signal
)

CSS = """
<style>
  .st { --st-cham: #6a4ce2; --st-thr: #00b894; --st-ro: #ec4647; --st-small: #f2a23a; --st-zero: #b4b8bf; --st-na: #8a8f98;
        --st-a: #f47230; --st-b: #9aa0aa; --st-track: rgba(0,0,0,.07); }
  @media (prefers-color-scheme: dark) {
    .st { --st-cham: #9887ef; --st-thr: #00a888; --st-ro: #eb6263; --st-small: #d98d2c; --st-zero: #5d626b; --st-na: #9c9c9c;
          --st-a: #e76624; --st-b: #6c717a; --st-track: rgba(255,255,255,.10); } }
  .st-sum svg { width: 100%; max-width: 640px; height: auto; display: block; overflow: visible; }
  .st-card svg { width: 100%; max-width: 300px; height: auto; display: block; overflow: visible; }
  .st svg text { font-family: inherit; fill: currentColor; font-size: 12px; }
  .st svg text.m { fill: var(--fg-muted, #5f6570); }
  .st svg text.b { font-weight: 700; }
  .st-sum { border: 1px solid var(--border, #e3e0d8); border-radius: 10px; background: var(--bg-elev, #fff); padding: .6rem .8rem; margin: 1rem 0; }
  .st-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(290px, 1fr)); gap: .8rem; margin: .8rem 0 1.2rem; }
  .st-card { border: 1px solid var(--border, #e3e0d8); border-radius: 10px; background: var(--bg-elev, #fff); padding: .7rem .85rem .6rem;
             display: flex; flex-direction: column; gap: .35rem; }
  .st-card h4 { margin: 0; font-size: 1rem; line-height: 1.25; }
  .st-card .q { margin: 0; font-size: .88rem; color: var(--fg-muted, #5f6570); }
  .st-card .how { margin: 0; font-size: .86rem; }
  .st-card .eff { display: flex; align-items: baseline; gap: .5rem; margin-top: auto; padding-top: .35rem; border-top: 1px solid var(--border, #e3e0d8); }
  .st-card .eff .v { font-size: 1.35rem; font-weight: 700; font-variant-numeric: tabular-nums; }
  .st-card .eff .l { font-size: .84rem; color: var(--fg-muted, #5f6570); }
  .st-card .tag { display: inline-block; font-size: .72rem; font-weight: 700; letter-spacing: .04em; text-transform: uppercase;
                  border-radius: 999px; padding: .05em .6em; color: #fff; }
  .st-key { display: flex; flex-wrap: wrap; gap: .3rem 1rem; font-size: .84rem; color: var(--fg-muted, #5f6570); margin: .2rem 0 .4rem; }
  .st-key i { display: inline-block; width: .8em; height: .8em; border-radius: 2px; margin-right: .35em; vertical-align: -.05em; }
  .st-how { font-size: .92rem; border-left: 4px solid var(--accent, #0b5cad); padding: .3rem .8rem; margin: .6rem 0; max-width: 82ch; }
</style>"""

CAT = {'cham': ('chamber', 'var(--st-cham)'), 'thr': ('VMM threshold', 'var(--st-thr)'),
       'ro': ('read-out hardware', 'var(--st-ro)'), 'small': ('small, measured', 'var(--st-small)'),
       'zero': ('tested: no effect', 'var(--st-zero)'), 'na': ('not attributed', 'var(--st-na)'),
       'side': ('other chamber', 'var(--st-b)')}


def e(s):
    return html.escape(str(s), quote=False)


def f1(x, d=1):
    s = f'{x:.{d}f}'
    return s.replace('-', '−') if not s.lstrip('-').strip('0.') == '' else s.lstrip('-')


def bars(rows, vmax=None, unit='%', w=300):
    """rows: (label, value, css colour, note) -> small horizontal bar figure, values printed at the bar end."""
    vmax = vmax or max(r[1] for r in rows) * 1.18 or 1
    lab_w, bh, gap = 132, 15, 9
    h = len(rows) * (bh + gap) + 4
    bw = w - lab_w - 48
    s = [f'<svg viewBox="0 0 {w} {h}" role="img" aria-label="{e("; ".join(f"{r[0]}: {r[1]:.1f}{unit}" for r in rows))}">']
    for i, (lab, v, col, note) in enumerate(rows):
        y = 2 + i * (bh + gap)
        s.append(f'<text x="{lab_w - 6}" y="{y + bh - 3}" text-anchor="end">{e(lab)}</text>')
        s.append(f'<rect x="{lab_w}" y="{y}" width="{bw}" height="{bh}" rx="3" style="fill:var(--st-track)"/>')
        s.append(f'<rect x="{lab_w}" y="{y}" width="{max(bw * min(v, vmax) / vmax, 1.5):.1f}" height="{bh}" rx="3" style="fill:{col}">'
                 f'<title>{e(lab)}: {v:.2f}{unit}{(" (" + note + ")") if note else ""}</title></rect>')
        txt = f'{v:.0f}' if unit == '' else f1(v, 2 if 0 < abs(v) < 0.95 else 1)
        s.append(f'<text class="b" x="{lab_w + bw * min(v, vmax) / vmax + 5:.1f}" y="{y + bh - 3}">{txt}{unit}</text>')
    s.append('</svg>')
    return ''.join(s)


def tests(R, P=None, R5=None):
    """the list of tests, each a dict: key, cat, title, question, how, figure rows, effect (points) or None, effect text."""
    T = R['tests']
    b = [x['value'] for x in R['budget']]
    tot = 100 * b[-1]
    pads = [p for p in R['pads'] if p.get('bad')]
    n6 = sum(p['n'] for p in pads)
    sil6 = 100 * sum(p['sil'] * p['n'] for p in pads) / n6
    nall = R['mid_classes_g6']['n']
    rest = 100 * R['bad_excess']['silent_wo_six']
    six = 100 * R['bad_excess']['excess_six']
    other_pads = 100 * (R['bad_excess']['excess'] - R['bad_excess']['excess_six'])
    tt = R['total']
    dt, hv, tc, win = T['dead_time'], T['hv'], T['time_cluster'], T['window']
    m_in = T['multi_n_in']
    sc, sh = R['scint'], R['shift']['silent']
    ph = T['phase']['P2_MID']['silent']
    h1, h2 = 100 * sum(ph[:8]) / 8, 100 * sum(ph[8:]) / 8
    cfg = {c['cfg']: c for c in R['by_cfg']}

    def gmean(prefix):
        cs = [c for k, c in cfg.items() if k.startswith(prefix)]
        n = sum(c['n'] for c in cs)
        return sum(c['silent'] * c['n'] for c in cs) / n

    A, B = 'var(--st-a)', 'var(--st-b)'
    X = FIXED
    L = []
    L.append(dict(key='chamber', cat='cham', title='The chamber itself',
                  q='Do some muons leave no signal in det2 at all, whatever the electronics?',
                  how=f'Same chamber, two days later, on the DREAM bench (25 Nov, same voltages), which records every pad down to '
                      f'{X["xd"]} % of the median muon signal. Muons with nothing at all: pillars, big pillars, a zero-signal floor.',
                  rows=[('DREAM: no signal', 100 * b[0], 'var(--st-cham)', 'stand angle mix'),
                        ('VMM: silent', tot, B, '')],
                  eff=100 * b[0]))
    L.append(dict(key='threshold', cat='thr', title='The VMM threshold',
                  q='How many real but small pulses fall below the VMM threshold?',
                  how=f'det2\'s DREAM pulse heights, cut at the threshold of the VMM channel each stand muon was predicted on '
                      f'({100 * R["calibrations"][next(iter(R["calibrations"]))]["x"]:.0f} % of the median signal instead of DREAM\'s {X["xd"]} %). '
                      f'Predicted silent share against the observed one (bad channels left out).',
                  rows=[('DREAM, its threshold', 100 * tt['pred0'], 'var(--st-cham)', ''),
                        ('DREAM, VMM thresh.', 100 * tt['pred'], 'var(--st-thr)', 'predicted'),
                        ('VMM: silent', 100 * tt['silent'], B, 'observed')],
                  eff=100 * b[1]))
    L.append(dict(key='pads', cat='ro', title='Six bad VMM channels',
                  q='Are some channels dead or weak?',
                  how=f'Pad by pad against the prediction. VMM 10 ch 29, 43, 59, 60, 62 and 11:48 are far above it; the bench sees these pads '
                      f'normally and four are bad again with det5 on the same hybrid: read-out side. {f1(100 * n6 / nall)} % of the muons '
                      f'cross them. (Four more pads, {f1(other_pads)} points, are chamber pads: a big pillar, shorted pairs.)',
                  rows=[('on these 6 channels', sil6, A, f'{n6} muons'), ('on all other pads', rest, B, '')],
                  eff=six))
    L.append(dict(key='window', cat='small', title='Hit just outside the time window',
                  q='Does the chamber fire, but too early or too late for the 140–310 ns window?',
                  how=f'Hits of det2 just before or after the window: {f1(100 * win["sil_pre"])} % / {f1(100 * win["sil_post"])} % of the silent '
                      f'muons have one, against {f1(100 * win["fo_pre"])} % / {f1(100 * win["fo_post"])} % of the found ones (random hits). The difference is real but late/early.',
                  rows=[('silent: hit before', 100 * win['sil_pre'], A, ''), ('found: hit before', 100 * win['fo_pre'], B, ''),
                        ('silent: hit after', 100 * win['sil_post'], A, ''), ('found: hit after', 100 * win['fo_post'], B, '')],
                  eff=100 * win['excess']))
    L.append(dict(key='dead', cat='small', title='Dead time',
                  q='Is the channel or chip still busy from the previous hit when the muon arrives?',
                  how=f'Muons whose chip had a hit less than 1 µs before, or whose channel less than 10 µs before: '
                      f'{f1(100 * dt["frac"], 2)} % of the muons.',
                  rows=[('busy channel/chip', 100 * dt['silent'], A, f'{f1(100 * dt["frac"], 2)} % of the muons'),
                        ('all others', 100 * dt['base'], B, '')],
                  eff=100 * dt['excess']))
    L.append(dict(key='chain', cat='small', title='Hits lost in the read-out chain',
                  q='Does the read-out lose hits on their way from the chip to the disk?',
                  how=f'The scintillator logic signals go through the same VMM read-out at random clock phase. Each time the coincidence '
                      f'(channel 0:40) is recorded, the three single-paddle pulses must be there too. Over {sc["n40"]:,} coincidences '
                      f'({sc["runs"]} runs) one of them is missing in {100 * sc["mean_loss"]:.2f} %.',
                  rows=[('pulses missing', 100 * sc['mean_loss'], A, 'per hit'), ('silent muons', tot, B, 'for scale')],
                  eff=100 * sc['mean_loss']))
    L.append(dict(key='wrongtime', cat='zero', title='Hits stamped with a wrong time',
                  q='Did the chamber fire, but the hit got a time stamp one read-out frame (92 µs) off?',
                  how=f'For the {sh["n"]:,} silent muons, hits near the predicted point up to ±3.2 ms away, folded on the frame. '
                      f'A wrongly dated hit would pile up at a multiple of the frame: {sh["peak"]} found where {sh["expected"]:.0f} are expected by chance.',
                  rows=[('at frame multiples', sh['peak'], A, 'hits found'), ('expected by chance', sh['expected'], B, '')], unit='',
                  eff=None, efft='< 0.05'))
    L.append(dict(key='hv', cat='zero', title='High-voltage events',
                  q='Is the chamber blind around a spark or a current spike on its HV supply?',
                  how=f'{hv["rate_h"]:.0f} small events per hour on the P2_MID supply (current +0.1 µA or 1 V). Muons within 10 s after or '
                      f'5 s before an event: {f1(100 * hv["frac"])} % of the muons.',
                  rows=[('near an HV event', 100 * hv['silent'], A, ''), ('all others', 100 * hv['base'], B, '')],
                  eff=100 * hv['excess'], efft='0'))
    L.append(dict(key='cluster', cat='zero', title='Silent muons in bunches',
                  q='Do silent muons come in bursts (a chip or the chamber off for a while)?',
                  how='Silent share of the muon that follows a silent muon, against the one that follows a found muon '
                      f'(median {tc["dt_median"]:.1f} s apart).',
                  rows=[('after a silent muon', 100 * tc['after_silent'], A, ''), ('after a found muon', 100 * tc['after_other'], B, '')],
                  eff=max(0.0, 100 * (tc['after_silent'] - tc['after_other'])), efft='0'))
    L.append(dict(key='phase', cat='zero', title='Position in the read-out frame',
                  q='Does the chip lose hits at some moments of its 92 µs read-out cycle?',
                  how=f'Silent share against the time of the muon within the frame (16 bins, χ²/ndf {T["phase"]["P2_MID"]["chi2"]:.1f}: flat). '
                      'Shown as first and second half of the frame.',
                  rows=[('first half', h1, A, ''), ('second half', h2, B, '')],
                  eff=None, efft='0'))
    L.append(dict(key='second', cat='zero', title='Second particles, wrong tags', short='Second particles, wrong tags',
                  q='Are the silent muons badly predicted, because a second particle or a noise hit spoilt a tag?',
                  how=f'Events with two or more hits in the tag chamber P2_IN ({f1(100 * m_in["n2"] / (m_in["n1"] + m_in["n2"]))} % of the muons). '
                      'Their "far" share doubles, but not their silent share. Silent is also flat in the tag pulse height.',
                  rows=[('2+ hits in a tag', 100 * m_in['sil2'], A, ''), ('one hit', 100 * m_in['sil1'], B, '')],
                  eff=max(0.0, 100 * (m_in['sil2'] - m_in['sil1']) * m_in['n2'] / (m_in['n1'] + m_in['n2'])), efft='0'))
    L.append(dict(key='xtalk', cat='zero', title='Crosstalk between channels',
                  q='Does crosstalk between neighbouring VMM channels cost efficiency?',
                  how=f'A neighbouring channel fires next to {f1(X["xtalk"]["medium"], 0)} % of medium muon pads and {f1(X["xtalk"]["saturated"], 0)} % of saturated ones. '
                      f'Crosstalk adds hits, it cannot remove one. It costs tags instead: {f1(X["xtalk"]["rejected_mid"])} % of the P2_MID muon windows are rejected '
                      'for an extra pad (smaller sample, same efficiency).',
                  rows=[('medium muon pad', X['xtalk']['medium'], B, 'neighbour fires'), ('saturated pad', X['xtalk']['saturated'], A, 'neighbour fires')],
                  eff=None, efft='0'))
    L.append(dict(key='gain', cat='zero', title='The VMM gain setting',
                  q='Does more electronics gain make the chamber more efficient?',
                  how='Weekend grid: gain 3, 4.5, 6 and 9 mV/fC, thresholds set from the noise of each channel. Gains 3–6 put the threshold at '
                      'the same charge and give the same silent share; gain 9 sits higher and loses more (not used in the budget).',
                  rows=[('gain 3', gmean('g3'), B, ''), ('gain 4.5 (REF)', gmean('g4.5'), B, ''), ('gain 6', gmean('g6'), B, ''),
                        ('gain 9', gmean('g9'), A, 'not used')],
                  eff=None, efft='0', sumt='0 (gains 3–6)'))
    sw = X['swap']
    L.append(dict(key='swap', cat='zero', title='Electronics or chamber? The read-out swap', short='Read-out swap (chamber or electronics)',
                  q='Does the silent share follow the electronics or the chamber?',
                  how='On 24 Nov the read-out of P2_MID and P2_OUT was swapped (cards and cables, connector for connector). '
                      'det5 at MID kept its 17 %, det1 at OUT its 8 %: the loss stays with the chamber.',
                  rows=[('det5, VMM 8–13', sw['det5_before'], A, 'before'), ('det5, VMM 14–19', sw['det5_after'], A, 'after'),
                        ('det1, VMM 14–19', sw['det1_before'], B, 'before'), ('det1, VMM 8–13', sw['det1_after'], B, 'after')],
                  eff=None, efft='0'))
    L.append(dict(key='edges', cat='na', title='Muons near the edge of the read-out area',
                  q='Are muons predicted close to the edge counted as silent although they missed the pads?',
                  how=f'Silent minus predicted, by distance of the prediction from the edge. Far from the edge it is {f1(100 * T["edge_pred"][4][2])} points (the '
                      f'"not attributed" offset); 5–15 mm from the edge ({f1(X["edge_share"])} % of the muons) it is '
                      f'{f1(100 * (T["edge_pred"][1][2] - T["edge_pred"][4][2]))}–{f1(100 * (T["edge_pred"][0][2] - T["edge_pred"][4][2]))} points more. '
                      'That extra is part of the "not attributed" term.',
                  rows=[('5–10 mm from edge', 100 * T['edge_pred'][0][2], A, 'silent − predicted'),
                        ('10–15 mm', 100 * T['edge_pred'][1][2], A, 'silent − predicted'),
                        ('30 mm and more', 100 * T['edge_pred'][4][2], B, 'silent − predicted')], unit=' pt',
                  eff=X['edge_points'], efft=f'≈ {X["edge_points"]}'))
    if P:
        var = {v['label']: v for v in R['budget_variants']}
        old = var.get('measured edges, pedestal = lever - 4.5 ADC')
        new = var.get(R.get('primary', ''))
        ef = (f'{100 * old["rest"]:.1f} → {100 * new["rest"]:.1f}') if old and new else P['efft']
        L.append(dict(key='pedestal', cat='thr', title='Where the threshold really sits: the pedestal',
                      q='The threshold in charge is threshold − pedestal: is the pedestal what we assumed?',
                      how=P['how'], rows=P['rows'], unit=P.get('unit', ' ADC'), eff=None, efft=ef,
                      effl='points not attributed (assumed → measured pedestal)'))
    if R5 and R5.get('groups'):
        g5 = R5['groups'].get('connector 5 (chips 12, 13), all pads')
        if g5:
            L.append(dict(key='det5', cat='na', title='The same test on det5, same position',
                          q='Does another chamber, read by the same chips at P2_MID, show the same leftover?',
                          how=f'det5 replaced det2 at P2_MID on 23 Nov (same VMM 8–13, same thresholds) and has its own DREAM run (9 Sep). '
                              f'On connector 5, where its contacts are good, it is {100 * g5["silent"]:.1f} ± {100 * g5["err"]:.1f} % silent against '
                              f'{100 * g5["pred"]:.1f} % predicted from its own spectrum: a leftover of the same size as det2\'s.',
                          rows=[('det5: silent', 100 * g5['silent'], A, 'connector 5'), ('det5: predicted', 100 * g5['pred'], B, 'own DREAM spectrum')],
                          eff=None, efft=f'+{100 * (g5["silent"] - g5["pred"]):.1f}', effl='points above the prediction (det5, connector 5)'))
    ph_in = T['phase_in_chip'].get('6')
    if ph_in:
        L.append(dict(key='p2in', cat='side', title='Side finding: P2_IN chip 6',
                      q='Is any chip of the other chambers losing hits with the read-out cycle?',
                      how=f'det3 at P2_IN, chip 6: its silent share moves with the 92 µs frame (χ²/ndf {ph_in["chi2"]:.1f}). '
                          'P2_MID and P2_OUT are flat. Not det2; to be followed up.',
                      rows=[('lowest phase bin', 100 * min(ph_in['silent']), B, ''), ('highest phase bin', 100 * max(ph_in['silent']), A, '')],
                      eff=None, efft='≥ 2', effl='points of P2_IN\'s silent share (det3)'))
    return L, tot, 100 * b[7]


def summary_svg(L, tot, na):
    rows = [t for t in L if t['cat'] in ('cham', 'thr', 'ro', 'small') and t.get('eff')] + \
           [dict(title='Not attributed', cat='na', eff=na)]
    rows.sort(key=lambda t: -t['eff'])
    zero = [t for t in L if t['cat'] == 'zero']
    w, lab_w, bh, gap = 600, 215, 16, 8
    n = len(rows) + len(zero)
    h = n * (bh + gap) + 46
    vmax = 8.0
    bw = w - lab_w - 60
    X = lambda v: lab_w + bw * v / vmax
    s = [f'<svg viewBox="0 0 {w} {h}" role="img" aria-label="effect of every test in points of the silent share">']
    for v in range(0, 9, 2):
        s.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="0" y2="{h - 34}" style="stroke:var(--st-track)"/>'
                 f'<text class="m" x="{X(v):.1f}" y="{h - 20}" text-anchor="middle">{v}</text>')
    s.append(f'<text class="m" x="{lab_w + bw / 2:.0f}" y="{h - 4}" text-anchor="middle">points of the {tot:.1f} % silent muons of det2 on the stand</text>')
    y = 2
    for t in rows + zero:
        col = CAT[t['cat']][1]
        v = t.get('eff') or 0.0
        txt = (t.get('sumt') or t.get('efft')) if t['cat'] == 'zero' else f1(v, 2 if v < 0.95 else 1)
        s.append(f'<text x="{lab_w - 8}" y="{y + bh - 3}" text-anchor="end">{e(t.get("short", t["title"]))}</text>')
        if t['cat'] == 'zero':
            s.append(f'<circle cx="{X(0) + 4:.1f}" cy="{y + bh / 2:.1f}" r="4" style="fill:{col}"/>')
            s.append(f'<text class="m" x="{X(0) + 14:.1f}" y="{y + bh - 3}">{e(txt)}: tested, no effect</text>')
        else:
            s.append(f'<rect x="{X(0):.1f}" y="{y}" width="{max(X(v) - X(0), 2):.1f}" height="{bh}" rx="3" style="fill:{col}">'
                     f'<title>{e(t["title"])}: {v:.2f} points</title></rect>')
            s.append(f'<text class="b" x="{X(v) + 6:.1f}" y="{y + bh - 3}">{txt}</text>')
        y += bh + gap
    s.append('</svg>')
    return ''.join(s)


def card(t):
    name, col = CAT[t['cat']]
    unit = t.get('unit', '%')
    vmax = None
    if unit == '%':
        vmax = max(max(r[1] for r in t['rows']) * 1.15, 1.0)
    fig = bars(t['rows'], vmax=vmax, unit=unit if unit != '%' else ' %')
    if t.get('eff') is not None and t['cat'] != 'zero':
        ev = f1(t['eff'], 2 if t['eff'] < 0.95 else 1)
        if t.get('efft'):
            ev = t['efft']
    else:
        ev = t.get('efft', '0')
    return (f'<div class="st-card" id="test-{t["key"]}"><span class="tag" style="background:{col}">{e(name)}</span>'
            f'<h4>{e(t["title"])}</h4><p class="q">{e(t["q"])}</p>{fig}<p class="how">{t["how"]}</p>'
            f'<div class="eff"><span class="v">{e(ev)}</span><span class="l">{e(t.get("effl", "points of the silent share"))}</span></div></div>')


def fragment(R, P=None, heading=None, intro=True, R5=None):
    L, tot, na = tests(R, P, R5)
    keys = ''.join(f'<span><i style="background:{c}"></i>{e(n)}</span>' for k, (n, c) in CAT.items() if k != 'side')
    h = [CSS, '<div class="st">']
    if heading:
        h.append(heading)
    if intro:
        h.append(f'<p class="st-how"><b>How to read the cards.</b> Every test splits the tested muons into the ones the effect could touch and '
                 f'all the others, and compares how often each group is silent. The effect in <b>points</b> (per cent of all tested muons) is '
                 f'<i>share of muons touched × (silent with − silent without)</i>. The total to explain is {tot:.1f} points (det2 at P2_MID, '
                 f'weekend 19–22 Nov, REF, gain 3 and gain 6).</p>')
    h.append(f'<div class="st-sum">{summary_svg(L, tot, na)}<div class="st-key">{keys}</div></div>')
    h.append('<div class="st-grid">' + ''.join(card(t) for t in L) + '</div></div>')
    return '\n'.join(h)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('results_dir')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    R = json.load(open(os.path.join(a.results_dir, 'results.json')))
    pp = os.path.join(a.results_dir, '..', 'pedestal', 'pedestal_card.json')
    P = json.load(open(pp)) if os.path.exists(pp) else None
    p5 = os.path.join(a.results_dir, 'results_det5.json')
    open(a.out, 'w').write(fragment(R, P, R5=json.load(open(p5)) if os.path.exists(p5) else None))
    print('wrote', a.out)
