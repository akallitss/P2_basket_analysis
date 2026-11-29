#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""CERN page "det2 with VMM and with DREAM: where the missed muons go" (29 Nov 2026), self-contained HTML.

Usage: det2_vmm_audit_page.py RESULTS_DIR OUT_HTML

RESULTS_DIR is the breakdown folder of det2_audit_breakdown.py (results.json, results_det5.json, summary.txt).
Optional inputs, read through RESULTS_DIR/.. when they exist (the page degrades gracefully without them):
  dream_emu/spectra.csv, loss_by_angle.csv, pillar_profile.csv   (stage 59: fine loss curve, loss by angle, pillar profile)
  calib/x_summary.csv, chip_calib.csv                            (threshold edge, lever pedestal, median muon per configuration)

Every chart is inline SVG built here from those files (no matplotlib, no external script, font or image). Numbers in
the prose are formatted from results.json wherever the JSON has them; the numbers that exist only in the audit text
(cosmic_vmm_analysis/AUDIT_det2_vmm_missed_muons_20261129.md) are collected in AUDIT below, or read from summary.txt.
Standard library only. The page is unlisted (cern-site/notes/unlisted/); this script does not build the hub or deploy.
"""
import csv
import html
import json
import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stand_tests as ST  # noqa: E402  (the test cards, shared with the stand note)

TITLE = 'det2 with VMM and with DREAM: where the missed muons go'
DATE = '2026-11-29'
STATUS_DATE = '29 Nov 2026'
TAGS = 'P2,det2,VMM,DREAM,cosmics,efficiency,threshold,pillars,analysis'
STAND_NOTE = '2026-11-19-where-do-the-missed-muons-go-the-vmm-cosmic-stand-step-by-step.html'
BENCH_NOTE = '../2026-11-26-chasing-det2s-lost-muons-a-cosmic-bench-efficiency-investigation.html'
DEFORM_NOTE = '../2026-11-27-how-det2-is-bent-reading-a-detectors-shape-from-its-pulses.html'

# Numbers that are in the audit text only (not in results.json). Update here if the audit changes.
AUDIT = dict(
    x_dream=0.025,              # DREAM hit rule as a fraction of the median signal (28 ADC of 1142)
    dream_rule_adc=28, dream_noise=5.9,
    gain_rms=0.33,              # rms of ln(local median) over connectors 3-5 (summary.txt: 0.332)
    stand_pointing=4.7, stand_radius=14.4, stand_margin=5.5, bench_pointing=0.7,
    delta=1.1, delta_lo=-0.4, delta_hi=2.6,         # lever - pedestal, ADC: measured 29 Nov on VMM 8-13 (gain 4.5), +- 1.5
    delta_old=4.5,                                   # what was assumed before the pulser run of 29 Nov (range 1-8)
    # lever - direct pedestal [ADC], error of the median; 29 Nov from pedestal/summary.txt (det2_audit_pedestal_run.py),
    # 16 Nov converted to the per-configuration lever (K-scan lever - b_lever = 0.8 / 1.8 ADC on VMM 2 / 3)
    ped_direct=[(('29 Nov, VMM 8–13 (det2\'s chips)', 'gain 4.5, 380 channels'), 1.1, 0.35),
                (('29 Nov, VMM 8–13', 'gain 3'), 0.9, 0.4),
                (('29 Nov, VMM 8–13', 'gain 6'), 0.7, 0.45),
                (('16 Nov, VMM 2 (P2_IN)', 'old DAQ PC'), 4.1, 1.0),
                (('16 Nov, VMM 3 (P2_IN)', 'old DAQ PC'), -0.6, 1.1),
                (('same test pulse at gain 4.5', 'and gain 9 (12 channels)'), 10.0, 4.0)],
    ped_hv200=0.2, ped_sig0=2.97, ped_sig200=4.45, ped_stab='+0.6 / +0.8', edge_shift=-0.7,
    slope_mid=1.11,             # ADC per monitor-mV, P2_MID
    lever_chips=[45, 45, 41, 43, 52, 47],           # lever pedestal, chip medians VMM 8-13 (calib/chip_calib.csv if present)
    x_old=0.11, x_in=0.125, x_out=0.22, x_g9='0.25–0.29',
    lin=[0.98, 0.94, 0.90, 0.84],                    # pdo response / linear at 300 / 500 / 700 / 900 ADC
    g9_ratio='0.91–0.94',
    k_scan_low='13.1', k_scan_low_err='1.6 ± 1.2', found_low='77.3 ± 1.0', found_k0='77.6',
    far_tail=1.4, edge_overall=0.2,
    ref_pads=dict(e=63.5, b_lever=44.6, t_set=17.0, m_raw=189.5),     # REF, P2_MID medians (calib/x_summary.csv if present)
)

MINUS = '\u2212'


# ---------------------------------------------------------------- formatting
def num(x, d=1):
    s = f'{x:.{d}f}'
    if s.startswith('-'):
        s = s[1:] if float(s) == 0 else MINUS + s[1:]
    return s


def pc(x, d=1):
    return num(100 * x, d)


def sgn(x, d=1):
    s = num(x, d)
    return s if s.startswith(MINUS) else '+' + s


def ti(n):
    return f'{int(n):,}'


def esc(s):
    return html.escape(str(s), quote=True)


def binerr(p, n):
    return math.sqrt(max(p * (1 - p), 0) / n) if n else 0.0


def interp(x, xs, ys):
    if x <= xs[0]:
        return ys[0]
    for i in range(1, len(xs)):
        if x <= xs[i]:
            f = (x - xs[i - 1]) / (xs[i] - xs[i - 1])
            return ys[i - 1] + f * (ys[i] - ys[i - 1])
    return ys[-1]


def nice_ticks(lo, hi, n=5):
    span = hi - lo
    step = 10 ** math.floor(math.log10(span / n))
    e = span / n / step
    step *= 10 if e >= 7.5 else 5 if e >= 3.5 else 2 if e >= 1.5 else 1
    t = math.ceil(lo / step - 1e-9) * step
    out = []
    while t <= hi + 1e-9:
        out.append(0.0 if abs(t) < 1e-12 else round(t, 10))
        t += step
    return out


def tf(t):
    return f'{t:g}'.replace('-', MINUS)


def mix(c1, c2, f):
    a = [int(c1[i:i + 2], 16) for i in (1, 3, 5)]
    b = [int(c2[i:i + 2], 16) for i in (1, 3, 5)]
    return '#' + ''.join(f'{round(a[i] + f * (b[i] - a[i])):02x}' for i in range(3))


def ramp(stops, n):
    """n colours along a list of hex stops (piecewise linear in sRGB)."""
    out = []
    for i in range(n):
        t = i / (n - 1) * (len(stops) - 1)
        j = min(int(t), len(stops) - 2)
        out.append(mix(stops[j], stops[j + 1], t - j))
    return out


# ---------------------------------------------------------------- inputs
def read_csv(path):
    if not os.path.exists(path):
        return None
    with open(path, newline='') as f:
        return list(csv.DictReader(f))


def fl(v, default=float('nan')):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def load(results_dir):
    R = json.load(open(os.path.join(results_dir, 'results.json')))
    p5 = os.path.join(results_dir, 'results_det5.json')
    R5 = json.load(open(p5)) if os.path.exists(p5) else None
    up = os.path.dirname(os.path.abspath(results_dir).rstrip('/'))
    E = {}
    pc_ = os.path.join(up, 'pedestal', 'pedestal_card.json')
    E['pedcard'] = json.load(open(pc_)) if os.path.exists(pc_) else None
    sp = os.path.join(up, 'dream_emu', 'spectra.csv')
    E['curve'] = None
    if os.path.exists(sp):
        cur = []
        with open(sp, newline='') as f:
            for r in csv.DictReader(f):
                if r['dataset'] == 'long' and r['sample'] == 'conn3-5' and r['split'] == 'all':
                    cur.append((fl(r['x_ref']), 100 * fl(r['L_near'])))
        E['curve'] = sorted(c for c in cur if c[0] == c[0]) or None
    ang = read_csv(os.path.join(up, 'dream_emu', 'loss_by_angle.csv'))
    E['angle'] = [r for r in ang if r['dataset'] == 'long' and r['sample'] == 'conn3-5' and r['split'] == 'tan_theta'
                  and fl(r['hi']) <= 0.4 + 1e-9] if ang else None
    pil = read_csv(os.path.join(up, 'dream_emu', 'pillar_profile.csv'))
    E['pillar'] = pil
    xs = read_csv(os.path.join(up, 'calib', 'x_summary.csv'))
    E['ref'] = dict(AUDIT['ref_pads'], src='audit text')
    if xs:
        for r in xs:
            if r['chamber'] == 'P2_MID' and r['lab'].strip().endswith('REF'):
                E['ref'] = dict(e=fl(r['e_adc']), b_lever=fl(r['b_lever']), t_set=fl(r['T_set_mV']), m_raw=fl(r['m_median_raw']),
                                src='calib/x_summary.csv')
    cc = read_csv(os.path.join(up, 'calib', 'chip_calib.csv'))
    E['lever_chips'] = AUDIT['lever_chips']
    if cc:
        v = [round(fl(r['b_lever_REF'])) for r in cc if r['chamber'] == 'P2_MID']
        if len(v) == 6:
            E['lever_chips'] = v
    st = os.path.join(results_dir, 'summary.txt')
    E['gain_rms'] = AUDIT['gain_rms']
    E['lin'] = AUDIT['lin']
    if os.path.exists(st):
        txt = open(st).read()
        m = re.search(r'gain map rms of ln\(local median\) ([\d.]+)', txt)
        if m:
            E['gain_rms'] = float(m.group(1))
        m = re.search(r'response vs linear at expected ADC 300 / 500 / 700 / 900[^:]*: ([\d.]+) / ([\d.]+) / ([\d.]+) / ([\d.]+)', txt)
        if m:
            E['lin'] = [float(g) for g in m.groups()]
    return R, R5, E


# ---------------------------------------------------------------- SVG helpers
class Fr:
    """Small chart frame: axes, grid, ticks; data coordinates -> pixels."""

    def __init__(self, x, y, w=540, h=330, title=None, xl=None, yl=None, xt=None, yt=None, xf=tf, yf=tf, m=None, aria=None,
                 nx=6, ny=5, xlabels=None):
        self.w, self.h = w, h
        self.m = dict(l=52, r=16, t=32 if title else 14, b=46)
        if m:
            self.m.update(m)
        self.x0, self.x1 = x
        self.y0, self.y1 = y
        M = self.m
        o = [f'<svg viewBox="0 0 {w} {h}" role="img" aria-label="{esc(aria or title or "")}">']
        if title:
            o.append(f'<text class="ttl" x="{M["l"]}" y="18">{esc(title)}</text>')
        yt = nice_ticks(self.y0, self.y1, ny) if yt is None else yt
        for t in yt:
            o.append(f'<line class="s-grid" x1="{M["l"]}" x2="{w - M["r"]}" y1="{self.Y(t):.1f}" y2="{self.Y(t):.1f}"/>'
                     f'<text x="{M["l"] - 7}" y="{self.Y(t) + 4:.1f}" text-anchor="end">{yf(t)}</text>')
        if xlabels is not None:
            for xv, lab in xlabels:
                o.append(f'<text x="{self.X(xv):.1f}" y="{h - M["b"] + 16}" text-anchor="middle">{esc(lab)}</text>')
        else:
            xt = nice_ticks(self.x0, self.x1, nx) if xt is None else xt
            for t in xt:
                o.append(f'<text x="{self.X(t):.1f}" y="{h - M["b"] + 16}" text-anchor="middle">{xf(t)}</text>')
        o.append(f'<line class="s-axis" x1="{M["l"]}" x2="{w - M["r"]}" y1="{h - M["b"]}" y2="{h - M["b"]}"/>')
        if xl:
            o.append(f'<text class="lab" x="{M["l"] + (w - M["l"] - M["r"]) / 2:.1f}" y="{h - 8}" text-anchor="middle">{esc(xl)}</text>')
        if yl:
            cy = M['t'] + (h - M['t'] - M['b']) / 2
            o.append(f'<text class="lab" transform="rotate(-90 14 {cy:.1f})" x="14" y="{cy:.1f}" text-anchor="middle">{esc(yl)}</text>')
        self.o = o

    def X(self, v):
        return self.m['l'] + (v - self.x0) / (self.x1 - self.x0) * (self.w - self.m['l'] - self.m['r'])

    def Y(self, v):
        return self.h - self.m['b'] - (v - self.y0) / (self.y1 - self.y0) * (self.h - self.m['t'] - self.m['b'])

    def add(self, s):
        self.o.append(s)

    def path(self, pts, cls, width=2, dash=None, opacity=None):
        d = ''.join(f'{"L" if i else "M"}{self.X(a):.1f},{self.Y(b):.1f}' for i, (a, b) in enumerate(pts))
        extra = (f' stroke-dasharray="{dash}"' if dash else '') + (f' opacity="{opacity}"' if opacity else '')
        self.o.append(f'<path class="s-{cls} f-none" stroke-width="{width}" stroke-linejoin="round" stroke-linecap="round"{extra} d="{d}"/>')

    def area(self, upper, lower, cls, opacity=1.0, sep=True):
        pts = [(self.X(a), self.Y(b)) for a, b in upper] + [(self.X(a), self.Y(b)) for a, b in reversed(lower)]
        d = ' '.join(f'{a:.1f},{b:.1f}' for a, b in pts)
        st = ' style="stroke:var(--plot)" stroke-width="1.5" stroke-linejoin="round"' if sep else ''
        self.o.append(f'<polygon class="f-{cls}" opacity="{opacity}"{st} points="{d}"/>')

    def ebar(self, x, y, e, cls, width=1.5):
        if e and e == e:
            self.o.append(f'<line class="s-{cls}" stroke-width="{width}" x1="{self.X(x):.1f}" x2="{self.X(x):.1f}" '
                          f'y1="{self.Y(y - e):.1f}" y2="{self.Y(y + e):.1f}"/>')

    def hbar(self, x, y, e, cls, width=1.5):
        self.o.append(f'<line class="s-{cls}" stroke-width="{width}" y1="{self.Y(y):.1f}" y2="{self.Y(y):.1f}" '
                      f'x1="{self.X(x - e):.1f}" x2="{self.X(x + e):.1f}"/>')

    def mark(self, x, y, cls, shape='c', r=4.5, hollow=False, tip=None):
        self.o.append(marker(self.X(x), self.Y(y), cls, shape, r, hollow, tip))

    def text(self, x, y, s, cls='lab', anchor='start', dx=0, dy=0, halo=False):
        c = cls + (' halo' if halo else '')
        self.o.append(f'<text class="{c}" x="{self.X(x) + dx:.1f}" y="{self.Y(y) + dy:.1f}" text-anchor="{anchor}">{esc(s)}</text>')

    def vline(self, x, cls='muted', dash='4 3', y0=None, y1=None, width=1.2):
        ya = self.Y(self.y0 if y0 is None else y0)
        yb = self.Y(self.y1 if y1 is None else y1)
        d = f' stroke-dasharray="{dash}"' if dash else ''
        self.o.append(f'<line class="s-{cls}" stroke-width="{width}"{d} x1="{self.X(x):.1f}" x2="{self.X(x):.1f}" y1="{ya:.1f}" y2="{yb:.1f}"/>')

    def hline(self, y, cls='muted', dash='4 3', x0=None, x1=None, width=1.2):
        xa = self.X(self.x0 if x0 is None else x0)
        xb = self.X(self.x1 if x1 is None else x1)
        d = f' stroke-dasharray="{dash}"' if dash else ''
        self.o.append(f'<line class="s-{cls}" stroke-width="{width}"{d} y1="{self.Y(y):.1f}" y2="{self.Y(y):.1f}" x1="{xa:.1f}" x2="{xb:.1f}"/>')

    def band(self, xa, xb, cls, opacity=0.5):
        self.o.append(f'<rect class="f-{cls}" opacity="{opacity}" x="{self.X(xa):.1f}" y="{self.m["t"]}" width="{self.X(xb) - self.X(xa):.1f}" '
                      f'height="{self.h - self.m["t"] - self.m["b"]}"/>')

    def done(self):
        return ''.join(self.o) + '</svg>'


def marker(cx, cy, cls, shape='c', r=4.5, hollow=False, tip=None):
    if hollow:
        a = f'class="s-{cls}" style="fill:var(--plot)" stroke-width="1.8"'
    else:
        a = f'class="f-{cls}" style="stroke:var(--plot)" stroke-width="1.5"'
    if shape == 'c':
        s = f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r}" {a}/>'
    elif shape == 's':
        q = r * 0.9
        s = f'<rect x="{cx - q:.1f}" y="{cy - q:.1f}" width="{2 * q:.1f}" height="{2 * q:.1f}" {a}/>'
    elif shape == 'd':
        q = r * 1.25
        s = f'<polygon points="{cx:.1f},{cy - q:.1f} {cx + q:.1f},{cy:.1f} {cx:.1f},{cy + q:.1f} {cx - q:.1f},{cy:.1f}" {a}/>'
    else:
        q = r * 1.25
        s = f'<polygon points="{cx:.1f},{cy - q:.1f} {cx + q:.1f},{cy + q * 0.85:.1f} {cx - q:.1f},{cy + q * 0.85:.1f}" {a}/>'
    if tip:
        s += f'<circle class="hit" cx="{cx:.1f}" cy="{cy:.1f}" r="12"><title>{esc(tip)}</title></circle>'
    return s


def key(cls, shape='line', hollow=False, dash=None, label=''):
    """one legend entry: a small inline SVG key + text."""
    if shape == 'line':
        d = f' stroke-dasharray="{dash}"' if dash else ''
        k = f'<svg class="key" viewBox="0 0 22 12" aria-hidden="true"><line class="s-{cls}" stroke-width="2.4"{d} x1="1" x2="21" y1="6" y2="6"/></svg>'
    elif shape == 'box':
        k = f'<svg class="key" viewBox="0 0 12 12" aria-hidden="true" style="width:12px"><rect class="f-{cls}" x="1" y="1" width="10" height="10" rx="2"/></svg>'
    else:
        k = f'<svg class="key" viewBox="0 0 14 12" aria-hidden="true" style="width:14px">{marker(7, 6, cls, shape, 3.8, hollow)}</svg>'
    return f'<span>{k}{label}</span>'


def legend(*items):
    return '<div class="legend">' + ''.join(items) + '</div>'


def chart(svg, cap=None, leg=''):
    c = f'<figcaption>{cap}</figcaption>' if cap else ''
    return f'<figure><div class="chart">{svg}{leg}</div>{c}</figure>'


def table(head, rows, cls='t num', foot=None, left=()):
    def td(tag, i, c):
        return f'<{tag} class="l">{c}</{tag}>' if i in left else f'<{tag}>{c}</{tag}>'
    h = '<tr>' + ''.join(td('th', i, c) for i, c in enumerate(head)) + '</tr>'
    b = ''.join('<tr>' + ''.join(td('td', i, c) for i, c in enumerate(r)) + '</tr>' for r in rows)
    return f'<div class="tw"><table class="{cls}">{h}{b}</table></div>' + (f'<p class="muted small">{foot}</p>' if foot else '')


CFG = {'g4.5 trimmed_Km18': 'REF (gain 4.5, trimmed)', 'g3 gscan_hvon2': 'gain 3, R2', 'g3 gscan_hvon10': 'gain 3, R10',
       'g3 gscan_hvon50': 'gain 3, R50', 'g6 gscan_hvon2': 'gain 6, R2', 'g6 gscan_hvon10': 'gain 6, R10',
       'g6 gscan_hvon50': 'gain 6, R50', 'g9 gscan_hvon2': 'gain 9, R2', 'g9 gscan_hvon10': 'gain 9, R10',
       'g9 gscan_hvon50': 'gain 9, R50'}
VAR = {'measured edges, pedestal = lever - 4.5 ADC': 'adopted: pedestal = lever − 4.5 ADC',
       'measured edges, lever - 1 ADC': 'pedestal = lever − 1 ADC',
       'measured edges, lever - 8 ADC': 'pedestal = lever − 8 ADC',
       'nominal: 46 ADC, 1.07 ADC/mV x dist_mV': 'old recipe: 46 ADC, 1.07 ADC/mV',
       'DREAM pad within 22 mm (not anywhere in the event)': 'DREAM: largest pad within 22 mm',
       'DREAM spectrum of 24 Nov (same voltages, other day)': 'DREAM spectrum of 24 Nov',
       'measured edges, pedestal measured with the pulser (29 Nov)': 'adopted: pedestal measured with the pulser (29 Nov)',
       'measured edges, pulser pedestal + 1.5 ADC': 'pulser pedestal + 1.5 ADC',
       'measured edges, pulser pedestal - 1.5 ADC': 'pulser pedestal − 1.5 ADC'}
K0, K1, K8, KN = list(VAR)[:4]


def cfgname(c):
    return CFG.get(c, c)


def tanmid(lab):
    a, b = [float(v) for v in re.findall(r'[\d.]+', lab)[:2]]
    return (a + b) / 2, a, b


# ---------------------------------------------------------------- derived numbers used in several places
def derive(R, R5, E):
    global K0, K1, K8
    K0 = R.get('primary', K0)                       # the calibration the budget uses (results.json says which)
    K1, K8 = R.get('range_labels', [K1, K8])        # its range: smaller / larger threshold term
    D = {'pulser': K0.startswith('measured edges, pedestal measured')}
    b = [x['value'] for x in R['budget']]
    D['b'] = b
    D['tot'] = b[8]
    D['minor'] = b[3] + b[4] + b[5] + b[6]
    var = {v['label']: v for v in R['budget_variants']}
    D['var'] = var
    D['thr_lo'], D['thr_hi'] = var[K1]['threshold'], var[K8]['threshold']
    D['na_lo'], D['na_hi'] = var[K8]['rest'], var[K1]['rest']
    cal = R['calibrations']
    D['x0'] = cal[K0].get('x', 0.166)
    D['x1'] = cal[K1].get('x', 0.143)
    D['x8'] = cal[K8].get('x', 0.189)
    D['xn'] = cal[KN].get('x', 0.126)
    db = [d for d in R['dream_budget'] if d['sample'] == 'conn3-5']
    D['db'] = db
    xs = []
    for d in db:
        m = re.search(r'([\d.]+)\s*$', str(d['threshold']))
        xs.append(float(m.group(1)) if m and 'x' in str(d['threshold']) else AUDIT['x_dream'])
    D['dbx'] = xs
    D['parts'] = {k: [d[k] for d in db] for k in ('small_pillars', 'tail_far', 'big_pillars', 'distant', 'total')}
    D['at_vmm'] = {k: interp(D['x0'], xs, v) for k, v in D['parts'].items()}
    ds = {(r['dataset'], r['sample']): r for r in R['dream_stability']}
    D['long'] = ds.get(('long', 'conn3-5'))
    D['align'] = ds.get(('align', 'conn3-5'))
    D['mesh'] = sorted((r for r in R['dream_stability'] if r['sample'] == 'conn3-5' and r['kind'] == 'mesh'), key=lambda r: r['v_mesh'])
    D['median'] = D['long']['median_found']
    D['ntr'] = db[0]['n']
    sp = R['spectrum']
    D['above1_vmm'] = sum(v for e, v in zip(sp['edges'][:-1], sp['vmm']) if e >= 1.0 - 1e-9)
    D['above1_dream'] = sum(v for e, v in zip(sp['edges'][:-1], sp['dream']) if e >= 1.0 - 1e-9)
    P = R['pads']
    Q = [p for p in P if p['n'] >= 50]
    D['npad50'] = len(Q)
    D['chi2_all'] = sum(p['zsc'] ** 2 for p in Q) / len(Q)
    lo = [p for p in Q if p['zsc'] <= 3]
    D['chi2_wo'] = sum(p['zsc'] ** 2 for p in lo) / len(lo)
    D['flag'] = sorted((p for p in Q if p['zsc'] > 3), key=lambda p: -p['zsc'])
    D['det5bad'] = {(a[0], a[1]) for a in R5['bad_pads']['pads']} if R5 and 'bad_pads' in R5 else set()
    return D


# ---------------------------------------------------------------- charts
def budget_svg(R, D):
    b = [100 * v for v in D['b']]
    tot = b[8]
    W, H, x0, x1, yb, hb = 580, 158, 10, 570, 58, 30
    sc = (x1 - x0) / tot
    names = ['the chamber: nothing for DREAM either', 'VMM threshold on the low tail of the spectrum', 'pads far above the prediction',
             'dead time of the channel / chip', 'hit lost in the read-out chain', 'HV events', 'hit outside the 140–310 ns window',
             'not attributed']
    cls = ['cham', 'thr', 'pads', 'minor', 'minor', 'minor', 'minor', 'na']
    o = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="Budget of the silent muons of det2 on the VMM stand, in points of the tested muons: '
         + ', '.join(f'{n} {num(v, 2)}' for n, v in zip(names, b)) + f'; total {num(tot)}.">',
         '<defs><pattern id="hatch" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'
         '<rect width="6" height="6" class="f-plot"/><line x1="0" y1="0" x2="0" y2="6" class="s-na" stroke-width="3"/></pattern></defs>',
         f'<text class="ttl" x="{x0}" y="18">Of 100 tested muons, {num(tot)} leave no hit in det2 on the VMM stand</text>']
    x = x0
    cen = []
    for v, c, n in zip(b, cls, names):
        w = v * sc
        cen.append(x + w / 2)
        if w > 0.6:
            fill = 'fill="url(#hatch)" class="s-na" stroke-width="1"' if c == 'na' else f'class="f-{c}"'
            o.append(f'<rect {fill} x="{x + 1:.1f}" y="{yb}" width="{max(w - 2, 1):.1f}" height="{hb}" rx="3"><title>{esc(n)}: {num(v, 2)} points</title></rect>')
        x += w
    for i, lab in ((0, 'the chamber'), (1, 'the VMM threshold'), (2, 'pads')):
        o.append(f'<text class="lab" x="{cen[i]:.1f}" y="{yb - 9}" text-anchor="middle">{lab}</text>')
        o.append(f'<text class="on-{cls[i]} b" x="{cen[i]:.1f}" y="{yb + hb / 2 + 5:.1f}" text-anchor="middle" style="font-size:15px">{num(b[i])}</text>')
    xm = (cen[3] - b[3] * sc / 2 + cen[6] + b[6] * sc / 2) / 2
    xn = cen[7]
    o.append(f'<line class="s-muted" x1="{xm:.1f}" x2="{xm:.1f}" y1="{yb + hb + 3}" y2="{yb + hb + 18}"/>')
    o.append(f'<text class="lab" x="{xm + 4:.1f}" y="{yb + hb + 32}" text-anchor="end">dead time, read-out chain, time window '
             f'<tspan class="b">{num(100 * D["minor"])}</tspan></text>')
    o.append(f'<line class="s-muted" x1="{xn:.1f}" x2="{xn:.1f}" y1="{yb + hb + 3}" y2="{yb + hb + 42}"/>')
    o.append(f'<text class="lab" x="{x1}" y="{yb + hb + 56}" text-anchor="end">not attributed <tspan class="b">{num(b[7])}</tspan> '
             f'({num(100 * D["na_lo"])} … {sgn(100 * D["na_hi"])})</text>')
    return ''.join(o) + '</svg>'


def setup_stand_svg(D):
    def xm(y):
        return 238 + (y - 14) * 64 / 336
    o = ['<svg class="ill" viewBox="0 0 540 372" role="img" aria-label="VMM cosmic stand: three pad chambers between scintillator paddles. '
         'The muon is tagged in P2_IN and P2_OUT; the straight line through the two tags predicts where it crossed det2 at P2_MID.">',
         '<rect class="f-muted" x="170" y="26" width="200" height="7" rx="2"/><rect class="f-muted" x="170" y="38" width="200" height="7" rx="2"/>',
         '<text class="m" x="380" y="40">two top paddles</text>',
         '<rect class="f-muted" x="170" y="326" width="200" height="7" rx="2"/><text class="m" x="380" y="334">bottom paddle</text>']
    for y, nm, sub, hi in ((96, 'P2_IN', 'det3 · tag', False), (176, 'P2_MID', 'det2 · probe', True), (256, 'P2_OUT', 'det1 · tag', False)):
        c = 'class="f-vmmsoft s-vmm" stroke-width="1.6"' if hi else 'class="f-pad"'
        o.append(f'<rect {c} x="120" y="{y}" width="300" height="20" rx="3"/>')
        o.append(f'<text class="b" x="112" y="{y + 9}" text-anchor="end">{nm}</text><text class="m" x="112" y="{y + 23}" text-anchor="end">{sub}</text>')
    o.append(f'<line class="s-fg" stroke-width="1.6" x1="{xm(14):.1f}" y1="14" x2="{xm(350):.1f}" y2="350"/><text class="b" x="{xm(14) - 46:.1f}" y="20">muon</text>')
    for y in (106, 266):
        o.append(f'<rect class="f-fg" x="{xm(y) - 6:.1f}" y="{y - 6}" width="12" height="12" rx="2"/>')
    xp = xm(186)
    o.append(f'<line class="s-vmm" stroke-width="1.6" x1="{xp - 34:.1f}" x2="{xp + 34:.1f}" y1="168" y2="168"/>'
             f'<line class="s-vmm" stroke-width="1.6" x1="{xp - 34:.1f}" x2="{xp - 34:.1f}" y1="163" y2="173"/>'
             f'<line class="s-vmm" stroke-width="1.6" x1="{xp + 34:.1f}" x2="{xp + 34:.1f}" y1="163" y2="173"/>'
             f'<circle cx="{xp:.1f}" cy="186" r="5" class="f-none s-fg" stroke-width="1.6"/>')
    o.append(f'<text x="{xp + 44:.1f}" y="160">hit within {AUDIT["stand_radius"]} mm of the</text><text x="{xp + 44:.1f}" y="174">predicted point?</text>')
    o.append('<text class="m" x="432" y="110">clean cluster</text><text class="m" x="432" y="270">clean cluster</text>')
    o.append(f'<text class="m" x="432" y="196">prediction good</text><text class="m" x="432" y="210">to {AUDIT["stand_pointing"]} mm</text>')
    o.append(f'<text class="sm m" x="12" y="364">A VMM channel records a hit only above its own threshold: {num(100 * D["x0"], 0)} % of the median muon signal.</text>')
    return ''.join(o) + '</svg>'


def setup_bench_svg(D):
    o = ['<svg class="ill" viewBox="0 0 540 372" role="img" aria-label="DREAM cosmic bench: the M3 tracker measures the muon line, which is '
         'extended to the plane of det2. Every pad of det2 is recorded as a full waveform.">',
         '<rect class="f-none s-muted" x="150" y="36" width="240" height="96" rx="6" stroke-dasharray="5 4"/>']
    for y in (52, 74, 96, 118):
        o.append(f'<line class="s-fg" stroke-width="2" x1="166" x2="374" y1="{y}" y2="{y}"/>')
    o.append('<text class="b" x="142" y="80" text-anchor="end">M3 tracker</text><text class="m" x="142" y="94" text-anchor="end">reference telescope</text>')
    o.append('<rect class="f-dreamsoft s-dream" stroke-width="1.6" x="120" y="206" width="300" height="20" rx="3"/>')
    o.append('<text class="b" x="112" y="215" text-anchor="end">det2</text><text class="m" x="112" y="229" text-anchor="end">same pads</text>')

    def xm(y):
        return 246 + (y - 14) * 44 / 240
    o.append(f'<line class="s-fg" stroke-width="1.6" x1="{xm(14):.1f}" y1="14" x2="{xm(132):.1f}" y2="132"/>'
             f'<line class="s-fg" stroke-width="1.6" stroke-dasharray="5 4" x1="{xm(132):.1f}" y1="132" x2="{xm(250):.1f}" y2="250"/>'
             f'<text class="b" x="{xm(14) - 46:.1f}" y="20">muon</text>')
    xp = xm(216)
    o.append(f'<circle cx="{xp:.1f}" cy="216" r="5" class="f-none s-fg" stroke-width="1.6"/>')
    o.append(f'<text x="{xp + 16:.1f}" y="176">track extended</text><text x="{xp + 16:.1f}" y="190">to the plane of det2</text>')
    o.append(f'<text class="m" x="432" y="212">prediction good</text><text class="m" x="432" y="226">to {AUDIT["bench_pointing"]} mm</text>')
    # waveform inset: 32 samples of one pad
    x0, y0, w, h = 150, 262, 250, 78
    o.append(f'<rect class="f-plot s-grid" x="{x0}" y="{y0}" width="{w}" height="{h}" rx="5"/>')
    pts = []
    for i in range(32):
        t = (i - 6) / 3.2
        a = (t ** 2) * math.exp(2 - 2 * t) if t > 0 else 0.0
        a += 0.02 * math.sin(i * 2.1)
        pts.append((x0 + 10 + i * (w - 20) / 31, y0 + h - 12 - a * (h - 24)))
    o.append('<polyline class="s-dream f-none" stroke-width="2" stroke-linejoin="round" points="' + ' '.join(f'{a:.1f},{b:.1f}' for a, b in pts) + '"/>')
    o.append(''.join(f'<circle class="f-dream" cx="{a:.1f}" cy="{b:.1f}" r="1.8"/>' for a, b in pts))
    yt = y0 + h - 12 - 0.06 * (h - 24)
    o.append(f'<line class="s-thr" stroke-width="1.4" stroke-dasharray="4 3" x1="{x0 + 6}" x2="{x0 + w - 6}" y1="{yt:.1f}" y2="{yt:.1f}"/>')
    o.append(f'<line class="s-muted" x1="{xp:.1f}" y1="228" x2="{x0 + 40}" y2="{y0}"/>')
    o.append(f'<text class="sm" x="{x0 + w - 8}" y="{y0 + 16}" text-anchor="end">one pad: 32 samples</text>')
    o.append(f'<text class="sm m" x="{x0 + w + 8}" y="{yt + 4:.1f}">hit rule: {AUDIT["dream_rule_adc"]} ADC</text>')
    o.append(f'<text class="sm m" x="12" y="364">Every pad near the track is stored whatever its size; DREAM\'s own hit rule is {num(100 * AUDIT["x_dream"])} % of the median signal.</text>')
    return ''.join(o) + '</svg>'


COMP = (('small_pillars', 'sp', 'small pillars (3 mm lattice)'), ('tail_far', 'tail', 'low tail far from pillars'),
        ('big_pillars', 'bp', 'big pillars'), ('distant', 'dist', 'hit only far from the track'))


def thr_svg(R, D, E):
    """loss against the threshold with its composition; returns (svg, js data)."""
    xs, P = D['dbx'], D['parts']
    f = Fr((0, 0.27), (0, 18), w=600, h=372, m=dict(r=128, t=46), xl='threshold x (fraction of the median recorded signal)',
           yl='tracks without a signal above x [%]', title='det2 on the DREAM bench: tracks lost against the threshold',
           xt=[0, 0.05, 0.1, 0.15, 0.2, 0.25], yt=[0, 4, 8, 12, 16])
    cum = [0.0] * len(xs)
    mids = {}
    for k, c, lab in COMP:
        up = [a + b for a, b in zip(cum, P[k])]
        f.area(list(zip(xs, up)), list(zip(xs, cum)), 'c-' + c, 0.9)
        mids[c] = (cum[-1] + up[-1]) / 2
        cum = up
    # range of the VMM threshold
    yb = f.m['t'] - 6
    f.add(f'<line class="s-fg" stroke-width="1.6" x1="{f.X(D["x1"]):.1f}" x2="{f.X(D["x8"]):.1f}" y1="{yb}" y2="{yb}"/>'
          f'<line class="s-fg" stroke-width="1.6" x1="{f.X(D["x1"]):.1f}" x2="{f.X(D["x1"]):.1f}" y1="{yb - 4}" y2="{yb + 4}"/>'
          f'<line class="s-fg" stroke-width="1.6" x1="{f.X(D["x8"]):.1f}" x2="{f.X(D["x8"]):.1f}" y1="{yb - 4}" y2="{yb + 4}"/>'
          f'<circle class="f-fg" cx="{f.X(D["x0"]):.1f}" cy="{yb}" r="3.2"/>'
          f'<text class="lab" x="{f.X(D["x8"]) + 8:.1f}" y="{yb + 4}">VMM on the stand: {num(D["x0"], 3)}</text>')
    f.vline(xs[0], 'dream', dash='4 3', y1=P['total'][0] + 3.2)
    f.text(xs[0], P['total'][0] + 3.2, "DREAM's own rule", 'lab', 'start', dx=-8, dy=-6)
    cur = E['curve']
    if cur:
        c2 = [c for c in cur if AUDIT['x_dream'] - 0.004 <= c[0] <= 0.262]
        f.path(c2, 'dream', 2.2)
    else:
        f.path(list(zip(xs, P['total'])), 'dream', 2.2)
    for x, d in zip(xs, D['db']):
        f.mark(x, d['total'], 'dream', 'c', 4.5, tip=f'x = {num(x, 3)}: lost {num(d["total"], 2)} ± {num(d["e_total"], 2)} %\n'
               f'small pillars {num(d["small_pillars"], 2)}\nlow tail far from pillars {num(d["tail_far"], 2)}\n'
               f'big pillars {num(d["big_pillars"], 2)}\nhit only far from the track {num(d["distant"], 2)}')
    xr = f.X(xs[-1]) + 14
    f.add(f'<text class="lab" x="{xr:.1f}" y="{f.Y(mids["sp"]) + 4:.1f}">small pillars</text>')
    f.add(f'<text class="lab" x="{xr:.1f}" y="{f.Y(mids["tail"]) - 3:.1f}">low tail far</text><text class="lab" x="{xr:.1f}" y="{f.Y(mids["tail"]) + 11:.1f}">from pillars</text>')
    f.add(f'<text class="lab" x="{xr:.1f}" y="{f.Y(mids["bp"]) + 12:.1f}">big pillars</text>')
    f.add(f'<text class="lab" x="{xr:.1f}" y="{f.Y(mids["dist"]) - 8:.1f}">hit only far away</text>')
    # movable marker (initial position = VMM threshold)
    xv = round(D['x0'], 3)
    curj = [[round(a, 4), round(b, 3)] for a, b in (cur or []) if a <= 0.27]       # exactly what the slider script uses
    yv = interp(xv, [c[0] for c in curj], [c[1] for c in curj]) if curj else interp(xv, xs, P['total'])
    dmax = max(abs(interp(c[0], xs, P['total']) - c[1]) for c in curj if xs[0] <= c[0] <= xs[-1]) if curj else 0.0
    f.add(f'<line id="thr-line" class="s-fg" stroke-width="1.4" x1="{f.X(xv):.1f}" x2="{f.X(xv):.1f}" y1="{f.Y(0):.1f}" y2="{f.m["t"] + 4}"/>'
          f'<circle id="thr-dot" class="f-fg" style="stroke:var(--plot)" stroke-width="2" cx="{f.X(xv):.1f}" cy="{f.Y(yv):.1f}" r="5.5"/>')
    js = dict(xs=xs, parts={c: P[k] for k, c, _ in COMP}, tot=P['total'], curve=curj,
              ax=f.X(0), bx=f.X(1) - f.X(0), ay=f.Y(0), by=f.Y(1) - f.Y(0), x0=xv)
    return f.done(), js, yv, dmax


def lattice_svg():
    """3 mm triangular lattice to scale, with the 0.5 mm core and the 0.5-1 mm ring around each small pillar."""
    s, p = 40.0, 3.0            # px per mm, pitch
    W, H = 300, 236
    o = [f'<svg class="ill" viewBox="0 0 {W} {H}" role="img" aria-label="Small pillars on a 3 mm triangular lattice, drawn to scale: a core of '
         '0.5 mm radius around each lattice point where the signal is very small, and a ring from 0.5 to 1 mm where it is reduced.">',
         f'<clipPath id="lc"><rect x="6" y="6" width="{W - 12}" height="{H - 46}" rx="6"/></clipPath>',
         f'<rect class="f-plot s-grid" x="6" y="6" width="{W - 12}" height="{H - 46}" rx="6"/><g clip-path="url(#lc)">']
    for j in range(-1, 4):
        for i in range(-1, 5):
            cx = 30 + (i + 0.5 * (j % 2)) * p * s
            cy = 34 + j * p * s * math.sqrt(3) / 2
            o.append(f'<circle class="f-c-sp" opacity="0.28" cx="{cx:.1f}" cy="{cy:.1f}" r="{1.0 * s}"/>'
                     f'<circle class="f-c-sp" cx="{cx:.1f}" cy="{cy:.1f}" r="{0.5 * s}"/><circle class="f-fg" cx="{cx:.1f}" cy="{cy:.1f}" r="2.5"/>')
    o.append('</g>')
    y = H - 24
    o.append(f'<line class="s-fg" stroke-width="1.5" x1="30" x2="{30 + p * s}" y1="{y}" y2="{y}"/><line class="s-fg" x1="30" x2="30" y1="{y - 4}" y2="{y + 4}"/>'
             f'<line class="s-fg" x1="{30 + p * s}" x2="{30 + p * s}" y1="{y - 4}" y2="{y + 4}"/><text x="{30 + p * s + 8}" y="{y + 4}">3.0 mm pitch</text>')
    o.append(f'<text class="sm m" x="6" y="{H - 4}">solid: within 0.5 mm · pale: the 0.5–1 mm ring</text>')
    return ''.join(o) + '</svg>'


def pillar_svg(E):
    rows = [r for r in (E['pillar'] or []) if r['sample'] == 'conn3-5' and fl(r['th_lo']) == 0 and fl(r['th_hi']) == 90]
    if not rows:
        return None
    labs = [f'{r["d_sp_lo"]}–{r["d_sp_hi"]}' for r in rows]
    f = Fr((-0.5, len(rows) - 0.5), (0, 34), w=540, h=330, title='Close to a small pillar the signal is small, not absent',
           xl='distance of the track from the nearest small pillar [mm]', yl='tracks lost [%]', xlabels=list(enumerate(labs)), yt=[0, 10, 20, 30])
    a = [(i, fl(r['dream_nohit'])) for i, r in enumerate(rows)]
    b = [(i, fl(r['L_x0.15'])) for i, r in enumerate(rows)]
    f.path(b, 'thr', 2)
    f.path(a, 'dream', 2)
    for (i, v), (_, w), r in zip(a, b, rows):
        n = int(fl(r['n']))
        f.ebar(i, w, 100 * binerr(w / 100, n), 'thr')
        f.ebar(i, v, 100 * binerr(v / 100, n), 'dream')
        tip = f'{labs[i]} mm from a small pillar ({ti(n)} tracks)\nmedian amplitude {num(fl(r["median_a_near"]), 0)} ADC\nlost at DREAM\'s rule {num(v)} %\nlost at x = 0.15: {num(w)} %'
        f.mark(i, w, 'thr', 's', 4.5, tip=tip)
        f.mark(i, v, 'dream', 'c', 4.5, tip=tip)
    return f.done()


def dream_angle_svg(E):
    A = E['angle']
    if not A:
        return None
    xc = [(fl(r['lo']) + fl(r['hi'])) / 2 for r in A]
    f = Fr((0, 0.4), (0, 20), w=540, h=330, m=dict(r=92), title='Raising the threshold flattens the loss in angle',
           xl='tan θ of the track', yl='tracks lost on the DREAM bench [%]', xt=[0, 0.1, 0.2, 0.3, 0.4], yt=[0, 5, 10, 15, 20])
    for col, lab, op in (('L_x0.25', 'x = 0.25', 1.0), ('L_x0.20', 'x = 0.20', 0.8), ('L_x0.15', 'x = 0.15', 0.6), ('L_x0.11', 'x = 0.11', 0.42)):
        v = [fl(r[col]) for r in A]
        f.path(list(zip(xc, v)), 'thr', 2, opacity=op)
        for x, y, r in zip(xc, v, A):
            if col == 'L_x0.20':
                f.ebar(x, y, fl(r['err_x0.20']), 'thr')
            f.add(f'<g opacity="{op}">' + marker(f.X(x), f.Y(y), 'thr', 's', 4) + '</g>'
                  + f'<circle class="hit" cx="{f.X(x):.1f}" cy="{f.Y(y):.1f}" r="10"><title>tan θ {r["lo"]}–{r["hi"]} ({ti(fl(r["n"]))} tracks)\n{lab}: lost {num(y)} %</title></circle>')
        f.text(xc[-1], v[-1], lab, 'lab', 'start', dx=12, dy=4)
    v = [fl(r['dream_nohit']) for r in A]
    f.path(list(zip(xc, v)), 'dream', 2.2)
    for x, y, r in zip(xc, v, A):
        f.ebar(x, y, 100 * binerr(y / 100, fl(r['n'])), 'dream')
        f.mark(x, y, 'dream', 'c', 4.5, tip=f'tan θ {r["lo"]}–{r["hi"]} ({ti(fl(r["n"]))} tracks)\nDREAM\'s own rule: lost {num(y)} %')
    f.text(xc[-1], v[-1], 'DREAM rule', 'lab', 'start', dx=12, dy=4)
    return f.done()


def adc_svg(E, D):
    r = E['ref']
    e, bl, ts, mr = r['e'], r['b_lever'], r['t_set'], r['m_raw']
    b = bl - AUDIT['delta']
    old = 40 + 1.07 * ts
    W, H = 640, 250
    x0, x1, lo, hi = 30, 610, 20, 220

    def X(v):
        return x0 + (v - lo) / (hi - lo) * (x1 - x0)
    ya = 170
    o = [f'<svg class="ill" style="max-width:760px" viewBox="0 0 {W} {H}" role="img" aria-label="pdo ADC axis of a P2_MID channel in the REF configuration: pedestal at '
         f'{num(b, 0)} ADC, threshold edge (noise spike) at {num(e, 0)} ADC, median muon at {num(mr, 0)} ADC.">']
    # sketch of the muon spectrum (schematic) and the noise spike
    pts = []
    for i in range(0, 81):
        v = e + (hi - e) * i / 80
        t = (v - b) / (mr - b) / 0.8          # sketch: a peak below the median and a long tail
        pts.append((X(v), ya - 84 * (t ** 3) * math.exp(3 * (1 - t))))
    o.append('<path class="f-vmmsoft" d="M' + f'{X(e):.1f},{ya} L' + ' L'.join(f'{a:.1f},{c:.1f}' for a, c in pts) + f' L{X(hi):.1f},{ya} Z"/>')
    o.append('<path class="s-vmm f-none" stroke-width="1.6" stroke-dasharray="2 3" d="M' + ' L'.join(f'{a:.1f},{c:.1f}' for a, c in pts) + '"/>')
    o.append(f'<path class="f-thr" d="M{X(e - 2.5):.1f},{ya} L{X(e):.1f},{ya - 118} L{X(e + 2.5):.1f},{ya} Z"/>')
    o.append(f'<rect class="f-cham" opacity="0.25" x="{X(bl - AUDIT["delta_hi"]):.1f}" y="{ya - 26}" width="{X(bl - AUDIT["delta_lo"]) - X(bl - AUDIT["delta_hi"]):.1f}" height="26"/>')
    o.append(f'<line class="s-cham" stroke-width="2.4" x1="{X(b):.1f}" x2="{X(b):.1f}" y1="{ya}" y2="{ya - 40}"/>')
    o.append(f'<line class="s-muted" stroke-width="1.4" stroke-dasharray="4 3" x1="{X(old):.1f}" x2="{X(old):.1f}" y1="{ya}" y2="{ya - 62}"/>')
    o.append(f'<line class="s-vmm" stroke-width="2" stroke-dasharray="5 3" x1="{X(mr):.1f}" x2="{X(mr):.1f}" y1="{ya}" y2="{ya - 112}"/>')
    o.append(f'<line class="s-fg" stroke-width="1.4" x1="{x0}" x2="{x1}" y1="{ya}" y2="{ya}"/>')
    for t in range(20, 221, 20):
        o.append(f'<line class="s-fg" x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{ya}" y2="{ya + 5}"/><text class="m" x="{X(t):.1f}" y="{ya + 19}" text-anchor="middle">{t}</text>')
    o.append(f'<text class="m" x="{x1}" y="{ya + 36}" text-anchor="end">pulse height (pdo) [ADC]</text>')
    o.append(f'<text class="b" x="{X(b) - 6:.1f}" y="{ya - 46}" text-anchor="end">pedestal {num(b, 0)}</text>'
             f'<text class="sm m" x="{X(b) - 6:.1f}" y="{ya - 32}" text-anchor="end">range {num(bl - AUDIT["delta_hi"], 0)}–{num(bl - AUDIT["delta_lo"], 0)}</text>')
    o.append(f'<text class="b" x="{X(e) + 8:.1f}" y="{ya - 108}">threshold edge {num(e, 1)}</text>'
             f'<text class="sm m" x="{X(e) + 8:.1f}" y="{ya - 94}">centre of the noise spike</text>')
    o.append(f'<text class="sm m" x="{X(old) - 4:.1f}" y="{ya - 68}" text-anchor="end">old estimate {num(old, 0)}</text>')
    o.append(f'<text class="b" x="{X(mr) + 8:.1f}" y="{ya - 102}">median muon {num(mr, 0)}</text>'
             f'<text class="sm m" x="{X(125):.1f}" y="{ya - 28}" text-anchor="middle">muon spectrum (sketch, not data)</text>')
    yb = ya + 50
    for a, c, lab, cls in ((b, e, f'{num(e - b, 0)} ADC', 'thr'), (b, mr, f'{num(mr - b, 0)} ADC', 'vmm')):
        o.append(f'<line class="s-{cls}" stroke-width="2" x1="{X(a):.1f}" x2="{X(c):.1f}" y1="{yb}" y2="{yb}"/>'
                 f'<line class="s-{cls}" stroke-width="2" x1="{X(a):.1f}" x2="{X(a):.1f}" y1="{yb - 4}" y2="{yb + 4}"/>'
                 f'<line class="s-{cls}" stroke-width="2" x1="{X(c):.1f}" x2="{X(c):.1f}" y1="{yb - 4}" y2="{yb + 4}"/>'
                 f'<text class="lab" x="{X(c) + 8:.1f}" y="{yb + 4}">{lab}</text>')
        yb += 18
    return ''.join(o) + '</svg>', dict(b=b, e=e, mr=mr, old=old, ts=ts, bl=bl, ratio=(e - b) / (mr - b))


def pedestal_svg():
    rows = AUDIT['ped_direct']
    n = len(rows)
    f = Fr((-2, 18), (-0.6, n + 0.1), w=560, h=60 + 38 * n, m=dict(l=200, b=46, t=32), yt=[], xt=[0, 4, 8, 12, 16],
           title='How far the true pedestal lies below the lever value', xl='lever pedestal minus direct pedestal [ADC]')
    f.band(AUDIT['delta_lo'], AUDIT['delta_hi'], 'cham', 0.16)
    f.vline(AUDIT['delta'], 'cham', dash=None, width=2)
    f.vline(0, 'muted', dash=None, width=1)
    for i, (lab, v, e) in enumerate(rows):
        y = n - 1 - i
        f.hbar(v, y, e, 'fg', 1.6)
        f.mark(v, y, 'fg', 'c', 4.5, tip=f'{" ".join(lab)}: {num(v)} ± {num(e)} ADC')
        f.add(f'<text class="lab" x="{f.m["l"] - 12}" y="{f.Y(y) - 2:.1f}" text-anchor="end">{esc(lab[0])}</text>'
              f'<text class="lab" x="{f.m["l"] - 12}" y="{f.Y(y) + 12:.1f}" text-anchor="end">{esc(lab[1])}</text>')
        f.text(18, y, f'{num(v)} ± {num(e)}', 'lab', 'end', dx=0, dy=4)
    f.vline(AUDIT['delta_old'], 'muted', dash='4 3', width=1.2)
    f.text(AUDIT['delta_hi'], n + 0.1, f'measured {num(AUDIT["delta"])} ± 1.5 (assumed before: {num(AUDIT["delta_old"])}, dashed)', 'lab', 'start', dx=8, dy=16)
    return f.done()


def vmmclosure_svg(R):
    C = R['closure']
    n = len(C)
    f = Fr((10, 32), (-0.6, n - 0.4), w=540, h=64 + 26 * n, m=dict(l=92, t=32, b=46), yt=[], xt=[10, 15, 20, 25, 30],
           title='Thresholds of one configuration applied to the muons recorded in REF', xl='silent share [%]')
    for i, c in enumerate(C):
        y = n - 1 - i
        nm = cfgname(c['B'])
        f.add(f'<text class="lab" x="{f.m["l"] - 8}" y="{f.Y(y) + 4:.1f}" text-anchor="end">{esc(nm)}</text>')
        f.hline(y, 'grid', dash=None, width=1)
        tip = (f'{nm}\nobserved {pc(c["obs"])} ± {pc(c["err"])} %\npredicted from its thresholds {pc(c["pred"])} %\n'
               f'thresholds × 1.3: {pc(c["pred13"])} %\nthresholds × 1.6: {pc(c["pred16"])} %')
        f.mark(100 * c['pred13'], y, 'muted', 'd', 3.6, hollow=True)
        f.mark(100 * c['pred16'], y, 'muted', 'd', 3.6, hollow=True)
        f.mark(100 * c['pred'], y, 'thr', 'd', 4.6)
        f.hbar(100 * c['obs'], y, 100 * c['err'], 'vmm', 1.8)
        f.mark(100 * c['obs'], y, 'vmm', 'c', 4.5)
        f.add(f'<rect class="hit" x="{f.m["l"]}" y="{f.Y(y) - 12:.1f}" width="{f.w - f.m["l"] - f.m["r"]}" height="24"><title>{esc(tip)}</title></rect>')
    return f.done()


def angle_svg(R):
    T = R['by_tan']
    xc = [tanmid(t['tan'])[0] for t in T]
    f = Fr((0, 0.55), (0, 17), w=600, h=360, m=dict(r=18), title='Muons without a hit, by track angle', xl='tan θ of the track',
           yl='muons without a hit [%]', xt=[0, 0.1, 0.2, 0.3, 0.4, 0.5], yt=[0, 4, 8, 12, 16])
    p0 = [(x, t['pred_DREAM0']) for x, t in zip(xc, T)]
    p1 = [(x, t['pred']) for x, t in zip(xc, T)]
    f.area(p0, [(x, 0) for x in xc], 'cham', 0.13, sep=False)
    f.area(p1, p0, 'thr', 0.15, sep=False)
    f.text(xc[1], p0[1][1] / 2, 'the chamber: lost for DREAM too', 'lab', 'start', dx=-22, dy=4)
    f.text(xc[1], (p0[1][1] + p1[1][1]) / 2, 'below the VMM threshold', 'lab', 'start', dx=-22, dy=6)
    f.path(p0, 'dream', 2.2)
    f.path(p1, 'thr', 2.2)
    for x, t in zip(xc, T):
        tip = (f'tan θ {t["tan"].strip("(]").replace(", ", "–")} ({ti(t["n"])} muons)\nstand, silent: {num(t["silent"])} ± {num(t["err"])} %\n'
               f'DREAM cut at the VMM threshold: {num(t["pred"])} ± {num(t["dream_err"])} %\nDREAM at its own threshold: {num(t["pred_DREAM0"])} %\n'
               f'difference: {sgn(t["residual"])}')
        f.mark(x, t['pred_DREAM0'], 'dream', 'd', 4.2)
        f.ebar(x, t['pred'], t['dream_err'], 'thr')
        f.mark(x, t['pred'], 'thr', 's', 4.5)
        f.ebar(x, t['silent'], t['err'], 'vmm', 1.8)
        f.mark(x, t['silent'], 'vmm', 'c', 5, tip=tip)
    return f.done()


def closure_svg(R, R5):
    f = Fr((5, 42), (5, 45), w=600, h=440, title='Observed against predicted, every data set', xl='predicted: DREAM spectrum of the chamber cut at the VMM threshold [%]',
           yl='silent on the VMM stand [%]', xt=[5, 10, 15, 20, 25, 30, 35, 40], yt=[5, 10, 15, 20, 25, 30, 35, 40, 45])
    f.path([(5, 5), (42, 42)], 'muted', 1.2)
    f.text(33, 33, 'observed = predicted', 'm', 'start', dx=8, dy=22)
    for k in R.get('kscan', []):
        x, y, e = 100 * k['pred'], 100 * k['silent'], 100 * k['err']
        f.ebar(x, y, e, 'vmm')
        f.mark(x, y, 'vmm', 'd', 4.4, hollow=True, tip=f'threshold scan 3–5 Nov, K = {sgn(k["K"], 0)} ({ti(k["n"])} muons)\nsilent {num(y)} ± {num(e)} %\npredicted {num(x)} %')
    for c in R['by_cfg']:
        g9 = c['cfg'].startswith('g9')
        f.ebar(c['pred'], c['silent'], c['err'], 'vmm')
        f.mark(c['pred'], c['silent'], 'vmm', 't' if g9 else 'c', 4.6, hollow=g9,
               tip=f'weekend, {cfgname(c["cfg"])} ({ti(c["n"])} muons)\nsilent {num(c["silent"], 2)} ± {num(c["err"], 2)} %\npredicted {num(c["pred"], 2)} %')
    g9 = [c for c in R['by_cfg'] if c['cfg'].startswith('g9')]
    if g9:
        f.text(max(c['pred'] for c in g9), sum(c['silent'] for c in g9) / len(g9), 'gain 9', 'lab', 'start', dx=24, dy=5)
    ks = {k['K']: k for k in R.get('kscan', [])}
    for K, dx, dy, an in ((64, -12, 4, 'end'), (40, 12, 4, 'start'), (24, -10, -8, 'end')):
        if K in ks:
            f.text(100 * ks[K]['pred'], 100 * ks[K]['silent'], f'K = +{K}', 'lab', an, dx=dx, dy=dy)
    if R5:
        g = R5['groups'].get('connector 5 (chips 12, 13), all pads')
        if g:
            x, y, e = 100 * g['pred'], 100 * g['silent'], 100 * g['err']
            f.ebar(x, y, e, 'vmm')
            f.mark(x, y, 'vmm', 's', 5, tip=f'det5 at P2_MID, connector 5 ({ti(g["n"])} muons)\nsilent {num(y)} ± {num(e)} %\npredicted {num(x)} %')
            f.add(f'<line class="s-muted" x1="{f.X(x) + 5:.1f}" y1="{f.Y(y) + 5:.1f}" x2="{f.X(x) + 26:.1f}" y2="{f.Y(y) + 30:.1f}"/>')
            f.text(x, y, 'det5, connector 5', 'lab', 'start', dx=30, dy=40)
    return f.done()


def kscan_svg(R):
    K = R.get('kscan')
    if not K:
        return None
    f = Fr((-16, 68), (0, 46), w=540, h=330, title='Threshold scan of 3–5 Nov', xl='global threshold offset K [DAC counts]', yl='silent [%]',
           xt=[-12, 0, 12, 24, 40, 64], yt=[0, 10, 20, 30, 40], xf=lambda t: sgn(t, 0) if t else '0')
    f.path([(k['K'], 100 * k['pred']) for k in K], 'thr', 2.2)
    for k in K:
        f.mark(k['K'], 100 * k['pred'], 'thr', 's', 3.6)
    for k in K:
        f.ebar(k['K'], 100 * k['silent'], 100 * k['err'], 'vmm')
        f.mark(k['K'], 100 * k['silent'], 'vmm', 'c', 4.5, tip=f'K = {sgn(k["K"], 0)} ({ti(k["n"])} muons on clean pads)\nsilent {pc(k["silent"])} ± {pc(k["err"])} %\n'
               f'predicted {pc(k["pred"])} %\nfound {pc(k["found"])} %')
    return f.done()


def zt_svg(R):
    Z = R['by_zT']
    f = Fr((0.06, 0.36), (4, 20), w=540, h=330, title='By threshold in units of the local signal', xl='threshold of the predicted channel / local median signal (z_T)',
           yl='silent [%]', xt=[0.1, 0.15, 0.2, 0.25, 0.3, 0.35], yt=[5, 10, 15, 20])
    f.path([(z['zT_med'], z['pred']) for z in Z], 'thr', 2.2)
    for z in Z:
        f.mark(z['zT_med'], z['pred'], 'thr', 's', 3.6)
    for z in Z:
        f.ebar(z['zT_med'], z['silent'], z['err'], 'vmm')
        f.mark(z['zT_med'], z['silent'], 'vmm', 'c', 4.5, tip=f'z_T {z["zT"].strip("(]").replace(", ", "–")} ({ti(z["n"])} muons)\nsilent {num(z["silent"])} ± {num(z["err"])} %\n'
               f'predicted {num(z["pred"])} %\ndifference {sgn(z["residual"])}')
    return f.done()


def spectrum_svg(R, zoom):
    S = R['spectrum']['survival']
    z = S['z']
    if zoom:
        f = Fr((0, 0.6), (60, 100), w=540, h=350, title='The threshold region', xl='pulse height of the largest pad / local median signal (z)',
               yl='muons above that pulse height [%]', xt=[0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6], yt=[60, 70, 80, 90, 100])
        f.band(0.1, 0.25, 'thr', 0.14)
        f.text(0.175, 100, 'VMM thresholds', 'lab', 'middle', dy=14)
        f.text(0.175, 100, 'sit here', 'lab', 'middle', dy=28)
    else:
        f = Fr((0, 3.3), (0, 100), w=540, h=350, title='The two spectra on one axis', xl='pulse height of the largest pad / local median signal (z)',
               yl='muons above that pulse height [%]', xt=[0, 0.5, 1, 1.5, 2, 2.5, 3], yt=[0, 20, 40, 60, 80, 100])
        f.add(f'<rect class="f-none s-muted" stroke-dasharray="4 3" x="{f.X(0):.1f}" y="{f.Y(100):.1f}" width="{f.X(0.6) - f.X(0):.1f}" height="{f.Y(60) - f.Y(100):.1f}"/>')
        f.text(0.6, 88, 'zoom on the right', 'm', 'start', dx=8, dy=0)
    lim = f.x1
    for g, dash in (('g3', None), ('g4.5', '7 4'), ('g6', '2 4')):
        if g in S:
            f.path([(a, 100 * b) for a, b in zip(z, S[g]) if a <= lim + 1e-9], 'vmm', 1.9, dash=dash)
    f.path([(a, 100 * b) for a, b in zip(z, S['dream']) if a <= lim + 1e-9], 'dream', 2.4)
    if zoom:
        f.text(0.36, 100 * interp(0.36, z, S['dream']), 'DREAM bench', 'lab', 'start', dx=6, dy=-8)
        f.text(0.3, 100 * interp(0.3, z, S['g6']), 'VMM stand', 'lab', 'end', dx=-6, dy=18)
    else:
        f.text(1.0, 100 * interp(1.0, z, S['dream']), 'DREAM bench and VMM stand', 'lab', 'start', dx=10, dy=-6)
    return f.done()


def padmap_svg(R, D):
    P = R['pads']
    xs = [p['cx'] for p in P]
    ys = [p['cy'] for p in P]
    pw, ph = 11.4, 11.0
    xlo, xhi, ylo, yhi = min(xs) - 12, max(xs) + 12, min(ys) - 12, max(ys) + 12
    W = 700
    ml, mr, mt, mb = 46, 12, 10, 42
    s = (W - ml - mr) / (xhi - xlo)
    H = round(mt + mb + s * (yhi - ylo))

    def X(v):
        return ml + (v - xlo) * s

    def Y(v):
        return H - mb - (v - ylo) * s
    o = [f'<svg id="padmap" viewBox="0 0 {W} {H}" role="img" aria-label="Map of the {len(P)} pads of det2 read out on the stand (connectors 3 to 5), '
         'coloured by the silent share of the muons predicted on each pad.">']
    for t in nice_ticks(xlo, xhi, 6):
        o.append(f'<text x="{X(t):.1f}" y="{H - mb + 16}" text-anchor="middle">{tf(t)}</text><line class="s-axis" x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{H - mb}" y2="{H - mb + 4}"/>')
    for t in nice_ticks(ylo, yhi, 5):
        o.append(f'<text x="{ml - 7}" y="{Y(t) + 4:.1f}" text-anchor="end">{tf(t)}</text><line class="s-axis" x1="{ml - 4}" x2="{ml}" y1="{Y(t):.1f}" y2="{Y(t):.1f}"/>')
    o.append(f'<line class="s-axis" x1="{ml}" x2="{W - mr}" y1="{H - mb}" y2="{H - mb}"/><line class="s-axis" x1="{ml}" x2="{ml}" y1="{mt}" y2="{H - mb}"/>')
    o.append(f'<text class="lab" x="{(ml + W - mr) / 2:.1f}" y="{H - 8}" text-anchor="middle">pad x [mm]</text>')
    o.append(f'<text class="lab" transform="rotate(-90 13 {(mt + H - mb) / 2:.1f})" x="13" y="{(mt + H - mb) / 2:.1f}" text-anchor="middle">pad y [mm]</text>')
    flag = {(p['pv'], p['pc']): i + 1 for i, p in enumerate(D['flag'])}
    late = []
    for p in P:
        few = p['n'] < 30
        q = 'lo' if few else f'q{min(int(100 * p["sil"] / 5), 7)}'
        qp = f'q{min(int(100 * p["pred"] / 5), 7)}'
        dz = 'lo' if few else f'd{max(0, min(8, round((p["zsc"] + 5) / 10 * 8)))}'
        st = p.get('dream_status', 'ok')
        tip = (f'VMM {p["pv"]}:{p["pc"]} at ({num(p["cx"], 0)}, {num(p["cy"], 0)}) mm\n{p["n"]} muons, silent {pc(p["sil"])} %\npredicted {pc(p["pred"])} %'
               f'\n(silent − prediction − constant) / σ = {sgn(p["zsc"])}' + (f'\non the bench: {st.replace("_", " ")}' if st != 'ok' else '')
               + ('\nfewer than 30 muons: not coloured' if few else ''))
        base = 'pd flag' if (p['pv'], p['pc']) in flag else 'pd'
        r = (f'<rect class="{base} {q}" data-b="{base}" data-v0="{q}" data-v1="{qp}" data-v2="{dz}" x="{X(p["cx"] - pw / 2):.1f}" y="{Y(p["cy"] + ph / 2):.1f}" '
             f'width="{pw * s:.1f}" height="{ph * s:.1f}" rx="1.5"><title>{esc(tip)}</title></rect>')
        (late if base != 'pd' else o).append(r)
    o.extend(late)
    for p in D['flag']:
        i = flag[(p['pv'], p['pc'])]
        o.append(f'<text class="lab b halo pn" x="{X(p["cx"]):.1f}" y="{Y(p["cy"]) + 4:.1f}" text-anchor="middle">{i}</text>')
    return ''.join(o) + '</svg>'


def strip(classes, labels, title):
    w = 26
    o = [f'<svg viewBox="0 0 {len(classes) * w + 8} 34" style="width:{len(classes) * w + 8}px;max-width:100%" role="img" aria-label="{esc(title)}">']
    for i, c in enumerate(classes):
        o.append(f'<rect class="{c}" x="{4 + i * w}" y="2" width="{w - 2}" height="12" rx="2"/>')
    for pos, lab in labels:
        o.append(f'<text x="{4 + pos * w:.1f}" y="29" text-anchor="middle">{lab}</text>')
    return ''.join(o) + '</svg>'


def phase_svg(vals, n_tot, title, span):
    nb = len(vals)
    v = [100 * a for a in vals]
    mean = sum(v) / nb
    lo = 2 * math.floor((mean - span / 2) / 2)
    f = Fr((0, nb), (lo, lo + span), w=360, h=250, m=dict(l=40, r=10, b=44), title=title, xl='phase within the 92.16 µs frame', yl=None,
           xlabels=[(0, '0'), (nb / 2, '½'), (nb, '1')], ny=4)
    if n_tot:
        e = 100 * binerr(mean / 100, n_tot / nb)
        f.add(f'<rect class="f-muted" opacity="0.16" x="{f.X(0):.1f}" y="{f.Y(mean + e):.1f}" width="{f.X(nb) - f.X(0):.1f}" height="{f.Y(mean - e) - f.Y(mean + e):.1f}"/>')
    f.hline(mean, 'muted', dash=None, width=1.2)
    f.path([(i + 0.5, a) for i, a in enumerate(v)], 'vmm', 1.6)
    for i, a in enumerate(v):
        f.mark(i + 0.5, a, 'vmm', 'c', 3.6, tip=f'{title}\nphase bin {i + 1} of {nb}: silent {num(a)} %')
    return f.done()


def fold_svg(R):
    H = R.get('shift_hist')
    if not H:
        return None
    fs = H['fold_silent']
    nf = len(fs)
    cen = nf // 2
    bw = 0.25
    step = 8
    start = (cen - 4) % step
    bins = []
    i = start
    while i + step <= nf:
        bins.append(((i - cen) * bw, sum(fs[i:i + step])))
        i += step
    ymax = max(b[1] for b in bins)
    top = 50 * math.ceil(ymax * 1.15 / 50)
    f = Fr((-46.08, 46.08), (0, top), w=540, h=300, title='No pile of hits one frame early or late', xl='time from the nearest multiple of the 92.16 µs frame [µs]',
           yl='hits near the prediction, per 2 µs', xt=[-40, -20, 0, 20, 40])
    rest = [b[1] for b in bins if abs(b[0] + step * bw / 2) > 10]
    flat = sum(rest) / len(rest)
    for x, c in bins:
        mid = abs(x + step * bw / 2) < 0.2
        f.add(f'<rect class="f-{"vmm" if mid else "minor"}" x="{f.X(x) + 1:.1f}" y="{f.Y(c):.1f}" width="{f.X(x + step * bw) - f.X(x) - 2:.1f}" height="{f.Y(0) - f.Y(c):.1f}">'
              f'<title>{num(x, 0)} to {num(x + step * bw, 0)} µs: {c} hits</title></rect>')
    f.hline(flat, 'fg', dash='5 3', width=1.3)
    f.text(-46, flat, 'flat level', 'lab', 'start', dx=4, dy=-6, halo=True)
    f.text(0, bins[len(bins) // 2][1], 'a wrongly dated hit would land here', 'lab', 'middle', dy=-16, halo=True)
    return f.done()


def edge_svg(R):
    T = R['tests']
    f = Fr((0, 100), (-2, 8), w=540, h=300, title='Stand minus prediction, against the distance from an edge', xl='distance from the edge of the read-out area [mm]',
           yl='silent − predicted [points]', xt=[0, 20, 40, 60, 80, 100], yt=[-2, 0, 2, 4, 6, 8])
    f.hline(0, 'muted', dash=None, width=1.2)
    for row in T['edge_tag']:
        a, b = [float(v) for v in re.findall(r'[\d.]+', row[0])[:2]]
        x, y, e = (a + b) / 2, 100 * row[2], 100 * row[3]
        f.hbar(x, y, (b - a) / 2, 'muted', 1)
        f.ebar(x, y, e, 'muted')
        f.mark(x, y, 'muted', 's', 4.2, hollow=True, tip=f'nearer-to-edge tag {row[0]} mm from the edge of its chamber ({ti(row[1])} muons)\nsilent − predicted {sgn(y, 2)} ± {num(e, 2)}')
    for row in T['edge_pred']:
        a, b = [float(v) for v in re.findall(r'[\d.]+', row[0])[:2]]
        x, y, e = (a + b) / 2, 100 * row[2], 100 * row[3]
        f.hbar(x, y, (b - a) / 2, 'vmm', 1)
        f.ebar(x, y, e, 'vmm', 1.8)
        f.mark(x, y, 'vmm', 'c', 4.6, tip=f'det2 prediction {row[0]} mm from the edge ({ti(row[1])} muons)\nsilent − predicted {sgn(y, 2)} ± {num(e, 2)}')
    return f.done()


def det5_svg(R5):
    C = R5['by_chip']
    f = Fr((7.4, 13.6), (0, 28), w=540, h=330, title='det5 at the same position, chip by chip', xl='VMM chip', yl='muons without a hit [%]',
           xt=[8, 9, 10, 11, 12, 13], yt=[0, 5, 10, 15, 20, 25])
    for a, b, lab in ((7.5, 9.5, 'connector 3'), (9.5, 11.5, 'connector 4'), (11.5, 13.5, 'connector 5')):
        f.text((a + b) / 2, 28, lab, 'm', 'middle', dy=12)
        if b < 13:
            f.vline(b, 'grid', dash=None, width=1)
    f.path([(c['pv'], c['pred']) for c in C], 'thr', 2.2)
    for c in C:
        f.mark(c['pv'], c['pred'], 'thr', 's', 4.2)
    for c in C:
        f.ebar(c['pv'], c['silent'], c['err'], 'vmm', 1.8)
        f.mark(c['pv'], c['silent'], 'vmm', 'c', 5, tip=f'VMM {c["pv"]} ({ti(c["n"])} muons)\nsilent {num(c["silent"])} ± {num(c["err"])} %\npredicted {num(c["pred"])} %\ndifference {sgn(c["residual"])}')
    return f.done()


def variants_svg(R):
    V = R['budget_variants']
    n = len(V)
    W, H = 640, 76 + 30 * n
    xl, a0, a1, b0, b1 = 236, 246, 430, 480, 628
    tmax, rlo, rhi = 9.0, -1.0, 4.0
    o = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="Threshold term and unattributed term of the budget under six assumptions; their sum is fixed.">',
         f'<text class="ttl" x="{a0}" y="18">threshold term</text><text class="ttl" x="{b0}" y="18">not attributed</text>']

    def XA(v):
        return a0 + v / tmax * (a1 - a0)

    def XB(v):
        return b0 + (v - rlo) / (rhi - rlo) * (b1 - b0)
    yb = 34 + 30 * n
    for t in (0, 3, 6, 9):
        o.append(f'<line class="s-grid" x1="{XA(t):.1f}" x2="{XA(t):.1f}" y1="30" y2="{yb}"/><text x="{XA(t):.1f}" y="{yb + 15}" text-anchor="middle">{t}</text>')
    for t in (-1, 0, 1, 2, 3, 4):
        o.append(f'<line class="s-{"axis" if t == 0 else "grid"}" x1="{XB(t):.1f}" x2="{XB(t):.1f}" y1="30" y2="{yb}"/><text x="{XB(t):.1f}" y="{yb + 15}" text-anchor="middle">{tf(t)}</text>')
    o.append(f'<line class="s-axis" x1="{a0}" x2="{a0}" y1="30" y2="{yb}"/>')
    for i, v in enumerate(V):
        y = 40 + 30 * i
        t, r = 100 * v['threshold'], 100 * v['rest']
        lab = VAR.get(v['label'], v['label'])
        o.append(f'<text class="lab{" b" if i == 0 else ""}" x="{xl}" y="{y + 12}" text-anchor="end">{esc(lab)}</text>')
        o.append(f'<path class="f-thr" d="M{XA(0):.1f},{y} H{XA(t) - 3:.1f} q3,0 3,3 V{y + 13} q0,3 -3,3 H{XA(0):.1f} Z"><title>{esc(lab)}: threshold term {num(t, 2)} points</title></path>')
        o.append(f'<text class="lab" x="{XA(t) + 5:.1f}" y="{y + 12}">{num(t)}</text>')
        xa, xb = sorted((XB(0), XB(r)))
        o.append(f'<rect fill="url(#hatch)" class="s-na" stroke-width="1" x="{xa:.1f}" y="{y}" width="{max(xb - xa, 1):.1f}" height="16" rx="2"><title>{esc(lab)}: not attributed {num(r, 2)} points</title></rect>')
        o.append(f'<text class="lab" x="{(XB(r) + 5) if r >= 0 else (XB(r) - 5):.1f}" y="{y + 12}" text-anchor="{"start" if r >= 0 else "end"}">{num(r)}</text>')
    o.append(f'<text x="{(a0 + b1) / 2:.1f}" y="{H - 4}" text-anchor="middle">points of the tested muons</text>')
    return ''.join(o) + '</svg>'


def mesh_svg(D):
    rows = [r for r in D['mesh'] if r['v_mesh'] >= 390 and r.get('L_x0.15') == r.get('L_x0.15')]
    al = D['align']
    if not rows or not al:
        return None
    pts = rows + [dict(al, v_mesh=430)]
    f = Fr((385, 435), (0, 46), w=540, h=330, m=dict(r=20), title='Lower gain: harmless if the threshold follows, costly if it stays',
           xl='mesh voltage [V] (drift field kept, 24 Nov)', yl='tracks lost on the DREAM bench [%]', xt=[390, 400, 410, 420, 430], yt=[0, 10, 20, 30, 40])
    a = [(r['v_mesh'], r['L_ref186']) for r in pts]
    b = [(r['v_mesh'], r['L_x0.15']) for r in pts]
    f.path(a, 'thr', 2, dash='6 4')
    f.path(b, 'thr', 2.2)
    for r in pts:
        n = r['n']
        tip = (f'mesh {r["v_mesh"]} V ({ti(n)} tracks, median signal {num(r["median_found"], 0)} ADC)\nthreshold fixed at 186 ADC: lost {num(r["L_ref186"])} %\n'
               f'threshold at x = 0.15 of the run\'s own median: lost {num(r["L_x0.15"])} %')
        f.ebar(r['v_mesh'], r['L_ref186'], 100 * binerr(r['L_ref186'] / 100, n), 'thr')
        f.mark(r['v_mesh'], r['L_ref186'], 'thr', 'd', 4.2, hollow=True, tip=tip)
        f.ebar(r['v_mesh'], r['L_x0.15'], 100 * binerr(r['L_x0.15'] / 100, n), 'thr')
        f.mark(r['v_mesh'], r['L_x0.15'], 'thr', 's', 4.4, tip=tip)
    f.text(a[0][0], a[0][1], 'threshold fixed in ADC (186 ADC)', 'lab', 'start', dx=14, dy=2)
    f.text(b[0][0], b[0][1], 'threshold following the signal (x = 0.15)', 'lab', 'start', dx=4, dy=20)
    return f.done()


# ---------------------------------------------------------------- page
CSS = r"""
  /* same look as the 27 Nov note "How det2 is bent". Colours: orange = VMM stand, blue = DREAM bench,
     aqua = the threshold part / the DREAM spectrum cut at the VMM threshold, violet = the chamber part. */
  :root { --vmm: #f47230; --dream: #257de0; --thr: #00b894; --cham: #6a4ce2; --pads: #ec4647; --minor: #b4b8bf; --na: #8a8f98;
          --c-sp: #f2a600; --c-tail: #ee7fac; --c-bp: #008a17; --c-dist: #b4b8bf;
          --vmm-soft: #fde9de; --dream-soft: #e3effc; --thr-soft: #d6f3ec; --cham-soft: #ebe6fb;
          --on-cham: #ffffff; --on-thr: #10231e; --on-pads: #ffffff;
          --pad: #e7e4dc; --grid: rgba(0,0,0,.09); --plot: #ffffff; --lo: #efede7;
          SEQL DIVL }
  @media (prefers-color-scheme: dark) {
    :root { --vmm: #e76624; --dream: #338ced; --thr: #00a888; --cham: #9887ef; --pads: #eb6263; --minor: #5d626b; --na: #9c9c9c;
            --c-sp: #d28e05; --c-tail: #e24d8b; --c-bp: #0aac23; --c-dist: #5d626b;
            --vmm-soft: #3a2216; --dream-soft: #15273d; --thr-soft: #10332c; --cham-soft: #272141;
            --on-cham: #14101f; --on-thr: #06211b; --on-pads: #1f0b0b;
            --pad: #2f333b; --grid: rgba(255,255,255,.10); --plot: #1c1f25; --lo: #2a2d34;
            SEQD DIVD }
  }
  main.wrap, .site-header .wrap, .site-footer .wrap { max-width: 1180px; }
  .note-body { max-width: none; }
  .note-body p, .note-body ul, .note-body ol, .note-body details, .note-body dl { max-width: 82ch; }
  .sec { border-top: 1px solid var(--border); padding: 1.6rem 0 1rem; }
  .kicker { font-size: .78rem; letter-spacing: .08em; text-transform: uppercase; color: var(--accent); font-weight: 700; margin: 0; }
  .sec h2 { margin-top: .2rem; text-wrap: balance; }
  .sec h3 { margin: 1.4rem 0 .3rem; font-size: 1.05rem; }
  .take { border-left: 4px solid var(--accent); background: var(--accent-soft); padding: .6rem 1rem; border-radius: 0 8px 8px 0; margin: 1rem 0; max-width: 82ch; }
  .take b:first-child { color: var(--accent); }
  .status { border: 1px solid var(--border); border-radius: 8px; padding: .5rem .9rem; background: var(--bg-elev); font-size: .92rem; max-width: 82ch; }
  .two { display: grid; grid-template-columns: 1fr 1fr; gap: 1.4rem; align-items: start; }
  .two > * { min-width: 0; }
  .two.wide-left { grid-template-columns: 1.25fr 1fr; }
  @media (max-width: 860px) { .two, .two.wide-left { grid-template-columns: 1fr; } }
  .grid3 { display: grid; gap: 1rem; margin: 1rem 0; grid-template-columns: repeat(auto-fit, minmax(280px, 1fr)); align-items: start; }
  .grid3 > * { min-width: 0; margin: 0; }
  .toc { columns: 2; max-width: 82ch; font-size: .95rem; padding-left: 1.2rem; }
  @media (max-width: 700px) { .toc { columns: 1; } }
  .kpis { display: grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: .8rem; margin: 1rem 0; }
  .kpi { border: 1px solid var(--border); border-radius: var(--radius); padding: .7rem .9rem; background: var(--bg-elev); }
  .kpi .big { font-size: 1.7rem; font-weight: 700; line-height: 1.15; }
  .kpi .big small { font-size: .95rem; font-weight: 600; color: var(--fg-muted); }
  .kpi .lbl { color: var(--fg-muted); font-size: .88rem; }
  .kpi .bar { height: 4px; border-radius: 2px; margin-bottom: .45rem; }
  .sw { display: inline-block; width: .8em; height: .8em; border-radius: 2px; vertical-align: -.05em; margin-right: .35em; }
  .sw.hatch { background: repeating-linear-gradient(45deg, var(--na) 0 2px, transparent 2px 4px); outline: 1px solid var(--na); }
  .tw { overflow-x: auto; max-width: 100%; }
  table.t td, table.t th { vertical-align: top; }
  table.t td:first-child { min-width: 7.5em; }
  table.num td:not(:first-child), table.num th:not(:first-child) { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }
  table.num td.l, table.num th.l { text-align: left; white-space: normal; }
  table.num td.l { min-width: 17em; }
  table.t tr.sum td { font-weight: 700; border-top: 2px solid var(--border); }
  table.t code { overflow-wrap: anywhere; }
  table.nw td:first-child { white-space: nowrap; }
  dl.words { display: grid; grid-template-columns: max-content 1fr; gap: .3rem 1rem; }
  dl.words dt { font-weight: 700; } dl.words dd { margin: 0; }
  @media (max-width: 560px) { dl.words { grid-template-columns: 1fr; } dl.words dd { margin-bottom: .4rem; } }

  /* illustrations */
  svg.ill { width: 100%; height: auto; display: block; margin: .6rem 0; }
  svg.ill text { font-family: var(--font); fill: var(--fg); font-size: 13px; }
  svg.ill .m { fill: var(--fg-muted); font-size: 12px; }
  svg.ill .sm { font-size: 11.5px; }
  svg .b { font-weight: 700; }
  .f-vmm { fill: var(--vmm); } .s-vmm { stroke: var(--vmm); } .f-vmmsoft { fill: var(--vmm-soft); }
  .f-dream { fill: var(--dream); } .s-dream { stroke: var(--dream); } .f-dreamsoft { fill: var(--dream-soft); }
  .f-thr { fill: var(--thr); } .s-thr { stroke: var(--thr); } .f-thrsoft { fill: var(--thr-soft); }
  .f-cham { fill: var(--cham); } .s-cham { stroke: var(--cham); }
  .f-pads { fill: var(--pads); } .f-minor { fill: var(--minor); } .s-na { stroke: var(--na); }
  .f-c-sp { fill: var(--c-sp); } .f-c-tail { fill: var(--c-tail); } .f-c-bp { fill: var(--c-bp); } .f-c-dist { fill: var(--c-dist); }
  .f-pad { fill: var(--pad); } .f-none { fill: none; } .f-fg { fill: var(--fg); } .f-muted { fill: var(--fg-muted); } .f-plot { fill: var(--plot); }
  .s-fg { stroke: var(--fg); } .s-muted { stroke: var(--fg-muted); } .s-grid { stroke: var(--grid); } .s-axis { stroke: var(--fg-muted); }
  svg text.on-cham { fill: var(--on-cham); } svg text.on-thr { fill: var(--on-thr); } svg text.on-pads { fill: var(--on-pads); }
  figure { margin: 1rem 0; }
  @media (max-width: 600px) { .sx { overflow-x: auto; } .sx > svg { min-width: 580px; } }
  figcaption { max-width: 92ch; }

  /* charts */
  .chart { background: var(--plot); border: 1px solid var(--border); border-radius: var(--radius); padding: .5rem .5rem .2rem; }
  .chart svg { width: 100%; height: auto; display: block; overflow: visible; }
  .chart text { font-family: var(--font); font-size: 12px; fill: var(--fg-muted); }
  .chart .ttl { fill: var(--fg); font-size: 13px; font-weight: 600; }
  .chart .lab { fill: var(--fg); font-size: 12px; }
  .chart .m { fill: var(--fg-muted); }
  .chart .halo { paint-order: stroke; stroke: var(--plot); stroke-width: 3.5px; stroke-linejoin: round; }
  .chart .hit { fill: transparent; stroke: none; }
  .legend { display: flex; flex-wrap: wrap; gap: .3rem 1rem; font-size: .86rem; color: var(--fg-muted); padding: .3rem .4rem .5rem; align-items: center; }
  .legend span { display: inline-flex; align-items: center; gap: .35em; }
  .chart .legend svg.key, svg.key { width: 22px; height: 12px; display: inline-block; flex: none; overflow: visible; }
  #tip { position: fixed; z-index: 50; pointer-events: none; background: var(--bg-elev); color: var(--fg); border: 1px solid var(--border);
         box-shadow: var(--shadow); border-radius: 8px; padding: .4rem .6rem; font-size: .84rem; line-height: 1.35; max-width: 300px;
         font-variant-numeric: tabular-nums; white-space: pre-line; }
  #tip::first-line { font-weight: 600; }

  /* pad map */
  #padmap .pd { stroke: var(--plot); stroke-width: 1; }
  #padmap .pd.flag { stroke: var(--fg); stroke-width: 1.8; }
  #padmap .pd:hover { stroke: var(--fg); stroke-width: 1.8; }
  #padmap .pn { font-size: 10.5px; pointer-events: none; stroke-width: 2.6px; }
  .lo { fill: var(--lo); }
  .maplegend { display: flex; flex-wrap: wrap; gap: .4rem 1.4rem; align-items: flex-end; padding: .3rem .4rem .5rem; font-size: .86rem; color: var(--fg-muted); }
  .maplegend > span { display: inline-flex; flex-direction: column; gap: .15rem; }
  .maplegend [hidden] { display: none; }

  /* controls */
  .ctl { margin: .7rem 0; max-width: 520px; }
  .ctl label { display: block; font-size: .9rem; font-weight: 600; }
  .ctl output { float: right; font-variant-numeric: tabular-nums; font-weight: 700; }
  .ctl input[type=range] { width: 100%; margin: .25rem 0 0; accent-color: var(--accent); }
  .seg { display: flex; flex-wrap: wrap; gap: .4rem; margin: .5rem 0; }
  .seg button { font: inherit; font-size: .88rem; padding: .35em .8em; border-radius: 999px; border: 1px solid var(--border); background: var(--bg-elev); color: var(--fg); cursor: pointer; }
  .seg button:hover { border-color: var(--accent); }
  .seg button[aria-pressed=true] { background: var(--accent); border-color: var(--accent); color: var(--bg-elev); }
  .seg button:focus-visible, .ctl input:focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; }
  .reads { display: grid; grid-template-columns: repeat(auto-fit, minmax(130px, 1fr)); gap: .6rem; margin: .6rem 0; }
  .read { border: 1px solid var(--border); border-radius: 8px; padding: .45rem .7rem; background: var(--bg-elev); }
  .read .v { font-size: 1.25rem; font-weight: 700; font-variant-numeric: tabular-nums; }
  .read .l { font-size: .82rem; color: var(--fg-muted); }
  .cbar { display: flex; height: 18px; gap: 2px; margin: .6rem 0 .2rem; max-width: 520px; }
  .cbar i { display: block; border-radius: 3px; min-width: 2px; }
"""

JS = r"""
(function () {
'use strict';
var tip = document.getElementById('tip');
/* native <title> tooltips become one styled tooltip (also on touch); without JS the titles still work */
Array.prototype.forEach.call(document.querySelectorAll('.note-body svg title'), function (t) {
  var p = t.parentNode;
  if (p && p.tagName.toLowerCase() !== 'svg') { p.setAttribute('data-tip', t.textContent); p.removeChild(t); }
});
function showTip(text, x, y) {
  tip.textContent = text; tip.hidden = false;
  var r = tip.getBoundingClientRect(), W = window.innerWidth, H = window.innerHeight;
  var left = x + 14, top = y + 14;
  if (left + r.width > W - 8) left = x - r.width - 14;
  if (top + r.height > H - 8) top = y - r.height - 14;
  tip.style.left = Math.max(6, left) + 'px'; tip.style.top = Math.max(6, top) + 'px';
}
function hideTip() { tip.hidden = true; }
document.addEventListener('mousemove', function (e) {
  var t = e.target.closest && e.target.closest('[data-tip]');
  if (t) showTip(t.getAttribute('data-tip'), e.clientX, e.clientY); else hideTip();
});
document.addEventListener('touchstart', function (e) {
  var t = e.target.closest && e.target.closest('[data-tip]');
  if (t) { var p = e.touches[0]; showTip(t.getAttribute('data-tip'), p.clientX, p.clientY); } else hideTip();
}, { passive: true });

/* threshold slider: marker on the loss curve, composition interpolated between the tabulated thresholds */
var el = document.getElementById('d-thr');
if (el) {
  var T = JSON.parse(el.textContent), sl = document.getElementById('sl-thr');
  var interp = function (x, xs, ys) {
    if (x <= xs[0]) return ys[0];
    for (var i = 1; i < xs.length; i++) if (x <= xs[i]) return ys[i - 1] + (x - xs[i - 1]) / (xs[i] - xs[i - 1]) * (ys[i] - ys[i - 1]);
    return ys[ys.length - 1];
  };
  var cx = T.curve.map(function (c) { return c[0]; }), cy = T.curve.map(function (c) { return c[1]; });
  var set = function (id, v) { var n = document.getElementById(id); if (n) n.textContent = v; };
  var upd = function () {
    var x = parseFloat(sl.value), tot = (cx.length && x > T.xs[0] + 1e-9) ? interp(x, cx, cy) : interp(x, T.xs, T.tot), sum = 0;
    var px = T.ax + T.bx * x;
    var ln = document.getElementById('thr-line'), dot = document.getElementById('thr-dot');
    ln.setAttribute('x1', px); ln.setAttribute('x2', px); dot.setAttribute('cx', px); dot.setAttribute('cy', T.ay + T.by * tot);
    ['sp', 'tail', 'bp', 'dist'].forEach(function (k) {
      var v = interp(x, T.xs, T.parts[k]); sum += v;
      set('rd-' + k, v.toFixed(1)); var b = document.getElementById('cb-' + k); if (b) b.style.flexGrow = v;
    });
    set('rd-tot', tot.toFixed(1)); set('rd-x', x.toFixed(3)); set('rd-xp', (100 * x).toFixed(1));
  };
  sl.addEventListener('input', upd);
  var rs = document.getElementById('thr-reset');
  if (rs) rs.addEventListener('click', function (e) { sl.value = e.target.getAttribute('data-x'); upd(); });
  var rd = document.getElementById('thr-dream');
  if (rd) rd.addEventListener('click', function (e) { sl.value = e.target.getAttribute('data-x'); upd(); });
}

/* pad map: what the colour shows */
var seg = document.getElementById('map-seg');
if (seg) {
  seg.hidden = false;
  seg.addEventListener('click', function (e) {
    var b = e.target.closest('button'); if (!b) return;
    var k = b.getAttribute('data-k');
    Array.prototype.forEach.call(seg.querySelectorAll('button'), function (x) { x.setAttribute('aria-pressed', x === b ? 'true' : 'false'); });
    Array.prototype.forEach.call(document.querySelectorAll('#padmap .pd'), function (r) { r.setAttribute('class', r.getAttribute('data-b') + ' ' + r.getAttribute('data-v' + k)); });
    Array.prototype.forEach.call(document.querySelectorAll('.maplegend [data-for]'), function (l) { l.hidden = l.getAttribute('data-for').indexOf(k) < 0; });
  });
}
})();
"""


def css():
    sl = ramp(['#fdf0e6', '#f8a877', '#e2601f', '#7d2c06'], 8)
    sd = ramp(['#3a2a22', '#8a431d', '#e76624', '#ffcfb0'], 8)
    dl = ramp(['#1757ac', '#84b9f3', '#efefef', '#f09a9b', '#c2282a'], 9)
    dd = ramp(['#9dc8f7', '#2f6fbf', '#383838', '#b34a4b', '#ffa9a9'], 9)
    c = CSS
    c = c.replace('SEQL', ' '.join(f'--q{i}: {v};' for i, v in enumerate(sl))).replace('DIVL', ' '.join(f'--d{i}: {v};' for i, v in enumerate(dl)))
    c = c.replace('SEQD', ' '.join(f'--q{i}: {v};' for i, v in enumerate(sd))).replace('DIVD', ' '.join(f'--d{i}: {v};' for i, v in enumerate(dd)))
    c += '  ' + ' '.join(f'.q{i} {{ fill: var(--q{i}); }}' for i in range(8)) + '\n'
    c += '  ' + ' '.join(f'.d{i} {{ fill: var(--d{i}); }}' for i in range(9)) + '\n'
    return c


def sec(sid, kicker, title, body):
    return f'\n<!-- ============================================================ {sid} -->\n<section class="sec" id="{sid}">\n  <p class="kicker">{kicker}</p>\n  <h2>{title}</h2>\n{body}\n</section>\n'


def body(R, R5, E):
    D = derive(R, R5, E)
    b = D['b']
    tot = D['tot']
    mc = R['mid_classes_g6']
    tt = R['total']
    T = R['tests']
    x0 = D['x0']
    xd = AUDIT['x_dream']
    S = []

    # ------------------------------------------------------------ 0 answer
    kp = [('--fg-muted', f'{pc(tot)} %', f'of the tested muons leave no hit in det2 on the VMM stand ("silent"); REF, gain 3 and gain 6 configurations, {ti(mc["n"])} muons'),
          ('--cham', pc(b[0]), 'points: the chamber. DREAM sees nothing for these either (pillars, zero-signal floor)'),
          ('--thr', pc(b[1]), f'points: the VMM threshold, cutting the low tail of det2\'s signal spectrum ({pc(D["thr_lo"])}–{pc(D["thr_hi"])})'),
          ('--pads', pc(b[2]), f'points: pads far above the prediction, of which {pc(R["bad_excess"]["excess_six"])} on six VMM channels'),
          ('--minor', pc(D['minor']), 'points: hits outside the time window, dead time, hits lost in the read-out chain'),
          ('--na', pc(b[7]), f'points not attributed ({num(100 * D["na_lo"])} … {sgn(100 * D["na_hi"])} from the pedestal uncertainty alone)')]
    kpis = ''.join(f'<div class="kpi"><div class="bar" style="background:var({c})"></div><div class="big">{v}</div><div class="lbl">{l}</div></div>' for c, v, l in kp)
    names = [('cham', 'nothing for DREAM either', 'the chamber: small pillars on the 3 mm lattice, big pillars, zero-signal floor'),
             ('thr', 'VMM threshold cutting the low tail of det2\'s pulse-height spectrum', f'threshold at {num(100 * x0, 0)} % of the median muon signal; DREAM\'s is at {num(100 * xd)} %'),
             ('pads', 'pads far above the prediction', f'of which {pc(R["bad_excess"]["excess_six"])} on six VMM channels (five on chip 10); four of them are bad again with det5 on the same hybrid: read-out side'),
             ('minor', 'dead time of the channel / chip', 'previous hit of the channel &lt; 10 µs or of the chip &lt; 1 µs before'),
             ('minor', 'hit lost in the read-out chain', 'measured with the asynchronous scintillator logic pulses'),
             ('minor', 'HV events of the P2_MID supply', 'no excess within 10 s of a current spike'),
             ('minor', 'hit outside the 140–310 ns window', 'early or late hits'),
             ('na', 'not attributed', f'uniform; range {num(100 * D["na_lo"])} … {sgn(100 * D["na_hi"])} for the pedestal uncertainty alone')]
    rows = []
    for i, (c, n, w) in enumerate(names):
        sw = '<i class="sw hatch"></i>' if c == 'na' else f'<i class="sw" style="background:var(--{c})"></i>'
        v = pc(b[i], 1 if i < 3 or i == 7 else 2)
        if i == 1:
            v += f' ({pc(D["thr_lo"])}–{pc(D["thr_hi"])})'
        rows.append((sw + n, v, w))
    btab = ('<div class="tw"><table class="t num"><tr><th>share of the tested muons</th><th>points</th><th class="l">what it is</th></tr>'
            + ''.join(f'<tr><td>{a}</td><td>{v}</td><td class="l">{w}</td></tr>' for a, v, w in rows)
            + f'<tr class="sum"><td>total silent</td><td>{pc(tot)}</td><td class="l"></td></tr></table></div>')
    S.append(f"""
<section class="sec" style="border-top:0">
  <p class="status"><b>Update / status, {STATUS_DATE}.</b> {"Updated in the afternoon of 29 Nov: the pedestal of the VMM chips that read det2 was measured with the test pulser (section 3). It is 1.1 ADC, not 4.5, below the earlier estimate, so the VMM threshold sits at " + num(100 * x0, 0) + " % of the muon signal instead of 17 %, and " + pc(b[7]) + " points instead of 0.7 are left unattributed. Every test of the stand now has its own card (section 7). " if D["pulser"] else "First complete version. "}The numbers are from <code>det2_audit_breakdown.py</code>
  (its <code>results.json</code>); the page is generated from that file and is rebuilt when the tables are refreshed.</p>
  <p class="kicker">The answer in one screen</p>
  <p><b>det2</b> sat in the middle position (P2_MID) of the VMM cosmic stand until 23 November. There, {pc(tot)} % of the muons that the two
  neighbouring chambers point to leave no hit at all in det2. Two days after it left the stand, the same chamber was measured on the DREAM cosmic bench,
  which stores the waveform of every pad. That second data set says how large the signal of each muon really is in this chamber, also for the small
  signals that a VMM channel never records. With it, the {pc(tot)} % split as follows. A "point" on this page is one per cent of the tested muons.</p>
  <div class="kpis">{kpis}</div>
  <figure style="max-width:860px"><div class="chart">{budget_svg(R, D)}</div></figure>
  {btab}
  <div class="take"><b>Is the VMM itself producing inefficiency?</b> Mostly through its threshold, plus a handful of bad channels. {num(100 * (b[0] + b[1]), 0)} of the
  {pc(tot)} points are the chamber's own signal spectrum, read once at a threshold of {num(100 * xd)} % of the median signal (DREAM, {pc(b[0])} lost) and once
  at {num(100 * x0, 0)} % (VMM, {pc(b[0] + b[1])} lost). {pc(b[7])} points ({num(100 * D["na_lo"])} … {num(100 * D["na_hi"])}) are left over, spread evenly over angles, chips and pads.
  det5, read by the same chips at the same position, shows a leftover of the same size. That is about as large as det2's own change between two days on the bench, so it is not yet
  a measured loss of the VMM; a common excess of about 2 points at P2_MID is possible.</div>
  <p>Two things limit this statement, and both are spelled out in <a href="#meaning">section 9</a>: {"the pedestal of the VMM pulse-height scale on the P2_MID chips, measured with the test pulser on 29 November, to ±1.5 ADC (about 1 point of silent muons per 3 ADC)" if D["pulser"] else "the pedestal of the VMM pulse-height scale on the P2_MID chips is known to ±3.5 ADC only (about 1 point of silent muons per 3 ADC)"}, and the chamber itself changed by {num(100 * (tt["pred"] - tt["pred_align"]))} points between 24 and
  25 November on the bench at identical voltages.</p>
  <ol class="toc">
    <li><a href="#setups">The two set-ups and the idea</a></li>
    <li><a href="#spectrum">det2's signal spectrum, seen by DREAM</a></li>
    <li><a href="#scale">Where the VMM threshold sits on that scale</a></li>
    <li><a href="#closure">Prediction against observation</a></li>
    <li><a href="#spectra">The two pulse-height spectra on one axis</a></li>
    <li><a href="#pads">Pad by pad</a></li>
    <li><a href="#not">Every test, one card each</a></li>
    <li><a href="#det5">det5 at the same position, as a control</a></li>
    <li><a href="#meaning">What it means, and how firm it is</a></li>
    <li><a href="#side">Side findings, code and data</a></li>
  </ol>
</section>
""")

    # ------------------------------------------------------------ 1 set-ups
    S.append(sec('setups', '1 · The method', 'The two set-ups and the idea', f"""
  <p>The chamber and its pads are the same in both places, and so are the voltages (mesh 430 V, drift 730 V). What differs is how well the muon is located and what the
  electronics keep.</p>
  <div class="two">
    <figure>{setup_stand_svg(D)}
      <figcaption><b>VMM cosmic stand</b> (19–22 Nov, runs 268–388). Side view, not to scale. The only tracker is the two other pad chambers.</figcaption></figure>
    <figure>{setup_bench_svg(D)}
      <figcaption><b>DREAM cosmic bench</b> (long run of 25 Nov). Schematic, not to scale. A separate tracker gives the muon line.</figcaption></figure>
  </div>
  {table(['', 'VMM cosmic stand', 'DREAM cosmic bench'], [
      ('where the muon went', f'line through one clean cluster in P2_IN and one in P2_OUT; good to {AUDIT["stand_pointing"]} mm at det2', f'M3 tracker; good to {AUDIT["bench_pointing"]} mm at det2'),
      ('what is kept', 'a hit (time, pulse height) for every channel that crosses its own discriminator threshold; nothing below it', 'the waveform (32 samples) of every pad near the track, whatever its size'),
      ('threshold / median muon signal', f'{num(x0, 3)} ({num(D["x1"], 3)}–{num(D["x8"], 3)}), <a href="#scale">section 3</a>', f'{num(xd, 3)}: hit rule {AUDIT["dream_rule_adc"]} ADC for a median of {num(D["median"], 0)} ADC (noise {AUDIT["dream_noise"]} ADC)'),
      ('muons used here', f'{ti(mc["n"])} tested muons (REF, gain 3, gain 6); det2 on VMM chips 8–13, connectors 3–5, 384 pads', f'{ti(D["ntr"])} tracks on the same connectors 3–5, at least 2 mm inside the live area')],
      cls='t')}
  <h3>The words used on the stand</h3>
  <dl class="words">
    <dt>tagged muon</dt><dd>a scintillator coincidence with one clean cluster in P2_IN and one in P2_OUT that lie on a straight line.</dd>
    <dt>tested muon</dt><dd>a tagged muon whose predicted point in det2 (the probe) falls on a live pad, at least {AUDIT["stand_margin"]} mm inside the read-out area, and that passes the paddle cut.
      This is the denominator of every percentage on the stand.</dd>
    <dt>found</dt><dd>det2 has a hit within {AUDIT["stand_radius"]} mm of the predicted point, in time with the tags: {pc(mc["found"])} %.</dd>
    <dt>silent</dt><dd>det2 has no hit anywhere in the muon window, 140–310 ns after the scintillator: {pc(mc["silent"])} %. This is the number the page explains.</dd>
    <dt>far, late</dt><dd>a hit in the window but further than {AUDIT["stand_radius"]} mm from the point ({pc(mc["far"])} %), or a hit near the point but more than 100 ns from the tag hit that serves as the clock ({pc(mc["late"], 2)} %).</dd>
    <dt>REF</dt><dd>the reference electronics configuration: gain 4.5 mV/fC with per-channel trimmed thresholds. The gain-scan configurations are named by gain and noise-rate
      setting (R2, R10, R50). The <code>bscan</code> configurations and the pulser runs are left out of the muon numbers.</dd>
  </dl>
  <h3>The idea</h3>
  <p>If the stand loses a muon only because its signal was below the VMM threshold, the bench must show the same muons as small signals. So: express every pulse height
  as a fraction <b>z</b> of the median muon signal <i>of its own pad</i>, take the bench spectrum of z, and for every stand muon read off the probability that z is below the
  threshold of the channel it points to, z<sub>T</sub> = threshold / (gain × k × local median). Here k = {num(R["calibrations"][K0]["k"], 3)} VMM charge units per DREAM ADC,
  from matching the upper quantiles of the two spectra. The bench spectrum is re-weighted to the track angles of the stand. Summed over the stand muons, this is the
  <b>predicted</b> silent share. Nothing in it is fitted to the stand's silent share.</p>
  <div class="take"><b>In short:</b> the bench tells what signal each kind of muon leaves in det2; the stand's thresholds, measured on the same scale, tell how many of those signals a VMM channel cannot see.</div>
"""))

    # ------------------------------------------------------------ 2 DREAM spectrum
    svg, js, ycur, dmax = thr_svg(R, D, E)
    av = {k: interp(js['x0'], D['dbx'], v) for k, v in D['parts'].items()}
    db = D['db']
    comp_reads = ''.join(f'<div class="read"><div class="v"><span id="rd-{c}">{num(av[k])}</span></div><div class="l"><i class="sw" style="background:var(--c-{c})"></i>{lab}</div></div>'
                         for k, c, lab in COMP)
    cbar = ''.join(f'<i id="cb-{c}" style="flex:{av[k]:.3f} 1 0;background:var(--c-{c})"></i>' for k, c, _ in COMP)
    drows = [(('DREAM rule (x = ' + num(xd, 3) + ')') if i == 0 else f'x = {num(x, 2)}', f'<b>{num(d["total"], 2)}</b> ± {num(d["e_total"], 2)}', num(d['small_pillars'], 2), num(d['big_pillars'], 2),
              num(d['tail_far'], 2), num(d['distant'], 2)) for i, (x, d) in enumerate(zip(D['dbx'], db))]
    pil = pillar_svg(E)
    dang = dream_angle_svg(E)
    al, lg = D['align'], D['long']
    A = E['angle']
    ang_txt = ''
    if A:
        ang_txt = (f'At x = 0.20 the loss is {" / ".join(num(fl(r["L_x0.20"])) for r in A)} % for tan θ {" / ".join(r["lo"] + "–" + r["hi"] for r in A)}, '
                   f'against {" / ".join(num(fl(r["dream_nohit"])) for r in A)} % at DREAM\'s own threshold.')
    pil_txt = ''
    if E['pillar']:
        pv = {(r['d_sp_lo'], r['d_sp_hi']): r for r in E['pillar'] if r['sample'] == 'all_conn' and fl(r['th_lo']) == 0 and fl(r['th_hi']) == 5}
        if ('0', '0.5') in pv and ('0.5', '1') in pv and ('1.25', '1.5') in pv:
            pil_txt = (f' For near-vertical tracks the median amplitude is {num(fl(pv[("0", "0.5")]["median_a_near"]), 0)} ADC within 0.5 mm of a lattice point, '
                       f'{num(fl(pv[("0.5", "1")]["median_a_near"]), 0)} ADC at 0.5–1 mm and about {round(fl(pv[("1.25", "1.5")]["median_a_near"]), -2):.0f} ADC beyond 1.25 mm.')
    S.append(sec('spectrum', '2 · The chamber', "det2's signal spectrum, seen by DREAM", f"""
  <p>Take the {ti(D["ntr"])} bench tracks on connectors 3–5 and ask, for each one, how large the largest pad signal within 22 mm of the track is, however small.
  Then raise a threshold x, written as a fraction of the median recorded signal, and count the tracks that have nothing above it. This is the low end of the survival curve
  of det2's pulse-height spectrum, read as a loss. At DREAM's own hit rule {num(db[0]["total"], 1)} % are lost. Move the threshold to see what a higher one costs, and which tracks pay.</p>
  <div class="two wide-left">
    <figure><div class="chart">{svg}</div>
      <figcaption>Blue line: tracks with no pad above the threshold (measured in 5 ADC steps). Coloured bands: where those tracks cross the chamber, tabulated at the five
      thresholds marked by dots and joined by straight lines. Bracket on top: where the VMM threshold sits on the stand, with its range.</figcaption></figure>
    <div>
      <div class="ctl"><label for="sl-thr">Threshold x<output><span id="rd-x">{num(x0, 3)}</span> = <span id="rd-xp">{num(100 * x0)}</span> % of the median</output></label>
        <input type="range" id="sl-thr" min="{xd}" max="0.25" step="0.001" value="{x0:.3f}" aria-label="Threshold as a fraction of the median signal"></div>
      <div class="seg"><button type="button" id="thr-dream" data-x="{xd}">DREAM's rule</button><button type="button" id="thr-reset" data-x="{x0:.3f}">VMM on the stand</button></div>
      <div class="reads"><div class="read"><div class="v"><span id="rd-tot">{num(ycur)}</span> %</div><div class="l">of the tracks lost (blue line)</div></div></div>
      <div class="cbar" aria-hidden="true">{cbar}</div>
      <div class="reads">{comp_reads}</div>
      <p class="muted small">The four parts are interpolated linearly between the tabulated thresholds (x = {", ".join(num(x, 3 if i == 0 else 2) for i, x in enumerate(D["dbx"]))}),
      so their sum can differ from the blue line by up to {num(math.ceil(10 * dmax) / 10)} points. Without JavaScript the numbers shown are those at the stand's threshold, x = {num(x0, 3)}.</p>
    </div>
  </div>
  {table(['threshold', 'lost [%]', 'small pillars', 'big pillars', 'low tail far from pillars', 'hit only far from the track'], drows,
         foot=f'DREAM long run of 25 Nov, connectors 3–5, {ti(D["ntr"])} tracks. Small pillars on the measured 3.0 mm lattice; the drift gap is not assumed uniform.')}
  <p>det2 has a long low tail: {num(db[1]["total"] - db[0]["total"], 0)} % of the tracks lie between DREAM's threshold and 11 % of the median, {num(db[3]["total"] - db[0]["total"], 0)} % below 20 %.
  It has two halves.</p>
  <div class="two">
    <div>
      <p><b>The soft edge of the small pillars.</b> The mesh of det2 stands on small pillars on a 3.0 mm triangular lattice. A track that passes close to one loses part of its
      charge, not all of it.{pil_txt} The ring between 0.5 and 1 mm holds 30 % of the area. At DREAM's threshold only the core costs muons; at a threshold of 15–20 % the ring does too.</p>
      <figure style="max-width:340px">{lattice_svg()}</figure>
      <p><b>A low tail far from pillars.</b> Even away from any pillar, 2.1 % of the tracks leave no signal and 3.8 % leave between 3 and 22 % of the pad median.
      This tail does not depend on the track angle. It is larger where the drift gap is thin and on low-gain pads.</p>
    </div>
    <div>
      {chart(pil, 'Tracks lost against the distance to the nearest small pillar (connectors 3–5, all angles; bars: statistics). Hover for the median amplitude.',
             legend(key('dream', 'c', label="DREAM's own rule"), key('thr', 's', label='threshold at x = 0.15'))) if pil else ''}
    </div>
  </div>
  <div class="two">
    <div>
      {chart(dang, 'Tracks lost on the bench against track angle, for five thresholds. Bars on the x = 0.20 and DREAM-rule points: statistics.') if dang else ''}
    </div>
    <div>
      <p><b>Why the loss becomes flat in angle.</b> At DREAM's threshold an inclined track spreads its charge sideways and escapes the dead core of a pillar, so the loss falls
      steeply with angle. At a threshold of {num(100 * x0, 0)} % the ring out to 1 mm matters, and it hardly fades with angle; the low tail far from pillars does not fade at all. {ang_txt}</p>
      <p>The stand analysis of 20–22 November argued "the loss is flat in angle, so it is not a geometric hole". That was right about the threshold tail and wrong as an
      argument against pillars.</p>
      <p><b>The chamber is not the same every day.</b> The alignment run of 24 November, at identical voltages, has a median signal {num(100 * (al["median_found"] / lg["median_found"] - 1), 0)} % higher
      and loses about 2 points less at every threshold (DREAM no-hit {num(al["dream_nohit_near"])} against {num(lg["dream_nohit_near"])} %). This matters for the comparison with the stand
      (<a href="#meaning">section 9</a>).</p>
    </div>
  </div>
  <div class="take"><b>Take-away:</b> read at {num(100 * x0, 0)} % of its median signal instead of {num(100 * xd)} %, det2 itself loses about {num(ycur, 0)} % of the muons instead of {num(db[0]["total"], 0)} %,
  half at the soft edge of the small pillars and half in a low charge tail, and that loss is nearly flat in angle.</div>
  <script type="application/json" id="d-thr">{json.dumps(js, separators=(",", ":"))}</script>
"""))

    # ------------------------------------------------------------ 3 threshold scale
    adc, av2 = adc_svg(E, D)
    cal = R['calibrations']
    crow = []
    for kx in (K0, K1, K8, KN):
        c, v = cal[kx], D['var'][kx]
        xv = c.get('x')
        crow.append((VAR[kx], num(c['k'], 4), num(c['uT_med'], 2), num(c['uA_med'], 1) if 'uA_med' in c else '–', f'<b>{num(xv, 3)}</b>' if xv is not None else '–',
                     pc(v['threshold'], 2), pc(v['rest'], 2)))
    C = R['closure']
    lo6 = [c for c in C if not c['B'].startswith('g9')]
    g9c = [c for c in C if c['B'].startswith('g9')]
    lev = E['lever_chips']
    lin = E['lin']
    S.append(sec('scale', '3 · The scale', 'Where the VMM threshold sits on that scale', f"""
  <p>A VMM hit carries a pulse height (pdo) in ADC counts. To say that the threshold is at some fraction of the muon signal, two positions on that axis are needed besides the muon
  peak: the <b>pedestal</b> (zero charge) and the <b>threshold edge</b> (the smallest pulse that fires the channel). Both were measured, per channel.</p>
  <figure><div class="sx">{adc}</div>
    <figcaption>The pdo axis of a typical P2_MID channel in the REF configuration (medians over channels; the muon spectrum is only sketched). The threshold edge is the centre of the
    noise spike of the channel's all-hits spectrum (aqua). Violet: the adopted pedestal with its range. Grey dashed: where the earlier estimate put the threshold (40 ADC + 1.07 ADC/mV × the set distance of {num(av2["ts"], 0)} mV).</figcaption></figure>
  <div class="two">
    <div>
      <ol>
        <li><b>The threshold edge is measured, not assumed.</b> It is known to ±1 ADC per channel, and real muon hits switch on within ±1 ADC of it. Over the threshold scan of 3–5 November and the four gain
        settings it slides linearly with the set threshold, {AUDIT["slope_mid"]} ADC per monitor-mV on P2_MID.</li>
        <li><b>The pedestal is not one number.</b> Sliding the edge back by the set distance gives a "lever" pedestal per channel: chip medians {" / ".join(str(v) for v in lev)} ADC for VMM 8–13,
        with ±6–8 ADC between channels of a chip.</li>
        <li><b>The pedestal is now measured on det2's own chips.</b> On 29 November the internal test pulser was fired on every third channel of all chips, with the neighbour
        read-out on: a neighbour read out at the pulse time carries no signal, so its ADC is the pedestal (two pulse heights, extrapolated to zero to remove the small crosstalk).
        On VMM 8–13 the true pedestal lies {num(AUDIT["delta"])} ADC below the lever value (gain 3, 4.5, 6: 0.9 / 1.1 / 0.7), not {num(AUDIT["delta_old"])} as estimated before from two
        P2_IN chips (chart). Each channel now uses its own measured pedestal.</li>
        <li><b>What it refers to.</b> The pedestal belongs to the chip: VMM 8–13 with their cards and cables, which since the read-out swap of 24 November read det1 at P2_OUT.
        With all chambers at 200 V it moves by {sgn(AUDIT["ped_hv200"])} ADC (the noise grows from {num(AUDIT["ped_sig0"], 1)} to {num(AUDIT["ped_sig200"], 1)} ADC); on two other chips it moved by
        {AUDIT["ped_stab"]} ADC between 16 and 29 November, and today's threshold edges sit {num(AUDIT["edge_shift"], 1)} ADC from the weekend ones. Adopted range: ±1.5 ADC.</li>
      </ol>
    </div>
    {chart(pedestal_svg(), 'Lever pedestal minus measured pedestal. Top three: the pulser run of 29 November on the chips that read det2 (380 channels; bars: error of the median). Below: the earlier estimates. Violet: the adopted value with ±1.5 ADC; dashed: the 4.5 ADC assumed before.')}
  </div>
  <p>With that pedestal the P2_MID threshold sits at <b>x = {num(x0, 3)} of the median recorded muon pulse height</b> ({num(cal[K0]["uT_med"], 1)} charge units for a median of {num(cal[K0].get("uA_med", 33.3), 1)}),
  {num(D["x1"], 3)} if the pedestal is 1.5 ADC higher and {num(D["x8"], 3)} if it is 1.5 ADC lower. It is the same for REF, gain 3 and gain 6, because the thresholds are set by the noise
  and stay at the same charge. Before the pulser run this page said 0.17 (pedestal = lever − 4.5 ADC); the 20 November estimate {AUDIT["x_old"]} assumed a pedestal of 40 ADC for every channel.
  At gain 9 the threshold is at {AUDIT["x_g9"]}. For comparison, in REF: P2_IN {AUDIT["x_in"]}, P2_OUT {AUDIT["x_out"]} (still with the old pedestal estimate; not redone with the measured pedestals).</p>
  {table(['calibration', 'k', 'median threshold', 'median amplitude', 'x', 'threshold term', 'not attributed'], crow, cls='t num nw',
         foot='k: VMM charge units per DREAM ADC. Threshold and recorded amplitude in VMM charge units; x is their ratio. The last two columns are the corresponding lines of the budget, in points: '
              'what the threshold explains moves, the total does not.')}
  <div class="two">
    {chart(vmmclosure_svg(R), 'Each row: one configuration B. Its per-channel thresholds are applied to the muons recorded in REF; every in-time hit that falls below them is counted as lost.',
           legend(key('vmm', 'c', label='observed in B'), key('thr', 'd', label='predicted from the thresholds of B'), key('muted', 'd', hollow=True, label='thresholds × 1.3 and × 1.6')))}
    <div>
      <p><b>The thresholds behave as set.</b> This check uses the VMM alone. Applying the thresholds of another configuration to the REF muons predicts its silent share to within
      {num(max(abs(100 * (c["obs"] - c["pred"])) for c in lo6))} points for all gain 3 and gain 6 configurations. Thresholds 1.3 or 1.6 times higher would overshoot by
      {num(min(100 * (c["pred13"] - c["obs"]) for c in lo6), 0)}–{num(max(100 * (c["pred16"] - c["obs"]) for c in lo6), 0)} points.</p>
      <p>Gain 9 is different: it loses {num(min(100 * (c["obs"] - c["pred"]) for c in g9c))}–{num(max(100 * (c["obs"] - c["pred"]) for c in g9c))} points more than its thresholds predict.
      These are the late hits and busy channels already seen in the stand analyses of 19–20 November; gain 9 is left out of the budget.</p>
      <p><b>Gain settings and linearity.</b> The "9 mV/fC" setting is {AUDIT["g9_ratio"]} × 9 relative to gain 3. The pdo response compresses above about 300 ADC:
      {" / ".join(num(v, 2) for v in lin)} of linear at 300 / 500 / 700 / 900 ADC.</p>
    </div>
  </div>
  <div class="take"><b>Take-away:</b> the VMM discriminates at {num(100 * x0, 0)} % of det2's median muon signal ({num(100 * D["x1"], 0)}–{num(100 * D["x8"], 0)} %), not at 11 %. On the bench curve of section 2 that
  is the difference between losing about {num(db[1]["total"], 0)} % and about {num(ycur, 0)} % of the muons.</div>
"""))

    # ------------------------------------------------------------ 4 prediction vs observation
    trow = [(t['tan'].strip('(]').replace(', ', '–'), ti(t['n']), f'{num(t["silent"])} ± {num(t["err"])}', num(t['pred_DREAM0']), f'{num(t["pred"])} ± {num(t["dream_err"])}', sgn(t['residual']))
            for t in R['by_tan']]
    trow.insert(0, ('all', ti(tt['n']), pc(tt['silent'], 2), pc(tt['pred0'], 2), pc(tt['pred'], 2), sgn(100 * (tt['silent'] - tt['pred']))))
    crow2 = [(cfgname(c['cfg']), ti(c['n']), f'{num(c["silent"])} ± {num(c["err"])}', num(c['pred_DREAM0']), num(c['pred']), num(c['zT_med'], 2), sgn(c['residual'])) for c in R['by_cfg']]
    c6 = [c for c in R['by_cfg'] if not c['cfg'].startswith('g9')]
    c9 = [c for c in R['by_cfg'] if c['cfg'].startswith('g9')]
    chips = R['by_chip']
    fit = R['fit'].get(K0 + ' | largest pad anywhere')
    ks = R.get('kscan') or []
    ksel = [k for k in ks if k['K'] in (-12, 0, 12, 24, 40, 64)]
    kline = ''
    if ksel:
        kline = (f'silent {" / ".join(pc(k["silent"]) for k in ksel)} % at K = {" / ".join(sgn(k["K"], 0) if k["K"] else "0" for k in ksel)}, against '
                 f'{" / ".join(pc(k["pred"]) for k in ksel)} % predicted')
    g5 = R5['groups'].get('connector 5 (chips 12, 13), all pads') if R5 else None
    S.append(sec('closure', '4 · The test', 'Prediction against observation', f"""
  <p>Now the stand. The six bad channels of <a href="#pads">section 6</a> are left out here, which leaves {ti(tt["n"])} tested muons at gain 3, 4.5 and 6. Of these {pc(tt["silent"], 2)} % are silent.
  The bench says that {pc(tt["pred0"], 2)} % would be lost even for DREAM, and that <b>{pc(tt["pred"], 2)} %</b> have a signal below the measured VMM threshold of the channel they point to.
  The difference is {sgn(100 * (tt["silent"] - tt["pred"]))} points.</p>
  <div class="two wide-left">
    {chart(angle_svg(R), 'Silent share against track angle. The stand follows the bench spectrum cut at the VMM thresholds, 1–3 points above it. The bench at its own threshold falls steeply with angle; the stand does not. '
           'Bars: statistics (for the prediction: of the bench sample in that angle class). The last bin holds ' + ti(R["by_tan"][-1]["n"]) + ' muons only.',
           legend(key('vmm', 'c', label='VMM stand: silent'), key('thr', 's', label='DREAM spectrum cut at the VMM threshold (prediction)'), key('dream', 'd', label='DREAM at its own threshold')))}
    <div>
      <p><b>By angle.</b> This chart is the whole argument in one plot. The violet area is what the chamber loses for any electronics. The aqua area is what a threshold at {num(100 * x0, 0)} % of the
      median signal adds. The orange points are what the stand measures.</p>
      <p><b>Per configuration.</b> For REF, gain 3 and gain 6 the silent share is {num(min(c["silent"] for c in c6))}–{num(max(c["silent"] for c in c6))} %, the prediction
      {num(min(c["pred"] for c in c6))}–{num(max(c["pred"] for c in c6))} %, and the difference {sgn(min(c["residual"] for c in c6))} … {sgn(max(c["residual"] for c in c6))} points.
      Gain 9 lies {num(min(c["residual"] for c in c9))}–{num(max(c["residual"] for c in c9))} points above the prediction: the known late hits and busy channels of that setting.</p>
      <p><b>Per chip</b> (VMM {chips[0]["pv"]}–{chips[-1]["pv"]}): {" / ".join(sgn(c["residual"]) for c in chips)} points. The chip pedestals are measured to ±1.5 ADC, about half a point each.</p>
    </div>
  </div>
  {table(['tan θ', 'muons', 'stand: silent [%]', 'DREAM sees nothing [%]', 'predicted at the measured threshold [%]', 'difference'], trow)}
  <div class="two wide-left">
    {chart(closure_svg(R, R5), 'Every comparison on one plot. On the diagonal the prediction is exact. Hover a point for its numbers.',
           legend(key('vmm', 'c', label='weekend, REF / gain 3 / gain 6 (7 configurations)'), key('vmm', 't', hollow=True, label='weekend, gain 9'),
                  key('vmm', 'd', hollow=True, label='threshold scan of 3–5 Nov'), key('vmm', 's', label='det5 at the same position, connector 5')))}
    <div>
      <p><b>The threshold scan of 3–5 November</b> gives a long lever arm: the global threshold was moved by K DAC counts (0.8 mV each) and the prediction uses the REF thresholds shifted by (K + 12) × 0.8 mV.
      On pads without masked, dead or blind neighbours: {kline}. The stand's silent share follows det2's bench spectrum from x = {num(x0, 2)} to 0.6 with the right slope.
      Below K = 0 it falls by only {AUDIT["k_scan_low_err"]} points ({AUDIT["k_scan_low"]} % for K −16 … −4; predicted 2–3), and the found share does not move ({AUDIT["found_low"]} against {AUDIT["found_k0"]} %).</p>
      {chart(kscan_svg(R), 'Threshold scan, clean pads only. The scan had no per-channel trims: indicative.',
             legend(key('vmm', 'c', label='stand: silent'), key('thr', 's', label='predicted'))) if ks else ''}
    </div>
  </div>
  {table(['configuration', 'muons', 'silent [%]', 'DREAM sees nothing', 'predicted', 'median z<sub>T</sub>', 'difference'], crow2,
         foot='R2 / R10 / R50: the noise-rate settings of the gain scan. Bad channels of section 6 excluded. DREAM long-run spectrum, largest pad anywhere in the event.')}
  <div class="two">
    {chart(zt_svg(R), 'The same weekend muons, grouped by the threshold of the predicted channel in units of the local signal.',
           legend(key('vmm', 'c', label='stand: silent'), key('thr', 's', label='predicted')))}
    <div>
      <p><b>An additive loss, or a wrong threshold scale?</b> A stretched threshold scale alone (factor {num(fit["s_only"], 2)}, no constant) fits badly: χ² {num(fit["chi2_s_only"], 0)} for {fit["ncell"] - 1} degrees of freedom
      ({fit["ncell"]} cells of threshold × angle). The thresholds as measured plus a constant of {pc(fit["c0_s1"])} % give χ² {num(fit["chi2_s1"], 0)}. The best fit takes half the threshold dependence and a constant of
      {pc(fit["c0_free"])} % (χ² {num(fit["chi2_free"], 0)}).</p>
      <p>That last number should not be read as a 6 % unexplained loss. The per-channel thresholds and per-pad gains are noisy (single-channel pedestal ±5–8 ADC, gain map ±10 %, and the predicted pad is not
      the true pad for a third of the muons), which flattens any dependence on z<sub>T</sub>, as the chart shows. The <b>mean difference</b> ({sgn(100 * fit["mean_resid"])} points) is the robust number, not the slope.</p>
    </div>
  </div>
  <div class="take"><b>Take-away:</b> by angle, by configuration, over a threshold scan from x = {num(x0, 2)} to 0.6{", and for a second chamber" if g5 else ""}, the stand's silent share is the bench spectrum of the chamber cut at
  the measured VMM threshold, plus {num(min(c["residual"] for c in c6))} to {num(max(c["residual"] for c in c6))} points (bad channels left out).</div>
"""))

    # ------------------------------------------------------------ 5 spectra
    sp = R['spectrum']
    ed = sp['edges']
    srow = [(f'{tf(a)}–{tf(b) if b < 50 else "∞"}', pc(d, 2), pc(v, 2), num(v / d, 2) if d else '–') for a, b, d, v in zip(ed[:-1], ed[1:], sp['dream'], sp['vmm'])]
    ratios = [v / d for a, d, v in zip(ed[:-1], sp['dream'], sp['vmm']) if 0.22 - 1e-9 <= a < 3.2 - 1e-9]
    S.append(sec('spectra', '5 · A direct look', 'The two pulse-height spectra on one axis', f"""
  <p>The prediction rests on one assumption: above the threshold, the VMM and DREAM see the same spectrum. That can be checked directly, as survival curves: the share of muons whose
  largest pad exceeds a pulse height z, in units of the local median signal.</p>
  <div class="two">
    {chart(spectrum_svg(R, False))}
    {chart(spectrum_svg(R, True))}
  </div>
  {legend(key('dream', 'line', label='DREAM bench, 25 Nov, re-weighted to the stand angles'), key('vmm', 'line', label='VMM stand, gain 3'), key('vmm', 'line', dash='7 4', label='gain 4.5 (REF)'), key('vmm', 'line', dash='2 4', label='gain 6'))}
  <p>From z = 0.55 up the two curves agree to 1–2 points ({pc(D["above1_vmm"])} against {pc(D["above1_dream"])} % above the local median). Per bin, between z = 0.22 and 3.2, the stand records
  {num(min(ratios), 2)}–{num(max(ratios), 2)} of the bench density. Below, the VMM curve leaves the DREAM curve exactly where the thresholds are (z 0.1–0.25) and then stays flat: these muons
  are the silent ones. The DREAM curve keeps rising down to z = 0.</p>
  <p><b>Why the unit has to be the local median.</b> det2's gain varies by {num(100 * E["gain_rms"], 0)} % rms (in the logarithm) over connectors 3–5, and the stand and the bench illuminate the pads differently.
  With raw pulse heights the two spectra do not have the same shape, and the comparison says nothing.</p>
  <details><summary>The spectrum in bins</summary>
  {table(['z bin', 'DREAM [% of tracks]', 'VMM [% of tested muons]', 'VMM / DREAM'], srow,
         foot='The open last bin is not comparable: neither read-out is linear there (the DREAM ADC saturates on part of the largest pads, the VMM pdo compresses above about 300 ADC).')}
  </details>
"""))

    # ------------------------------------------------------------ 6 pads
    notes = {(10, 59): 'baseline 60 mV off (threshold 76 mV)', (9, 56): 'sits on a big pillar, 2.4 mm from the fitted centre'}
    prow = []
    for i, p in enumerate(D['flag']):
        kk = (p['pv'], p['pc'])
        st = p.get('dream_status', 'ok')
        if p['bad']:
            w = 'VMM channel, read-out side: the bench sees this pad normally'
            if kk in D['det5bad']:
                w += '; bad again with det5 on the same hybrid'
        elif st == 'shorted':
            w = 'chamber: one of the pads shorted in pairs on the board'
        elif st == 'dead_noisy':
            w = 'chamber: "dead and noisy" pad on the bench'
        else:
            w = 'not identified'
        if kk in notes:
            w += '; ' + notes[kk]
        prow.append((f'{i + 1}', f'{p["pv"]}:{p["pc"]}', str(p['n']), pc(p['sil']), pc(p['pred']), sgn(p['zsc']), f'({num(p["cx"], 0)}, {num(p["cy"], 0)})', w))
    six = [p for p in D['flag'] if p['bad']]
    oth = [p for p in D['flag'] if not p['bad']]
    P = R['pads']
    pin = [p for p in P if p.get('dream_status') == 'dead_pinrow_bench' and p['n'] >= 50]
    dn = [p for p in P if p.get('dream_status') in ('dead_noisy', 'weak') and p['n'] >= 50 and p['zsc'] <= 3]
    bench_txt = ''
    if pin and dn:
        both = pin + dn
        bench_txt = (f'The other bench defects on these connectors are normal on the stand: the {len(dn)} other "dead but noisy" pads of connector 3 and the pads of the bench\'s dead pin row on connector 5 '
                     f'({len(pin)} with at least 50 muons) have {num(100 * min(p["sil"] for p in both), 0)}–{num(100 * max(p["sil"] for p in both), 0)} % silent. They are bench cabling, not the board.')
    S.append(sec('pads', '6 · Where', 'Pad by pad', f"""
  <p>The same comparison for each pad: the silent share of the muons predicted on it, against the bench prediction for that pad plus a constant of {pc(fit["c0_s1"])} %.
  {D["npad50"]} pads have at least 50 muons. They scatter around the prediction with χ²/ndf {num(D["chi2_all"])}, and {num(D["chi2_wo"])} once the {len(D["flag"])} pads more than 3σ above are removed.
  The excess is on a few pads, not spread over the chamber.</p>
  <div class="two wide-left">
    <div>
    <div class="seg" role="group" aria-label="Quantity shown on the map" id="map-seg" hidden>
      <button type="button" data-k="0" aria-pressed="true">Silent on the stand</button>
      <button type="button" data-k="1" aria-pressed="false">Predicted from the bench</button>
      <button type="button" data-k="2" aria-pressed="false">Excess in σ</button>
    </div>
    <figure><div class="chart"><div class="sx">{padmap_svg(R, D)}</div>
      <div class="maplegend">
        <span data-for="01">{strip([f"q{i}" for i in range(8)], [(0, "0"), (2, "10"), (4, "20"), (6, "30"), (8, "≥ 40 %")], "colour scale: 0 to 40 per cent")}</span>
        <span data-for="2" hidden>{strip([f"d{i}" for i in range(9)], [(0.5, "−5σ"), (4.5, "0"), (8.5, "+5σ")], "colour scale: minus 5 to plus 5 sigma")}</span>
        <span><svg viewBox="0 0 150 34" style="width:150px" aria-hidden="true"><rect class="lo" x="4" y="2" width="14" height="12" rx="2"/><text x="24" y="12">fewer than 30 muons</text>
          <rect class="f-none s-fg" stroke-width="1.8" x="4" y="19" width="14" height="12" rx="2"/><text x="24" y="29">more than 3σ above</text></svg></span>
      </div></div>
      <figcaption>The {len(P)} pads of det2 read out on the stand (connectors 3–5; each rectangle is one 11.4 × 11 mm pad, drawn upright). Numbers: the pads of the table below. Hover a pad for its chip and channel,
      the number of muons, the silent share and the prediction.</figcaption></figure>
    </div>
    <div>
    <ul>
      <li><b>Six VMM channels</b> ({", ".join(f"{p['pv']}:{p['pc']}" for p in six)}): {num(100 * min(p["sil"] for p in six), 0)}–{num(100 * max(p["sil"] for p in six), 0)} % silent for a prediction of
      {num(100 * min(p["pred"] for p in six), 0)}–{num(100 * max(p["pred"] for p in six), 0)} %. The DREAM bench sees these pads normally and they are 40–80 mm from any big pillar.
      Four of them are bad again when det5 sits on the same hybrid. This is the read-out side (chip 10 or its adaptation card): {pc(R["bad_excess"]["excess_six"])} points of det2's silent share.</li>
      <li><b>{len(oth)} pads of the chamber</b> ({", ".join(f"{p['pv']}:{p['pc']}" for p in oth)}): one on a big pillar, two of the pads shorted in pairs, one "dead and noisy" pad of the bench.
      Together {pc(R["bad_excess"]["excess"] - R["bad_excess"]["excess_six"])} points.</li>
      <li>{bench_txt}</li>
    </ul>
    </div>
  </div>
  {table(['', 'VMM chip:channel', 'muons', 'silent [%]', 'predicted [%]', 'excess [σ]', 'pad (x, y) [mm]', 'what it is'], prow, left=(7,))}
  <div class="take"><b>Take-away:</b> {pc(R["bad_excess"]["excess"])} points sit on {len(D["flag"])} pads. Six of them are VMM channels, and this is the only loss on the page that belongs to the read-out hardware rather than to its threshold.</div>
"""))

    # ------------------------------------------------------------ 7 tests
    sc, sh = R['scint'], R.get('shift')
    dt_, hv, tc, rn, ph = T['dead_time'], T['hv'], T['time_cluster'], T['runs'], T['phase']
    mi, mo = T['multi_n_in'], T['multi_n_out']
    ta = [r[2] for r in T['tag_adc']]
    ep, et = T['edge_pred'], T['edge_tag']
    wn = T['window']
    rows7 = [
        ('dead time', f'the chip had a hit less than 1 µs before, or the channel less than 10 µs before: {pc(dt_["frac"])} % of the muons, of which {pc(dt_["silent"], 0)} % are silent', pc(b[3], 2)),
        ('read-out chain, asynchronous pulses', f'whenever the three-fold scintillator coincidence (channel 0:40) is recorded, each single-paddle logic pulse (0:41, 0:44, 0:45; constant height, random clock phase) '
         f'is missing in {" / ".join(pc(sc["loss"][k], 2) for k in ("41", "44", "45"))} % ({ti(sc["n40"])} coincidences, {sc["runs"]} runs); {pc(sc["glitch40"] / sc["n40"], 2)} % of the coincidence hits carry a glitched time stamp', pc(b[4], 2)),
    ]
    if sh:
        s_ = sh['silent']
        rows7.append(('hits at a wrong time', f'hits of pads within {AUDIT["stand_radius"]} mm of the prediction, up to ±3.2 ms away, folded on the 92.16 µs frame: {s_["peak"]} hits within ±1 µs of a multiple of the frame '
                      f'for {num(s_["expected"], 0)} expected from the flat level ({sgn(s_["peak"] - s_["expected"], 0)} ± {num(math.sqrt(s_["expected"]), 0)}), for {ti(s_["n"])} silent muons', '&lt; 0.05'))
    rows7 += [
        ('BCID frame phase', f'silent share against the phase within the frame: flat for P2_MID (χ²/ndf {num(ph["P2_MID"]["chi2"])}) and P2_OUT ({num(ph["P2_OUT"]["chi2"])}); <b>not flat for P2_IN</b> ({num(ph["P2_IN"]["chi2"])}), see <a href="#side">section 10</a>', '–'),
        ('HV of the P2_MID supply', f'mesh median {num(hv["vmed"], 2)} V; {num(hv["rate_h"], 0)} events per hour (current +0.1 µA or 1 V); muons within 10 s after or 5 s before an event: {pc(hv["silent"])} % silent against {pc(hv["base"])} %', pc(b[5], 2)),
        ('time clustering', f'silent share right after a silent muon {pc(tc["after_silent"])} % against {pc(tc["after_other"])} % otherwise; the {rn["n"]} REF runs range from {pc(rn["lo"])} to {pc(rn["hi"])} % (χ²/ndf {num(rn["chi2"])})', '–'),
        ('second particles, wrong tags', f'events with two or more hits in P2_IN: far {pc(mi["far2"])} % against {pc(mi["far1"])} %, but silent {pc(mi["sil2"])} ± {num(100 * binerr(mi["sil2"], mi["n2"]))} % against {pc(mi["sil1"])} %; '
         f'silent is flat in the tag pulse height ({pc(min(ta))}–{pc(max(ta))} %) and in the paddle-miss distance', '–'),
        ('edges', f'prediction {ep[0][0].strip("[)").replace(", ", "–")} mm from the edge of the read-out area: {sgn(100 * ep[0][2])} ± {num(100 * ep[0][3])} points above the prediction; '
         f'{ep[1][0].strip("[)").replace(", ", "–")} mm: {sgn(100 * ep[1][2])}; 20 mm and more: {sgn(100 * ep[3][2])} … {sgn(100 * ep[4][2])}. Tags at least 50 mm inside their chambers: {sgn(100 * et[-1][2])} ± {num(100 * et[-1][3])}', f'{AUDIT["edge_overall"]} overall'),
        ('time window', f'silent muons with a det2 hit before the window: {pc(wn["sil_pre"])} % (found muons: {pc(wn["fo_pre"])} %); after it: {pc(wn["sil_post"])} % (found: {pc(wn["fo_post"])} %). The excess is counted as early or late hits', pc(b[6], 2)),
    ]
    n_in = sum(v['n'] for v in T['phase_in_chip'].values())
    c6_ = T['phase_in_chip'].get('6')
    fold = fold_svg(R)
    S.append(sec('not', '7 · Cross-checks', 'Every test, one card each', f"""
  <p>Every effect that could make a muon silent was tested on the same muons: the chamber, the threshold, single channels, the read-out, the
  timing, the HV, the sample. Each card gives the question, how it was tested, the few numbers that decide it, and how many points of the
  {pc(tot)} % it explains. After the chamber, the threshold and the pads, {pc(D["minor"] + b[7])} points are left.</p>
  {ST.fragment(R, E.get('pedcard'), R5=R5)}
  <details><summary><b>The detailed numbers and plots behind the cards</b></summary>
  {table(['test', 'result', 'points'], rows7, left=(1,))}
  <div class="grid3">
    {chart(phase_svg(ph["P2_MID"]["silent"], tt["n"], "P2_MID (det2): flat", 12), 'Silent share [%] in 16 bins of the frame phase. Line: mean. Band: expected statistical scatter of one bin (equal occupancy assumed).')}
    {chart(phase_svg(ph["P2_IN"]["silent"], n_in, "P2_IN (det3): not flat", 12), 'The same for P2_IN: the silent share moves with the read-out frame.')}
    {chart(phase_svg(c6_["silent"], c6_["n"], "P2_IN, chip 6 alone", 18), 'Chip 6 carries most of it (8 bins; χ²/ndf ' + num(c6_["chi2"]) + ').') if c6_ else ''}
  </div>
  <div class="two">
    {chart(fold, 'Hits near the predicted point of the ' + ti(sh["silent"]["n"]) + ' silent muons, by their time relative to the nearest multiple of the read-out frame. A hit dated one or more frames wrong would pile up in the orange bin.') if fold and sh else ''}
    {chart(edge_svg(R), 'Difference between the stand and the prediction against the distance from an edge. Horizontal bars: bin width; vertical: statistics.',
           legend(key('vmm', 'c', label='det2 prediction to the edge of the read-out area'), key('muted', 's', hollow=True, label='nearer tag to the edge of its chamber')))}
  </div>
  </details>
  <p><b>The "far" class is not a det2 loss.</b> Of its {pc(mc["far"])} %, {AUDIT["far_tail"]} points are the tail of the pointing (hits 14.4–20 mm away); the rest are muon-like hits 20–600 mm away,
  twice as frequent when a tag chamber has a second hit, that is, two-particle events. They do not add silent muons.</p>
  <div class="take"><b>Take-away:</b> timing, dead time and the read-out chain together explain {pc(D["minor"])} points. Nothing else was found: no HV effect, no clustering in time, no wrongly dated hits, no dependence on the frame phase in det2.</div>
"""))

    # ------------------------------------------------------------ 8 det5
    if R5:
        G = R5['groups']
        g34 = G.get('connectors 3-4 (chips 8-11), all pads')
        d5 = R5.get(R5.get('primary', '4.5'), R5['4.5'])
        grow = [(k.replace('3-4', '3–4'), ti(g['n']), f'{pc(g["silent"])} ± {pc(g["err"])}', pc(g['pred']), sgn(100 * (g['silent'] - g['pred']))) for k, g in G.items()]
        dd = R['det5']
        S.append(sec('det5', '8 · A control', 'det5 at the same position', f"""
  <p>On 23 November det5 replaced det2 at P2_MID, on the same VMM hybrids with the same thresholds. det5 has its own DREAM long run (9 September; thicker drift gap, CERN pillars), so the same
  prediction can be made for a second chamber: {ti(d5["n"])} tested muons. Its signal on the stand is half of det2's in VMM units (median {num(d5["u_med"], 1)} units), so the same thresholds sit at
  z<sub>T</sub> = {num(d5["zT"], 2)} of its signal.</p>
  <div class="two">
    {chart(det5_svg(R5), 'det5 on the stand against its own bench spectrum cut at the VMM thresholds, per VMM chip. Bars: statistics.',
           legend(key('vmm', 'c', label='det5 on the VMM stand: silent'), key('thr', 's', label='predicted from the DREAM spectrum of det5 and the thresholds')))}
    <div>
      {table(['pads', 'muons', 'silent [%]', 'predicted [%]', 'diff.'], grow)}
      <p><b>Connector 5</b> (chips 12, 13, good contacts): {pc(g5["silent"])} ± {pc(g5["err"])} % silent against {pc(g5["pred"])} % predicted, {sgn(100 * (g5["silent"] - g5["pred"]))} points: the same size as det2's leftover.</p>
      <p><b>Connectors 3–4</b> do not: {pc(g34["silent"])} % against {pc(g34["pred"])} %. Here {R5["bad_pads"]["n"]} pads more than 4σ above the prediction carry {pc(R5["bad_pads"]["excess"])} points,
      on runs of neighbouring channels (10:38–62 mostly, 9:22–38, 11:45–63). These are contacts on det5's connectors 3–4 (the Kapton card): the read-out swap of 24 November showed that the loss
      stayed with det5 and not with the electronics.</p>
    </div>
  </div>
  <div class="take"><b>Take-away:</b> where det5's contacts are good, its own bench spectrum cut at the threshold predicts all but {sgn(100 * (g5["silent"] - g5["pred"]))} points of its silent share,
  the same leftover as det2. Two chambers on the same chips at the same position: a common excess of about 2 points at P2_MID (the position, its HV supply, the VMM chips, or the day) is possible and not
  yet resolved. det5's reference run is 2.5 months older than its stand data.</div>
"""))

    # ------------------------------------------------------------ 9 meaning
    vr = R['budget_variants']
    vrow = [(VAR.get(v['label'], v['label']), pc(v['threshold'], 2), pc(v['rest'], 2)) for v in vr]
    v24 = D['var'][list(VAR)[5]]
    mesh = mesh_svg(D)
    eff_stand = 1 - mc['silent']
    S.append(sec('meaning', '9 · Conclusions', 'What it means, and how firm it is', f"""
  <div class="two">
    <div>
      <p><b>Is the VMM itself producing inefficiency?</b> Its threshold is: {num(100 * b[1], 0)} of the {pc(tot)} points exist only because the VMM discriminates at {num(100 * x0, 0)} % of the median signal where
      DREAM records down to {num(100 * xd)} %. Six channels are bad on the read-out side ({pc(R["bad_excess"]["excess_six"])} points). Dead time, chain losses and timing together are {pc(D["minor"])} points.
      {pc(b[7])} points are unattributed ({num(100 * D["na_lo"])} to {num(100 * D["na_hi"])} for the pedestal range), uniform in angle, chip and pad. det5 at the same position has a leftover of the same
      size. It is not a measured VMM loss yet: det2 itself changed by more than that between two bench days.</p>
      <p><b>Can the rest be explained?</b> Yes. {pc(b[0])} points are the chamber as DREAM sees it (on the bench's own angle mix {num(db[0]["total"])}: small pillars {num(db[0]["small_pillars"])}, big pillars {num(db[0]["big_pillars"], 2)},
      zero-signal floor {num(db[0]["tail_far"])}, hit only far from the track {num(db[0]["distant"])}). The {pc(b[1])} threshold points are the chamber's low tail: about {num(av["small_pillars"] - db[0]["small_pillars"])} pillar soft edge and
      {num(av["tail_far"] - db[0]["tail_far"])} low charge tail far from pillars (bench budget between DREAM's rule and x = {num(x0, 3)}, interpolated).</p>
      <p><b>In efficiency terms</b> (any in-time hit in the chamber, per tested muon): {pc(eff_stand)} % on the stand. The bench data of det2 give {pc(1 - b[0])} % at DREAM's threshold and {pc(1 - b[0] - b[1])} % when cut at
      the VMM thresholds. The {num(round(100 * (1 - b[0] - b[1]), 1) - round(100 * eff_stand, 1))} points in between are the bad pads ({pc(b[2])}), dead time, chain and window ({pc(D["minor"])}) and the unattributed {pc(b[7])}.
      The "found" share ({pc(mc["found"])} %) is lower by the far class, which is the stand's tracking, not det2.</p>
    </div>
    <div>
      <figure><div class="chart">{variants_svg(R)}</div>
        <figcaption>The threshold term and the unattributed term under other assumptions. Their sum is fixed by the data; only the split moves.</figcaption></figure>
    </div>
  </div>
  <h3>The two limits</h3>
  <ol>
    <li><b>The pedestal of the P2_MID chips</b> was measured on 29 November with the test pulser (section 3), to ±1.5 ADC: threshold term {pc(D["thr_lo"])}–{pc(D["thr_hi"])}, unattributed {num(100 * D["na_lo"])} … {num(100 * D["na_hi"])}.
    This limit is now smaller than the next one.</li>
    <li><b>The state of the chamber.</b> On the bench, at identical voltages, det2 lost {num(100 * (tt["pred"] - tt["pred_align"]))} points less at the VMM threshold on 24 November than on 25 November.
    With the 24 November spectrum as reference the unattributed part would be {pc(v24["rest"], 2)} points instead of {pc(b[7], 2)}. A difference of this size between stand and bench is therefore not a measurement
    of the electronics. <i>What closes it:</i> a DREAM run of det2 with a hygrometer reading, or simply the next bench run, tells which state is the usual one.</li>
  </ol>
  {table(['assumption', 'threshold term [points]', 'not attributed [points]'], vrow)}
  <h3>What would raise det2's efficiency with the VMM</h3>
  <div class="two">
    <div>
      <ul>
        <li><b>The ratio of threshold to signal.</b> Every 0.01 in x is 0.4–0.5 points.</li>
        <li><b>More gas gain.</b> The spectrum scales with the gain, so +10 V on the mesh (gain × 1.5) at the same thresholds is worth about 3 points. The chart shows the same thing downwards: at a threshold that
        follows the signal the loss does not change from 430 down to 380 V; at a threshold fixed in ADC, 10 V less on the mesh costs 4–6 points.</li>
        <li><b>Not the VMM gain setting.</b> The thresholds in charge are set by the noise and stay at {num(cal[K0]["uT_med"], 1)} units at gain 3, 4.5 and 6.</li>
        <li><b>The pillars.</b> At this threshold the soft edge of the small pillars costs 5–6 points on a 3 mm lattice. For a design, the pitch and diameter table of the pillar audit applies with its
        "poor margin" column, not the nominal one.</li>
        <li><b>A thicker drift gap</b> moves the whole spectrum up. det5 has half the VMM signal of det2 at its voltages, but only {pc(dd["dream"]["nohit"], 0)} % DREAM loss and
        {pc(interp(0.15, dd["dream"]["x"], dd["dream"]["loss"]), 0)} % at x = 0.15.</li>
      </ul>
    </div>
    {chart(mesh, 'Mesh scan of 24 Nov on the bench (about 950 tracks per point; 430 V: the alignment run of the same day). Squares: threshold at 15 % of each run\'s own median. Open diamonds: threshold fixed at 186 ADC, which is x = 0.15 at 430 V on 25 Nov. Bars: statistics.') if mesh else ''}
  </div>
"""))

    # ------------------------------------------------------------ 10 side findings, code
    pin_ = ph['P2_IN']['silent']
    c6s = c6_['silent'] if c6_ else None
    S.append(sec('side', '10 · Loose ends', 'Side findings, code and data', f"""
  <div class="two">
    <div>
      <h3 style="margin-top:0">Side findings</h3>
      <ul>
        <li><b>P2_IN (det3) loses muons in step with the read-out frame.</b> Its silent share moves between {pc(min(pin_))} and {pc(max(pin_))} % with the phase inside the 92.16 µs frame (χ²/ndf {num(ph["P2_IN"]["chi2"])} over 16 bins).
        {"Chip 6 carries it (" + pc(min(c6s)) + "–" + pc(max(c6s)) + " %, χ²/ndf " + num(c6_["chi2"]) + "), with chips 5 and 7." if c6s else ""} P2_MID and P2_OUT are flat.
        A read-out-phase effect on those chips (noise synchronous with the frame, or their read-out), not followed up here: at least 2 points of P2_IN's silent share.</li>
        <li><b>The <code>bscan</code> configurations</b> (hvon10, hvon50) put 50 % and 19 % of the P2_MID muons in "far": the tag positions are not reliable there. Do not use their found share; their silent
        share is unaffected (13–14 %).</li>
        <li><b>Blind pads in the early-November scan.</b> VMM 9 channels 19–63 (45 pads) were blind before the <code>sl 1</code> bit of 13 November (found 14–16 %). This is the low "band" of det2 in the early-November maps.</li>
        <li><b>Bench-side dead pads.</b> The 13 "dead but noisy" pads of det2 (connector 3, top) and the dead pin row on connector 5 are on the bench side, not on the board.</li>
      </ul>
    </div>
    <div>
      <h3 style="margin-top:0">Still open</h3>
      <ul>
        <li>The usual state of the chamber (section 9), and whether the ~2-point leftover seen on det2 and det5 belongs to the P2_MID position or to the day.</li>
        <li>Chip 10 channels 29, 43, 59, 60, 62 and 11:48: look at the hybrid and adaptation card; they followed the electronics from det2 to det5.</li>
        <li>The frame-phase dependence of P2_IN chip 6.</li>
        <li>det1 and det3 at P2_OUT and P2_IN were not compared quantitatively: their DREAM runs are from July at other voltages.</li>
        <li>The efficiency definition of the stand stays as it is; nothing here changes the classes found / silent / far / late.</li>
      </ul>
    </div>
  </div>
      <h3>Code and data</h3>
      {table(['file (<code>P2_basket_analysis/cosmic_vmm_analysis/</code>)', 'what'], [
          ('<code>AUDIT_det2_vmm_missed_muons_20261129.md</code>', 'the full audit, with every assumption'),
          ('<code>det2_audit_ntuple.py</code> (+ job files)', 'per-muon table of a run, HTCondor'),
          ('<code>det2_audit_lib.py</code>', 'loader, hit summaries, class tables'),
          ('<code>det2_audit_calib_{{hist,edges,muons,x,turnon}}.py</code>'.replace('{{', '{').replace('}}', '}'), 'threshold edge, pedestal, x per channel and configuration'),
          ('<code>det2_audit_wk2_{{configs,table}}.py</code>'.replace('{{', '{').replace('}}', '}'), 'threshold scan of 3–5 Nov'),
          ('<code>det2_audit_shifted_hits.py</code>, <code>det2_audit_scint_pairs.py</code>', 'wrong-time search; asynchronous logic-pulse test'),
          ('<code>det2_audit_breakdown.py</code>', 'scales, comparison with the bench, pads, cross-checks and the budget; <code>breakdown/summary.txt</code>, <code>results.json</code>'),
          ('<code>det2_audit_det5_control.py</code>', 'det5 control'),
          ('<code>../cosmic_bench_analysis/59_vmm_threshold_emulation.py</code>', 'DREAM per-track tables, integral spectra, anatomy of the tail, day and voltage dependence'),
          ('<code>note/det2_vmm_audit_page.py</code>', 'this page')], cls='t')}
      <p class="muted small">Outputs: <code>…/data/Cosmic_Bench/Analysis/det2/vmm_stand_audit_20261129/</code> (<code>ntuple/</code>, <code>calib/</code>, <code>wk2/</code>, <code>dream_emu/</code>, <code>det5/</code>, <code>hv/</code>,
      <code>shift/</code>, <code>scint/</code>, <code>breakdown/</code>). Assumptions behind every number: the funnel cuts of the stand analysis; DREAM tracks at least 2 mm inside the live area with the trimmed alignment,
      vetoed events out; the measured 3.0 mm pillar lattice; a non-uniform drift gap; pedestal of each channel measured with the test pulser on 29 Nov (±1.5 ADC); k = {num(cal[K0]["k"], 3)}.</p>
      <p class="muted small">Related notes: <a href="{STAND_NOTE}">the VMM cosmic stand, step by step</a> (classes and funnel), <a href="{BENCH_NOTE}">chasing det2's lost muons</a> (bench efficiency),
      <a href="{DEFORM_NOTE}">how det2 is bent</a> (drift gap and gain map).</p>
"""))
    return ''.join(S), D


def page(R, R5, E):
    content, D = body(R, R5, E)
    b = D['b']
    desc = (f'The same chamber on the VMM cosmic stand and on the DREAM cosmic bench: {pc(D["tot"])} % of the stand muons leave no hit in det2. '
            f'The bench data split this into {pc(b[0])} points of the chamber itself, {pc(b[1])} of the VMM threshold cutting the low tail of its signal spectrum, '
            f'{pc(b[2])} on a few bad pads, {pc(D["minor"])} of timing and dead time, and {pc(b[7])} not attributed.')
    tags = ', '.join(TAGS.split(',')[:8])
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<!-- ===== hub metadata (read by scripts/build_hub.py) ===================== -->
<title>{esc(TITLE)}</title>
<meta name="description" content="{esc(desc)}">
<meta name="category" content="Analysis">
<meta name="keywords" content="{esc(TAGS)}">
<meta name="date" content="{DATE}">
<meta name="updated" content="{DATE}">
<meta name="visibility" content="unlisted">
<!-- ======================================================================= -->
<!-- generated by P2_basket_analysis/cosmic_vmm_analysis/note/det2_vmm_audit_page.py : do not edit by hand -->
<link rel="stylesheet" href="../../assets/site.css">
<style>{css()}</style>
</head>
<body>
<header class="site-header"><div class="wrap">
  <a class="brand" href="../../">Alexandra Kallitsopoulou</a>
  <nav class="nav"><a href="../../">Home</a><a href="../../notes/">Notes</a></nav>
</div></header>

<main class="wrap">
  <article>
    <header class="note-header">
      <h1>{esc(TITLE)}</h1>
      <p class="muted">{esc(desc)}</p>
      <div class="meta-row">
        <span class="pill">Analysis</span>
        <time datetime="{DATE}">{DATE}</time>
        <span class="faint">{esc(tags)}</span>
      </div>
    </header>

    <div class="note-body">
{content}
    </div>
  </article>
</main>

<footer class="site-footer"><div class="wrap">
  <span>Alexandra Kallitsopoulou</span>
  <span><a href="../../notes/">← all notes</a></span>
</div></footer>

<div id="tip" hidden></div>
<script>{JS}</script>
</body>
</html>
"""


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__.split('\n\n')[1])
    R, R5, E = load(sys.argv[1])
    out = page(R, R5, E)
    with open(sys.argv[2], 'w', encoding='utf-8') as f:
        f.write(out)
    print(f'wrote {sys.argv[2]} ({len(out) / 1024:.0f} kB, {out.count("<svg")} inline SVGs)')


if __name__ == '__main__':
    main()
