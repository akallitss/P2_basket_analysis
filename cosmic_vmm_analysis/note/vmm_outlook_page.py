#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""CERN page "P2 with the VMM: what efficiency to expect, and what would raise it" (29 Nov 2026), self-contained HTML.

Usage: vmm_outlook_page.py RESULTS_DIR OUT_HTML

RESULTS_DIR = output of cosmic_bench_analysis/60_vmm_design_study.py (results.json). Charts are inline SVG built with
the helpers of det2_vmm_audit_page.py (same look as the 29 Nov page). Standard library only. Public note (cern-site/notes/).
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import det2_vmm_audit_page as ap  # noqa: E402

esc, num, Fr, key, legend, chart, table = ap.esc, ap.num, ap.Fr, ap.key, ap.legend, ap.chart, ap.table
MINUS = ap.MINUS
TITLE = 'P2 with the VMM: what efficiency to expect, and what would raise it'
DATE = '2026-11-29'
TAGS = 'P2,VMM,efficiency,design,pillars,drift gap,gain,micromegas,analysis'
UNL = 'unlisted/'
P2_CSV = os.path.join(os.path.dirname(os.path.dirname(HERE)), 'p2_kinematics', 'reference', 'incidence_events_B85_baseline.csv')
NEWD = '0.5 hex 4.11, 6 mm'
LINK_AUDIT = UNL + '2026-11-29-det2-with-vmm-and-with-dream-where-the-missed-muons-go.html'
LINK_BENT = '2026-11-27-how-det2-is-bent-reading-a-detectors-shape-from-its-pulses.html'
LINK_BENCH = '2026-11-26-chasing-det2s-lost-muons-a-cosmic-bench-efficiency-investigation.html'

# VMM-side terms of the 29 Nov stand budget (fractions)
T_PADS, T_PADS_FIXED, T_DEAD, T_CHAIN, T_WIN, T_WIN_FIXED, T_UNATTR = 0.011, 0.002, 0.0012, 0.0011, 0.005, 0.002, 0.016   # measured pedestal (29 Nov)
EXTRA_TODAY = T_PADS + T_DEAD + T_CHAIN + T_WIN + T_UNATTR
EXTRA_FIXED = T_PADS_FIXED + T_DEAD + T_CHAIN + T_WIN_FIXED + T_UNATTR
K_P2 = 0.168                 # s68 / drift time at the P2 median of 13 deg (stage 52)
V_D = 4.0 / 120.0            # mm/ns at 750 V/cm


def eff(ch, extra=EXTRA_FIXED):
    return 100.0 * (1.0 - ch - extra)


def sig_p2(gap):
    return K_P2 * gap / V_D


def pm(lo, hi, d=1):
    a, b = sorted((lo, hi))
    return num(a, d) if num(a, d) == num(b, d) else f'{num(a, d)}–{num(b, d)}'


# ---------------------------------------------------------------- data access
class Res:
    def __init__(self, path):
        self.R = json.load(open(path))
        self.vars = [v for v in ('part', 'tail') if f'design_{v}' in self.R]
        self.P = self.R['design_' + self.vars[0]]

    def rows(self, sect, var=None):
        return self.R['design_' + (var or self.vars[0])][sect]

    def pick(self, sect, col='p2', var=None, **f):
        for r in self.rows(sect, var):
            if all((abs(r[k] - v) < 1e-6 if isinstance(v, float) else r[k] == v) for k, v in f.items()):
                return r[col]
        return float('nan')

    def span(self, sect, col='p2', rules=None, **f):
        vals = []
        for v in self.vars:
            for rule in (rules or [None]):
                ff = dict(f)
                if rule:
                    ff['rule'] = rule
                x = self.pick(sect, col, v, **ff)
                if x == x:
                    vals.append(x)
        return min(vals), max(vals)


# ---------------------------------------------------------------- charts
def budget_svg(R):
    b = {r['label']: 100 * r['value'] for r in R['vmm_side']['budget']}
    bb = [100 * r['value'] for r in R['vmm_side']['budget']]
    parts = [('the chamber itself (DREAM sees nothing either)', bb[0], 'cham'),
             ('the VMM threshold cutting the chamber’s low tail', bb[1], 'thr'),
             ('six bad VMM channels + chamber pads', bb[2], 'pads'),
             ('dead time, read-out chain, time window', bb[3] + bb[4] + bb[5] + bb[6], 'minor'),
             ('not attributed', bb[7], 'na')]
    tot = sum(v for _, v, _ in parts)
    W, H, x0, x1, yb, hb = 640, 150, 10, 630, 52, 30
    sc = (x1 - x0) / tot
    o = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="Where det2 loses its 13.8 % on the VMM stand: ' +
         ', '.join(f'{n} {num(v, 1)}' for n, v, _ in parts) + '">',
         '<defs><pattern id="hatch2" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'
         '<rect width="6" height="6" class="f-plot"/><line x1="0" y1="0" x2="0" y2="6" class="s-na" stroke-width="3"/></pattern></defs>',
         f'<text class="ttl" x="{x0}" y="18">det2 on the VMM stand today: 13.8 of 100 muons leave no hit</text>']
    x = x0
    cen = []
    for n, v, c in parts:
        w = v * sc
        cen.append((x + w / 2, w))
        fill = 'fill="url(#hatch2)" class="s-na" stroke-width="1"' if c == 'na' else f'class="f-{c}"'
        o.append(f'<rect {fill} x="{x + 1:.1f}" y="{yb}" width="{max(w - 2, 1):.1f}" height="{hb}" rx="3"><title>{esc(n)}: {num(v, 2)} points</title></rect>')
        x += w
    lab = [f'chamber {num(parts[0][1])}', f'VMM threshold × chamber tail {num(parts[1][1])}', f'pads {num(parts[2][1])}']
    for i in range(3):
        cx, w = cen[i]
        o.append(f'<text class="lab" x="{cx:.1f}" y="{yb - 9}" text-anchor="middle">{esc(lab[i])}</text>')
    o.append(f'<text class="lab" x="{x1}" y="{yb + hb + 22}" text-anchor="end">small VMM terms {num(parts[3][1])} · not attributed {num(parts[4][1])} (open)</text>')
    o.append(f'<text class="m" x="{x0}" y="{yb + hb + 44}">Threshold at 0.14 of the median signal (pedestals measured 29 Nov): pillar soft edge + low charge tail.</text>')
    return ''.join(o) + '</svg>'


def _steps(Rs, sect):
    out = []
    for r in Rs.rows(sect):
        if r['rule'] != 'const':
            continue
        st = r['step']
        vs, vp = [], []
        for v in Rs.vars:
            for rr in Rs.rows(sect, v):
                if rr['step'] == st:
                    vs.append(100 - 100 * rr['total'])
                    vp.append(100 - 100 * rr['total_p2'])
        out.append(dict(step=st, s=100 - 100 * r['total'], p=100 - 100 * r['total_p2'], s_lo=min(vs), s_hi=max(vs),
                        p_lo=min(vp), p_hi=max(vp), sig=sig_p2(r['gap'])))
    return out


def roadmap_svg(Rs):
    steps = _steps(Rs, 'roadmap')
    blocked = _steps(Rs, 'roadmap_blocked')
    steps[0]['s'] = steps[0]['s_lo'] = steps[0]['s_hi'] = 86.2      # measured
    short = ['det2 today (measured)', 'fix the 6 bad VMM channels, wider time window', 'new board: 0.5 mm pillars, 4.11 mm hex (V3B c9-10)',
             'drift gap 4.4 → 6 mm (same field)']
    short_b = ['… + mesh +10 V', '… + VMM thresholds 25 % lower']
    W, rowh, top, lab_w, col_w = 820, 44, 40, 300, 190
    gap_b = 34
    H = top + rowh * (len(steps) + len(blocked)) + gap_b + 40
    xa, xb = 84.0, 98.0
    X = lambda v: lab_w + (v - xa) / (xb - xa) * (W - lab_w - col_w - 10)
    y_end = top + rowh * len(steps) + gap_b + rowh * len(blocked)
    o = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="Roadmap of the possible steps: ' +
         '; '.join(f'{s}: stand {num(d["s"])} %, P2 {num(d["p"])} %' for s, d in zip(short, steps)) + '">',
         '<defs><pattern id="hb" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'
         '<rect width="6" height="6" class="f-plot"/><line x1="0" y1="0" x2="0" y2="6" class="s-na" stroke-width="3"/></pattern></defs>',
         f'<text class="ttl" x="10" y="18">Possible steps, cumulative — bar: cosmic-stand angles · diamond: P2 signal electrons (median 13°)</text>',
         f'<text class="m" x="{W - col_w + 4}" y="{top - 10}">stand · P2 · σt</text>']
    for t in range(84, 99, 2):
        o.append(f'<line class="s-grid" x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{top - 6}" y2="{y_end}"/>'
                 f'<text x="{X(t):.1f}" y="{y_end + 16}" text-anchor="middle">{t}</text>')
    o.append(f'<text class="lab" x="{X(91):.1f}" y="{H - 4}" text-anchor="middle">efficiency with the VMM [%] (1 − silent share, stand definition)</text>')

    def row(y, lab, d, cls, hatch=False, show_p=True):
        o.append(f'<text class="lab" x="{lab_w - 10}" y="{y + 19}" text-anchor="end">{esc(lab)}</text>')
        fill = 'fill="url(#hb)" class="s-na" stroke-width="1"' if hatch else f'class="f-{cls}"'
        o.append(f'<rect {fill} x="{X(xa):.1f}" y="{y + 6}" width="{X(d["s"]) - X(xa):.1f}" height="20" rx="4">'
                 f'<title>{esc(lab)}\ncosmic-stand angle mix: {num(d["s"])} % (model range {pm(d["s_lo"], d["s_hi"])})\n'
                 f'P2 signal electrons: {num(d["p"])} % ({pm(d["p_lo"], d["p_hi"])})\ntime spread at P2 angles: {num(d["sig"], 0)} ns</title></rect>')
        if d['s_hi'] - d['s_lo'] > 0.1:
            o.append(f'<line class="s-fg" stroke-width="1.5" x1="{X(d["s_lo"]):.1f}" x2="{X(d["s_hi"]):.1f}" y1="{y + 16}" y2="{y + 16}" opacity=".55"/>')
        px = X(d['p'])
        o.append(f'<polygon class="f-fg" points="{px:.1f},{y + 8} {px + 6:.1f},{y + 16} {px:.1f},{y + 24} {px - 6:.1f},{y + 16}" style="stroke:var(--plot)" stroke-width="1.5"/>')
        o.append(f'<text class="lab" x="{W - col_w + 4}" y="{y + 20}"><tspan class="b">{num(d["s"])} %</tspan> · {num(d["p"])} %'
                 f'<tspan class="m"> · {num(d["sig"], 0)} ns</tspan></text>')

    for i, (lab, d) in enumerate(zip(short, steps)):
        row(top + i * rowh, lab, d, 'vmm' if i == 0 else 'dream')
    yb = top + rowh * len(steps) + gap_b
    o.append(f'<text class="m" x="10" y="{yb - 10}">Not possible, shown for reference only (on top of the last step): 430 V is the mesh limit; the VMM thresholds are at the noise baseline</text>')
    for i, (lab, d) in enumerate(zip(short_b, blocked)):
        row(yb + i * rowh, lab, d, 'na', hatch=True)
    return ''.join(o) + '</svg>'


CLS = {'det2': 'vmm', '0.5 hex 4.11': 'dream', '0.5 hex 3.47': 'thr', 'CERN 0.5 sq 2.0': 'cham', 'none': 'na'}
LAB = {'det2': 'today’s pillars: 0.8 mm on 3 mm', '0.5 hex 4.11': '0.5 mm, 4.11 mm hex (V3B c9-10)', '0.5 hex 3.47': '0.5 mm, 3.47 mm hex (V3B c3-4)',
       'CERN 0.5 sq 2.0': '0.5 mm, 2 mm square (CERN, V3B c1-2)', 'none': 'no small pillars (limit)'}


def gap_svg(Rs, col='p2'):
    f = Fr((3, 8), (80, 97), w=640, h=380, title=None, xl='drift gap [mm] (field kept at the det2 operating point)',
           yl='efficiency with the VMM [%]', xt=[3, 4, 5, 6, 7, 8], yt=[80, 85, 90, 95], m=dict(r=130, b=64),
           aria='Efficiency against drift gap for four small-pillar layouts at P2 angles')
    for gp in [4, 5, 6, 7, 8]:
        f.add(f'<text x="{f.X(gp):.1f}" y="{f.h - f.m["b"] + 31}" text-anchor="middle" class="m">σt {num(sig_p2(gp), 0)} ns</text>')
    f.vline(4.35, 'muted', '3 3')
    f.text(4.35, 81.0, 'det2 now', 'm', 'start', dx=4)
    for lab, cls in CLS.items():
        pts = []
        band_lo, band_hi = [], []
        for r in Rs.rows('gap_scan'):
            if r['pillars'] == lab:
                lo, hi = Rs.span('gap_scan', col, pillars=lab, gap=r['gap'])
                pts.append((r['gap'], eff(r[col])))
                band_lo.append((r['gap'], eff(hi)))
                band_hi.append((r['gap'], eff(lo)))
        pts.sort()
        band_lo.sort()
        band_hi.sort()
        f.area(band_hi, band_lo, cls, opacity=0.18, sep=False)
        f.path(pts, cls, width=2.2, dash='5 4' if lab == 'none' else None)
        for g_, e_ in pts:
            f.mark(g_, e_, cls, r=3.2, tip=f'{LAB[lab]}, gap {num(g_)} mm\nefficiency {num(e_)} % at P2 angles\n'
                   f'time spread {num(sig_p2(g_), 0)} ns')
        if lab == 'det2':
            f.text(5.0, eff(Rs.pick('gap_scan', col, pillars='det2', gap=5.0)), 'today’s pillars', 'lab', dx=8, dy=14, halo=True)
    leg = legend(*[key(c, dash='5 4' if l == 'none' else None, label=LAB[l]) for l, c in CLS.items()],
                 '<span class="m">shaded: model variants</span>')
    return f.done(), leg


PATS = [('square', 2.0, '□ 2.0', 'held', 'CERN · c1-2'), ('hex', 3.0, '3.0', None, 'det2 lattice'), ('hex', 3.47, '3.47', 'held', 'c3-4'),
        ('hex', 4.11, '4.11', 'held', 'c9-10'), ('hex', 4.5, '4.5', None, 'not tested'), ('hex', 4.91, '4.91', 'detached', 'c7-8'),
        ('hex', 5.93, '5.93', 'detached', 'c5-6')]


def heat_svg(Rs, gap, col='p2'):
    diams = [0.5, 0.6, 0.8]
    cw, chh, l, t = 84, 50, 78, 70
    W, H = l + cw * len(PATS) + 10, t + chh * len(diams) + 40
    o = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="Efficiency for small-pillar diameter and pattern at {num(gap)} mm drift gap">',
         '<defs><pattern id="hx" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'
         '<line x1="0" y1="0" x2="0" y2="6" style="stroke:var(--plot)" stroke-width="2.2" opacity=".55"/></pattern></defs>',
         f'<text class="ttl" x="8" y="18">drift gap {num(gap)} mm (σt ≈ {num(sig_p2(gap), 0)} ns at P2 angles)</text>']
    for j, (lat, p, lab, st, note) in enumerate(PATS):
        x = l + cw * j + cw / 2
        o.append(f'<text class="lab b" x="{x:.1f}" y="{t - 30}" text-anchor="middle">{lab} mm</text>')
        mark = {'held': '✓ ', 'detached': '✗ '}.get(st, '')
        o.append(f'<text class="m" x="{x:.1f}" y="{t - 14}" text-anchor="middle" style="font-size:11px">{mark}{note}</text>')
    o.append(f'<text class="m" x="{l + cw * len(PATS) / 2:.1f}" y="{H - 8}" text-anchor="middle">pitch [mm] (hexagonal unless □ = square) · '
             '✓ / ✗ = mesh held / detached on the V3B_final test board</text>')
    for i, d in enumerate(diams):
        o.append(f'<text class="lab" x="{l - 10}" y="{t + chh * i + chh / 2 + 4:.1f}" text-anchor="end">Ø {num(d)} mm</text>')
        for j, (lat, p, lab, st, note) in enumerate(PATS):
            e = eff(Rs.pick('pillar_grid', col, gap=gap, rule='const', diam=d, pitch=p, lattice=lat))
            lo, hi = Rs.span('pillar_grid', col, rules=['const', 'prop'], gap=gap, diam=d, pitch=p, lattice=lat)
            elo, ehi = eff(hi), eff(lo)
            q = int(round(min(7, max(0, (97 - e) / (97 - 84) * 7))))
            txt = 'on-thr' if q < 4 else 'on-cham'
            area = Rs.pick('pillar_grid', 'area', gap=gap, rule='const', diam=d, pitch=p, lattice=lat) * 100
            x, y = l + cw * j, t + chh * i
            tag = 'det2' if (abs(d - 0.8) < 1e-6 and abs(p - 3.0) < 1e-6) else ''
            o.append(f'<rect class="q{q}" x="{x + 1}" y="{y + 1}" width="{cw - 2}" height="{chh - 2}" rx="4" style="stroke:var(--plot)" stroke-width="2">'
                     f'<title>Ø {num(d)} mm drawn ({num(d + 0.05, 2)} after lamination), {"square" if lat == "square" else "hexagonal"} {num(p, 2)} mm, gap {num(gap)} mm\n'
                     f'efficiency at P2 angles: {num(e)} % (dead ring of fixed width)\nwith the dead radius ∝ D: {num(max(elo, ehi))} %\n'
                     f'pillar area {num(area, 1)} %' + (f'\ntest board: {st} ({note})' if st else '') + '</title></rect>')
            if st == 'detached':
                o.append(f'<rect fill="url(#hx)" x="{x + 1}" y="{y + 1}" width="{cw - 2}" height="{chh - 2}" rx="4" pointer-events="none"/>')
            o.append(f'<text class="{txt} b" x="{x + cw / 2:.1f}" y="{y + chh / 2 + (0 if tag else 5):.1f}" text-anchor="middle" style="font-size:14px" pointer-events="none">{num(e)}</text>')
            if tag:
                o.append(f'<text class="{txt}" x="{x + cw / 2:.1f}" y="{y + chh / 2 + 15:.1f}" text-anchor="middle" style="font-size:10.5px" pointer-events="none">{tag}</text>')
    return ''.join(o) + '</svg>'


def angle_svg():
    """weighted P2 incidence-angle distribution (p2_kinematics reference sample)."""
    import csv
    if not os.path.exists(P2_CSV):
        return None, None
    al, w = [], []
    for r in csv.DictReader(open(P2_CSV)):
        al.append(float(r['alpha_deg']))
        w.append(float(r['weight']))
    bins = [i * 1.0 for i in range(0, 31)]
    h = [0.0] * 30
    for a, ww in zip(al, w):
        k = int(a)
        if 0 <= k < 30:
            h[k] += ww
    tot = sum(h)
    h = [100 * v / tot for v in h]
    order = sorted(range(len(al)), key=lambda i: al[i])
    c, qs, acc = sum(w), {}, 0.0
    for i in order:
        acc += w[i]
        for q in (0.05, 0.5, 0.95):
            if q not in qs and acc >= q * c:
                qs[q] = al[i]
    f = Fr((0, 30), (0, max(h) * 1.15), w=460, h=230, xl='angle to the wheel normal [deg]', yl='share [%]', xt=[0, 5, 10, 15, 20, 25, 30],
           ny=4, m=dict(r=14), aria='P2 signal-electron incidence angle on the wheels, weighted, median 13 degrees')
    for k, v in enumerate(h):
        if v > 0:
            f.add(f'<rect class="f-dream" x="{f.X(k) + 1:.1f}" y="{f.Y(v):.1f}" width="{f.X(1) - f.X(0) - 2:.1f}" height="{f.Y(0) - f.Y(v):.1f}" rx="2">'
                  f'<title>{k}–{k + 1}°: {num(v, 1)} %</title></rect>')
    f.vline(qs[0.5], 'fg', '4 3')
    f.text(qs[0.5], max(h) * 1.08, f'median {num(qs[0.5], 0)}°', 'lab', 'start', dx=4)
    return f.done(), qs


def mesh_svg(Rs, R):
    f = Fr((-20, 30), (-12, 6), w=560, h=330, xl='mesh voltage change from 430 V [V]', yl='change in efficiency [points]',
           xt=[-20, -10, 0, 10, 20, 30], yt=[-12, -9, -6, -3, 0, 3, 6], m=dict(r=120),
           aria='Change in efficiency against mesh voltage, model and bench data')
    f.hline(0, 'muted', None)
    f.vline(0, 'muted', '3 3')
    sc = R['part_a']['scans']
    al = [r for r in sc if r['ds'] == 'align'][0]
    for r in sc:
        if r['ds'].startswith('mesh_') and r['vm'] >= 410:
            dv = r['vm'] - 430
            dy = -(r['fixed'] - al['fixed'])
            f.ebar(dv, dy, r.get('err', 0.6) * 1.4, 'fg', 1.2)
            f.mark(dv, dy, 'fg', 's', 4, hollow=True, tip=f'bench data, 24 Nov, mesh {r["vm"]} V\nlost at a fixed VMM-like threshold: '
                   f'{num(r["fixed"])} % (430 V: {num(al["fixed"])} %)')
    for lab, cls in [('det2', 'vmm'), ('0.5 hex 4.11, 4.4 mm', 'dream'), ('0.5 hex 4.11, 6 mm', 'thr')]:
        rows = [r for r in Rs.rows('mesh') if r['design'] == lab and r['k'] == 0.041]
        base = [r for r in rows if r['dv'] == 0][0]['p2']
        pts = sorted((r['dv'], -100 * (r['p2'] - base)) for r in rows)
        f.path(pts, cls, 2.2)
        for x_, y_ in pts:
            f.mark(x_, y_, cls, r=3.2, tip=f'model, {lab}\nmesh {x_:+d} V: {num(y_, 1)} points (P2 angles)')
        f.text(pts[-1][0], pts[-1][1], {'det2': 'det2 board', '0.5 hex 4.11, 4.4 mm': '0.5 on 4.11 mm', '0.5 hex 4.11, 6 mm': '+ 6 mm gap'}[lab],
               'lab', dx=6, dy=4, halo=True)
    leg = legend(key('vmm', label='model, today’s board'), key('dream', label='model, 0.5 mm on 4.11 mm, 4.4 mm gap'),
                 key('thr', label='model, same with 6 mm gap'), key('fg', 's', hollow=True, label='bench data (det2, fixed threshold)'))
    return f.done(), leg


def drift_svg(R):
    sc = R['part_a']['scans']
    pts = [(r['vd'], r['fixed'], r.get('err', 0.6)) for r in sc if r['ds'].startswith('drift_') and r['vd'] >= 605]
    f = Fr((600, 960), (5, 14), w=560, h=320, xl='drift electrode voltage at mesh 430 V [V]  (field ≈ (V − 430) / 0.44 cm)',
           yl='lost at the VMM-like threshold [%]', xt=[600, 680, 760, 840, 920], yt=[6, 8, 10, 12, 14], m=dict(r=20),
           aria='Lost muons at a VMM-like fixed threshold against the drift voltage, det2 bench 24 Nov')
    f.vline(730, 'vmm', '4 3')
    f.text(730, 13.6, 'operating point', 'm', 'middle', dy=-4)
    for x_, y_, e_ in pts:
        f.ebar(x_, y_, e_, 'dream', 1.2)
        f.mark(x_, y_, 'dream', r=4, tip=f'drift {x_} V ({num((x_ - 430) / 0.44, 0)} V/cm)\nlost {num(y_)} ± {num(e_)} %')
    # quadratic fit
    n = len(pts)
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    ws = [1 / p[2] ** 2 for p in pts]
    S = [[sum(w * x ** (i + j) for x, w in zip(xs, ws)) for j in range(3)] for i in range(3)]
    b = [sum(w * y * x ** i for x, y, w in zip(xs, ys, ws)) for i in range(3)]
    c = solve3(S, b)
    curve = [(x, c[0] + c[1] * x + c[2] * x * x) for x in range(605, 960, 10)]
    f.path(curve, 'dream', 1.6, dash='5 4', opacity=0.8)
    xmin = -c[1] / (2 * c[2])
    ymin = c[0] + c[1] * xmin + c[2] * xmin ** 2
    y730 = c[0] + c[1] * 730 + c[2] * 730 ** 2
    return f.done(), dict(xmin=xmin, ymin=ymin, y730=y730, n=n)


def solve3(A, b):
    import copy
    M = copy.deepcopy(A)
    v = list(b)
    for i in range(3):
        p = max(range(i, 3), key=lambda r: abs(M[r][i]))
        M[i], M[p] = M[p], M[i]
        v[i], v[p] = v[p], v[i]
        for r in range(i + 1, 3):
            fct = M[r][i] / M[i][i]
            for k in range(i, 3):
                M[r][k] -= fct * M[i][k]
            v[r] -= fct * v[i]
    x = [0, 0, 0]
    for i in (2, 1, 0):
        x[i] = (v[i] - sum(M[i][k] * x[k] for k in range(i + 1, 3))) / M[i][i]
    return x


def thr_svg(Rs):
    f = Fr((0.45, 1.15), (84, 99), w=600, h=340, xl='VMM threshold relative to today’s (same noise rate = 1.0)',
           yl='efficiency with the VMM [%]', xt=[0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1], yt=[84, 87, 90, 93, 96, 99],
           xf=lambda t: f'{t:.1f}', m=dict(r=120), aria='Efficiency against the VMM threshold scale for today’s board and a new design')
    marks = [(0.86, 'Samtec 2 m → 0.5 m'), (0.80, 'noise rate 10 Hz → 1 kHz'), (0.70, '10 kHz'), (0.5, 'noise σ halved')]
    for i, (x_, lab) in enumerate(marks):
        f.vline(x_, 'muted', '3 3')
        f.add(f'<text class="m halo" x="{f.X(x_) + 4:.1f}" y="{f.Y([93.7, 92.8, 93.7, 92.8][i]):.1f}">{esc(lab)}</text>')
    for lab, cls, txt in [('det2', 'vmm', 'today’s board'), ('0.5 hex 4.11, 6 mm', 'dream', 'new board, 6 mm gap')]:
        pts = sorted((r['scale'], eff(r['p2'])) for r in Rs.rows('threshold') if r['design'] == lab)
        f.path(pts, cls, 2.2)
        for x_, y_ in pts:
            f.mark(x_, y_, cls, r=3.3, tip=f'{txt}\nthreshold × {num(x_, 2)}: {num(y_)} % (P2 angles, bad channels fixed)')
        f.text(pts[-1][0], pts[-1][1], txt, 'lab', dx=6, dy=4, halo=True)
    leg = legend(key('vmm', label='today’s board (det2)'), key('dream', label='0.5 mm pillars on 4.11 mm, 6 mm gap'))
    return f.done(), leg


# ---------------------------------------------------------------- body
def body(Rs):
    R = Rs.R
    A = R['part_a']
    P = Rs.P
    vv = Rs.vars

    def road(i, col='total_p2', rules=('const',), sect='roadmap'):
        st = [r for r in Rs.rows(sect) if r['rule'] == 'const'][i]['step']
        vals = [100 - 100 * r[col] for v in vv for r in Rs.rows(sect, v) if r['step'] == st and r['rule'] in rules]
        return min(vals), max(vals)

    r_fix = road(1, 'total')
    r_pil = road(2, 'total', ('const', 'prop'))
    r_gap = road(3, 'total', ('const', 'prop'))
    p_today = road(0, 'total_p2')
    p_fix = road(1, 'total_p2')
    p_pil = road(2, 'total_p2', ('const', 'prop'))
    p_gap = road(3, 'total_p2', ('const', 'prop'))
    b_mesh = road(0, 'total_p2', ('const', 'prop'), 'roadmap_blocked')
    b_thr = road(1, 'total_p2', ('const', 'prop'), 'roadmap_blocked')
    d_mesh = (b_mesh[0] - p_gap[0], b_mesh[1] - p_gap[1])
    d_thr = (b_thr[0] - p_gap[0], b_thr[1] - p_gap[1])
    BB = [100 * r['value'] for r in R['vmm_side']['budget']]
    # floor: no small pillars, 8 mm
    fl = [eff(Rs.pick('gap_scan', 'p2', v, pillars='none', gap=8.0)) for v in vv]
    # gap numbers (det2 pillars)
    g44 = [eff(Rs.pick('gap_scan', 'p2', v, pillars='det2', gap=4.4)) for v in vv]
    g60 = [eff(Rs.pick('gap_scan', 'p2', v, pillars='det2', gap=6.0)) for v in vv]
    g80 = [eff(Rs.pick('gap_scan', 'p2', v, pillars='det2', gap=8.0)) for v in vv]
    n44 = [eff(Rs.pick('gap_scan', 'p2', v, pillars='0.5 hex 4.11', gap=4.4)) for v in vv]
    n60 = [eff(Rs.pick('gap_scan', 'p2', v, pillars='0.5 hex 4.11', gap=6.0)) for v in vv]
    n80 = [eff(Rs.pick('gap_scan', 'p2', v, pillars='0.5 hex 4.11', gap=8.0)) for v in vv]
    gc = A['gap_classes']
    # pillar numbers at 4.4 mm (P2 angles, const rule; ranges incl. prop)
    asvg, aq = angle_svg()
    od = [100 * (Rs.R['design_' + v]['orient']['random'] - Rs.R['design_' + v]['orient']['row']) for v in vv]
    on = [100 * (Rs.R['design_' + v]['orient_v3b']['random'] - Rs.R['design_' + v]['orient_v3b']['row']) for v in vv]
    orient_d, orient_n = (min(od), max(od)), (min(on), max(on))

    def diff(a, b):
        return (a[0] - b[0], a[1] - b[1])

    def pil(d, p, gap=4.4, lat='hex'):
        lo, hi = Rs.span('pillar_grid', 'p2', rules=['const', 'prop'], gap=gap, diam=d, pitch=p, lattice=lat)
        return eff(hi), eff(lo)
    # mesh
    m10 = [100 * (Rs.pick('mesh', 'p2', v, design='det2', dv=0, k=k) - Rs.pick('mesh', 'p2', v, design='det2', dv=10, k=k)) for v in vv for k in (0.033, 0.041)]
    m10n = [100 * (Rs.pick('mesh', 'p2', v, design=NEWD, dv=0, k=0.041) - Rs.pick('mesh', 'p2', v, design=NEWD, dv=10, k=0.041)) for v in vv]
    uni = [100 * (Rs.pick('uniformity', 'p2', v, design='det2', lnG_scale=1.0) - Rs.pick('uniformity', 'p2', v, design='det2', lnG_scale=0.0)) for v in vv]
    unin = [100 * (Rs.pick('uniformity', 'p2', v, design=NEWD, lnG_scale=1.0) - Rs.pick('uniformity', 'p2', v, design=NEWD, lnG_scale=0.0)) for v in vv]
    own = A['own_vs_common']
    # threshold
    def thr_gain(design, s):
        return [100 * (Rs.pick('threshold', 'p2', v, design=design, scale=1.0) - Rs.pick('threshold', 'p2', v, design=design, scale=s)) for v in vv]
    t75 = thr_gain('det2', 0.7) + thr_gain('det2', 0.8)
    t75n = thr_gain(NEWD, 0.7) + thr_gain(NEWD, 0.8)
    t50 = thr_gain('det2', 0.5)
    t50n = thr_gain(NEWD, 0.5)
    ion = [100 * (Rs.pick('ionisation', 'p2', v, design=NEWD, ion=1.0) - Rs.pick('ionisation', 'p2', v, design=NEWD, ion=1.15)) for v in vv]
    iond = [100 * (Rs.pick('ionisation', 'p2', v, design='det2', ion=1.0) - Rs.pick('ionisation', 'p2', v, design='det2', ion=1.15)) for v in vv]
    dsvg, dfit = drift_svg(R)
    xs = {(r['lab'].strip() if isinstance(r.get('lab'), str) else ''): r for r in R['vmm_side']['x_summary'] if r.get('chamber') == 'P2_MID'}

    o = []
    # ---------------- short answer
    o.append(f"""
<div class="status"><b>Status 29 Nov 2026.</b> Built on the det2 audits of 27–29 Nov (VMM stand against DREAM bench, pillar lattice,
deformation). Every number is either measured (marked <i>data</i>) or comes from a charge model fitted to det2's bench data and
checked on det5 (marked <i>model</i>; method and checks in the folded sections). Efficiency = share of tagged muons with a VMM hit
in the chamber (the stand's definition). "P2 angles" = the incidence of the P2 signal electrons on the wheels: weighted
sample of the kinematics study of 29 Nov (collaboration field map P2_calc_V2_07T at B_85, wheels at −2.7 / −3.0 / −3.3 m):
median {num(aq[0.5], 0)}°, 5–95 % {num(aq[0.05], 0)}–{num(aq[0.95], 0)}°, radial. Small pillars: 0.5 mm is the smallest the shop makes,
and on the V3B_final test board the mesh detached on the 4.91 and 5.93 mm patterns: only patterns up to 4.11 mm are
counted as feasible.</div>

<section class="sec" id="answer"><p class="kicker">The short answer</p>
<h2>Today 86 %; ~88 % with read-out fixes; ~94–95 % needs the new board</h2>
<div class="kpis">
  <div class="kpi"><div class="bar" style="background:var(--vmm)"></div><div class="big">86.2<small> %</small></div><div class="lbl">det2 on the VMM stand today (<i>data</i>, 49,482 muons); {pm(*p_today)} % for P2 signal electrons</div></div>
  <div class="kpi"><div class="bar" style="background:var(--dream)"></div><div class="big">{pm(*r_fix)}<small> %</small></div><div class="lbl">same board, six bad VMM channels fixed and a wider time window ({pm(*p_fix)} % for P2 electrons)</div></div>
  <div class="kpi"><div class="bar" style="background:var(--dream)"></div><div class="big">{pm(*p_pil)}<small> %</small></div><div class="lbl">new board: 0.5 mm pillars on the 4.11 mm pattern that held, same gap and voltages (P2 electrons)</div></div>
  <div class="kpi"><div class="bar" style="background:var(--thr)"></div><div class="big">{pm(*p_gap)}<small> %</small></div><div class="lbl">+ 6 mm drift gap (P2 electrons); time spread 22 → {num(sig_p2(6.0), 0)} ns</div></div>
  <div class="kpi"><div class="bar" style="background:var(--na)"></div><div class="big">≈ {num(max(fl), 0)}<small> %</small></div><div class="lbl">ceiling with what we know: 2 % "no signal at all" on the bench + {num(100 * EXTRA_FIXED, 1)} points on the stand side (of which {num(BB[7], 1)} not attributed)</div></div>
</div>
<div class="take"><b>Where we stand.</b> The mesh cannot go above 430 V and the VMM thresholds are already at the noise baseline
(pedestals measured on 29 Nov: threshold at 0.14 of the median muon signal). With those fixed, the only levers left are the
read-out hardware (six bad channels, the time window: about +1.2 points) and the board: the small-pillar pattern and the drift
gap. Together they take a P2 chamber from about {num(p_fix[1], 0)} % to about {num(p_gap[1], 0)} % for the signal electrons. Of the
13.8 points det2 loses on the stand today, {num(BB[0] + BB[1], 0)} are its own pulse-height spectrum (pillars, low charge tail) read at
the VMM threshold, which is why the board, not the VMM, is where the efficiency is.</div>
<ol>
<li><b>Small pillars</b> — the biggest step. Within what can be built (≥ 0.5 mm, mesh held up to a 4.11 mm pitch), the sparsest
pattern that held is the best: 0.5 mm on 4.11 mm gives {pm(*pil(0.5, 4.11))} % against {pm(*pil(0.8, 3.0))} % for today's 0.8 mm on
3 mm and {pm(*pil(0.5, 3.47))} % for 0.5 mm on 3.47 mm (4.4 mm gap, P2 electrons). The dense CERN grid (0.5 mm on 2 mm square) is
{pm(*pil(0.5, 2.0, lat='square'))} %. The patterns that detached would have added only {pm(*diff(pil(0.5, 5.93), pil(0.5, 4.11)))} points.</li>
<li><b>Drift gap</b> — the second step, paid in time: +1 mm costs ~5 ns of spread (σt ≈ 0.17 × drift time). With the 4.11 mm pattern:
{pm(min(n44), max(n44))} % at 4.4 mm, {pm(min(n60), max(n60))} % at 6 mm, {pm(min(n80), max(n80))} % at 8 mm; most of the gain is in by
5–6 mm. On today's pillars the gap would matter much more ({pm(min(g44), max(g44))} → {pm(min(g60), max(g60))} %). det2 shows the trend itself
(<i>data</i>): its own 3.7 / 4.4 / 5.3 / 7.1 mm zones lose {num(gc[0]["vmm"])} / {num(gc[1]["vmm"])} / {num(gc[2]["vmm"])} / {num(gc[3]["vmm"])} % at the VMM threshold.</li>
<li><b>Mesh voltage and planarity</b> — not a lever any more: 430 V is the limit. On the new board +10 V would only have added
{pm(*d_mesh)} points anyway. Planarity still matters at fixed voltage through the thin spots: det2's thin 3.7 mm centre loses
{num(gc[0]["vmm"])} % against {num(gc[1]["vmm"])} % in the nominal zone. A perfectly uniform gain at the same average is worth only
{pm(min(uni), max(uni))} point (<i>data</i>: {num(own["common"] - own["own"])}).</li>
<li><b>VMM side</b> — the thresholds are at the noise baseline (per-channel, fixed noise rate, measured pedestals): nothing more there.
What is left is hardware: the six bad channels on chips 10/11 (+0.9) and a wider time window (+0.3). The gain setting does not help,
the 200 ns peaking time is already the longest. On the new board even a 25 % lower threshold would have added only {pm(*d_thr)} point.
{num(BB[7], 1)} points stay unexplained at P2_MID (det5 there shows +2.6 as well): position, its HV supply, the chips or the day.</li>
<li><b>Other</b> — the drift field is the one operating-point knob left: 830 V instead of 730 V on the drift electrode cuts the loss by
{num(dfit["y730"] - dfit["ymin"], 1)}–1.8 points on the bench (<i>data</i>), not yet tested on the stand. det2 also moved by 2 points between two
days at identical voltages. P2's electrons ionise ~15 % more than cosmic muons (not included): +{pm(min(ion), max(ion))} point on the new board.</li>
</ol>
</section>
""")
    # ---------------- today
    o.append(f"""
<section class="sec" id="today"><p class="kicker">1 · Where we are</p>
<h2>What det2 loses on the VMM stand, and why that says "chamber"</h2>
<div style="max-width:780px">{chart(budget_svg(R))}</div>
<p>The 29 Nov audit put det2's VMM stand data next to its DREAM bench data (same chamber, same voltages). DREAM records pulses
down to 2.5 % of the median signal and loses {num(BB[0])} %; the VMM discriminates at 14 % (pedestals measured on 29 Nov) and loses
{num(BB[0] + BB[1])} % plus a few bad channels, {num(BB[3] + BB[4] + BB[5] + BB[6])} of timing and dead time and {num(BB[7])} not attributed. The
difference is not something the VMM does wrong: it is the low end of det2's own pulse-height spectrum. About half of that low end
is tracks passing within ~1 mm of a small pillar (the pillars sit on a 3 mm lattice, so 40 % of the area is within 1 mm of one),
half is a low charge tail far from the pillars, heavier where the drift gap is thin or the gain low.</p>
<p>So the question "what efficiency will the VMM give" is mostly the question "what does the chamber's spectrum look like below 15 %
of its median". With the mesh at its 430 V limit and the thresholds at the noise baseline, that is set by the pillar layout and the
drift gap — what the board design controls. Details: <a href="{LINK_AUDIT}">the 29 Nov audit page</a> (CERN login), <a href="{LINK_BENT}">How det2 is bent</a>.</p>
</section>

<section class="sec" id="roadmap"><p class="kicker">2 · The roadmap</p>
<h2>Only the possible steps: from 86 % to about 94–95 %</h2>
{chart(roadmap_svg(Rs), 'Each row keeps the steps above it, all at today\'s mesh voltage (430 V) and today\'s VMM thresholds. Bars: the cosmic-stand angle mix (what the stand will measure). Diamonds: '
           'P2 signal electrons (median 13°). Thin line: range over the two model variants and the two pillar-scaling rules. Grey numbers: time spread '
           'at P2 angles (σt ≈ 0.17 × drift time, measured on det2). The first row is measured; the others are the model, read out with '
           'the stand\'s own per-channel thresholds.')}
<p>Where we stand: without a new board, fixing the read-out (six channels, the time window) brings det2 to {pm(*r_fix)} % on the
stand ({pm(*p_fix)} % for P2 electrons), and that is the end of what the electronics and the operating point can give, apart from a drift-field
test (section 7). The new pillar pattern is the big step (+{num(p_pil[0] - p_fix[1], 0)} to +{num(p_pil[1] - p_fix[0], 0)} points), the 6 mm gap adds about
one more and costs 8 ns. The two levers we do not have (mesh voltage, lower thresholds) would add only {pm(*d_mesh)} and {pm(*d_thr)} point on
top of the new board: a good board's spectrum is already clear of the threshold.</p>
<div class="two"><div>{chart(asvg, f'Incidence angle of the P2 signal electrons on the BASKET wheels (elastic e-p, 140–150°, weighted; '
    f'p2_kinematics reference sample, map P2_calc_V2_07T at B_85). Median {num(aq[0.5], 1)}°, 5–95 % {num(aq[0.05], 1)}–{num(aq[0.95], 1)}°. '
    'Almost purely radial: ~17° on the inner occupied radii, 6–10° at the outer edge.')}</div>
<div><p><b>Which angles.</b> The stand measures cosmic muons from 0 to ~25° (a quarter of them below 6°). The P2 signal electrons
come in at {num(aq[0.05], 0)}–{num(aq[0.95], 0)}°, almost never at normal incidence, so their track footprint on the mesh is
gap × tan α ≈ 0.7–1.4 mm: they rarely lose all their charge on one pillar. Every "P2" number on this page simulates tracks with that
weighted distribution, radial at a random orientation to the pillar lattice (taking the radial direction along a lattice row
instead changes the loss by {num(max(abs(x) for x in orient_d + orient_n), 2)} point at most). That is why the P2 numbers are 1–2 points better
than the stand's on today's board and nearly the same on a good one.</p></div></div>
<p>The model has a floor of about 3 % lost even with no small pillars and a thick gap: 2 % of the bench tracks give no signal
at all, far from any pillar and at every angle, and nothing in the physics of a 4 mm argon gap explains that (the chance of a
track with no ionisation cluster is 10⁻⁵). Whether this is the chamber or the bench's reference tracking is the most useful open
question for the ceiling (test list, section 7).</p>
</section>
""")
    # ---------------- drift gap
    gsvg, gleg = gap_svg(Rs)
    tab = [[f'{num(r["gap_true"], 1)} mm', f'{num(r["E"] / 1.11, 0)} V/cm', num(r['dream']), f'{num(r["vmm"])} ({pm(r["vmm_lo"], r["vmm_hi"])})']
           for r in gc]
    o.append(f"""
<section class="sec" id="gap"><p class="kicker">3 · Lever: the drift gap</p>
<h2>+1 mm of gap removes about a third of the lost muons and costs ~5 ns</h2>
<div class="two wide-left">
<div>{chart(gsvg, 'Model, P2 angles (median 13°), VMM thresholds of the stand, bad channels fixed. Grey numbers under the axis: time spread '
            'σt at P2 angles for that gap. The drift field is held at det2\'s operating point (the drift voltage grows with the gap). '
            'Shaded: the two model variants.', gleg)}</div>
<div>
<p>A thicker drift gap does three things: more primary electrons (the signal grows ~in proportion), a longer track footprint
on the mesh (an inclined track spreads over gap × tan θ, so fewer tracks lose all their charge on one pillar), and more diffusion
(same effect). The price is time: the arrival-time spread is 0.16–0.17 of the drift time at every field and angle we measured, so
σt grows ~linearly with the gap.</p>
<p><b>det2 already contains the experiment</b> — its gap varies from 3.3 to 7 mm across the board. Cut at the VMM threshold
(<i>data</i>, bench, 25 Nov, 40,625 tracks):</p>
{table(['drift gap', 'field', 'DREAM lost %', 'VMM-like lost %'], tab,
       foot=f'{sum(r["n"] for r in gc):,} tracks ({", ".join(f"{r[chr(110)]:,}" for r in gc)}). VMM-like = no pad above 0.140 of the chamber median (range 0.131–0.150). The thick zone also runs at a lower field '
            '(480 V/cm), which costs: the pure gap effect is larger than this.')}
<p>With today's pillars the gain keeps coming up to 8 mm. With a sparse pillar layout most of it is already in hand by 5–6 mm,
so a 5.5–6 mm gap (σt ≈ {num(sig_p2(5.5), 0)}–{num(sig_p2(6.0), 0)} ns) is the natural choice if 30 ns is acceptable. det5, the CERN
bulk, has a 6.0–6.75 mm gap by accident (all drawings say 4 mm) and is the chamber to test this on the stand.</p>
</div></div>
</section>
""")
    # ---------------- pillars
    o.append(f"""
<section class="sec" id="pillars"><p class="kicker">4 · Lever: the small pillars</p>
<h2>Within what holds the mesh: the sparsest pattern that held, 0.5 mm on 4.11 mm</h2>
<div class="grid3" style="grid-template-columns:1fr; max-width:900px">
<figure><div class="chart">{heat_svg(Rs, 4.4)}</div></figure>
<figure><div class="chart">{heat_svg(Rs, 6.0)}</div></figure>
</div>
<p class="muted small">Efficiency with the VMM [%] for the P2 signal electrons (median 13°), stand thresholds, bad channels fixed.
Rows: drawn pillar diameter (+0.05 mm after lamination); columns: the V3B_final test patterns (all 0.5 mm there) plus det2's 3.0 mm
lattice and an untested 4.5 mm. Hatched: the mesh detached on the test board. Darker = more muons lost. Printed: the conservative
rule (the dead ring around a pillar keeps its width); hover for the optimistic rule (dead radius ∝ diameter) and the pillar area.</p>
<div class="two">
<div>
<p><b>The constraints.</b> 0.5 mm is the smallest pillar the shop makes. The V3B_final board tested five 0.5 mm patterns, one per
connector pair: the CERN 2 mm square grid (c1-2), and hexagonal 3.47 (c3-4), 5.93 (c5-6), 4.91 (c7-8) and 4.11 mm (c9-10). The mesh
came off on c5-6 and c7-8, so the sparse limit lies between 4.11 and 4.91 mm. All zones but c1-2 had the same closed resist wall
(no venting during lamination), and c3-4 and c9-10 held, so the pitch is the likely cause.</p>
<p><b>What the data say about one pillar.</b> On det2 the fitted model has every electron arriving within
{num(0.4 + P_off(Rs), 2)} mm of a pillar centre lost, and a further ~40 % gain loss over the next 0.25 mm: much more than the
pillar itself (0.4–0.43 mm radius). That is why the VMM threshold sees a "soft edge" out to 1 mm, and why the number of pillars
per cm² matters more than their size.</p>
</div>
<div>
<p><b>What the feasible patterns give</b> (4.4 mm gap / 6 mm gap, P2 angles): 0.5 mm on 4.11 mm {pm(*pil(0.5, 4.11))} /
{pm(*pil(0.5, 4.11, 6.0))} %; on 3.47 mm {pm(*pil(0.5, 3.47))} / {pm(*pil(0.5, 3.47, 6.0))} %; CERN 2 mm square
{pm(*pil(0.5, 2.0, lat='square'))} / {pm(*pil(0.5, 2.0, 6.0, 'square'))} %; today's 0.8 mm on 3 mm {pm(*pil(0.8, 3.0))} /
{pm(*pil(0.8, 3.0, 6.0))} %. Going to 0.6 mm on 4.11 mm, if a larger pillar holds better, costs {pm(*diff(pil(0.5, 4.11), pil(0.6, 4.11)))} points.</p>
<p><b>What the detached patterns would have bought:</b> 5.93 mm {pm(*diff(pil(0.5, 5.93), pil(0.5, 4.11)))} points over 4.11 mm at
4.4 mm gap, {pm(*diff(pil(0.5, 5.93, 6.0), pil(0.5, 4.11, 6.0)))} at 6 mm. An untested 4.5 mm would add {pm(*diff(pil(0.5, 4.5), pil(0.5, 4.11)))}.
So it is not worth pushing the mechanics further; holding 4.11 mm reliably over a full board is what matters. Watch the mesh
flatness between pillars: each µm of extra sag or lift changes the gain by 3–4 % (section 5).</p>
<p><b>Check on another chamber.</b> The model was fitted on det2 only. det5 (CERN bulk, the c1-2 pattern: 0.5 mm on a 2 mm square
grid, 6.4 mm gap) was not used: it loses {num(R["model_part"]["det5"]["data"]["0.14"])} % at the VMM-like threshold on the bench,
the model gives {pm(R["model_part"]["det5"]["prop_6.4"]["0.14"], R["model_part"]["det5"]["const_6.4"]["0.14"])} % (the two pillar rules).</p>
</div></div>
</section>
""")
    # ---------------- gain
    msvg, mleg = mesh_svg(Rs, R)
    o.append(f"""
<section class="sec" id="gain"><p class="kicker">5 · Gain, mesh voltage and planarity</p>
<h2>The mesh stays at 430 V: what matters is the thin spots, not the average gain</h2>
<div class="two wide-left">
<div>{chart(msvg, 'Change in efficiency against the mesh voltage at fixed VMM thresholds (P2 angles for the model). Squares: det2 on the '
            'bench (24 Nov mesh scan, loss at a fixed VMM-like threshold, relative to 430 V). Above 430 V the model assumes the '
            'measured gain slope (×1.5 per 10 V) continues. Above 0 V: not possible (430 V is the limit), shown to size what is lost.', mleg)}</div>
<div>
<p><b>Mesh voltage.</b> The VMM thresholds are fixed in charge (set by the noise), so more gain pushes the whole spectrum away
from them: +10 V is +{pm(min(m10), max(m10))} points on today's board, and the bench data below 430 V follow the same slope (−10 V
costs 3–4 points). On a good board the spectrum is already clear of the threshold: +10 V gives only {pm(min(m10n), max(m10n))}.
430 V is the limit (the 25 Nov long run ended on a mesh trip), so the right half of the chart is out of reach; it shows that on
the new board it would not matter much anyway. The left half is a warning: a board that has to run 10 V lower loses 2–4 points.</p>
<p><b>Gain uniformity.</b> det2's intrinsic gain varies by 0.29 in ln G (±34 %) across the board; about half of it is the
amplification gap (~6 µm rms of 150 µm). If every pad had the median gain, the loss would drop by only {pm(min(uni), max(uni))}
points (<i>data</i>: {num(own["common"] - own["own"])} points when each pad is cut at its own median). Low-gain pads lose more, high-gain
pads less, and the two nearly cancel.</p>
<p><b>Why planarity still matters.</b> At a fixed voltage it works through the extremes, not the average. The thinnest
amplification gap decides where the board sparks, so a flatter board is what keeps 430 V usable (det2's top 1 % of the area runs at
~2.3× the median intrinsic gain). And thin drift-gap spots lose more: det2's 3.7 mm centre loses {num(gc[0]["vmm"])} % against
{num(gc[1]["vmm"])} % in the nominal zone. On the new board both effects shrink below a point.</p>
</div></div>
</section>
""")
    # ---------------- VMM
    tsvg, tleg = thr_svg(Rs)
    cfgx = []
    for lab in ['g3 R2', 'g3 R10', 'g3 R50', 'g4.5 REF', 'g4.5 R10', 'g6 R10', 'g9 R10']:
        r = xs.get(lab)
        if r:
            cfgx.append([lab.replace('g', 'gain ', 1).replace(' REF', ', REF (trimmed)').replace(' R', ', ').replace(', ', ', R', 1) if 'REF' not in lab else 'gain 4.5, REF (trimmed)',
                         num(float(r['x']), 3)])
    o.append(f"""
<section class="sec" id="vmm"><p class="kicker">6 · The VMM side</p>
<h2>The thresholds are at the noise baseline; what is left is hardware</h2>
<div class="two wide-left">
<div>{chart(tsvg, 'For reference only — the thresholds cannot go lower. Model, P2 angles, bad channels fixed. Dashed: what each option would do to the threshold. Samtec: the signal '
            'falls ~10 % per metre of cable (pulser and Fe55 data, Oct 2026). Noise rate: from the stand\'s R2 / R10 / R50 ladder '
            '(threshold −10 % for ×25 in rate), extrapolated with the Gaussian (Rice) rate formula; 1 kHz gives 0.78–0.85, 10 kHz '
            '0.62–0.78.', tleg)}</div>
<div>
<p>The stand runs every channel at its own threshold for a fixed noise rate (10 Hz), with a 200 ns peaking time. Measured on
P2_MID with the pedestals measured on 29 Nov, that threshold sits at 0.14 of the median muon signal (0.13–0.15); the gain setting cannot
help (the noise grows with it; gain 9 is worse). So there is nothing more to take from the thresholds.</p>
<p>The chart shows why this is not a loss on the new board: lowering the threshold matters for today's board (its spectrum has a
fat low end) and hardly at all for a board with sparse pillars and a thicker gap. The remaining VMM items are hardware fixes and
one open question (below).</p>
</div></div>
{table(['VMM item', 'points now', 'what can be done', 'gain'], [
        ['six bad channels (chip 10: 29, 43, 59, 60, 62; 11:48)', '0.9', 'hybrid / adaptation card of H5; they followed the electronics to det5', '+0.9'],
        ['hits outside the 140–310 ns window', '0.5', 'widen the window (accidentals are negligible within a track road)', '≈ +0.3'],
        ['dead time, lost in the read-out chain', '0.2', 'measured with test pulses and logic pulses', '—'],
        ['thresholds', '—', 'at the noise baseline (pedestals measured 29 Nov); no further lowering', '—'],
        ['not attributed (P2_MID)', f'{num(BB[7])}', 'common ~2-point excess at P2_MID also seen with det5: position, iseg HV, chips or day; test by swapping a chamber between positions', '?'],
      ], left=(0, 2), foot='Not useful: the gain setting, a shorter peaking time (the pulse is ~250 ns long: drift + ion tail), neighbour '
                           'triggering (no charge sharing on 12 mm pads: 0.05 sub-threshold neighbours per track).')}
</section>
""")
    # ---------------- other + tests
    o.append(f"""
<section class="sec" id="tests"><p class="kicker">7 · Other avenues, and the tests that would settle them</p>
<h2>What to measure next</h2>
<div class="two">
<div>
<h3>Operating point (no new hardware)</h3>
{chart(dsvg, f'det2 on the bench, 24 Nov drift scan at mesh 430 V: lost at a fixed VMM-like threshold. Dashed: quadratic fit, minimum '
             f'near {num(dfit["xmin"], 0)} V ({num(dfit["y730"] - dfit["ymin"], 1)} points below 730 V). Higher drift field shrinks the dead '
             f'ring around the pillars; above ~850 V the mesh transparency starts to cost gain.')}
<ul>
<li><b>Drift field.</b> 800–850 V on the drift electrode (≈ 850–950 V/cm on det2's nominal 4.4 mm) instead of 730 V. Test: one
REF run on the VMM stand at 430/830 V.</li>
<li><b>The day-to-day state.</b> At identical voltages det2 lost 2 points more on 25 than on 24 Nov (shadow depth, i.e. gas,
water, charging). Hygrometer on the exhaust and a run after a long flush would show whether drier gas is a free 1–2 points.</li>
</ul>
</div>
<div>
<h3>Board design</h3>
<ul>
<li><b>Microscope on a det1–det4 board</b>: the real pillar diameter on the 3 mm lattice (the model assumes the drawn 0.8 mm). It
decides between the two pillar-scaling rules (spread of the pillar map above).</li>
<li><b>The V3B_final board itself on the cosmic bench</b> (once bulked on a working chamber, or a full board with the 4.11 mm
pattern): five patterns on one board, so the shadow per zone measures the dead radius against the pattern directly and picks the
pillar-scaling rule; Fe55 maps per zone measure how flat the mesh is between pillars at 3.47 and 4.11 mm.</li>
<li><b>det5 as the thick-gap reference</b>: it already has a 6–6.75 mm gap (on the dense CERN grid) and its bench spectrum is
reproduced by the model; its stand signal is half det2's (x = 0.35 at 420 V), so it tests the gap only together with its gain.</li>
</ul>
<h3>The ceiling</h3>
<ul>
<li><b>The 2 % "no signal" floor.</b> Look at those bench tracks (M3 track quality, time in run, position, second-particle
activity) and at the stand's equivalent with scintillator-tagged muons. If it is the reference, the ceiling is ~1–2 points higher.</li>
<li><b>The {num(BB[7], 1)} points not attributed at P2_MID</b> (det5 at the same position: +2.6): swap a chamber between P2_MID and
P2_OUT, or move P2_MID to another HV channel, to see whether the excess follows the position, the supply or the chips.</li>
</ul>
</div></div>
<p>Signal electrons: P2's 155 MeV electrons sit on the relativistic plateau and ionise ~15 % more than cosmic muons (~+{pm(min(iond), max(iond))}
points on today's board, +{pm(min(ion), max(ion))} on a good one). The P2 angles are already in every "P2" number above; they are
gentler on the pillars than the near-vertical part of the cosmics. The ionisation gain is in none of the numbers.</p>
</section>
""")
    o.append(details(Rs))
    return '\n'.join(o)


def STAND_PRED_P(Rs):
    tot = Rs.R['vmm_side'].get('total')
    if not tot:
        f = os.path.expanduser('~/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2/vmm_stand_audit_20261129/breakdown/results.json')
        tot = json.load(open(f))['total'] if os.path.exists(f) else None
    return tot['pred'] if tot else float('nan')


def P_off(Rs):
    return Rs.R['model_' + Rs.vars[0]]['params']['r_off']


def details(Rs):
    R = Rs.R
    o = ['<section class="sec" id="details"><p class="kicker">8 · How the numbers were made</p><h2>Method, checks and limits</h2>']
    # model
    pr = {v: R[f'model_{v}']['params'] for v in Rs.vars}
    rows = []
    names = [('r_off', 'dead radius − 0.4 mm (0.8 mm pillars)', 3), ('soft_a', 'gain loss in the soft ring', 2), ('soft_lam', 'soft ring width [mm] (−0.02)', 2),
             ('s_p', 'reference pointing σ [mm]', 2), ('nc', 'primary clusters per mm', 2), ('theta', 'Polya θ', 2), ('s_smear', 'track gain smear (ln)', 2),
             ('f0', 'zero-signal floor', 3), ('f_x', 'pointing-tail / partial-charge fraction', 3), ('chi2_fit', 'χ² of the fit (150 cells)', 0)]
    for k, lab, d in names:
        rows.append([lab] + [num(pr[v][k], d) for v in Rs.vars])
    o.append('<details><summary>The charge model and its fit</summary>')
    o.append('<p>Per simulated track: primary clusters along the path (Poisson, Ar cluster-size table), transverse diffusion of the '
             'wet bench gas (0.042 √cm, Magboltz at 0.6 % water), the measured triangular pillar lattice with a dead disc (every electron '
             'arriving inside is lost) and a soft ring of reduced gain, Polya avalanche per electron, the local gain and drift gap of det2 '
             '(stage 49 maps, gap × 1.11 to true mm), 12 mm pads, and the pulse peak of the drift-time spread convolved with a 130 ns '
             'ion current and a CR-RC³ shaper (180 ns DREAM, 200 ns VMM). Fitted to det2\'s 25 Nov long run (40,381 tracks outside the '
             'big pillars): the lost share at 5 thresholds (2.6 % – 30 % of the median) and the median amplitude in 5 bins of distance '
             'to the nearest pillar × 5 angle bins. Two variants differ in what the low tail far from the pillars is: '
             '"part" = a pillar-independent partial-charge population, "tail" = a non-Gaussian tail of the reference pointing.</p>')
    o.append(table(['parameter'] + [f'variant {v}' for v in Rs.vars], rows))
    o.append('</details>')
    # validation
    for v in Rs.vars[:1]:
        V = R[f'model_{v}']['validation']
        rows = [[f'{num(r["gap_true"], 1)} mm'] + [f'{num(r[f"d{x}"])} / {num(r[f"m{x}"])}' for x in ('0.026', '0.14', '0.25')] +
                [f'{num(r["med_d"], 2)} / {num(r["med_m"], 2)}'] for r in V['gap_classes']]
        rows += [[f'gain {r["cls"]}'] + [f'{num(r[f"d{x}"])} / {num(r[f"m{x}"])}' for x in ('0.026', '0.14', '0.25')] + ['']
                 for r in V['gain_classes']]
        rows += [[f'{r["lo"]}–{r["hi"]}°' if r['hi'] < 90 else f'> {r["lo"]}°'] + [f'{num(r[f"d{x}"])} / {num(r[f"m{x}"])}' for x in ('0.026', '0.14', '0.25')] + ['']
                 for r in V['angle']]
        rows += [['all'] + [next(f'{num(q["data"])} / {num(q["mc"])}' for q in V['loss_vs_x'] if abs(q['x'] - float(x)) < 1e-6) for x in ('0.026', '0.14', '0.25')] + ['']]
        o.append('<details><summary>Checks of the model on det2 (gap zones, gain terciles, angles) and on det5</summary>')
        o.append(f'<p>Lost [%], bench data / model (variant {v}), at the DREAM threshold (0.026), the VMM-like threshold (0.14) and 0.25 of '
                 'the median. The gap zones, gain terciles and the overall curve were not fitted as such (the fit uses pillar distance × angle).</p>')
        o.append(table(['class', 'DREAM rule', 'x = 0.14', 'x = 0.25', 'median / chamber median'], rows))
        d5 = R[f'model_{v}']['det5']
        o.append('<p><b>det5</b> (not used in the fit; CERN bulk, 0.5 mm pillars on 2 mm as drawn, 6.4 mm gap, gain spread 0.22, bench run of 9 Sep): '
                 'lost at 0.11 / 0.14 / 0.25 / 0.35 of the median: data ' + ' / '.join(num(d5['data'][x]) for x in ('0.11', '0.14', '0.25', '0.35')) +
                 '; model, dead radius D/2 + δ: ' + ' / '.join(num(d5['const_6.4'][x]) for x in ('0.11', '0.14', '0.25', '0.35')) +
                 '; dead radius ∝ D: ' + ' / '.join(num(d5['prop_6.4'][x]) for x in ('0.11', '0.14', '0.25', '0.35')) + '.</p>')
        o.append('<p>Known misfit: far from the pillars the model\'s spectrum is a little narrower than the data between 20 and 50 % of the '
                 'median (10 % quantile 0.37 against 0.31). It is absorbed in the stand calibration below and makes the threshold lever '
                 'slightly conservative.</p></details>')
    o.append(f"""<details><summary>From the model to a stand efficiency</summary>
<p>Every det2 stand muon (gain ≤ 6, good channels, {R["stand_t"]["n"]:,} muons) carries its channel's threshold in units of det2's
median signal (median {num(R["stand_t"]["median"], 3)}, 16–84 %: {num(R["stand_t"]["q16"], 3)}–{num(R["stand_t"]["q84"], 3)}). A design is
scored by the share of simulated tracks below those thresholds, per angle class, weighted like the stand muons (all angles, or only
for the stand's angle mix; for "P2 angles" the simulated tracks take their angles from the weighted P2 kinematics sample, radial
at a random orientation to the pillar lattice, against the thresholds of all stand muons). The DREAM "distant" class (0.9 point: a pad above threshold elsewhere in the event) is subtracted and the
big pillars (0.5 point) added. The model gives det2 a little less than the audit's data-driven prediction ({num(100 * STAND_PRED_P(Rs), 2)} %, measured pedestals); that
difference ({num(100 * Rs.P["offset"], 2)} points, variant {Rs.vars[0]}) is added to every design. The stand total adds the VMM terms of the
audit (measured pedestals): today 1.1 (pads) + 0.12 + 0.11 + 0.5 + 1.6; "fixed" = 0.2 + 0.12 + 0.11 + 0.2 + 1.6.</p>
<p>Not modelled: the drift field (all designs at det2's operating field; the drift-scan lever is data only), the field dependence
of the dead radius, changes of the big pillars, the mechanics of the mesh. A thicker gap is assumed to keep the same field
(drift voltage × gap / 4.4 mm) and the same gas.</p></details>
<details><summary>Data, code, assumptions</summary>
<ul>
<li>Bench: det2 long run 25 Nov (430 / 730 V), 24 Nov alignment, drift and mesh scans; DREAM tracks ≥ 2 mm inside the live area,
trimmed alignment, measured 3.0 mm pillar lattice (stage 41), drift gap from stage 49 (dry-gas mm × 1.11), stage-59 tables.</li>
<li>Stand: det2 at P2_MID, 19–22 Nov, runs 268–388 (REF, gain 3 and 6), thresholds from the 29 Nov calibration (pedestal = lever −
4.5 ADC; ± 3.5 ADC is ± 1 point).</li>
<li>Time spread: s68 of the leading-pad time (20 % edge, includes the trigger) = 0.156–0.174 × drift time (stage 52), drift
velocity 4.0 mm / 120 ns at 750 V/cm.</li>
<li>Code: <code>P2_basket_analysis/cosmic_bench_analysis/60_vmm_design_study.py</code> and <code>p2_charge_mc.py</code>; this page:
<code>cosmic_vmm_analysis/note/vmm_outlook_page.py</code>; write-up <code>cosmic_bench_analysis/STUDY_vmm_efficiency_outlook_20261129.md</code>.</li>
</ul></details>
</section>""")
    return '\n'.join(o)


def page(Rs):
    content = body(Rs)
    desc = ('det2 loses 13.8 % of the muons on the VMM stand; most of it is the chamber\'s own pulse-height spectrum read at the VMM '
            'threshold. With the mesh at its limit and the thresholds at the noise baseline: about 88 % with read-out fixes, about 94–95 % '
            'with a new board (0.5 mm pillars on the 4.11 mm pattern that held, 6 mm drift gap).')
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
<!-- ======================================================================= -->
<!-- generated by P2_basket_analysis/cosmic_vmm_analysis/note/vmm_outlook_page.py : do not edit by hand -->
<link rel="stylesheet" href="../assets/site.css">
<style>{ap.css()}
  .kpi .bar {{ height: 4px; border-radius: 2px; margin-bottom: .45rem; }}
  .note-body ol li {{ margin-bottom: .45rem; }}
  .f-na {{ fill: var(--na); }}
  details {{ margin: .6rem 0; }} details summary {{ cursor: pointer; font-weight: 600; }}
</style>
</head>
<body>
<header class="site-header"><div class="wrap">
  <a class="brand" href="../">Alexandra Kallitsopoulou</a>
  <nav class="nav"><a href="../">Home</a><a href="./">Notes</a></nav>
</div></header>

<main class="wrap">
  <article>
    <header class="note-header">
      <h1>{esc(TITLE)}</h1>
      <p class="muted">{esc(desc)}</p>
      <div class="meta-row">
        <span class="pill">Analysis</span>
        <time datetime="{DATE}">{DATE}</time>
        <span class="faint">{esc(', '.join(TAGS.split(',')[:7]))}</span>
      </div>
    </header>

    <div class="note-body">
{content}
    </div>
  </article>
</main>

<footer class="site-footer"><div class="wrap">
  <span>Alexandra Kallitsopoulou</span>
  <span><a href="./">← all notes</a></span>
</div></footer>

<div id="tip" hidden></div>
<script>{ap.JS}</script>
</body>
</html>
"""


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    Rs = Res(os.path.join(sys.argv[1], 'results.json'))
    open(sys.argv[2], 'w').write(page(Rs))
    print('wrote', sys.argv[2])


if __name__ == '__main__':
    main()
