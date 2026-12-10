#!/usr/bin/env python3
"""Per-chamber read-out defects and crosstalk for the chamber overview deck (Dec 2026).

Left: pad map coloured by the std_census class of the chamber's long run (data-driven, no hand list), with the
attribution of std_bench_channels (_bench_dream, 10 Dec): x = bench channel (bad on >= 2 chambers through the same
FEU channel), ring = chamber (the same pad bad through two FEU channels), no mark = open (seen on one chamber only).
Right: electronics crosstalk from stage 26 (26_crosstalk/xtalk_rows.csv): neighbour value at the source-peak sample
divided by the source peak, median and IQR per electronics offset (same FEU; pads > 30 mm from the track, so no
real charge), and the far control channels (+-17..19, same chip).
Out: xtalk_<det>.png, xtalk_numbers.txt.   Usage: python make_figs_crosstalk.py FIGDIR
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import p2_qa_config as qa  # noqa: E402

OUT = sys.argv[1].rstrip('/') if len(sys.argv) > 1 else '.'
KEYS = {'det1': 'det1_long5', 'det2': 'det2_long_repos', 'det3': 'det3_initial1', 'det4': 'det4_long3',
        'det5': 'det5_long1'}
plt.rcParams.update({'font.size': 14, 'font.family': 'DejaVu Sans', 'axes.spines.top': False,
                     'axes.spines.right': False})
GRID = '#e6e6e6'
GROUP = {'ok': 'ok', 'ok_no_tracks': 'ok', 'pillar': 'big pillar (design)', 'weak': 'weak',
         'dead_noisy': 'dead', 'dead_low_rate': 'dead', 'silent': 'dead', 'shorted': 'shorted', 'hot': 'hot / noisy'}
COLG = {'ok': '#cfe3cf', 'dead connector': '#8c8c8c', 'big pillar (design)': '#7fb3d5', 'weak': '#e8b33d', 'dead': '#3a3a3a',
        'shorted': '#7b3fa0', 'hot / noisy': '#e5541a'}
NUM = []


def xtalk(cfg):
    f = cfg.out_dir('26_crosstalk') + '/xtalk_rows.csv'
    if not os.path.isfile(f):
        return None
    t = pd.read_csv(f)
    t = t[t.a_src > 0]
    t['k'] = t.at_src_peak
    rows = []
    for (kind, off), g in t.groupby(['kind', 'off']):
        rows.append(dict(kind=kind, off=off, k=100 * g.k.median(), lo=100 * g.k.quantile(.25), hi=100 * g.k.quantile(.75),
                         above5=100 * g.above5.mean(), n=len(g)))
    return pd.DataFrame(rows), int((t.kind == 'nb').sum()), t.src.nunique()


for d, key in KEYS.items():
    cfg = qa.get_config(key)
    cd = cfg.out_dir('std_census')
    P = pd.read_csv(cd + '/pads.csv')
    A = json.load(open(cd + '/attribution.json'))
    attr = {(c['feu'], c['channel']): c['attribution'] for c in A['channels']}
    for s in A.get('shorted', []):
        for m in s['members'].split():
            f_, c_ = map(int, m.split(':'))
            attr[(f_, c_)] = s['verdict']   # the group verdict wins over the single-channel one
    P['grp'] = P['class'].map(GROUP)
    DP = json.load(open(cd + '/defects_proposed.json'))
    dconn = DP.get('dead_connectors', [])
    P.loc[P.connector_N.isin(dconn) & (P.grp == 'dead'), 'grp'] = 'dead connector'
    P['attr'] = [attr.get((int(f), int(c))) if f == f and c == c else None for f, c in zip(P.feu, P.channel)]
    W = P[P['class'] != 'unwired']
    X = xtalk(cfg)

    fig, ax = plt.subplots(1, 2, figsize=(15.5, 6.2), gridspec_kw=dict(width_ratios=[1.15, 1]))
    a = ax[0]
    a.scatter(P.loc[P['class'] == 'unwired', 'pad_cx'], P.loc[P['class'] == 'unwired', 'pad_cy'], s=20, marker='s',
              c='#f2f2f2', lw=0)
    for gname, col in COLG.items():
        g = W[W.grp == gname]
        if len(g):
            a.scatter(g.pad_cx, g.pad_cy, s=20 if gname == 'ok' else 30, marker='s', c=col, lw=0,
                      label=f'{gname} ({len(g)})', zorder=2 if gname == 'ok' else 3)
    for at, mk, kw in (('bench', 'x', dict(c='#000000', lw=1.4)), ('chamber', 'o', dict(facecolors='none', edgecolors='#e50019', lw=1.8))):
        g = W[W.attr == at]
        if len(g):
            a.scatter(g.pad_cx, g.pad_cy, s=60, marker=mk, zorder=4, **kw)
    h, lab = a.get_legend_handles_labels()
    h += [Line2D([], [], marker='x', ls='', color='#000000', ms=8, mew=1.4),
          Line2D([], [], marker='o', ls='', mfc='none', mec='#e50019', ms=8, mew=1.8)]
    lab += [f'bench channel ({int((W.attr == "bench").sum())})', f'chamber ({int((W.attr.isin(["chamber", "bench+chamber"])).sum())})']
    a.legend(h, lab, frameon=False, fontsize=11, loc='upper left', bbox_to_anchor=(1.0, 1.0))
    a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
    for s_ in a.spines.values():
        s_.set_visible(False)
    a.set_title(f'{d} {key}: pad classes (std_census)', fontsize=14)

    a = ax[1]
    if X is not None:
        x, nsrc_rows, nsrc = X
        nb = x[x.kind == 'nb'].sort_values('off'); ct = x[x.kind == 'ctrl']
        a.bar(nb.off, nb.k, 0.7, color='#257de0', zorder=2, label='electronics neighbour (same FEU)')
        a.errorbar(nb.off, nb.k, [nb.k - nb.lo, nb.hi - nb.k], fmt='none', color='#222222', capsize=4, zorder=3)
        cm, clo, chi = ct.k.median(), ct.lo.median(), ct.hi.median()
        a.axhspan(clo, chi, color='#e3e3e3', zorder=0, label=f'far control +-17..19: {cm:+.2f} %')
        a.axhline(0, color='#5c5c5c', lw=1)
        a.set(xticks=[-3, -2, -1, 1, 2, 3], xticklabels=['-3', '-2', '-1', '+1', '+2', '+3'], ylim=(-0.8, 1.8),
              xlabel='electronics channel offset from the source', ylabel='neighbour / source peak [%]',
              title='Crosstalk (stage 26: median, IQR)')
        a.legend(frameon=False, fontsize=11, loc='upper right')
        k12 = nb[nb.off.abs().isin([1, 2])].k.mean(); k3 = nb[nb.off.abs() == 3].k.mean()
        f5 = nb[nb.off.abs() == 1].above5.mean()
        a.text(0.03, 0.04, f'+-1, +-2: {k12:.2f} %   +-3: {k3:.2f} %\n{f5:.0f} % of +-1 neighbours > 5 sigma noise',
               transform=a.transAxes, fontsize=12)
        xt = f'xtalk +-1,2 {k12:.2f} %, +-3 {k3:.2f} %, ctrl {cm:+.2f} %, +-1 above 5 sigma {f5:.0f} %, sources {nsrc}'
    else:
        a.text(0.5, 0.5, 'no stage-26 output', ha='center', transform=a.transAxes)
        xt = 'xtalk: not measured'
    a.grid(color=GRID, axis='y'); a.set_axisbelow(True)
    fig.tight_layout(); fig.savefig(f'{OUT}/xtalk_{d}.png', dpi=150); plt.close(fig)

    cnt = W.grp.value_counts().to_dict()
    att = W[W.grp.isin(['dead', 'dead connector', 'shorted', 'hot / noisy', 'weak'])].groupby(['grp', 'attr'], dropna=False).size().to_dict()
    sh = '; '.join(f"{s['members']} ({s['verdict']})" for s in A.get('shorted', []))
    NUM.append(f'{d} {key}: dead connectors {dconn}, wired pads {len(W)}, classes {cnt}; attribution {att}; shorted groups {len(A.get("shorted", []))}: {sh}; '
               f'halves {[(h["wired"], h["attribution"]) for h in A.get("halves", [])]}; {xt}')

with open(f'{OUT}/xtalk_numbers.txt', 'w') as fh:
    fh.write('\n'.join(NUM) + '\n')
print('\n'.join(NUM))
