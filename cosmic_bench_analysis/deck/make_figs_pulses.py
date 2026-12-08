#!/usr/bin/env python3
"""Real pulse shapes for the five-chamber deck: drift-gap and gain (amplification-gap) effects.

Pulses: stage-43 tables (p2_deform.load), leading hit pad of each event, near a track (d_trk < 4 mm), not
saturated, 200-3000 ADC. Pads are classed with 49_deform_decomposition/pads.csv (sliding 18 mm):
  gap figure:  gap / chamber median, with |ln G| < 0.2 (same gain);
  gain figure: lowest / highest 20 % of ln G of the chamber's pulses, with |gap / median - 1| < 0.03 (same drift gap).
Time axis = ns after the trigger (sample x 60 + ftst x 10). Mean shapes = each pulse divided by its amplitude,
interpolated on a 10 ns grid and averaged. Out: pulses_gap.png, pulses_gain.png, pulses_numbers.txt
Usage: python make_figs_pulses.py FIGDIR
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import p2_qa_config as qa  # noqa: E402
import p2_deform as pdf  # noqa: E402

OUT = sys.argv[1].rstrip('/') if len(sys.argv) > 1 else '.'
KEYS = {'det1': 'det1_long5', 'det2': 'det2_long_repos', 'det5': 'det5_long1'}
plt.rcParams.update({'font.size': 14, 'font.family': 'DejaVu Sans', 'axes.spines.top': False,
                     'axes.spines.right': False})
GRID = '#e6e6e6'
TG = np.arange(0, 1921, 2.0)
RNG = np.random.default_rng(8)
NUM = []


def leading(k):
    R, WF, cfg = pdf.load(k, with_features=True)
    m = (R.good & R.is_hit & R.near_track & (R.d_trk < 4) & ~R.saturated & R.amp.between(200, 3000)).to_numpy()
    R = R[m].copy(); R['row'] = np.flatnonzero(m)
    R = R.sort_values('amp', ascending=False).drop_duplicates('eventId')
    P = pd.read_csv(cfg.out_dir('49_deform_decomposition') + '/pads.csv')[['channel_id', 'gap', 'lnG']]
    P['grel'] = P.gap / P.gap.median()
    return R.merge(P, on='channel_id', how='inner'), WF


def shape(WF, rows, ftst):
    rows = np.asarray(rows)[:5000]; ftst = np.asarray(ftst)[:5000]
    acc = np.zeros_like(TG)
    for r, f in zip(rows, ftst):
        w = WF[r].astype(float)
        t = np.arange(len(w)) * 60.0 + f * 10.0
        acc += np.interp(TG, t, w / w.max())
    return acc / len(rows)


def width(y):
    i = int(np.argmax(y))
    lo = np.interp(0.5, y[:i + 1], TG[:i + 1]); hi = np.interp(0.5, y[i:][::-1], TG[i:][::-1])
    return hi - lo, TG[i]


def panel_pair(axr, axm, R, WF, classes, title):
    """classes: list of (label, mask, colour). Left: 4 real pulses per class near the class median amplitude."""
    for lab, msk, col in classes:
        g = R[msk]
        if len(g) < 50:
            continue
        med = g.amp.median()
        near = g.iloc[np.argsort(np.abs(g.amp.to_numpy() - med))[:60]]
        for j, (_, r) in enumerate(near.sample(4, random_state=3).iterrows()):
            w = WF[int(r.row)]
            axr.plot(np.arange(len(w)) * 60 + r.ftst * 10, w, '-', color=col, lw=1.3, alpha=0.85,
                     label=f'{lab}' if j == 0 else None)
        y = shape(WF, g.row.to_numpy(), g.ftst.to_numpy())
        fw, tp = width(y)
        axm.plot(TG, y, '-', color=col, lw=2.4, label=f'peak {tp:.0f} ns, FWHM {fw:.0f} ns')
        NUM.append(f'{title} | {lab}: {len(g)} pulses, median amp {med:.0f} ADC, mean-shape peak {tp:.0f} ns, '
                   f'median fwhm {g.fwhm.median():.0f} ns, '
                   f'FWHM {fw:.0f} ns, median rise {g.rise.median():.0f} ns, median t_l20 {g.t_l20.median():.0f} ns')
    axr.set(xlim=(0, 1500), xlabel='time after trigger [ns]', ylabel='ADC', title=f'{title}: single pulses')
    axm.set(xlim=(0, 1500), ylim=(-0.12, 1.08), xlabel='time after trigger [ns]', ylabel='pulse / its amplitude',
            title=f'{title}: mean shape')
    for a in (axr, axm):
        a.grid(color=GRID); a.legend(frameon=False, fontsize=11, loc='upper right')


D = {d: leading(k) for d, k in KEYS.items()}

# ---------------------------------------------------------------- drift gap at the same gain
fig, ax = plt.subplots(2, 2, figsize=(15.5, 9.4))
for i, (d, cuts) in enumerate((('det2', ((0, 0.9, 'thin (centre)', '#257de0'), (0.96, 1.04, 'nominal', '#5c5c5c'),
                                         (1.35, 9, 'thick (ridge)', '#e50019'))),
                               ('det5', ((0, 0.95, 'thinner (corner)', '#257de0'), (0.98, 1.02, 'median', '#5c5c5c'),
                                         (1.05, 9, 'thicker', '#e50019'))))):
    R, WF = D[d]
    same_g = R.lnG.abs() < 0.2
    cl = [(f'{lab} gap x{R.grel[same_g & R.grel.between(lo, hi)].median():.2f}',
           same_g & R.grel.between(lo, hi), col) for lo, hi, lab, col in cuts]
    panel_pair(ax[i, 0], ax[i, 1], R, WF, cl, f'{d}, same gain')
fig.tight_layout(); fig.savefig(f'{OUT}/pulses_gap.png', dpi=150); plt.close(fig)

# ---------------------------------------------------------------- gain at the same drift gap
fig, ax = plt.subplots(2, 3, figsize=(19.5, 9.6))
for i, d in enumerate(('det1', 'det2', 'det5')):
    R, WF = D[d]
    same_d = (R.grel - 1).abs() < 0.03
    q1, q2 = R.lnG[same_d].quantile([0.2, 0.8])
    lo, hi = same_d & (R.lnG <= q1), same_d & (R.lnG >= q2)
    cl = [(f'low gain (ln G {R.lnG[lo].median():+.2f})', lo, '#257de0'),
          (f'high gain (ln G {R.lnG[hi].median():+.2f})', hi, '#e50019')]
    panel_pair(ax[0, i], ax[1, i], R, WF, cl, f'{d}, same drift gap')
fig.tight_layout(); fig.savefig(f'{OUT}/pulses_gain.png', dpi=150); plt.close(fig)

with open(f'{OUT}/pulses_numbers.txt', 'w') as fh:
    fh.write('\n'.join(NUM) + '\n')
print('\n'.join(NUM))
