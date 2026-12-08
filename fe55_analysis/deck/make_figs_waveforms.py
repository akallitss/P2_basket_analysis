#!/usr/bin/env python3
"""DREAM average pulses that separate the two things called "gain": the amplification gap and the drift gap.

  amplification gap (avalanche gain): det1_long5 (19-20 Jul, 415/615 V); pads grouped by their Fe55 peak (9 Sep VMM map,
      = avalanche gain; det1's gain map is amplification gap by the pulse-shape test of DEFORM_det1_det5_20261208.md).
      Thinner gap -> more avalanche AND faster ions -> bigger, slightly EARLIER and NARROWER pulse.
  drift gap (primaries): det2_long_repos (24-25 Nov, 430/730 V); pads grouped by the drift-gap class of stage 49
      (3.4 / 3.9 / 4.8 / 6.4 mm, dry-gas scale). Thicker gap -> more primaries AND electrons arriving over a longer time
      -> bigger, LATER and WIDER pulse.

Hits: stage-43 waveform table (p2_deform.load), track-matched DREAM hits, not vetoed, not saturated. Average pulse on a
10 ns grid using the trigger fine time (60 ns samples), as in stage 47. Medians of the per-hit shape features
(peak time, FWHM) are written to waveform_groups.csv.
Run: .venv/bin/python fe55_analysis/deck/make_figs_waveforms.py OUTDIR
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, 'cosmic_bench_analysis'))
import fe55_muon_primaries as F  # noqa: E402
import p2_deform as P  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

OUT = sys.argv[1] if len(sys.argv) > 1 else '.'
os.makedirs(OUT, exist_ok=True)
BLUE, ORANGE, AQUA, INK, MUTED, GRID = '#257de0', '#f47230', '#00b894', '#222222', '#6b6b6b', '#dcdcdc'
LOW, HIGH = '#9bbfe9', '#1a56a6'
plt.rcParams.update({'font.size': 13, 'axes.edgecolor': '#9a9a9a', 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
                     'legend.frameon': False})
GRIDT = np.arange(-200, 1900, 10)


def mean_pulse(WF, ftst):
    s = np.zeros(len(GRIDT))
    c = np.zeros(len(GRIDT))
    for k in range(WF.shape[1]):
        t = k * P.TS + ftst * P.TF
        i = np.clip(np.searchsorted(GRIDT, t), 0, len(GRIDT) - 1)
        np.add.at(s, i, WF[:, k])
        np.add.at(c, i, 1)
    m = s / np.maximum(c, 1)
    m[c < 20] = np.nan
    return m


def groups(key):
    R, WF, cfg = P.load(key)
    sel = (R.good & R.near_track & R.is_hit & ~R.saturated).to_numpy()
    R = R[sel].reset_index(drop=True)
    WF = WF[sel]
    pads = pd.read_csv(cfg.out_dir('49_deform_decomposition') + '/pads.csv')
    R = R.merge(pads[['channel_id', 'gap', 'gclass']], on='channel_id', how='left')
    if key == 'det1_long5':
        fe = pd.read_csv(F.FE_MAP)
        fe = fe[fe.valid]
        d, i = cKDTree(fe[['pad_cx', 'pad_cy']].values).query(R[['pad_cx', 'pad_cy']].values)
        g = np.where(d < 1, fe.pad_peak_adc.values[i] - F.PED_FE, np.nan)
        R['grp'] = pd.qcut(g, 4, labels=False)
        R['gval'] = g / np.nanmedian(g)
    else:
        R['grp'] = R.gclass
        R['gval'] = R.gap
    out = {}
    for b in (0, 3):
        m = (R.grp == b).to_numpy()
        amp = R.amp.to_numpy()[m]
        shape = mean_pulse(WF[m] / amp[:, None], R.ftst.to_numpy()[m])
        out[b] = dict(pulse=shape * np.median(amp), n=int(m.sum()), val=float(np.nanmedian(R.gval[m])),
                      amp=float(np.median(R.amp[m])), tpk=float(np.median(R.t_pk[m])), fwhm=float(np.median(R.fwhm[m])),
                      rise=float(np.nanmedian(R.rise[m])))
    return out


A = groups('det1_long5')
D = groups('det2_long_repos')
rows = []
for name, G in (('amplification gap (det1, Fe55 gain groups)', A), ('drift gap (det2, gap classes)', D)):
    for b in (0, 3):
        g = G[b]
        rows.append(dict(effect=name, group='lowest' if b == 0 else 'highest', value=g['val'], n=g['n'], amp=g['amp'],
                         t_peak=g['tpk'], fwhm=g['fwhm'], rise=g['rise']))
tab = pd.DataFrame(rows)
tab.to_csv(os.path.join(OUT, 'waveform_groups.csv'), index=False)
print(tab.round(2).to_string())

fig, axs = plt.subplots(2, 2, figsize=(14, 8.4), layout='constrained')
for col, (G, ttl, labs) in enumerate((
        (A, 'Amplification gap (det1): pads grouped by avalanche gain',
         (f'lowest-gain pads ({A[0]["val"]:.2f} x median): wider amplification gap',
          f'highest-gain pads ({A[3]["val"]:.2f} x median): thinner amplification gap')),
        (D, 'Drift gap (det2): pads grouped by drift-gap thickness',
         (f'thin drift gap ({D[0]["val"]:.1f} mm)', f'thick drift gap ({D[3]["val"]:.1f} mm)')))):
    ax = axs[0, col]
    for b, c, lab in ((0, LOW, labs[0]), (3, HIGH, labs[1])):
        ax.plot(GRIDT, G[b]['pulse'], color=c, lw=2.4, label=lab)
    ax.set_title(ttl, loc='left', fontsize=13.5, fontweight='bold')
    ax.set_ylabel('average pulse [ADC]')
    ax.legend(loc='upper right', fontsize=10.5)
    ax.set_xlim(0, 1500)
    ax = axs[1, col]
    for b, c in ((0, LOW), (3, HIGH)):
        p = G[b]['pulse']
        ax.plot(GRIDT, p / np.nanmax(p), color=c, lw=2.4)
        ax.axvline(GRIDT[np.nanargmax(p)], color=c, lw=1.2, ls=':')
    dt = G[3]['tpk'] - G[0]['tpk']
    dw = G[3]['fwhm'] - G[0]['fwhm']
    da = G[3]['amp'] / G[0]['amp']
    ax.text(0.98, 0.95, f'bigger: x{da:.2f}\npeak {"earlier" if dt < 0 else "later"}: {dt:+.0f} ns\n'
            f'width (FWHM): {dw:+.0f} ns', transform=ax.transAxes, ha='right', va='top', fontsize=12.5,
            bbox=dict(boxstyle='round', fc='white', ec=GRID))
    ax.set_xlim(150, 900)
    ax.set_ylim(0, 1.08)
    ax.set_xlabel('time after the trigger [ns]')
    ax.set_ylabel('same pulses, scaled to 1')
fig.text(0.01, -0.03, 'DREAM, track-matched hits; average on a 10 ns grid (60 ns samples + trigger fine time), each pulse scaled to its own peak, then x the median peak. Numbers: '
         'medians of the single hits (highest group minus lowest group).', fontsize=10, color=MUTED)
fig.savefig(os.path.join(OUT, 'waveforms_two_gaps.png'), dpi=150, bbox_inches='tight')
print('   waveforms_two_gaps')
