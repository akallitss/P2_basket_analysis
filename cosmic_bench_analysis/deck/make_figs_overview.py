#!/usr/bin/env python3
"""Figures of the weekly deck "P2 pre-production chambers: measurements and analysis pipeline" (Dec 2026).

Sources: scan efficiencies of det1/det3/det5 = STD-v1 re-run of 7 Dec (RERUN_STD_V1_20261207.md, eff_reco,
no accidental subtraction); det2 = stage 11/16 tables of 26 Nov; maps = 49_deform_decomposition/pads.csv of
det1_long5, det2_long_repos, det5_long1 (8 Dec, DEFORM_det1_det5_20261208.md).
Usage: python make_figs_overview.py FIGDIR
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

OUT = sys.argv[1].rstrip('/') if len(sys.argv) > 1 else '.'
os.makedirs(OUT, exist_ok=True)
A = qa.ANALYSIS_ROOT
COL = {'det1': '#257de0', 'det2': '#e50019', 'det3': '#8a8a8a', 'det4': '#e8a33d', 'det5': '#2e8b3e'}
plt.rcParams.update({'font.size': 15, 'font.family': 'DejaVu Sans', 'axes.spines.top': False,
                     'axes.spines.right': False})
GRID = '#e6e6e6'

# ------------------------------------------------------------------ scans
MESH = {
    'det1': ([355, 360, 365, 370, 375, 380, 385, 390, 395, 400, 405, 410, 415, 420, 425, 430],
             [76.7, 83.5, 86.1, 90.0, 90.6, 92.8, 94.1, 94.6, 95.5, 96.2, 96.4, 97.0, 96.7, 97.1, 97.3, 97.7]),
    'det5': ([350, 360, 370, 380, 390, 400, 410, 420], [54.6, 70.0, 80.6, 90.0, 92.5, 94.6, 95.8, 96.5]),
}
DRIFT = {   # (mesh, drift voltages, eff, gap mm for the field axis)
    'det1': (415, [465, 515, 565, 615, 665, 715, 765, 815, 865, 915, 965],
             [89.8, 94.4, 95.3, 96.5, 97.1, 96.3, 96.8, 97.4, 97.2, 96.5, 96.9], 4.0),
    'det3': (420, [470, 520, 570, 620, 670, 720, 770, 820, 870, 900],
             [80.9, 91.5, 93.9, 95.5, 93.7, 94.2, 92.3, 94.2, 95.6, 94.9], 4.0),
    'det5': (420, [520, 570, 620, 670, 720, 770, 820], [88.2, 95.0, 95.1, 95.3, 96.1, 96.2, 95.6], 6.4),
}
d2 = f'{A}/det2/p2_det2_alignment_mesh_drift_scan_long_run_430_11-24-26'
m2 = pd.read_csv(f'{d2}/mesh_scan/11_hv_scan_efficiency/efficiency_vs_hv_without_connectors_1_10_spark_vetoed.csv')
MESH['det2'] = (m2.hv.tolist(), (100 * m2.eff_reco).tolist())
r2 = pd.read_csv(f'{d2}/drift_scan/16_drift_scan_efficiency/efficiency_vs_drift_without_connectors_1_10_spark_vetoed.csv')
r2 = r2[r2.drift > r2.mesh]
DRIFT['det2'] = (430, r2.drift.tolist(), (100 * r2.eff_reco).tolist(), 4.0)

fig, ax = plt.subplots(1, 2, figsize=(15, 5.6))
for d in ('det1', 'det2', 'det5'):
    x, y = MESH[d]
    ax[0].errorbar(x, y, 0.5, fmt='o-', color=COL[d], ms=6, lw=1.6, label=d)
ax[0].set(xlabel='mesh voltage [V]', ylabel='efficiency [%]', ylim=(50, 100),
          title='Mesh scans (drift field fixed)')
for d in ('det1', 'det2', 'det3', 'det5'):
    m, x, y, g = DRIFT[d]
    E = (np.array(x) - m) / (g / 10)
    ax[1].errorbar(E, y, 0.5, fmt='o-', color=COL[d], ms=6, lw=1.6,
                   label=f'{d} (mesh {m} V' + (', gap 6.4 mm)' if g != 4.0 else ')'))
ax[1].set(xlabel='drift field [V/cm]', ylabel='efficiency [%]', ylim=(78, 100),
          title='Drift scans (mesh fixed)')
for a in ax:
    a.grid(color=GRID); a.legend(frameon=False, fontsize=12, loc='lower right')
fig.tight_layout(); fig.savefig(f'{OUT}/scans.png', dpi=160); plt.close(fig)

# ------------------------------------------------------------------ maps
KEYS = {'det1': 'det1_long5', 'det2': 'det2_long_repos', 'det5': 'det5_long1'}
NUM = []
for d, k in KEYS.items():
    P = pd.read_csv(qa.get_config(k).out_dir('49_deform_decomposition') + '/pads.csv')
    P = P[P.gap.notna()]
    rel = P.gap / P.gap.median()
    fig, ax = plt.subplots(1, 3, figsize=(16.5, 4.9))
    for a, v, cm, lo, hi, ttl in (
            (ax[0], rel, 'viridis', 0.80, 1.25, 'drift gap / chamber median'),
            (ax[1], P.lnG, 'coolwarm', -0.6, 0.6, 'intrinsic gain  ln(G / median)'),
            (ax[2], P.S, 'PuOr_r', -30, 30, 'ion-tail term S [ns]')):
        sc = a.scatter(P.pad_cx, P.pad_cy, c=v, cmap=cm, vmin=lo, vmax=hi, s=22, marker='s', lw=0)
        a.set_aspect('equal'); a.set_title(ttl, fontsize=15)
        a.set_xticks([]); a.set_yticks([])
        for s in a.spines.values():
            s.set_visible(False)
        fig.colorbar(sc, ax=a, fraction=0.04, pad=0.02)
    fig.tight_layout(); fig.savefig(f'{OUT}/maps_{d}.png', dpi=160); plt.close(fig)
    NUM.append(f'{d}: pads {len(P)}, gap median {P.gap.median():.2f} mm, rel 5-95 % {rel.quantile(.05):.3f}-'
               f'{rel.quantile(.95):.3f}, lnG robust sd {1.4826 * np.nanmedian(np.abs(P.lnG - P.lnG.median())):.3f}, '
               f'r(S, lnG) {P[["S", "lnG"]].corr().iloc[0, 1]:+.2f}')

with open(f'{OUT}/numbers.txt', 'w') as fh:
    fh.write('\n'.join(NUM) + '\n')
print('\n'.join(NUM))
