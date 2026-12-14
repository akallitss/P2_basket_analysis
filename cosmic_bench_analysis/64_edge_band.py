#!/usr/bin/env python3
"""64_edge_band.py -- is there a dead band along the edge of the pad array? (det5 border pads, 14 Dec 2026)

det5's outermost pad row is at 81 % against 97-98 % inside, on its bottom and right sides only; det1/det2/det4 lose at most
1.3 points at the edge (det2 and det4 on the same P1 plane, so not the M3 acceptance). This stage measures, per side of the
pad array, the fraction of tracks with ANY P2 hit (no cluster matching, no edge guard) vs the distance of the track from the
outer edge of the pad tiles, on a long run, and the efficiency of the edge band at every point of the scan series.

A dead band (no signal at all over the first mm of the pads) shows as ~0 % next to the edge, rising over the pointing
resolution (~0.7 mm) to the interior value. A field or gain effect would move with the drift / mesh voltage; a band does not.

Usage: python3 64_edge_band.py <long-run key> [<series alignment key>] [--ref <long-run key of a reference chamber>]
       e.g. det5_long1 det5_initial1 --ref det4_long3
Out:   <Analysis>/<det>/64_edge_band/{profile.csv, scan.csv, summary.txt, edge_band.png}
"""
import argparse
import glob
import importlib
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.spatial import ConvexHull

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_qa_config as qa       # noqa: E402
import p2_study_cache as sc     # noqa: E402
import p2_mapping as pmap       # noqa: E402

s42 = importlib.import_module('42_pillar_shadow_vs_field')
BINS = np.arange(0, 16.5, 1.5)
LEFT = (100, 170)      # outward-normal angle of the left side of the fan in the pad frame [deg]


def setup(key, guard):
    cfg = qa.get_config(key)
    ct = sc.channel_table(cfg); ct.attrs['dead_guard'] = 2.0; ct.attrs['edge_guard'] = guard
    T, z, _ = s42.align_series(cfg, ct)
    _, v0 = pmap.pad_tiles(ct)
    H = ConvexHull(v0.reshape(-1, 2))
    return cfg, ct, T, z, H.equations


def tracks(cfg, ct, T, z, eq, d):
    s = s42.point(cfg, ct, d, T, z, np.zeros((1, 2)), np.empty((0, 2)))
    D = -(s['xp'] @ eq[:, :2].T + eq[:, 2])
    ang = np.degrees(np.arctan2(eq[:, 1], eq[:, 0]))[D.argmin(1)]
    side = np.where((ang > LEFT[0]) & (ang < LEFT[1]), 'left', 'bottom/right')
    return pd.DataFrame(dict(d_edge=D.min(1), side=side, hit=~s['nohit']))


def profile(key):
    cfg, ct, T, z, eq = setup(key, 0.0)
    t = tracks(cfg, ct, T, z, eq, cfg.sub_run_dir)
    t['bin'] = pd.cut(t.d_edge, BINS, right=False)
    g = t.groupby(['side', 'bin'], observed=True).hit.agg(['size', 'mean']).reset_index()
    g['d_lo'] = [b.left for b in g['bin']]; g['key'] = key; g['det'] = cfg.DET_TAG
    return g.drop(columns='bin').rename(columns={'size': 'n', 'mean': 'eff'})


def scan(key):
    cfg, ct, T, z, eq = setup(key, 2.0)
    rows = []
    for d in sorted(glob.glob(os.path.join(cfg.run_dir, '*_scan_*'))) + [cfg.sub_run_dir]:
        nm = os.path.basename(d)
        try:
            mesh, drift = (int(v) for v in nm.split('_')[-2:])
        except ValueError:
            continue
        if not glob.glob(os.path.join(d, 'combined_hits_root', '*.root')):
            continue
        t = tracks(cfg, ct, T, z, eq, d)
        for cls, m in [('edge band bottom/right (< 6 mm)', (t.d_edge < 6) & (t.side != 'left')),
                       ('edge band left (< 6 mm)', (t.d_edge < 6) & (t.side == 'left')),
                       ('interior (> 20 mm)', t.d_edge > 20)]:
            rows.append(dict(sub=nm.split('_')[0], mesh=mesh, drift=drift, E=(drift - mesh) / cfg.DRIFT_GAP_CM, cls=cls,
                             n=int(m.sum()), eff=t.hit[m].mean() if m.sum() else np.nan))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('key'); ap.add_argument('series', nargs='?'); ap.add_argument('--ref')
    a = ap.parse_args()
    cfg = qa.get_config(a.key)
    out = os.path.join(qa.ANALYSIS_ROOT, cfg.DET_TAG, '64_edge_band'); os.makedirs(out, exist_ok=True)
    P = pd.concat([profile(k) for k in [a.key] + ([a.ref] if a.ref else [])], ignore_index=True)
    P.to_csv(f'{out}/profile.csv', index=False)
    L = [f'{a.key}: fraction of tracks with any P2 hit vs distance from the outer edge of the pad tiles (no edge guard), '
         f'per side; reference {a.ref}', P.pivot_table(index='d_lo', columns=['det', 'side'], values='eff').round(3).to_string(),
         P.pivot_table(index='d_lo', columns=['det', 'side'], values='n').to_string()]
    S = None
    if a.series:
        S = scan(a.series); S.to_csv(f'{out}/scan.csv', index=False)
        L += [f'{a.series}: edge band (< 6 mm from the edge, 2 mm guard) and interior, every scan point',
              S.pivot_table(index=['sub', 'mesh', 'drift'], columns='cls', values='eff').round(3).to_string()]
    with open(f'{out}/summary.txt', 'w') as f:
        f.write('\n'.join(L) + '\n')
    print('\n'.join(L))
    fig, ax = plt.subplots(1, 2 if S is not None else 1, figsize=(14, 5), squeeze=False)
    for (det, side), g in P.groupby(['det', 'side']):
        g = g[g.n >= 20]
        ax[0, 0].plot(g.d_lo + 0.75, 100 * g.eff, 'o-', label=f'{det} {side}')
    ax[0, 0].set(xlabel='distance of the track from the outer edge of the pads [mm]', ylabel='tracks with a P2 hit [%]',
                 ylim=(0, 102), title='Edge of the pad array (long run)')
    ax[0, 0].grid(color='#e6e6e6'); ax[0, 0].legend(frameon=False, fontsize=9)
    if S is not None:
        for cls, g in S[S['sub'] == 'drift'].groupby('cls'):
            ax[0, 1].plot(g.E, 100 * g.eff, 'o-', label=cls)
        ax[0, 1].set(xlabel='drift field [V/cm] (bench gap)', ylabel='tracks with a P2 hit [%]', ylim=(0, 102),
                     title=f'{a.series}: drift scan')
        ax[0, 1].grid(color='#e6e6e6'); ax[0, 1].legend(frameon=False, fontsize=9)
    fig.tight_layout(); fig.savefig(f'{out}/edge_band.png', dpi=130); plt.close(fig)
    print('->', out)


if __name__ == '__main__':
    main()
