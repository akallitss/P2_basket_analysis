#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Where do REAL muon hits start, relative to the centre of the noise spike of their channel? (det2 audit, 29 Nov 2026)

The threshold edge e of det2_audit_calib_edges.py (e_mode) is the centre of the noise spike of a channel's all-hits
spectrum. If a pulse AT threshold has that pdo, the spectrum of the muon hits of the same channel, taken relative to
the channel's own e, must switch on at 0 and be flat right above it. If instead the threshold were the lower end of the
spike (noise overshooting the threshold), the muon hits would switch on ~3-4 ADC below.

Muon hits: every over-threshold hit of a live pad of the probe chamber within the pointing radius of the predicted
point and 140..310 ns after the scintillator, for rows of class >= probe_silent, from the per-muon ntuples; pulser
runs left out. For each: d = linearised ADC (dithered inside the code) - e_mode of that channel in that configuration
(x_channels.csv of det2_audit_calib_x.py).

Output: turnon.csv (chamber, gain, hits per 1-ADC bin of d from -12 to +30, plateau = mean of 6..26, 16 / 50 / 84 %
points of the rise) and fig_turnon.png.

Usage (from $W, env.sh): det2_audit_calib_turnon.py NTUPLE_DIR pseudo/chunks.json CALIB_DIR
"""
import glob
import json
import re
import sys

import numpy as np
import pandas as pd

NAME = {3: 'P2_IN', 2: 'P2_MID', 1: 'P2_OUT'}


def main():
    nt, chunks_f, C = sys.argv[1:4]
    X = pd.read_csv(f'{C}/x_channels.csv', low_memory=False)
    X = X[X.usable]
    em = {(c, v, ch): e for c, v, ch, e in zip(X.cfg, X.vmm, X.ch, X.e_mode)}
    L = np.load(f'{C}/lin_centres.npy')
    W = pd.read_csv(f'{C}/dnl.csv').set_index('vmm').values
    chunks = json.load(open(chunks_f))
    run_cfg = {int(v['run']): v['cfg'] for v in chunks.values()}
    rng = np.random.default_rng(5)
    out = []
    for f in sorted(glob.glob(f'{nt}/run*.npz')):
        run = int(re.search(r'run(\d+)\.npz', f)[1])
        cfg = run_cfg.get(run, '')
        if '_tp' in cfg or not cfg:
            continue
        Z = np.load(f, allow_pickle=True)
        rows = Z['rows']; cols = list(Z['cols']); meta = json.loads(str(Z['meta']))
        ix = {c: i for i, c in enumerate(cols)}
        ht, hv, hc, ha, hf, hx, hy, hl = (Z[k] for k in ('h_t', 'h_v', 'h_c', 'h_a', 'h_f', 'h_x', 'h_y', 'h_live'))
        pr = meta.get('probe_r') or {}
        i_sil = meta['classes'].index('probe_silent')
        g = float(re.search(r'gain([0-9.]+)', cfg)[1])
        for r in rows:
            if int(r[ix['cls']]) < i_sil:
                continue
            p = int(r[ix['probe']])
            i0, i1 = int(r[ix['h_i0']]), int(r[ix['h_i1']])
            t = ht[i0:i1]
            m = ((hf[i0:i1] == 1) & hl[i0:i1] & (t >= 140) & (t <= 310)
                 & (np.hypot(hx[i0:i1] - r[ix['px']], hy[i0:i1] - r[ix['py']]) <= pr.get(NAME[p], 15.0)))
            if not m.any():
                continue
            aa, vv, cc = ha[i0:i1][m], hv[i0:i1][m], hc[i0:i1][m]
            k = int(np.argmax(aa))
            for j in range(len(aa)):
                e = em.get((cfg, int(vv[j]), int(cc[j])))
                if e is None or aa[j] >= 1023:
                    continue
                al = L[vv[j], aa[j]] + (rng.random() - 0.5) * W[vv[j], aa[j] % 16]
                out.append((p, g, al - e, int(j == k)))
    D = pd.DataFrame(out, columns=['probe', 'g', 'd', 'ismax'])
    bins = np.arange(-12, 31, 1.0)
    rows = []
    for p in (2, 3, 1):
        for g in (3.0, 4.5, 6.0, 9.0):
            d = D[(D.probe == p) & (D.g == g)]
            h, _ = np.histogram(d.d, bins)
            plateau = h[(bins[:-1] >= 6) & (bins[:-1] < 26)].mean()
            cs = h / plateau

            def cross(q):
                k = int(np.argmax(cs >= q))
                return float(bins[k] + (q - cs[k - 1]) / (cs[k] - cs[k - 1])) if k > 0 else np.nan
            rec = dict(chamber=NAME[p], gain=g, hits=len(d), hits_not_max=int((d.ismax == 0).sum()),
                       plateau_per_adc=round(float(plateau), 1), rise16=round(cross(0.16), 2),
                       rise50=round(cross(0.5), 2), rise84=round(cross(0.84), 2))
            rec.update({f'd{int(b):+d}': int(x) for b, x in zip(bins[:-1], h)})
            rows.append(rec)
            print(f"{NAME[p]} gain {g}: {len(d)} muon hits, plateau {plateau:.0f} per ADC, rise 16 / 50 / 84 % at "
                  f"{rec['rise16']:+.1f} / {rec['rise50']:+.1f} / {rec['rise84']:+.1f} ADC from the spike centre", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(f'{C}/turnon.csv', index=False)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    INK, MUTED, GRID = '#191919', '#666666', '#e4e4e4'
    GC = {3.0: '#257de0', 4.5: '#f47230', 6.0: '#00b894', 9.0: '#6a4ce2'}
    plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'xtick.color': MUTED, 'ytick.color': MUTED,
                         'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'grid.color': GRID,
                         'grid.linewidth': 0.6, 'axes.axisbelow': True, 'legend.frameon': False,
                         'axes.titlesize': 10, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left'})
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True)
    x = bins[:-1] + 0.5
    for ax, p in zip(axs, (2, 3, 1)):
        for g in (3.0, 4.5, 6.0, 9.0):
            r = R[(R.chamber == NAME[p]) & (R.gain == g)].iloc[0]
            h = np.array([r[f'd{int(b):+d}'] for b in bins[:-1]]) / r.plateau_per_adc
            ax.step(x, h, where='mid', color=GC[g], lw=1.4, label=f'gain {g:g} (50 % at {r.rise50:+.1f})')
        ax.axvline(0, color=INK, lw=1)
        ax.axhline(1, color=MUTED, lw=0.8, ls='--')
        ax.set_title(NAME[p]); ax.set_xlabel('muon-hit pdo - spike centre of its channel (ADC)')
        ax.legend(fontsize=8, loc='lower right')
    axs[0].set_ylabel('muon hits per ADC / plateau (6..26 ADC)')
    fig.suptitle('Real muon hits switch on at the centre of the noise spike: that pdo is the threshold', x=0.01, ha='left', fontsize=10)
    fig.tight_layout()
    fig.savefig(f'{C}/fig_turnon.png', dpi=130)


if __name__ == '__main__':
    main()
