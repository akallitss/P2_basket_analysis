#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""An asynchronous test pulse for the VMM chain: the scintillator logic channels (det2 VMM audit, 29 Nov 2026).

VMM 0 receives four logic pulses of constant height: the single paddles 0:41, 0:45 (top), 0:44 (bottom) and their
coincidence 0:40 (the stand's muon reference). A coincidence pulse can only exist when the single pulses that made it
exist, so P(single recorded | coincidence recorded) is the efficiency of the read-out chain for a standard pulse that
arrives at a RANDOM phase of the 44.4 MHz clock and of the 92 us frame (the calibration test pulses are synchronous
with both and cannot see a phase-dependent loss).

Per chunk (efficiency_tp json -> capture files) this script
  * finds for every 0:40 hit the nearest hit of 0:41, 0:44, 0:45 and takes the median offset of each (dt0),
  * counts the coincidences with / without each single within +- --win ns of dt0,
  * for every MISSING single looks for a hit of that channel within +- --span ns and stores its dt (a wrong-frame
    time stamp shows up at dt0 + n x 92160 ns), and stores the phases of the coincidence hit: time modulo the BC
    (22.5 ns), modulo the frame (92.16 us) and modulo the marker period (16 frames),
  * the reverse: triple coincidences of the three singles (within --coinc ns after removing dt0) without a 0:40 hit.

Usage: det2_audit_scint_pairs.py EFF_JSON [EFF_JSON ...] --out OUT.json
"""
import argparse
import json
import sys

import numpy as np

from efficiency_tp import load

FRAME = 4096 * 22.5
SING = (41, 44, 45)


def nearest(tc, t):
    k = np.searchsorted(tc, t)
    d = np.full(len(t), np.inf)
    for kk in (k - 1, k):
        ok = (kk >= 0) & (kk < len(tc))
        dd = np.where(ok, tc[np.clip(kk, 0, max(len(tc) - 1, 0))] - t, np.inf) if len(tc) else np.full(len(t), np.inf)
        d = np.where(np.abs(dd) < np.abs(d), dd, d)
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('jsons', nargs='+')
    ap.add_argument('--out', required=True)
    ap.add_argument('--win', type=float, default=60.0)
    ap.add_argument('--span', type=float, default=2.0e6)
    ap.add_argument('--coinc', type=float, default=40.0)
    a = ap.parse_args()
    R = {'n40': 0, 'present': {str(c): 0 for c in SING}, 'all3': 0, 'missing': [], 'dt0': [], 'n_triple': 0,
         'triple_with40': 0, 'triple_missing': [], 'rates': {str(c): 0 for c in (40,) + SING}, 'span_s': 0.0,
         'adc': {str(c): [] for c in (40,) + SING}, 'chunks': 0, 'phase_bc_all': np.zeros(45, int).tolist()}
    pbc = np.zeros(45, int)
    for path in a.jsons:
        J = json.load(open(path))
        V, T, C, A = load(J['params']['files'])
        m = V == 0
        T0, C0, A0 = T[m], C[m], A[m]
        span = (T[-1] - T[0]) * 1e-9
        t40 = T0[C0 == 40]
        t40 = t40[(t40 > T[0] + 5e6) & (t40 < T[-1] - 5e6)]
        if len(t40) < 5:
            continue
        ts = {c: T0[C0 == c] for c in SING}
        dt0 = {}
        d = {}
        for c in SING:
            d[c] = nearest(ts[c], t40)
            near = np.abs(d[c]) < 300
            dt0[c] = float(np.median(d[c][near])) if near.sum() > 3 else 0.0
        pres = {c: np.abs(d[c] - dt0[c]) < a.win for c in SING}
        R['n40'] += len(t40)
        R['chunks'] += 1
        R['span_s'] += span
        R['dt0'].append([dt0[c] for c in SING])
        R['all3'] += int((pres[41] & pres[44] & pres[45]).sum())
        pbc += np.bincount(np.clip((np.mod(t40, 22.5) * 2).astype(int), 0, 44), minlength=45)
        for c in SING + (40,):
            R['rates'][str(c)] += int((C0 == c).sum())
            aa = A0[C0 == c]
            if len(aa):
                R['adc'][str(c)].append([float(x) for x in np.quantile(aa, [0.001, 0.01, 0.5, 0.99])])
        for c in SING:
            R['present'][str(c)] += int(pres[c].sum())
            for i in np.nonzero(~pres[c])[0]:
                t = t40[i]
                s, e = np.searchsorted(ts[c], t - a.span), np.searchsorted(ts[c], t + a.span)
                oth = (ts[c][s:e] - t - dt0[c]).tolist()
                R['missing'].append({'title': J['params']['title'], 'ch': c, 't': float(t), 'bc': float(np.mod(t, 22.5)),
                                     'frame': float(np.mod(t, FRAME) / 22.5), 'marker': float(np.mod(t, 16 * FRAME) / FRAME),
                                     'others': [bool(pres[x][i]) for x in SING], 'near': [round(x, 1) for x in oth][:40],
                                     'nearest': float(d[c][i] - dt0[c])})
        # reverse: triples of the singles without a coincidence hit
        t41 = ts[41] - dt0[41]
        d44 = nearest(ts[44] - dt0[44], t41)
        d45 = nearest(ts[45] - dt0[45], t41)
        tri = t41[(np.abs(d44) < a.coinc) & (np.abs(d45) < a.coinc)]
        tri = tri[(tri > T[0] + 5e6) & (tri < T[-1] - 5e6)]
        d40 = nearest(T0[C0 == 40], tri)
        R['n_triple'] += len(tri)
        R['triple_with40'] += int((np.abs(d40) < a.win).sum())
        for i in np.nonzero(np.abs(d40) >= a.win)[0][:200]:
            R['triple_missing'].append({'title': J['params']['title'], 't': float(tri[i]), 'd44': float(d44[np.searchsorted(t41, tri[i])]) if len(t41) else None,
                                        'nearest40': float(d40[i])})
        print(path, R['n40'], R['present'], len(R['missing']), R['n_triple'], R['triple_with40'], flush=True)
    R['phase_bc_all'] = pbc.tolist()
    json.dump(R, open(a.out, 'w'))


if __name__ == '__main__':
    sys.exit(main())
