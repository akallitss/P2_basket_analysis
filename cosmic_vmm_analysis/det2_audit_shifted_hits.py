#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Are the hits of the silent muons in the data stream at a WRONG TIME? (det2 VMM audit, 29 Nov 2026)

A muon that left a hit which the decoder dates wrongly (one or more BCID frames of 4096 x 22.5 ns = 92.16 us, or an SRS
marker period of 16 frames = 1.4746 ms away) is counted as silent. Test pulses are synchronous with the frame clock and
could not show this. For every TESTED muon of one probe chamber (rows of det2_audit_ntuple.py: run, chunk, probe, ts,
px, py, cls) this script looks in the raw hits of the chunk for hits of LIVE pads of the probe chamber within --r mm of
the prediction at ANY time within +- --span ns of the scintillator, and histograms dt = t_hit - ts
  * finely (--bin ns) over the whole span, per class (silent / found), and
  * folded on the frame period (dt mod 92160 ns), excluding |dt| < 5 us (the muon itself),
together with the ADC of those hits. A wrong-frame population shows up as narrow peaks at multiples of 92.16 us in the
silent class only, with a muon-like ADC; random hits are flat.

Usage: det2_audit_shifted_hits.py NTUPLE.npz EFF_JSON [EFF_JSON ...] --out OUT.npz [--probe 2] [--r 14.4]
"""
import argparse
import json
import sys

import numpy as np

import orientation_check as O
from efficiency_tp import DET, load

FRAME = 4096 * 22.5


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('ntuple')
    ap.add_argument('jsons', nargs='+')
    ap.add_argument('--out', required=True)
    ap.add_argument('--probe', type=int, default=2)
    ap.add_argument('--r', type=float, default=14.4)
    ap.add_argument('--span', type=float, default=3.2e6)
    ap.add_argument('--bin', type=float, default=1000.0)
    a = ap.parse_args()
    d = np.load(a.ntuple)
    cols = [str(c) for c in d['cols']]
    R = d['rows']
    c = {k: R[:, cols.index(k)] for k in ('chunk', 'probe', 'ts', 'px', 'py', 'cls')}
    nb = int(2 * a.span / a.bin)
    nf = int(FRAME / 250.0)
    H = {k: np.zeros(nb, np.int64) for k in ('silent', 'found', 'far')}
    F = {k: np.zeros(nf, np.int64) for k in ('silent', 'found', 'far')}
    N = {k: 0 for k in ('silent', 'found', 'far')}
    cand = []          # (class code, dt, adc, dist, vmm, ch) of hits within 2 us of a non-zero multiple of the frame
    name = {3: 'silent', 6: 'found', 4: 'far'}
    for path in a.jsons:
        J = json.load(open(path))
        p = J['params']
        chunk = int(p['title'].split()[0].split('_')[1])
        m = (c['chunk'] == chunk) & (c['probe'] == a.probe) & np.isin(c['cls'], (3, 4, 6))
        if not m.any():
            continue
        X, Y = O.Mapper(p['conn_shift']).xy_table(O.parse_orders(p['order']))
        V, T, C, A = load(p['files'])
        k = DET[V] == a.probe
        V, T, C, A = V[k], T[k], C[k], A[k]
        x, y = X[V, C], Y[V, C]
        ok = np.isfinite(x)
        V, T, C, A, x, y = V[ok], T[ok], C[ok], A[ok], x[ok], y[ok]
        for ts, px, py, cl in zip(c['ts'][m], c['px'][m], c['py'][m], c['cls'][m]):
            key = name[int(cl)]
            N[key] += 1
            s, e = np.searchsorted(T, ts - a.span), np.searchsorted(T, ts + a.span)
            if e <= s:
                continue
            dd = np.hypot(x[s:e] - px, y[s:e] - py)
            w = dd <= a.r
            if not w.any():
                continue
            dt = T[s:e][w] - ts
            np.add.at(H[key], np.clip(((dt + a.span) / a.bin).astype(int), 0, nb - 1), 1)
            far_ = np.abs(dt - 215.0) > 5000.0
            np.add.at(F[key], np.clip((np.mod(dt[far_] - 215.0 + FRAME / 2, FRAME) / 250.0).astype(int), 0, nf - 1), 1)
            mult = np.rint((dt - 215.0) / FRAME)
            near = (np.abs(dt - 215.0 - mult * FRAME) < 2000.0) & (mult != 0)
            for q in np.nonzero(near)[0]:
                cand.append((int(cl), float(dt[q]), int(A[s:e][w][q]), float(dd[w][q]), int(V[s:e][w][q]), int(C[s:e][w][q])))
        print(path, N, flush=True)
    np.savez_compressed(a.out, bin=a.bin, span=a.span, frame=FRAME, n=json.dumps(N),
                        **{f'h_{k}': v for k, v in H.items()}, **{f'f_{k}': v for k, v in F.items()},
                        cand=np.array(cand, float).reshape(-1, 6))
    print('done', N, 'candidates', len(cand))


if __name__ == '__main__':
    sys.exit(main())
