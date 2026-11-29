#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Muon pulse heights for the threshold calibration (det2 audit, 29 Nov 2026), from the per-muon ntuples
(det2_audit_ntuple.py, one npz per run).

One row per tagged muon and probe chamber with class >= probe_silent (i.e. physical, inside the area, live pad):
    run, probe (3 IN / 2 MID / 1 OUT), cls (ntuple class index), pv, pc (predicted chip, channel),
    mv, mc, amax   chip, channel and pdo ADC of the LARGEST pad among the muon's hits (-1 when none),
    npad, asum     number of such hits and their summed raw ADC,
    own            ADC of the predicted pad's own channel among them (-1 when it did not fire)
Muon hits = over-threshold (flag 1) hits of live pads within probe_r (the chamber's pointing radius written in the
ntuple meta) of the predicted point and 140..310 ns after the scintillator (--lo/--hi). This is the 'found' definition
of the funnel without the tag-time window (the scintillator window is the tighter clock).

The denominator of every survival fraction used later (share of ALL tagged muons with a max pad above a given ADC) is
the number of rows with cls >= probe_silent: it does not depend on where the threshold cuts the spectrum.

Output: OUT.npz with the row table 'rows' (columns 'cols') and 'cfg' (run -> configuration from pseudo/chunks.json).

Usage (from $W, env.sh): det2_audit_calib_muons.py NTUPLE_DIR pseudo/chunks.json OUT.npz [--lo 140 --hi 310]
"""
import argparse
import glob
import json
import re

import numpy as np

NAME = {3: 'P2_IN', 2: 'P2_MID', 1: 'P2_OUT'}
COLS = ['run', 'probe', 'cls', 'pv', 'pc', 'mv', 'mc', 'amax', 'npad', 'asum', 'own', 'tx', 'ty', 'px', 'py']


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('ntuples'); ap.add_argument('chunks'); ap.add_argument('out')
    ap.add_argument('--lo', type=float, default=140); ap.add_argument('--hi', type=float, default=310)
    a = ap.parse_args()
    chunks = json.load(open(a.chunks))
    run_cfg = {}
    for v in chunks.values():
        run_cfg[int(v['run'])] = v['cfg']
    out = []
    for f in sorted(glob.glob(f'{a.ntuples}/run*.npz')):
        run = int(re.search(r'run(\d+)\.npz', f)[1])
        try:
            Z = np.load(f, allow_pickle=True)
            rows = Z['rows']
            cols = list(Z['cols'])
            meta = json.loads(str(Z['meta']))
            ht, hv, hc, ha, hf, hx, hy, hl = (Z[k] for k in ('h_t', 'h_v', 'h_c', 'h_a', 'h_f', 'h_x', 'h_y', 'h_live'))
        except Exception as e:                                   # a file still being written
            print(f'{f}: {e!r}, skipped', flush=True)
            continue
        ix = {c: i for i, c in enumerate(cols)}
        i_sil = meta['classes'].index('probe_silent')
        pr_r = meta.get('probe_r') or {}
        n = 0
        for r in rows:
            cls = int(r[ix['cls']])
            if cls < i_sil:
                continue
            p = int(r[ix['probe']])
            rr = pr_r.get(NAME[p], 15.0)
            i0, i1 = int(r[ix['h_i0']]), int(r[ix['h_i1']])
            t = ht[i0:i1]
            m = ((hf[i0:i1] == 1) & hl[i0:i1] & (t >= a.lo) & (t <= a.hi)
                 & (np.hypot(hx[i0:i1] - r[ix['px']], hy[i0:i1] - r[ix['py']]) <= rr))
            pv, pc = int(r[ix['pv']]), int(r[ix['pc']])
            if m.any():
                aa, vv, cc = ha[i0:i1][m], hv[i0:i1][m], hc[i0:i1][m]
                k = int(np.argmax(aa))
                o = aa[(vv == pv) & (cc == pc)]
                rec = (run, p, cls, pv, pc, int(vv[k]), int(cc[k]), int(aa[k]), int(m.sum()), int(aa.sum()),
                       int(o.max()) if len(o) else -1)
            else:
                rec = (run, p, cls, pv, pc, -1, -1, -1, 0, 0, -1)
            out.append(rec + (r[ix['tx']], r[ix['ty']], r[ix['px']], r[ix['py']]))
            n += 1
        print(f'run {run} {run_cfg.get(run, "?")}: {n} muons', flush=True)
    R = np.array(out, dtype=float)
    np.savez_compressed(a.out, rows=R, cols=np.array(COLS), cfg=json.dumps({str(k): v for k, v in run_cfg.items()}),
                        lo=a.lo, hi=a.hi)
    print('rows', len(R), '->', a.out)


if __name__ == '__main__':
    main()
