#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Shared loader of the det2 VMM missed-muon audit (29 Nov 2026).

load(nt_dir, chunks_json)  -> (M, H): M = one row per tagged muon and probe (pandas), H = dict of flat probe-hit arrays
                              of det2_audit_ntuple.py, re-indexed so that M.h_i0:M.h_i1 point into them.
add_hit_summary(M, H, pr)  -> per-muon summaries of the probe hits (largest in-time ADC near the prediction, ...).

Conventions (as muon_funnel.py): probe 3 = P2_IN (det3), 2 = P2_MID (det2), 1 = P2_OUT (det1); classes = CLS;
a muon is TESTED when its class is one of silent / far / late / found (prediction on a live pad, inside the edge
margin, tag line through both paddles). Muon hits arrive LO..HI ns after the scintillator.
"""
import glob
import json
import os
import re

import numpy as np
import pandas as pd

CLS = ['unphysical', 'outside_area', 'dead_pad', 'probe_silent', 'probe_far', 'probe_near_late', 'found']
TESTED = (3, 4, 5, 6)
NAME = {3: 'P2_IN', 2: 'P2_MID', 1: 'P2_OUT'}
LO, HI = 140.0, 310.0
BASE_ADC = 40.0          # pdo pedestal ASSUMED by the earlier sessions; the audit re-measures it (calib/)


def short_cfg(cfg):
    """'cfg_gain4.5_peaktime200_opt_cosmic_trimmed_Km18_v1_hvm' -> ('g4.5 trimmed_Km18', 4.5, 'REF', None)."""
    g = float(re.search(r'gain([0-9.]+)', cfg).group(1))
    lab = cfg.split('opt_cosmic_')[1].replace('_hvm', '').replace('_v1', '')
    fam = 'REF' if lab.startswith('trimmed') else ('bscan' if lab.startswith('bscan') else 'gscan')
    m = re.search(r'hvon(\d+)', lab)
    R = int(m.group(1)) if m else None
    tp = lab.endswith('_tpA') or lab.endswith('_tpB')
    return f'g{g:g} {lab}', g, fam, R, tp


def load(nt_dir, chunks_json, runs=None):
    ch = json.load(open(chunks_json))
    run_cfg = {}
    for v in ch.values():
        run_cfg[v['run']] = v['cfg']
    Ms, Hs, n0 = [], {k: [] for k in ('t', 'v', 'c', 'a', 'f', 'x', 'y', 'live')}, 0
    metas = {}
    for p in sorted(glob.glob(os.path.join(nt_dir, 'run*.npz'))):
        r = int(re.search(r'run(\d+)\.npz', p).group(1))
        if runs is not None and r not in runs:
            continue
        d = np.load(p)
        cols = [str(c) for c in d['cols']]
        M = pd.DataFrame(d['rows'], columns=cols)
        if not len(M):
            continue
        M['h_i0'] += n0
        M['h_i1'] += n0
        n0 += len(d['h_t'])
        for k in Hs:
            Hs[k].append(d['h_' + k])
        cfg = run_cfg.get(r, '?')
        lab, g, fam, R, tp = short_cfg(cfg)
        M['cfg'] = lab; M['gain'] = g; M['fam'] = fam; M['R'] = R if R is not None else np.nan; M['tp'] = tp
        Ms.append(M)
        metas[r] = json.loads(str(d['meta']))
        metas[r]['counts'] = d['counts']
    M = pd.concat(Ms, ignore_index=True)
    for c in ('run', 'chunk', 'probe', 'pv', 'pc', 'cls', 'cls_raw', 'cls_off', 'na', 'nb', 'h_i0', 'h_i1'):
        M[c] = M[c].astype(int)
    for c in ('unphys', 'in_margin', 'plive'):
        M[c] = M[c].astype(bool)
    M['tan'] = np.hypot(M.tx, M.ty)
    M['tested'] = M.cls.isin(TESTED)
    H = {k: np.concatenate(v) for k, v in Hs.items()}
    return M, H, metas


def add_hit_summary(M, H, probe_r=None, lo=LO, hi=HI):
    """per muon: n hits in the scintillator window (flag 1), the largest-ADC live hit within probe_r of the prediction
    in the window (a_near, its chip/channel/time/distance), the largest ADC anywhere in the chamber in the window
    (a_any, d_any), number of hits before / after the window."""
    pr = {3: 25.9, 2: 14.4, 1: 25.5} if probe_r is None else probe_r
    n = len(M)
    out = {k: np.full(n, np.nan) for k in ('a_near', 't_near', 'd_near', 'v_near', 'c_near', 'a_any', 'd_any', 't_any',
                                           'a2_near', 'n_near')}
    out['n_win'] = np.zeros(n); out['n_pre'] = np.zeros(n); out['n_post'] = np.zeros(n); out['n_f0'] = np.zeros(n)
    i0, i1 = M.h_i0.to_numpy(), M.h_i1.to_numpy()
    px, py, prb = M.px.to_numpy(), M.py.to_numpy(), M.probe.to_numpy()
    t, a, x, y, v, c, f, lv = (H[k] for k in ('t', 'a', 'x', 'y', 'v', 'c', 'f', 'live'))
    for i in range(n):
        if i1[i] <= i0[i]:
            continue
        s = slice(i0[i], i1[i])
        tt, aa, ff = t[s], a[s], f[s]
        out['n_f0'][i] = (ff == 0).sum()
        w = (tt >= lo) & (tt <= hi) & (ff == 1)
        out['n_win'][i] = w.sum()
        out['n_pre'][i] = ((tt < lo) & (ff == 1)).sum()
        out['n_post'][i] = ((tt > hi) & (ff == 1)).sum()
        if not w.any():
            continue
        d = np.hypot(x[s] - px[i], y[s] - py[i])
        k = np.nonzero(w)[0]
        j = k[np.argmax(aa[k])]
        out['a_any'][i], out['d_any'][i], out['t_any'][i] = aa[j], d[j], tt[j]
        kn = k[(d[k] <= pr[prb[i]]) & lv[s][k]]
        out['n_near'][i] = len(kn)
        if len(kn):
            o = kn[np.argsort(aa[kn])[::-1]]
            j = o[0]
            out['a_near'][i], out['t_near'][i], out['d_near'][i] = aa[j], tt[j], d[j]
            out['v_near'][i], out['c_near'][i] = v[s][j], c[s][j]
            if len(o) > 1:
                out['a2_near'][i] = aa[o[1]]
    for k, val in out.items():
        M[k] = val
    return M


def frac(k, n):
    k, n = np.asarray(k, float), np.asarray(n, float)
    with np.errstate(invalid='ignore', divide='ignore'):
        p = k / n
        return p, np.sqrt(np.clip(p * (1 - p), 0, None) / n)


def class_table(M, by):
    """found / silent / far / late shares of the tested muons, per group."""
    T = M[M.tested]
    g = T.groupby(by)
    out = pd.DataFrame({'n': g.size()})
    for code, lab in ((6, 'found'), (3, 'silent'), (4, 'far'), (5, 'late')):
        k = g.cls.apply(lambda s, c=code: (s == c).sum())
        out[lab], out[lab + '_err'] = frac(k, out.n)
    return out
