#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Threshold edge of every VMM channel in pdo ADC, per run and per configuration (det2 audit, 29 Nov 2026).

Input: the full-resolution per-channel spectra of det2_audit_calib_hist.py (hist_run<N>.npz).

ADC code widths. The VMM 10-bit ADC has a period-16 pattern: the code 16k is ~2.6 average codes wide, 16k+1 ~1.25,
the others ~0.85. The widths w[chip, code mod 16] are measured from the data (all over-threshold hits of the weekend
REF runs, codes 208..719, normalised to mean 1) and every position below is given on the LINEARISED scale
    L(code) = 16 * (code // 16) + sum_{j < code mod 16} w[j] + w[code mod 16] / 2        (centre of the code)
(no long-range change: a period is still 16). Without it the edges pile up on the multiples of 16.

Per (run or configuration, chip, channel) with at least --min-hits over-threshold hits:
    p1, p5     1 % and 5 % points of the hit spectrum (linear inside the code)
    e_mode     centre of the first peak of the width-corrected spectrum (3-code box): the maximum inside
               [p1 - 3, p1 + 20] codes, centroid of the codes above 70 % of it around the maximum. For a channel whose
               hits are noise at threshold (a spike: noise above an N-sigma threshold falls within sigma / N) this is
               the pdo of a pulse AT threshold (+ <~ 0.5 ADC).
    e_half     where that spectrum first reaches half of that maximum on the rising side. For a channel whose hits are a
               smooth pulse-height spectrum cut by the threshold this is the 50 % point.
    w_rise     e_mode - p1 (the sharpness; ~2.3 sigma of the edge)
    f_peak     share of the channel's hits below e_mode + 2 * (e_mode - e_half) + 2 (1 = pure noise spike)
    n0, nb_med, nb_mad   flag-0 (neighbour) read-outs: number, median, 1.4826 * MAD on the linearised scale
and the applied settings (sdt of the chip, trim sd, mask sm, sg).

Outputs (OUT_DIR): dnl.csv, edges_run.csv, edges_cfg.csv (runs of the same cfg_* name summed first; runs 231-267,
which reuse the weekend names, are grouped apart as '<cfg>@pre'), and
spectra_cfg.npz (summed H1 of every configuration with --keep regex, chips 0-19) for the plots.

Usage: det2_audit_calib_edges.py HIST_DIR OUT_DIR [--min-hits 300] [--keep 'gscan|bscan|trimmed_Km18_v1_hvm|adwk2']
"""
import argparse
import csv
import glob
import os
import re

import numpy as np

REF = 'cfg_gain4.5_peaktime200_opt_cosmic_trimmed_Km18_v1_hvm'


def lin_tables(w):
    """w[32,16] -> centre L[32,1024] and lower boundary B[32,1025] of every code on the linearised scale"""
    L = np.zeros((32, 1024)); B = np.zeros((32, 1025))
    for v in range(32):
        cw = np.concatenate([[0.0], np.cumsum(w[v])])
        for k in range(64):
            B[v, 16 * k:16 * k + 16] = 16 * k + cw[:16]
            L[v, 16 * k:16 * k + 16] = 16 * k + cw[:16] + w[v] / 2
        B[v, 1024] = 1024.0
    return L, B


def pct(h, Bv, q):
    """q-quantile of the histogram h on the linearised scale (linear inside the code)"""
    c = np.cumsum(h)
    n = c[-1]
    i = int(np.searchsorted(c, q * n))
    i = min(i, len(h) - 1)
    prev = c[i - 1] if i > 0 else 0
    f = (q * n - prev) / max(h[i], 1)
    return Bv[i] + f * (Bv[i + 1] - Bv[i]), i


def estimators(h, wv, Lv, Bv):
    h = h.astype(float).copy()
    h[1023] = 0                                    # saturated hits carry no edge information
    n = h.sum()
    p1, i1 = pct(h, Bv, 0.01)
    p5, _ = pct(h, Bv, 0.05)
    d = h / np.tile(wv, 64)
    ds = np.convolve(d, np.ones(3) / 3, mode='same')
    lo, hi = max(i1 - 3, 1), min(i1 + 21, 1022)
    k = lo + int(np.argmax(ds[lo:hi]))
    pk = ds[k]
    a, b = k, k
    while a - 1 >= lo and ds[a - 1] > 0.7 * pk:
        a -= 1
    while b + 1 < hi and ds[b + 1] > 0.7 * pk:
        b += 1
    ww = ds[a:b + 1]
    e_mode = float((ww * Lv[a:b + 1]).sum() / ww.sum())
    j = k
    while j > 0 and ds[j] > 0.5 * pk:
        j -= 1
    if ds[j + 1] > ds[j]:
        e_half = Lv[j] + (0.5 * pk - ds[j]) / (ds[j + 1] - ds[j]) * (Lv[j + 1] - Lv[j])
    else:
        e_half = Lv[j]
    cut = e_mode + 2 * (e_mode - e_half) + 2
    f_peak = float(h[:int(np.searchsorted(Lv, cut))].sum() / n)
    return dict(p1=p1, p5=p5, e_mode=e_mode, e_half=float(e_half), w_rise=e_mode - p1, f_peak=f_peak)


def nb_stats(h, Lv):
    n = h.sum()
    if n < 30:
        return dict(n0=int(n), nb_med='', nb_mad='')
    c = np.cumsum(h)
    med = Lv[int(np.searchsorted(c, 0.5 * n))]
    dev = np.abs(Lv - med)
    o = np.argsort(dev)
    cm = np.cumsum(h[o])
    mad = dev[o][int(np.searchsorted(cm, 0.5 * n))]
    return dict(n0=int(n), nb_med=round(float(med), 2), nb_mad=round(1.4826 * float(mad), 2))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('hist_dir'); ap.add_argument('out_dir')
    ap.add_argument('--min-hits', type=int, default=300)
    ap.add_argument('--keep', default='gscan|bscan|trimmed_Km18_v1_hvm|adwk2|adwk1')
    a = ap.parse_args()
    files = sorted(glob.glob(os.path.join(a.hist_dir, 'hist_run*.npz')),
                   key=lambda f: int(re.search(r'run(\d+)', f)[1]))
    # 1. code widths per chip from the weekend REF runs
    acc = np.zeros((32, 1024))
    meta = {}
    for f in files:
        Z = np.load(f)
        r = int(Z['run']); cfg = str(Z['cfg'])
        meta[f] = (r, cfg)
        if cfg == REF and 268 <= r <= 390:
            acc += Z['H1'].sum(1)
    w = np.ones((32, 16))
    for v in range(32):
        x = acc[v, 208:720].reshape(-1, 16).sum(0)
        if x.sum() > 20000:
            w[v] = x / x.sum() * 16
    with open(os.path.join(a.out_dir, 'dnl.csv'), 'w', newline='') as fh:
        cw = csv.writer(fh)
        cw.writerow(['vmm'] + [f'w{j}' for j in range(16)])
        for v in range(20):
            cw.writerow([v] + [round(x, 4) for x in w[v]])
    L, B = lin_tables(w)
    np.save(os.path.join(a.out_dir, 'lin_centres.npy'), L[:20])

    cols = ['run', 'cfg', 'n_runs', 'vmm', 'ch', 'sg', 'sdt', 'sd', 'sm', 'n1', 'p1', 'p5', 'e_half', 'e_mode',
            'w_rise', 'f_peak', 'sat', 'n0', 'nb_med', 'nb_mad']

    def rows_of(tag, cfg, nruns, H1, H0, conf):
        out = []
        for v in range(2, 20):
            for c in range(64):
                h = H1[v, c]
                n = int(h.sum())
                n0 = int(H0[v, c].sum())
                if n < a.min_hits and n0 < 30:
                    continue
                row = dict(run=tag, cfg=cfg, n_runs=nruns, vmm=v, ch=c, sg=int(conf['sg'][v]), sdt=int(conf['sdt'][v]),
                           sd=int(conf['sd'][v, c]), sm=int(conf['sm'][v, c]), n1=n,
                           sat=round(float(h[1023]) / max(n, 1), 4))
                if n - h[1023] >= a.min_hits:
                    row.update({k: round(x, 3) for k, x in estimators(h, w[v], L[v], B[v]).items()})
                row.update(nb_stats(H0[v, c].astype(float), L[v]))
                out.append(row)
        return out

    groups, keep = {}, {}
    with open(os.path.join(a.out_dir, 'edges_run.csv'), 'w', newline='') as fh:
        cw = csv.DictWriter(fh, fieldnames=cols)
        cw.writeheader()
        for f in files:
            Z = np.load(f)
            r, cfg = meta[f]
            if not bool(Z['has_config']):
                print(f'run {r}: no applied config, skipped', flush=True)
                continue
            H1, H0 = Z['H1'].astype(np.int64), Z['H0'].astype(np.int64)
            conf = {k: Z[k] for k in ('sg', 'sdt', 'sd', 'sm')}
            cw.writerows(rows_of(r, cfg, 1, H1, H0, conf))
            if 231 <= r <= 267:                 # same names as the weekend, taken before it: kept apart
                cfg = cfg + '@pre'
            g = groups.setdefault(cfg, dict(H1=0, H0=0, runs=[], conf=conf))
            same = all(np.array_equal(g['conf'][k], conf[k]) for k in conf)
            if not same:
                print(f'run {r} {cfg}: settings differ from the first run of this configuration name', flush=True)
            # memory: ~150 configuration names; keep chips 0-19 as uint32, the flag-0 sum only where there is any
            g['H1'] = g['H1'] + H1[:20].astype(np.uint32)
            if H0.any():
                g['H0'] = g['H0'] + H0[:20].astype(np.uint32)
            g['runs'].append(r)
            print(f'run {r} {cfg} done', flush=True)
    with open(os.path.join(a.out_dir, 'edges_cfg.csv'), 'w', newline='') as fh:
        cw = csv.DictWriter(fh, fieldnames=cols)
        cw.writeheader()
        for cfg, g in groups.items():
            H0 = g['H0'] if isinstance(g['H0'], np.ndarray) else np.zeros((20, 64, 1024), np.uint32)
            cw.writerows(rows_of('+'.join(map(str, g['runs'])), cfg, len(g['runs']), g['H1'], H0, g['conf']))
            if re.search(a.keep, cfg):
                keep[cfg] = g['H1']
            else:
                g['H1'] = None
    names = sorted(keep)
    np.savez_compressed(os.path.join(a.out_dir, 'spectra_cfg.npz'), cfgs=np.array(names),
                        H1=np.stack([keep[k] for k in names]), w=w[:20],
                        runs=np.array(['+'.join(map(str, groups[k]['runs'])) for k in names]))
    print('configurations', len(groups), 'kept spectra', len(names))


if __name__ == '__main__':
    main()
