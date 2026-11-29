#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""VMM threshold on the scale of the muon pulse height, per channel and configuration (det2 audit, 29 Nov 2026).

x = (e - b) / (S)   with, all in pdo ADC on the linearised code scale (det2_audit_calib_edges.py):
    e   threshold edge of the channel = centre of the noise spike of its all-hits spectrum (e_mode)
    b   pedestal = pdo of a pulse of zero height on that channel in that configuration
    S   muon scale = median of (max-pad ADC - b) of the found muons whose largest pad is on the same chip

How b is obtained (the pedestal is NOT assumed):
  1. threshold lever. Per channel the edge follows the threshold linearly, e = c + s * V_thr, over the 4-6 Nov K scan
     (runs 179-230, global threshold moved by -18..+64 DAC) and over the 13 weekend configurations (4 gains). V_thr and
     the channel's analog baseline V_base are the hybrid-monitor readings of the calibration maps ('mV, hybrid ADC'),
     moved to each run's sdt / trim with the measured mV per sdt and per trim step (build_thr.py model). The lever
     pedestal of a channel in a configuration is the edge slid down by the set distance:
         b_lever = e - s * dist_mV          (dist_mV = V_thr - V_base, the 'T_set' of the earlier work)
  2. offset Delta between the lever pedestal and the pedestal seen by real pulses, b = b_lever - Delta. It is measured
     where a direct pedestal exists: (a) pulser-triggered neighbour read-outs of 16 Nov on chips 2 and 3 (the
     neighbour of a pulsed channel is read out below threshold; extrapolated to zero pulse height), (b) the same test
     pulse at gain 4.5 and 9.0 on one channel of 11 chips (pedestal = (r A45 - A9) / (r - 1), r = gain ratio).
     Delta is one number for all channels (--delta, with the range --delta-lo .. --delta-hi as the systematic).
  The noise-triggered neighbour read-outs of October (the old 'baseline 50-60 ADC') are shown but not used: they sit
  6-17 ADC above the pulser-triggered ones and move with the threshold (correlated noise fires the neighbour's
  trigger when the neighbour itself is high).

Outputs (OUT_DIR): channel_calib.csv, chip_calib.csv, x_channels.csv, x_summary.csv, pedestal_methods.csv,
summary.txt, fig_*.png.

Usage (from $W, env.sh):
    det2_audit_calib_x.py CALIB_DIR results/current/thr.csv pseudo/chunks.json OUT_DIR [--delta 4.5 --delta-lo 1 --delta-hi 8]
"""
import argparse
import json
import os
import re

import numpy as np
import pandas as pd

NAME = {3: 'P2_IN', 2: 'P2_MID', 1: 'P2_OUT'}
CHIPS = {'P2_IN': range(2, 8), 'P2_MID': range(8, 14), 'P2_OUT': range(14, 20)}
CHAMBER = {v: k for k, r in CHIPS.items() for v in r}
PROBE = {3: 'P2_IN', 2: 'P2_MID', 1: 'P2_OUT'}
REF = 'cfg_gain4.5_peaktime200_opt_cosmic_trimmed_Km18_v1_hvm'
OLD_PED, OLD_ADC_PER_MV = 40.0, 1.07


def label(cfg):
    g = re.search(r'gain([0-9.]+)', cfg)[1]
    t = re.sub(r'^cfg_gain[0-9.]+_peaktime200_opt_cosmic_', '', cfg).replace('_hvm', '').replace('_v1', '')
    if t.startswith('trimmed'):
        return f'g{g} REF'
    m = re.search(r'hvon(\d+)', t)
    return f'g{g} R{m[1]}' + ('' if 'gscan' in t or 'bscan' in t else ' ' + t)


def robust_line(x, y, nit=3, floor=1.5):
    """trimmed least squares y = i + s x; returns s, i, rms of the kept points, kept mask"""
    ok = np.ones(len(x), bool)
    s = i = np.nan
    for _ in range(nit):
        if ok.sum() < 3 or np.ptp(x[ok]) < 1e-6:
            break
        s, i = np.polyfit(x[ok], y[ok], 1)
        res = y - (i + s * x)
        sd = max(floor, 1.4826 * np.median(np.abs(res[ok] - np.median(res[ok]))))
        ok = np.abs(res) < 3.5 * sd
    res = y - (i + s * x)
    return s, i, float(np.sqrt(np.mean(res[ok] ** 2))) if ok.any() else np.nan, ok


def wquant(x, w, q):
    x, w = np.asarray(x, float), np.asarray(w, float)
    m = np.isfinite(x) & (w > 0)
    if not m.any():
        return [np.nan] * len(q)
    o = np.argsort(x[m])
    xs, cw = x[m][o], np.cumsum(w[m][o])
    return [float(xs[min(np.searchsorted(cw, qq * cw[-1]), len(xs) - 1)]) for qq in q]


def mode_of(a):
    """mode of a pulse-height sample: maximum of the histogram in bins of median/10, 3-bin box"""
    a = a[np.isfinite(a)]
    if len(a) < 100:
        return np.nan
    w = np.median(a) / 10
    h, e = np.histogram(a, np.arange(0, np.percentile(a, 95), w))
    hs = np.convolve(h, np.ones(3) / 3, mode='same')
    k = int(np.argmax(hs))
    return float(0.5 * (e[k] + e[k + 1]))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('calib'); ap.add_argument('thr'); ap.add_argument('chunks'); ap.add_argument('out')
    ap.add_argument('--delta', type=float, default=4.5)
    ap.add_argument('--delta-lo', type=float, default=1.0)
    ap.add_argument('--delta-hi', type=float, default=8.0)
    ap.add_argument('--no-plots', action='store_true')
    a = ap.parse_args()
    C, O = a.calib, a.out
    log = []

    def say(*x):
        s = ' '.join(str(v) for v in x)
        print(s, flush=True)
        log.append(s)

    L = np.load(f'{C}/lin_centres.npy')
    Wd = pd.read_csv(f'{C}/dnl.csv').set_index('vmm').values
    chunks = json.load(open(a.chunks))

    # ---------------------------------------------------------------- thresholds in mV
    T = pd.read_csv(a.thr)
    T['cfg'] = T.run.astype(str).map(lambda r: chunks[r]['cfg'])
    T = T.drop_duplicates(['cfg', 'vmm', 'ch'])[['cfg', 'vmm', 'ch', 'threshold_mV', 'baseline_mV', 'dist_mV']]
    m1 = json.load(open(f'{C}/trim_work_extract/map_Km18_i5.json'))
    m2 = json.load(open(f'{C}/trim_work_extract/map_Km18_i5_unmasked.json'))
    kcal = {int(c): abs(d['mV_per_sdt']) for c, d in json.load(open(f'{C}/trim_work_extract/sdtcal.json'))['fit'].items()}

    def kref(v, c):
        for M in (m1, m2):
            b = M['baseline'].get(str(v), {}).get(str(c)); t = M['threshold'].get(str(v), {}).get(str(c))
            if b is not None and t is not None and 120 < b < 220:
                return b, t, int(M['sdt'][str(v)])
        return None

    # ---------------------------------------------------------------- edges
    ER = pd.read_csv(f'{C}/edges_run.csv', low_memory=False)
    EK = ER[ER.cfg.str.contains('adwk2') & ER.e_mode.notna() & (ER.sm != 1) & (ER.n1 >= 300)].copy()
    EC = pd.read_csv(f'{C}/edges_cfg.csv', low_memory=False)
    EC = EC[EC.cfg.str.contains('_hvm') & ~EC.cfg.str.contains('@pre') & ~EC.cfg.str.contains('_tp')].copy()
    EC = EC.merge(T, on=['cfg', 'vmm', 'ch'], how='left')
    EC['good_thr'] = EC.dist_mV.notna() & (EC.dist_mV > 2) & (EC.baseline_mV > 120) & (EC.baseline_mV < 220)
    cfgs = sorted(EC.cfg.unique(), key=lambda c: (float(re.search(r'gain([0-9.]+)', c)[1]), 'trimmed' not in c,
                                                  -int((re.search(r'hvon(\d+)', c) or [0, 0])[1])))
    say('weekend configurations:', ', '.join(label(c) for c in cfgs))

    # ---------------------------------------------------------------- per-channel lever fits
    rows = []
    wk = {k: g for k, g in EC[EC.good_thr & EC.e_mode.notna() & (EC.sm != 1)].groupby(['vmm', 'ch'])}
    kk = {k: g for k, g in EK.groupby(['vmm', 'ch'])}
    for v in range(2, 20):
        for c in range(64):
            r = dict(vmm=v, ch=c)
            ref = kref(v, c)
            xa, ya = [], []
            g = kk.get((v, c))
            if ref is not None and g is not None and g.sdt.nunique() >= 5:
                b0, t0, s0 = ref
                d = (t0 - b0) + (g.sdt.values - s0) * kcal[v]
                s, i, rms, ok = robust_line(d, g.e_mode.values)
                r.update(sK=s, bK=i, rmsK=rms, nK=int(ok.sum()), dK_min=float(d.min()), dK_max=float(d.max()),
                         baseK_mV=b0)
                for est in ('e_half', 'p1'):
                    s_, i_, _, _ = robust_line(d, g[est].values)
                    r[f'sK_{est}'], r[f'bK_{est}'] = s_, i_
                xa += list(b0 + d); ya += list(g.e_mode.values)
            w = wk.get((v, c))
            if w is not None and len(w) >= 4:
                s, i, rms, ok = robust_line(w.threshold_mV.values, w.e_mode.values)
                r.update(sW=s, cW=i, rmsW=rms, nW=int(ok.sum()))
                w45 = w[w.cfg.str.contains('gain4.5')]
                if len(w45) >= 3 and np.ptp(w45.threshold_mV.values) >= 4:
                    r['sW45'] = np.polyfit(w45.threshold_mV.values, w45.e_mode.values, 1)[0]
                xa += list(w.threshold_mV.values); ya += list(w.e_mode.values)
            if len(xa) >= 6:
                s, i, rms, ok = robust_line(np.array(xa), np.array(ya))
                r.update(s_abs=s, c_abs=i, rms_abs=rms, n_abs=int(ok.sum()))
            rows.append(r)
    CC = pd.DataFrame(rows)
    for col in ('sK', 'bK', 'rmsK', 'nK', 'sW', 'sW45', 's_abs', 'c_abs', 'rms_abs', 'sK_e_half', 'bK_e_half',
                'sK_p1', 'bK_p1', 'rmsW', 'cW'):
        if col not in CC:
            CC[col] = np.nan
    okK = CC.sK.between(0.7, 1.6) & (CC.rmsK < 3) & (CC.nK >= 8)
    okA = CC.s_abs.between(0.7, 1.6) & (CC.rms_abs < 4)
    chip_s = CC[okK].groupby('vmm').sK.median()
    CC['s'] = np.where(okK, CC.sK, np.where(okA, CC.s_abs, CC.vmm.map(chip_s)))
    CC['s_src'] = np.where(okK, 'K scan', np.where(okA, 'K scan + weekend', 'chip median'))
    CC.round(4).to_csv(f'{O}/channel_calib.csv', index=False)
    say(f'slope source: {CC.s_src.value_counts().to_dict()}')

    # ---------------------------------------------------------------- per (cfg, channel) table
    X = EC.merge(CC[['vmm', 'ch', 's', 's_src', 'c_abs', 's_abs', 'bK', 'sK', 'baseK_mV']], on=['vmm', 'ch'], how='left')
    X['lab'] = X.cfg.map(label)
    X['gain'] = X.cfg.str.extract(r'gain([0-9.]+)')[0].astype(float)
    X['chamber'] = X.vmm.map(CHAMBER)
    X['usable'] = X.good_thr & X.e_mode.notna() & (X.sm != 1) & X.s.notna()
    X['b_lever'] = np.where(X.usable, X.e_mode - X.s * X.dist_mV, np.nan)
    X['b_abs'] = X.c_abs + X.s_abs * X.baseline_mV                      # the fitted line at the channel's baseline
    X['b_K'] = X.bK + X.sK * (X.baseline_mV - X.baseK_mV)                # K-scan line moved with the baseline
    X['b'] = X.b_lever - a.delta
    X['sigma_b'] = np.sqrt(((a.delta_hi - a.delta_lo) / 2) ** 2 + (X.b_lever - X.b_abs).fillna(0) ** 2)
    bmap = {(c, v, ch): b for c, v, ch, b in zip(X.cfg, X.vmm, X.ch, X.b_lever) if np.isfinite(b)}
    emap = {(c, v, ch): e for c, v, ch, e in zip(X.cfg, X.vmm, X.ch, X.e_mode) if np.isfinite(e)}

    # ---------------------------------------------------------------- muons
    Z = np.load(f'{C}/muons.npz')
    R = Z['rows']; cols = list(Z['cols']); run_cfg = json.loads(str(Z['cfg']))
    ix = {c: i for i, c in enumerate(cols)}
    rng = np.random.default_rng(7)
    mu = pd.DataFrame({k: R[:, ix[k]] for k in ('run', 'probe', 'cls', 'pv', 'pc', 'mv', 'mc', 'amax', 'npad', 'own')})
    for k in mu:
        mu[k] = mu[k].astype(int)
    mu['cfg'] = mu.run.astype(str).map(run_cfg)
    mu = mu[~mu.cfg.str.contains('_tp')].copy()
    mu['chamber'] = mu.probe.map(PROBE)
    found = mu.amax >= 0
    al = np.full(len(mu), np.nan)
    v_, a_ = mu.mv.values, mu.amax.values
    f_ = found.values
    al[f_] = L[v_[f_], a_[f_]] + (rng.random(f_.sum()) - 0.5) * Wd[v_[f_], a_[f_] % 16]
    al[f_ & (a_ >= 1023)] = 1100.0                                   # saturated: above everything
    mu['alin'] = al
    mu['bl'] = [bmap.get(k, np.nan) for k in zip(mu.cfg, mu.mv, mu.mc)]
    mu['em'] = [emap.get(k, np.nan) for k in zip(mu.cfg, mu.mv, mu.mc)]
    mu['A0'] = mu.alin - mu.bl                                       # pulse height above the LEVER pedestal
    mu['found'] = found
    n_nob = int((found & mu.bl.isna()).sum())
    say(f'muon rows (class >= probe_silent, no pulser runs): {len(mu)}, found {int(found.sum())}, '
        f'found on a channel without a lever pedestal: {n_nob}')

    # ---------------------------------------------------------------- Delta: direct pedestals
    ped = []
    # (a) pulser-triggered neighbours, chips 2 and 3
    P = f'{C}/trim_work_extract/pulsercheck/tp1/'
    pf = {40: 'p2b-config-cern-ext_gain4.5_peaktime200_opt_cosmic_pulsercheck_Km18i5_c2c3_p0_a40.ped.json',
          80: 'p2b-config-cern-ext_gain4.5_peaktime200_opt_cosmic_pulsercheck_Km18i5_c2c3_sdtp40_p0_a80.ped.json',
          160: 'p2b-config-cern-ext_gain4.5_peaktime200_opt_cosmic_pulsercheck_Km18i5_c2c3_sdtp40_p0_a160.ped.json'}
    nbr = []
    if all(os.path.exists(P + f) for f in pf.values()):
        D = {k: json.load(open(P + f)) for k, f in pf.items()}
        for chip in ('2', '3'):
            pulsed = set(D[40]['chips'][chip]['pulsed'])
            for c in range(64):
                if c in pulsed:
                    continue
                y = []
                for k in (40, 80, 160):
                    x = D[k]['chips'][chip]['channels'].get(str(c), {}).get('nb', {})
                    if x.get('n', 0) > 1000 and x.get('median', 0) > 10:
                        y.append(x['mean'])
                if len(y) == 3:
                    sl, ic = np.polyfit([40, 80, 160], y, 1)
                    nbr.append(dict(vmm=int(chip), ch=c, nb0=ic, nb40=y[0], nb_slope=sl))
    NB = pd.DataFrame(nbr)
    d_nb = {}
    if len(NB):
        NB = NB.merge(CC[['vmm', 'ch', 'bK', 'bK_e_half', 'bK_p1', 'sK']], on=['vmm', 'ch'])
        NB = NB[NB.sK.between(0.7, 1.6)]
        for v, g in NB.groupby('vmm'):
            d = g.bK - g.nb0
            d_nb[v] = (float(d.median()), float(1.25 * d.std() / np.sqrt(len(d))), len(d), float(d.std()))
            say(f'pulser-neighbour pedestal, chip {v}: {len(g)} channels, direct median {g.nb0.median():.1f} ADC; '
                f'lever (K scan, e_mode) - direct = {d.median():+.1f} +- {d_nb[v][1]:.1f} (per-channel rms {d.std():.1f}); '
                f'with e_half {np.median(g.bK_e_half - g.nb0):+.1f}, with p1 {np.median(g.bK_p1 - g.nb0):+.1f}')
            ped.append(dict(method='pulser-triggered neighbour read-out (16 Nov), amp->0', vmm=v, n_ch=len(g),
                            pedestal=round(float(g.nb0.median()), 2), lever_minus_this=round(float(d.median()), 2)))
    # (b) pulser at gain 4.5 and 9
    TP = {'A45': (270, 310, 342, 382), 'B45': (298, 330, 370), 'A9': (283, 315, 355, 387), 'B9': (285, 325, 357)}
    PCH = {'A': [(2, 31), (5, 31), (8, 31), (11, 31), (14, 31), (17, 31)],
           'B': [(3, 31), (6, 31), (12, 31), (15, 31), (18, 31), (9, 48)]}
    pk = {}
    for k, runs in TP.items():
        for r in runs:
            f = f'{C}/hist/hist_run{r}.npz'
            if not os.path.exists(f):
                continue
            H = np.load(f)['H1']
            for (v, c) in PCH[k[0]]:
                h = H[v, c].astype(float)
                if h.sum() < 1e6:
                    continue
                d = h / np.tile(Wd[v], 64)
                q = int(np.argmax(np.convolve(d, np.ones(3) / 3, mode='same')[:1020]))
                lo, hi = max(q - 12, 0), q + 13
                w = d[lo:hi]
                if h[lo:hi].sum() / h.sum() < 0.25:
                    continue
                pk.setdefault((v, c, k[1:]), []).append(float((w * L[v, lo:hi]).sum() / w.sum()))
    refc = {'45': REF, '9': 'cfg_gain9.0_peaktime200_opt_cosmic_gscan_hvon10_hvm'}
    pl = []
    for (v, c) in PCH['A'] + PCH['B']:
        if (v, c, '45') in pk and (v, c, '9') in pk:
            A45, A9 = np.mean(pk[(v, c, '45')]), np.mean(pk[(v, c, '9')])
            sp = max(np.std(pk[(v, c, '45')]), np.std(pk[(v, c, '9')]))
            b45, b9 = bmap.get((refc['45'], v, c), np.nan), bmap.get((refc['9'], v, c), np.nan)
            rec = dict(vmm=v, ch=c, A45=A45, A9=A9, run_spread=sp, b_lever45=b45, b_lever9=b9)
            for r in (2.0, 1.9, 2.1):
                rec[f'b_r{r}'] = (r * A45 - A9) / (r - 1)                       # same pedestal at both gains
                rec[f'delta_r{r}'] = ((A9 - b9) - r * (A45 - b45)) / (r - 1)    # with each gain's lever pedestal
            pl.append(rec)
    PL = pd.DataFrame(pl)
    if len(PL):
        PL = PL[PL.run_spread < 2]
        PL.round(2).to_csv(f'{O}/pulser_gain_lever.csv', index=False)
        d = PL['delta_r2.0'].dropna()
        say(f'pulser gain lever (same test pulse at gain 4.5 and 9.0, {len(PL)} channels, chips '
            f'{sorted(PL.vmm.tolist())}): pedestal for r = 2: median {PL["b_r2.0"].median():.1f} ADC '
            f'(16-84 %: {PL["b_r2.0"].quantile(.16):.1f}-{PL["b_r2.0"].quantile(.84):.1f}); lever - pulser = '
            f'{d.median():+.1f} +- {1.25 * d.std() / np.sqrt(len(d)):.1f} (rms {d.std():.1f}); for r = 1.9 / 2.1: '
            f'{PL["delta_r1.9"].median():+.1f} / {PL["delta_r2.1"].median():+.1f}')
        for _, r in PL.iterrows():
            ped.append(dict(method='pulser gain lever 4.5 vs 9.0 (r = 2)', vmm=int(r.vmm), n_ch=1,
                            pedestal=round(r['b_r2.0'], 2), lever_minus_this=round(r['delta_r2.0'], 2)))
    # (c) October noise-triggered neighbour read-outs (shown, not used)
    SN = ER[ER.run.astype(str).isin([str(r) for r in (28, 29, 30, 31, 32)]) & (ER.n0 >= 200) & (ER.nb_med > 15)]
    SN = SN.groupby(['vmm', 'ch']).nb_med.median().reset_index()
    SN = SN.merge(X[X.cfg == REF][['vmm', 'ch', 'b_lever']], on=['vmm', 'ch'])
    for v, g in SN.groupby('vmm'):
        if len(g) >= 5:
            ped.append(dict(method='noise-triggered neighbour read-out (23 Oct, HV off) - NOT a pedestal', vmm=v,
                            n_ch=len(g), pedestal=round(float(g.nb_med.median()), 2),
                            lever_minus_this=round(float((g.b_lever - g.nb_med).median()), 2)))
    for v, g in X[(X.cfg == REF) & X.usable].groupby('vmm'):
        ped.append(dict(method='threshold lever (b_lever, REF)', vmm=v, n_ch=len(g),
                        pedestal=round(float(g.b_lever.median()), 2), lever_minus_this=0.0))
    PED = pd.DataFrame(ped)
    PED.to_csv(f'{O}/pedestal_methods.csv', index=False)

    # ---------------------------------------------------------------- muon scale and x
    out_rows, sm_rows = [], []
    npred = mu.groupby(['cfg', 'pv', 'pc']).size()
    nmax = mu[found].groupby(['cfg', 'mv', 'mc']).size()
    med_ch = mu[found].groupby(['cfg', 'mv', 'mc']).A0.median()
    med_raw_ch = mu[found].groupby(['cfg', 'mv', 'mc']).alin.median()
    X['n_pred'] = [int(npred.get(k, 0)) for k in zip(X.cfg, X.vmm, X.ch)]
    X['n_muons'] = [int(nmax.get(k, 0)) for k in zip(X.cfg, X.vmm, X.ch)]
    X['m_median'] = [med_raw_ch.get(k, np.nan) if nmax.get(k, 0) >= 20 else np.nan for k in zip(X.cfg, X.vmm, X.ch)]
    chipS = {}
    for (cfg, v), g in mu[found & mu.A0.notna()].groupby(['cfg', 'mv']):
        chipS[(cfg, v)] = (float(g.A0.median()), mode_of(g.A0.values), len(g), float(g.alin.median()))
    X['S0_chip'] = [chipS.get(k, (np.nan,) * 4)[0] for k in zip(X.cfg, X.vmm)]         # above the lever pedestal
    X['S0_chip_mode'] = [chipS.get(k, (np.nan,) * 4)[1] for k in zip(X.cfg, X.vmm)]
    X['n_chip'] = [chipS.get(k, (np.nan, np.nan, 0))[2] for k in zip(X.cfg, X.vmm)]
    X['m_chip_median'] = [chipS.get(k, (np.nan,) * 4)[3] for k in zip(X.cfg, X.vmm)]
    X['thr_adc'] = X.s * X.dist_mV                                                     # e - b_lever

    def xcol(d):
        return (X.thr_adc + d) / (X.S0_chip + d)
    X['x'] = xcol(a.delta); X['x_lo'] = xcol(a.delta_lo); X['x_hi'] = xcol(a.delta_hi)
    X['x_lever'] = xcol(0.0)
    X['m_mode_chip'] = X.S0_chip_mode + X.b_lever                                      # mode on the raw ADC scale
    X['x_own'] = np.where(X.n_muons >= 30, (X.thr_adc + a.delta) /
                          (pd.Series([med_ch.get(k, np.nan) for k in zip(X.cfg, X.vmm, X.ch)]) + a.delta).values, np.nan)
    X['x_old'] = OLD_ADC_PER_MV * X.dist_mV / (X.m_chip_median - OLD_PED)              # T_set * 1.07 / (m - 40)
    keep = ['cfg', 'lab', 'gain', 'chamber', 'vmm', 'ch', 'sm', 'sd', 'sdt', 'n1', 'e_mode', 'e_half', 'p1', 'w_rise',
            'f_peak', 'threshold_mV', 'baseline_mV', 'dist_mV', 's', 's_src', 'b_lever', 'b_abs', 'b', 'sigma_b',
            'thr_adc', 'm_median', 'n_muons', 'n_pred', 'm_chip_median', 'm_mode_chip', 'S0_chip', 'S0_chip_mode',
            'n_chip', 'x', 'x_lo', 'x_hi', 'x_lever', 'x_own', 'x_old', 'usable']
    X[keep].rename(columns={'dist_mV': 'T_set_mV', 'n1': 'n_hits'}).round(4).to_csv(f'{O}/x_channels.csv', index=False)

    for cfg in cfgs:
        for cham in ('P2_MID', 'P2_IN', 'P2_OUT'):
            g = X[(X.cfg == cfg) & (X.chamber == cham)]
            u = g[g.usable & g.x.notna()]
            mm = mu[(mu.cfg == cfg) & (mu.chamber == cham)]
            f = mm[mm.found & mm.A0.notna()]
            ntag, nf = len(mm), int(mm.found.sum())
            nsil = int((mm.cls == 3).sum())                          # class probe_silent of the ntuple
            if not len(u) or len(f) < 200:
                continue
            S0 = float(f.A0.median())
            # amplitude exceeded by half of (found + silent) muons: the median of the FULL spectrum if every silent
            # muon is a pulse below threshold (the hypothesis under test); the other classes are left out
            q_all = 1 - 0.5 * (nf + nsil) / max(nf, 1)
            S0_all = float(f.A0.quantile(q_all)) if 0 < q_all < 1 else np.nan
            rec = dict(cfg=cfg, lab=label(cfg), chamber=cham, gain=float(g.gain.iloc[0]),
                       n_tagged=ntag, n_found=nf, n_silent=nsil, found_frac=nf / ntag,
                       silent_frac=nsil / max(nf + nsil, 1), n_ch=len(g), n_ch_usable=len(u),
                       pred_weight_usable=float(u.n_pred.sum() / max(g.n_pred.sum(), 1)),
                       T_set_mV=wquant(u.dist_mV, u.n_pred, [.5])[0], e_adc=wquant(u.e_mode, u.n_pred, [.5])[0],
                       b_lever=wquant(u.b_lever, u.n_pred, [.5])[0], thr_adc_lever=wquant(u.thr_adc, u.n_pred, [.5])[0],
                       m_median_raw=float(f.alin.median()), S_found_lever=S0, S_mode_lever=mode_of(f.A0.values),
                       S_all_lever=S0_all, sat_frac=float((f.alin > 1050).mean()))
            for tag, d in (('', a.delta), ('_dlo', a.delta_lo), ('_dhi', a.delta_hi), ('_lever', 0.0)):
                xx = (u.thr_adc + d) / (u.S0_chip + d)
                q = wquant(xx, u.n_pred, [.16, .5, .84])
                rec[f'x{tag}'] = q[1]
                if tag == '':
                    rec['x_16'], rec['x_84'] = q[0], q[2]
                rec[f'x_cham{tag}'] = wquant((u.thr_adc + d) / (S0 + d), u.n_pred, [.5])[0]
                rec[f'x_all{tag}'] = wquant((u.thr_adc + d) / (S0_all + d), u.n_pred, [.5])[0]
            rec['x_old_recipe'] = wquant(u.x_old, u.n_pred, [.5])[0]
            rec['S_over_T_old'] = 1 / rec['x_old_recipe']
            rec['adc_per_mV_implied'] = float(u.s.median())
            # low end of the found muons against the edge of their own channel
            dlt = (f.alin - f.em).dropna()
            rec['mu_below_edge_frac'] = float((dlt < -3).mean()) if len(dlt) else np.nan
            rec['mu_minus_edge_p01'] = float(dlt.quantile(.01)) if len(dlt) else np.nan
            # density of the found muons just above their channel's edge, and the loss if that density continued
            # flat down to zero pulse height (indicative: upper side; a density falling linearly to 0 gives half)
            dens = float(((dlt >= 2) & (dlt < 12)).sum() / 10.0)
            rec['dens_above_edge_per_adc'] = dens
            for tag, d in (('', a.delta), ('_dlo', a.delta_lo), ('_dhi', a.delta_hi)):
                lost = dens * (rec['thr_adc_lever'] + d)
                rec[f'loss_flat{tag}'] = lost / (len(f) + lost)
            for qq in (0.35, 0.40, 0.45):
                rec[f'S_q{int(qq * 100)}_lever'] = float(f.A0.quantile(qq))
            sm_rows.append(rec)
    SM = pd.DataFrame(sm_rows)
    SM.round(4).to_csv(f'{O}/x_summary.csv', index=False)

    # ---------------------------------------------------------------- chip table
    chip_rows = []
    for v in range(2, 20):
        c = CC[CC.vmm == v]
        g = X[(X.cfg == REF) & (X.vmm == v) & X.usable]
        rec = dict(vmm=v, chamber=CHAMBER[v], n_K=int(okK[CC.vmm == v].sum()),
                   s_K=c[okK[c.index]].sK.median(), s_K_16=c[okK[c.index]].sK.quantile(.16), s_K_84=c[okK[c.index]].sK.quantile(.84),
                   s_weekend=c[c.sW.between(0.5, 2)].sW.median(), s_weekend_g45=c[c.sW45.between(0.3, 2.5)].sW45.median(),
                   s_all=c[okA[c.index]].s_abs.median(), rms_K=c[okK[c.index]].rmsK.median(),
                   b_lever_REF=g.b_lever.median(), b_lever_16=g.b_lever.quantile(.16), b_lever_84=g.b_lever.quantile(.84),
                   b_REF=g.b.median(), b_lever_minus_abs=(g.b_lever - g.b_abs).median())
        for gg in (3.0, 6.0, 9.0):
            h = X[(X.gain == gg) & (X.vmm == v) & X.usable & X.lab.str.contains('R10')]
            rec[f'b_lever_g{gg}'] = h.b_lever.median()
            rec[f'baseline_mV_g{gg}'] = h.baseline_mV.median()
        rec['baseline_mV_REF'] = g.baseline_mV.median()
        chip_rows.append(rec)
    CH = pd.DataFrame(chip_rows)
    CH.round(3).to_csv(f'{O}/chip_calib.csv', index=False)

    # ---------------------------------------------------------------- summary text
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
    say('\nADC per mV (hybrid-monitor mV) from the edge against the threshold, median over the channels of a chip:')
    say(CH[['vmm', 'chamber', 'n_K', 's_K', 's_K_16', 's_K_84', 's_weekend', 's_weekend_g45', 's_all', 'rms_K']].round(3).to_string(index=False))
    for cham in ('P2_MID', 'P2_IN', 'P2_OUT'):
        c = CC[CC.vmm.isin(CHIPS[cham]) & okK]
        say(f'{cham}: ADC per mV = {c.sK.median():.3f} (16-84 % of channels {c.sK.quantile(.16):.3f}-{c.sK.quantile(.84):.3f}), '
            f'assumed before: {OLD_ADC_PER_MV}')
    say('\nlever pedestal per chip (median over channels; b = b_lever - Delta):')
    say(CH[['vmm', 'chamber', 'b_lever_REF', 'b_lever_16', 'b_lever_84', 'b_lever_g3.0', 'b_lever_g6.0', 'b_lever_g9.0',
            'baseline_mV_REF', 'baseline_mV_g9.0', 'b_lever_minus_abs']].round(1).to_string(index=False))
    say(f'\nDelta adopted: {a.delta} ADC (range {a.delta_lo} .. {a.delta_hi})')
    say('\nx per configuration and chamber (muon-weighted over the predicted pads):')
    show = SM[['lab', 'chamber', 'n_found', 'found_frac', 'T_set_mV', 'thr_adc_lever', 'b_lever', 'm_median_raw',
               'S_found_lever', 'S_mode_lever', 'x', 'x_16', 'x_84', 'x_dlo', 'x_dhi', 'x_lever', 'silent_frac', 'x_all',
               'x_all_dlo', 'x_all_dhi', 'x_old_recipe', 'S_over_T_old', 'loss_flat', 'loss_flat_dlo', 'loss_flat_dhi']]
    for cham in ('P2_MID', 'P2_IN', 'P2_OUT'):
        say(show[show.chamber == cham].round(3).to_string(index=False))
    with open(f'{O}/x_tables.txt', 'w') as fh:
        fh.write('\n'.join(log) + '\n')

    if a.no_plots:
        return
    plots(C, O, X, CC, CH, SM, PED, mu, cfgs, Wd, L, a, okK)


def plots(C, O, X, CC, CH, SM, PED, mu, cfgs, Wd, L, a, okK):
    okK = okK.copy()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    INK, MUTED, GRID = '#191919', '#666666', '#e4e4e4'
    COL = ['#257de0', '#f47230', '#00b894', '#6a4ce2']           # blue, orange, aqua, violet (fixed order: gain 3, 4.5, 6, 9)
    GC = {3.0: COL[0], 4.5: COL[1], 6.0: COL[2], 9.0: COL[3]}
    plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED,
                         'ytick.color': MUTED, 'axes.spines.top': False, 'axes.spines.right': False,
                         'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6, 'axes.axisbelow': True,
                         'legend.frameon': False, 'figure.facecolor': 'white', 'axes.facecolor': 'white',
                         'axes.titlesize': 10, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left'})

    # ---- 1. spectra of one channel at the four gains
    S = np.load(f'{C}/spectra_cfg.npz')
    names = list(S['cfgs'])
    pick = [c for c in cfgs if 'trimmed' in c or 'hvon10' in c and 'gain4.5' not in c]
    pick = sorted(pick, key=lambda c: float(re.search(r'gain([0-9.]+)', c)[1]))
    v, ch = 8, 40
    fig, axs = plt.subplots(1, len(pick), figsize=(3.6 * len(pick), 3.3), sharey=True)
    for ax, cfg in zip(axs, pick):
        h = S['H1'][names.index(cfg), v, ch].astype(float) / np.tile(Wd[v], 64)
        r = X[(X.cfg == cfg) & (X.vmm == v) & (X.ch == ch)].iloc[0]
        g = float(r.gain)
        lo, hi = int(r.b) - 25, int(r.e_mode + 0.6 * r.S0_chip + 40)
        ax.step(L[v, lo:hi], np.maximum(h[lo:hi], 0.5), where='mid', color=GC[g], lw=1.2)
        ax.set_yscale('log')
        ax.axvline(r.e_mode, color=INK, lw=1); ax.axvline(r.b, color=INK, lw=1, ls='--')
        ax.axvspan(r.b_lever - a.delta_hi, r.b_lever - a.delta_lo, color=MUTED, alpha=0.15, lw=0)
        ax.axvline(r.b + r.S0_chip + a.delta, color=MUTED, lw=1, ls=':')
        ax.set_title(f'{label(cfg)}: T_set {r.dist_mV:.0f} mV, x = {r.x:.2f}')
        ax.text(r.e_mode + 1, 0.93, f'edge {r.e_mode:.0f}', transform=ax.get_xaxis_transform(), color=INK, fontsize=8)
        ax.text(r.b + 1.5, 0.80, f'pedestal {r.b:.0f}', transform=ax.get_xaxis_transform(), color=INK, fontsize=8, ha='left')
        ax.text(r.b + r.S0_chip + a.delta - 1, 0.93, 'chip muon\nmedian', transform=ax.get_xaxis_transform(),
                color=MUTED, fontsize=8, ha='right', va='top')
        ax.set_xlabel('pdo ADC (linearised codes)')
    axs[0].set_ylabel('hits per code (all hits of the configuration)')
    fig.suptitle(f'VMM {v} channel {ch} (P2_MID): all-hits spectrum, threshold edge, pedestal (band: Delta range)',
                 x=0.01, ha='left', fontsize=10)
    fig.tight_layout(); fig.savefig(f'{O}/fig_spectra.png', dpi=130); plt.close(fig)

    # ---- 2. threshold lever
    ER = pd.read_csv(f'{C}/edges_run.csv', low_memory=False)
    EK = ER[ER.cfg.str.contains('adwk2') & ER.e_mode.notna() & (ER.sm != 1) & (ER.n1 >= 300)]
    m1 = json.load(open(f'{C}/trim_work_extract/map_Km18_i5.json'))
    m2 = json.load(open(f'{C}/trim_work_extract/map_Km18_i5_unmasked.json'))
    kcal = {int(c): abs(d['mV_per_sdt']) for c, d in json.load(open(f'{C}/trim_work_extract/sdtcal.json'))['fit'].items()}
    fig, axs = plt.subplots(2, 3, figsize=(11, 6.4))
    for ax, v in zip(axs.flat, range(8, 14)):
        cand = CC[(CC.vmm == v) & okK].sort_values('rmsK')
        if not len(cand):
            ax.axis('off'); continue
        chn = int(cand.iloc[len(cand) // 2].ch)
        cc = cand[cand.ch == chn].iloc[0]
        for M in (m1, m2):                         # same rule as the fit: first map with a sane baseline
            b0 = M['baseline'].get(str(v), {}).get(str(chn)); t0 = M['threshold'].get(str(v), {}).get(str(chn))
            if b0 is not None and t0 is not None and 120 < b0 < 220:
                s0 = int(M['sdt'][str(v)]); break
        g = EK[(EK.vmm == v) & (EK.ch == chn)]
        dk = (t0 - b0) + (g.sdt.values - s0) * kcal[v]
        ax.plot(dk, g.e_mode, 'o', ms=4, mfc='none', mec=MUTED, mew=1, label='K scan 4-6 Nov (gain 4.5, per run)')
        w = X[(X.vmm == v) & (X.ch == chn) & X.usable]
        for gg, q in w.groupby('gain'):
            ax.plot(q.dist_mV, q.e_mode - cc.sK * (q.baseline_mV - cc.baseK_mV), 's', ms=6, color=GC[gg],
                    mec='white', mew=0.8, label=f'weekend, gain {gg:g}')
        xx = np.array([0, max(dk.max(), w.dist_mV.max()) + 5])
        ax.plot(xx, cc.bK + cc.sK * xx, '-', color=INK, lw=1)
        ax.plot([0], [cc.bK], 'o', color=INK, ms=5)
        ax.annotate(f'lever pedestal {cc.bK:.0f}', (0, cc.bK), xytext=(6, -2), textcoords='offset points', fontsize=8,
                    va='top')
        ax.set_title(f'VMM {v} ch {chn}: {cc.sK:.2f} ADC/mV, rms {cc.rmsK:.1f}')
        ax.set_xlim(-3, None)
        if v == 8:
            ax.legend(fontsize=7, loc='lower right')
    fig.supxlabel('threshold above baseline, monitor (mV)'); fig.supylabel('threshold edge e (pdo ADC; weekend points moved to the K-scan baseline)')
    fig.suptitle('The edge follows the set threshold linearly; the line at 0 mV is the lever pedestal', x=0.01, ha='left', fontsize=10)
    fig.tight_layout(); fig.savefig(f'{O}/fig_lever.png', dpi=130); plt.close(fig)

    # ---- 3. pedestal methods per chip
    fig, ax = plt.subplots(figsize=(11, 4.2))
    chips = np.arange(2, 20)
    lev = PED[PED.method.str.startswith('threshold lever')].set_index('vmm').pedestal.reindex(chips)
    ax.fill_between(chips, lev - a.delta_hi, lev - a.delta_lo, color=COL[0], alpha=0.18, lw=0, step='mid')
    ax.plot(chips, lev - a.delta, 'o', color=COL[0], ms=7, mec='white', mew=1, label=f'adopted: lever - {a.delta:g} (band {a.delta_lo:g}..{a.delta_hi:g})')
    ax.plot(chips, lev, '_', color=COL[0], ms=12, mew=2, label='threshold lever (edge slid down by T_set)')
    q = PED[PED.method.str.startswith('pulser-triggered')]
    ax.plot(q.vmm, q.pedestal, 'D', color=COL[2], ms=7, mec='white', mew=1, label='direct: pulser-triggered neighbour read-out (16 Nov)')
    q = PED[PED.method.str.startswith('pulser gain')]
    ax.plot(q.vmm + 0.18, q.pedestal, '^', color=COL[3], ms=7, mec='white', mew=1, label='direct: test pulse at gain 4.5 and 9 (one channel, r = 2)')
    q = PED[PED.method.str.startswith('noise-triggered')]
    ax.plot(q.vmm - 0.18, q.pedestal, 'x', color=COL[1], ms=7, mew=1.6, label='noise-triggered neighbour read-out (23 Oct): biased up, not used')
    ax.axhline(OLD_PED, color=MUTED, lw=1, ls='--'); ax.text(19.4, OLD_PED + 0.6, 'assumed before: 40', color=MUTED, fontsize=8, ha='right')
    for x0 in (7.5, 13.5):
        ax.axvline(x0, color=GRID, lw=1.5)
    for nm, x0 in (('P2_IN', 4.5), ('P2_MID', 10.5), ('P2_OUT', 16.5)):
        ax.text(x0, 1.0, nm, transform=ax.get_xaxis_transform(), ha='center', va='bottom', color=MUTED)
    ax.set_xticks(chips); ax.set_xlabel('VMM chip'); ax.set_ylabel('pdo pedestal (ADC, chip median)')
    ax.legend(fontsize=7.5, ncol=2, loc='upper left', bbox_to_anchor=(0, -0.16))
    ax.set_title('pdo pedestal by method (REF configuration)', pad=14)
    fig.tight_layout(); fig.savefig(f'{O}/fig_pedestal.png', dpi=130); plt.close(fig)

    # ---- 4. x per configuration and chamber
    fig, axs = plt.subplots(1, 3, figsize=(12.5, 4.4), sharey=True)
    for ax, cham in zip(axs, ('P2_MID', 'P2_IN', 'P2_OUT')):
        q = SM[SM.chamber == cham].reset_index(drop=True)
        yy = np.arange(len(q))[::-1]
        for y, r in zip(yy, q.itertuples()):
            ax.plot([r.x_16, r.x_84], [y, y], '-', color=GC[r.gain], lw=2, solid_capstyle='round')
            ax.plot([r.x_dlo, r.x_dhi], [y - 0.28, y - 0.28], '-', color=MUTED, lw=1)
            ax.plot(r.x, y, 'o', color=GC[r.gain], ms=7, mec='white', mew=1)
            ax.plot(r.x_old_recipe, y, '|', color=INK, ms=9, mew=1.5)
            ax.text(max(r.x_84, r.x_dhi) + 0.008, y, f'{r.x:.2f}', va='center', fontsize=8, color=INK)
        ax.set_yticks(yy); ax.set_yticklabels(q.lab)
        ax.set_title(cham); ax.set_xlabel('x = threshold / median muon max-pad signal'); ax.set_xlim(0, None)
    axs[0].plot([], [], 'o-', color=MUTED, lw=2, mec='white', label='median and 16-84 % of the muons (channel spread)')
    axs[0].plot([], [], '-', color=MUTED, lw=1, label='median for the pedestal range (systematic)')
    axs[0].plot([], [], '|', color=INK, ms=9, mew=1.5, ls='none', label='old recipe: 1.07 T_set / (median ADC - 40)')
    hh, ll = axs[0].get_legend_handles_labels()
    fig.legend(hh, ll, fontsize=8, loc='lower left', ncol=3, bbox_to_anchor=(0.01, 0.0))
    fig.suptitle('Threshold relative to the median muon signal of the found muons, per configuration (colour = gain)', x=0.01, ha='left', fontsize=10)
    fig.tight_layout(rect=(0, 0.06, 1, 1)); fig.savefig(f'{O}/fig_x.png', dpi=130); plt.close(fig)

    # ---- 5. muon spectrum in units of the chip median with the thresholds, P2_MID
    fig, axs = plt.subplots(2, 4, figsize=(13, 5.2), sharex=True, sharey='row',
                            gridspec_kw={'height_ratios': [2, 1]})
    bins = np.linspace(0, 3, 61)
    for k, gg in enumerate((3.0, 4.5, 6.0, 9.0)):
        ax, axb = axs[0, k], axs[1, k]
        cf = [c for c in cfgs if float(re.search(r'gain([0-9.]+)', c)[1]) == gg and ('hvon10' in c)]
        cfg = cf[0]
        mm = mu[(mu.cfg == cfg) & (mu.chamber == 'P2_MID') & mu.found & mu.A0.notna()]
        sc = X[(X.cfg == cfg)].drop_duplicates('vmm').set_index('vmm').S0_chip
        u = (mm.A0 + a.delta) / (mm.mv.map(sc) + a.delta)
        ax.hist(u, bins, histtype='stepfilled', color=GC[gg], alpha=0.35, lw=0)
        ax.hist(u, bins, histtype='step', color=GC[gg], lw=1.3)
        q = X[(X.cfg == cfg) & (X.chamber == 'P2_MID') & X.usable & X.x.notna()]
        axb.hist(q.x, bins, weights=q.n_pred / q.n_pred.sum(), histtype='stepfilled', color=MUTED, alpha=0.5, lw=0)
        r = SM[(SM.cfg == cfg) & (SM.chamber == 'P2_MID')].iloc[0]
        for z in (ax, axb):
            z.axvline(r.x, color=INK, lw=1)
        ax.set_title(f'{label(cfg)}: x = {r.x:.2f} ({r.x_dlo:.2f}-{r.x_dhi:.2f})')
        axb.set_xlabel('pulse height / chip median of the found muons')
    axs[0, 0].set_ylabel('found muons (max pad) per bin')
    axs[1, 0].set_ylabel('share of muons whose\npad threshold is here')
    fig.suptitle('P2_MID: muon max-pad spectrum (top) and where the channel thresholds sit on the same scale (bottom)', x=0.01, ha='left', fontsize=10)
    fig.tight_layout(); fig.savefig(f'{O}/fig_muon_thr.png', dpi=130); plt.close(fig)
    print('plots written', flush=True)


if __name__ == '__main__':
    main()
