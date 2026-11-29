#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""det2 on the VMM cosmic stand: where do the missed muons go, and is any of it the VMM? (audit of 29 Nov 2026)

Joins the per-muon table of the stand (det2_audit_ntuple.py; det2 = P2_MID, weekend 19-22 Nov 2026, runs 268-388) with
the DREAM bench data of the SAME chamber (cosmic_bench_analysis/59_vmm_threshold_emulation.py on det2_long_repos,
25 Nov, and on the 24 Nov series) and answers, with numbers:

  1. which share of the silent muons (no hit at all in the chamber 140-310 ns after the scintillator) is what the
     chamber does anyway (DREAM sees nothing either),
  2. which share is the VMM threshold cutting into det2's low-amplitude tail, computed PER MUON from the nominal
     threshold of the predicted channel (thr.csv dist_mV) and the DREAM spectrum of the pad-normalised amplitude,
  3. which share is read-out hardware (bad channels), dead time, HV, time window,
  4. what is left, and how it behaves (angle, local gain, threshold, pad, configuration, time, frame phase, tag
     position): a threshold-scale error and an amplitude-independent loss are fitted against each other.

Scales (all measured here, see summary.txt):
  pdo pedestal B_ADC (gain lever: muon quantiles vs gain 3 / 4.5 / 6 are linear with a common intercept),
  ADC per mV C_ADC_MV (closure of one configuration's thresholds on another's recorded muons),
  effective gain of the "9 mV/fC" setting (0.94 x 9), VMM charge unit per DREAM ADC K_SCALE (quantile matching in
  pad-normalised units). z = amplitude / local median of the DREAM gain map (median of found muons within 14 mm).

Assumptions written to summary.txt: funnel cuts of muon_funnel.py (pointing radius 14.4 mm, edge margin 5.5 mm,
paddle cut 3 sigma), bscan configurations and pulser runs excluded, DREAM denominator = M3 tracks >= 2 mm inside the
live area with the trimmed alignment, small pillars on the measured 3.0 mm lattice (stage 41), det2 drift gap not
uniform (stage 49): nothing here assumes 4 mm or the Gerber lattice.

Usage: det2_audit_breakdown.py [--dir AUDIT_DIR] [--out OUT_DIR]
"""
import argparse
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import det2_audit_lib as L      # noqa: E402

DEF_DIR = ('/local/home/ak271430/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2/'
           'vmm_stand_audit_20261129')
B_ADC = 46.0            # pdo pedestal [ADC]
C_ADC_MV = 1.07         # pdo ADC per mV of discriminator threshold
G9_EFF = 0.94           # real / nominal gain of the 9 mV/fC setting
K_SCALE = 0.0275        # VMM charge unit per DREAM ADC of the NOMINAL calibration (the measured ones fit their own)
DELTA = 4.5             # ADC: lever pedestal minus true pedestal (pulser-triggered neighbour read-out, range 1-8)
BAD = {(10, 62), (10, 43), (10, 59), (10, 60), (11, 48), (10, 29)}     # VMM channels with > 40 % silent (section 6)
TB = np.array([0, .05, .1, .15, .2, .25, .3, .4, 1.0])
FRAME = 4096 * 22.5
GEFF = {3.0: 3.0, 4.5: 4.5, 6.0: 6.0, 9.0: 9.0 * G9_EFF}


def wq(v, w, q):
    o = np.argsort(v)
    c = np.cumsum(w[o])
    return np.interp(q, c / c[-1], v[o])


def binom(k, n):
    p = k / n
    return p, np.sqrt(np.clip(p * (1 - p), 1e-9, None) / n)


def pct(x, d=2):
    return f'{100 * x:.{d}f}'


class Out:
    def __init__(self, path):
        self.f = open(path, 'w')

    def __call__(self, *a):
        s = ' '.join(str(x) for x in a)
        print(s)
        self.f.write(s + '\n')
        self.f.flush()


# ---------------------------------------------------------------------------------------------------------------------
def load_vmm(nt_dir, chunks, thr_csv, gm, pads_xy, xcal=None, pedcsv=None):
    """tested-muon table of the three probes with hit summaries; for P2_MID also thresholds, pad gain, z."""
    M, H, metas = L.load(nt_dir, chunks)
    M = L.add_hit_summary(M, H)
    M['geff'] = M.gain.map(GEFF)
    M['badch'] = np.array([(v, c) in BAD for v, c in zip(M.pv, M.pc)]) & (M.probe == 2).to_numpy()
    # pad of the largest in-time hit (any distance)
    i0, i1 = M.h_i0.to_numpy(), M.h_i1.to_numpy()
    hx = np.full(len(M), np.nan); hy = np.full(len(M), np.nan); hv = np.full(len(M), -1); hc = np.full(len(M), -1)
    for k in range(len(M)):
        s = slice(i0[k], i1[k])
        tm = H['t'][s]
        w = (tm >= L.LO) & (tm <= L.HI) & (H['f'][s] == 1)
        if w.any():
            j = np.nonzero(w)[0][np.argmax(H['a'][s][w])]
            hx[k], hy[k], hv[k], hc[k] = H['x'][s][j], H['y'][s][j], H['v'][s][j], H['c'][s][j]
    M['hv'], M['hc'] = hv, hc
    tree = cKDTree(pads_xy[['pad_cx', 'pad_cy']].to_numpy())
    d, i = tree.query(M[['pcx', 'pcy']].to_numpy())
    M['cid'] = pads_xy.channel_id.to_numpy()[i]
    M['m_pred'] = M.cid.map(gm)
    okh = np.isfinite(hx)
    dd, ii = tree.query(np.c_[np.where(okh, hx, 0), np.where(okh, hy, 0)])
    M['m_hit'] = np.where(okh & (dd < 8), pads_xy.channel_id.map(gm).to_numpy()[ii], np.nan)
    thr = pd.read_csv(thr_csv)
    M['dist'] = np.nan
    for lab in M.cfg.unique():
        g = M.gain[M.cfg == lab].iloc[0]
        key = lab.split()[1]
        full = [c for c in thr.cfg.unique() if f'gain{g:.1f}' in c
                and c.split('opt_cosmic_')[1].replace('_hvm', '').replace('_v1', '') == key]
        if not full:
            continue
        s = thr[thr.cfg == full[0]].set_index(['vmm', 'ch']).dist_mV
        m = M.cfg == lab
        M.loc[m, 'dist'] = [s.get((v, c), np.nan) for v, c in zip(M.pv[m], M.pc[m])]
    M['tb'] = np.clip(np.digitize(M.tan, TB) - 1, 0, 7)
    # measured threshold edge and lever pedestal of every channel and configuration (det2_audit_calib_x.py)
    M['edge'] = np.nan; M['bl_pred'] = np.nan; M['bl_hit'] = np.nan
    if xcal is not None:
        X = pd.read_csv(xcal)
        for lab in M.cfg.unique():
            g = M.gain[M.cfg == lab].iloc[0]
            key = lab.split()[1]
            full = [c for c in X.cfg.unique() if f'gain{g:.1f}' in c
                    and c.split('opt_cosmic_')[1].replace('_hvm', '').replace('_v1', '') == key]
            if not full:
                continue
            xs = X[X.cfg == full[0]].set_index(['vmm', 'ch'])
            e, bl = xs.e_mode.to_dict(), xs.b_lever.to_dict()
            blm = xs.groupby(level=0).b_lever.median().to_dict()
            m = M.cfg == lab
            M.loc[m, 'edge'] = [e.get((v, c), np.nan) for v, c in zip(M.pv[m], M.pc[m])]
            M.loc[m, 'bl_pred'] = [bl.get((v, c), np.nan) for v, c in zip(M.pv[m], M.pc[m])]
            M.loc[m, 'bl_hit'] = [bl.get((v, c), blm.get(v, np.nan)) for v, c in zip(M.hv[m], M.hc[m])]
        for c in ('edge', 'bl_pred'):          # channels without a measured edge: chip median of the configuration
            M[c] = M[c].fillna(M.groupby(['cfg', 'pv'])[c].transform('median'))
        M['bl_hit'] = M.bl_hit.fillna(M.groupby(['cfg', 'pv']).bl_pred.transform('median'))
    # direct pdo pedestal per gain and channel (pulser run of 29 Nov, det2_audit_pedestal_run.py); chip median where a
    # channel has none; NaN (-> lever - DELTA) for gains without a measurement
    M['pd_pred'] = np.nan; M['pd_hit'] = np.nan
    if pedcsv is not None:
        P = pd.read_csv(pedcsv)
        pc_ = {(round(g, 1), int(v), int(c)): x for g, v, c, x in zip(P.gain, P.vmm, P.ch, P.ped)}
        pm_ = P.groupby(['gain', 'vmm']).ped.median().to_dict()
        pm_ = {(round(g, 1), int(v)): x for (g, v), x in pm_.items()}
        g_ = M.gain.round(1).to_numpy()
        M['pd_pred'] = [pc_.get((g, v, c), pm_.get((g, v), np.nan)) for g, v, c in zip(g_, M.pv, M.pc)]
        M['pd_hit'] = [pc_.get((g, v, c), pm_.get((g, v), np.nan)) if v == v else np.nan for g, v, c in zip(g_, M.hv, M.hc)]
        M['pd_hit'] = M.pd_hit.fillna(M.pd_pred)
    return M, H, metas, thr


def gain_map(t, pads_xy, r=14.0, nmin=15):
    """local median of the found DREAM muons (a_near >= 28 ADC) within r mm of every pad centre of connectors 3-5."""
    tt = cKDTree(t[['xp', 'yp']].to_numpy())
    af = t.a_near.to_numpy()
    ok = af >= 28
    loc = []
    for x, y in pads_xy[['pad_cx', 'pad_cy']].to_numpy():
        idx = np.array(tt.query_ball_point([x, y], r), int)
        idx = idx[ok[idx]] if len(idx) else idx
        loc.append(np.median(af[idx]) if len(idx) >= nmin else np.nan)
    m = pd.Series(loc, index=pads_xy.channel_id.to_numpy())
    return m.fillna(m.median())


class Dream:
    """DREAM reference: per tan(theta) class the sorted pad-normalised amplitudes z (a / local median)."""

    def __init__(self, t, gm, col='a_any', chcol='ch_any', scale=1.0):
        t = t.copy()
        t['tb'] = np.clip(np.digitize(t.tan_theta, TB) - 1, 0, 7)
        t['z'] = t[col] / (t[chcol].map(gm).fillna(gm.median()) * scale)
        self.t = t
        self.all = np.sort(t.z.to_numpy())
        self.cdf = {}
        for i in range(8):
            z = np.sort(t.z[t.tb == i].to_numpy())
            self.cdf[i] = z if len(z) > 150 else self.all
        self.n = {i: int((t.tb == i).sum()) for i in range(8)}

    def F(self, zT, tb):
        zT = np.asarray(zT, float)
        tb = np.asarray(tb, int)
        out = np.empty(len(zT))
        for i in range(8):
            m = tb == i
            if m.any():
                out[m] = np.searchsorted(self.cdf[i], zT[m]) / len(self.cdf[i])
        return out

    def weights(self, tbv):
        hv = np.bincount(tbv, minlength=8) / len(tbv)
        hd = np.bincount(self.t.tb, minlength=8) / len(self.t)
        w = (hv / np.where(hd > 0, hd, 1))[self.t.tb.to_numpy()]
        return w / w.sum()


def table(G, by, pred_cols, lab, out, extra=None):
    g = G.groupby(by, observed=True)
    o = pd.DataFrame({'n': g.size(), 'silent': 100 * g.sil.mean()})
    o['err'] = np.sqrt(o.silent * (100 - o.silent) / o.n)
    for c, name in pred_cols:
        o[name] = 100 * g[c].mean()
    if extra:
        for c, name in extra:
            o[name] = g[c].median()
    o['residual'] = o.silent - o[pred_cols[-1][1]]
    out(f'--- {lab}')
    out(o.round(2).to_string())
    return o.reset_index()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--dir', default=DEF_DIR)
    ap.add_argument('--out', default='')
    ap.add_argument('--pedestal', default=None, help='pedestal_direct.csv of det2_audit_pedestal_run.py (default: DIR/pedestal/ if present)')
    ap.add_argument('--ped-syst', type=float, default=2.0, help='ADC: systematic range of the direct pedestal (variants +- this)')
    a = ap.parse_args()
    D = a.dir
    PEDCSV = a.pedestal or os.path.join(D, 'pedestal', 'pedestal_direct.csv')
    PEDCSV = PEDCSV if os.path.exists(PEDCSV) else None
    O = a.out or os.path.join(D, 'breakdown')
    os.makedirs(O, exist_ok=True)
    out = Out(os.path.join(O, 'summary.txt'))
    pd.set_option('display.width', 260)
    RES = {}
    out('det2 (P2_2) on the VMM cosmic stand, weekend 19-22 Nov 2026 (runs 268-388): missed-muon breakdown against the')
    out('DREAM bench data of the same chamber (25 Nov long run 430/730; 24 Nov series). det2_audit_breakdown.py')
    out(f'constants: pdo pedestal {B_ADC} ADC, {C_ADC_MV} ADC/mV, gain-9 setting = {G9_EFF} x 9, '
        f'VMM unit per DREAM ADC k = {K_SCALE}')
    out('ASSUMPTIONS: stand = funnel of muon_funnel.py (scintillator 0:40, clean time-group tags in P2_IN and P2_OUT,')
    out('  straight line + chunk median offset, MID radius 14.4 mm, edge margin 5.5 mm, paddle cut 3 sigma + 10 mm);')
    out('  tested = prediction on a live pad inside the margin and physical; silent = no hit of the chamber 140-310 ns')
    out('  after the scintillator. bscan configurations (tag positions unreliable, 7-50 % far) and pulser runs excluded.')
    out('  DREAM = det2_long_repos tracks >= 2 mm inside the live area (trimmed alignment, plane z 246), vetoed events')
    out('  out, connectors 3-5; amplitude = largest sample of the largest pad anywhere in the event (a_any) unless')
    out('  stated; gain map = median of found muons within 14 mm of each pad centre. Pillars: measured 3.0 mm lattice')
    out('  (stage 41) enters only through the DREAM data themselves; the drift gap is not assumed uniform.')

    # ------------------------------------------------------------------ DREAM
    mp = pd.read_csv(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                  'Detector_Mapping', 'P2_BASKET', 'P2_BASKET_mapping.csv'))
    lo = mp.connector_number.min()
    pads_xy = mp[mp.connector_number.isin([3 + lo - 1, 4 + lo - 1, 5 + lo - 1])][['channel_id', 'pad_cx', 'pad_cy']]
    pads_xy = pads_xy.reset_index(drop=True)
    tl = pd.read_pickle(os.path.join(D, 'dream_emu', 'tracks_long.pkl'))
    tl = tl[tl.good & (tl.sd >= 2) & tl.connector_N.isin([3, 4, 5])].copy()
    gm = gain_map(tl, pads_xy)
    DR = Dream(tl, gm)
    DRn = Dream(tl, gm, col='a_near', chcol='ch_near')
    out(f'\nDREAM reference: {len(tl)} tracks on connectors 3-5; no DREAM hit within 22 mm '
        f'{pct(1 - tl.is_hit_near.mean())} %, anywhere {pct(1 - tl.is_hit_any.mean())} %; '
        f'gain map rms of ln(local median) {np.std(np.log(gm)):.3f}; chamber median {np.median(tl.a_near[tl.a_near >= 28]):.0f} ADC')
    ta = pd.read_pickle(os.path.join(D, 'dream_emu', 'tracks_align.pkl'))
    sdc = 'sd_pad' if 'sd_pad' in ta else 'sd'
    ta = ta[ta.good & (ta[sdc] >= 2) & ta.connector_N.isin([3, 4, 5])].copy()
    r_day = np.median(ta.a_near[ta.a_near >= 28]) / np.median(tl.a_near[tl.a_near >= 28])
    DRa = Dream(ta, gm, scale=r_day)
    out(f'24 Nov alignment run (same voltages): {len(ta)} tracks, median x {r_day:.3f} of the long run, '
        f'no DREAM hit anywhere {pct(1 - ta.is_hit_any.mean())} %')

    # ------------------------------------------------------------------ VMM
    xc = os.path.join(D, 'calib', 'x_channels.csv')
    M, H, metas, thr = load_vmm(os.path.join(D, 'ntuple'), os.path.join(D, 'calib', 'chunks.json'),
                                os.path.join(D, 'calib', 'thr_cfg.csv'), gm, pads_xy, xc if os.path.exists(xc) else None,
                                PEDCSV)
    M['sil'] = (M.cls == 3).astype(float)
    Mn = M[~M.tp]
    out(f'\nVMM ntuples: {M.run.nunique()} runs, {len(M)} tagged-muon rows')
    out('\n=== 1. Classes per configuration (% of tested muons; all pads)')
    RES['classes'] = {}
    for pr in (2, 3, 1):
        ct = L.class_table(Mn[Mn.probe == pr], 'cfg')
        out(L.NAME[pr])
        out((100 * ct).round(1).assign(n=ct.n.astype(int)).to_string())
        RES['classes'][L.NAME[pr]] = ct.reset_index().to_dict('records')
    C = Mn[(Mn.fam != 'bscan') & Mn.tested].copy()
    T = C[C.probe == 2].copy()
    Tg = T[T.gain <= 6]
    cl = {k: (Tg.cls == c).mean() for k, c in (('found', 6), ('silent', 3), ('far', 4), ('late', 5))}
    out(f'\nP2_MID, REF + gain 3 + gain 6 (no bscan): {len(Tg)} tested muons: ' +
        ', '.join(f'{k} {pct(v)} %' for k, v in cl.items()))
    RES['mid_classes_g6'] = dict(n=int(len(Tg)), **cl)

    # ------------------------------------------------------------------ scales
    out('\n=== 2. Scales')
    out('pedestal from the gain lever: ADC of the muon at a fixed fraction of the tested muons (largest in-time hit) vs gain')
    ped = []
    for p in (0.2, 0.3, 0.4, 0.5, 0.6):
        y = [np.quantile(T[T.gain == g].a_any.fillna(0), 1 - p) for g in (3.0, 4.5, 6.0)]
        c = np.polyfit([3.0, 4.5, 6.0], y, 1)
        ped.append(c[1])
        out(f'   top {int(100 * p)} %: ADC {y[0]:.0f} / {y[1]:.0f} / {y[2]:.0f} at gain 3 / 4.5 / 6 -> intercept {c[1]:.1f}, '
            f'slope {c[0]:.2f}, residuals {np.round(np.array(y) - np.polyval(c, [3, 4.5, 6]), 1)}')
    out(f'   intercepts {min(ped):.1f}-{max(ped):.1f} (assumes the nominal gain ratios; the NOMINAL calibration below uses {B_ADC} ADC and '
        f'{C_ADC_MV} ADC/mV, the primary one the measured edges and pedestals of calib/x_channels.csv)')
    RES['pedestal'] = dict(intercepts=ped, adopted=B_ADC)
    # gain 9 and non-linearity from quantile-quantile against gain 3
    ps = np.linspace(0.05, 0.75, 29)
    A3 = np.quantile(T[T.gain == 3.0].a_any.fillna(0), 1 - ps)
    lin = {}
    for g in (4.5, 6.0, 9.0):
        Ag = np.quantile(T[T.gain == g].a_any.fillna(0), 1 - ps)
        ex = B_ADC + (A3 - B_ADC) * g / 3
        lin[g] = (ex, Ag / ex)
    m9 = (lin[9.0][0] > 150) & (lin[9.0][0] < 330)
    out(f'   gain 9 / nominal (expected ADC 150-330): {np.median(lin[9.0][1][m9]):.3f}; response vs linear at expected ADC '
        '300 / 500 / 700 / 900 (gain 4.5 and 6): ' +
        ' / '.join(f'{np.interp(x, np.r_[lin[4.5][0], lin[6.0][0]][np.argsort(np.r_[lin[4.5][0], lin[6.0][0]])], np.r_[lin[4.5][1], lin[6.0][1]][np.argsort(np.r_[lin[4.5][0], lin[6.0][0]])]):.3f}' for x in (300, 500, 700, 900)))
    RES['linearity'] = {str(g): dict(expected=lin[g][0].tolist(), ratio=lin[g][1].tolist()) for g in lin}
    # threshold closure
    out('threshold closure (VMM only): thresholds of configuration B applied to the muons RECORDED in A (every in-time hit')
    out('   below pedestal + C x dist_mV(B, channel) x gain ratio -> lost); predicted silent_B = silent_A + that share')
    Tc = T[~T.badch].reset_index(drop=True)
    i0, i1 = Tc.h_i0.to_numpy(), Tc.h_i1.to_numpy()
    hl = []
    for k in range(len(Tc)):
        s = slice(i0[k], i1[k])
        tm = H['t'][s]
        w = (tm >= L.LO) & (tm <= L.HI) & (H['f'][s] == 1)
        hl.append(list(zip((H['a'][s][w] - B_ADC) / Tc.geff.iloc[k], H['v'][s][w].astype(int), H['c'][s][w].astype(int))))
    Tc['hits'] = hl
    ucfg = {}
    for lab in Tc.cfg.unique():
        g = Tc.gain[Tc.cfg == lab].iloc[0]
        key = lab.split()[1]
        full = [c for c in thr.cfg.unique() if f'gain{g:.1f}' in c
                and c.split('opt_cosmic_')[1].replace('_hvm', '').replace('_v1', '') == key][0]
        s = thr[(thr.cfg == full) & thr.vmm.isin(range(8, 14))].set_index(['vmm', 'ch']).dist_mV
        ucfg[lab] = (s * C_ADC_MV / GEFF[g]).to_dict()
    RES['closure'] = []
    Aref = 'g4.5 trimmed_Km18'
    VA = Tc[Tc.cfg == Aref]
    sA = VA.sil.mean()
    for Bc in sorted(ucfg):
        if Bc == Aref:
            continue
        uB = ucfg[Bc]
        r = {}
        for sc in (1.0, 1.3, 1.6):
            lost = np.array([len(h) > 0 and all(u < sc * uB.get((v, c), 1e9) for u, v, c in h) for h in VA.hits])
            r[sc] = sA + lost.mean()
        VB = Tc[Tc.cfg == Bc]
        sB, eB = binom(VB.sil.sum(), len(VB))
        out(f'   A = REF -> B = {Bc:18s} (median threshold {np.median(list(uB.values())):4.1f} units): observed '
            f'{pct(sB)} +- {pct(eB)} | predicted {pct(r[1.0])} (thresholds x 1.3: {pct(r[1.3])}, x 1.6: {pct(r[1.6])})')
        RES['closure'].append(dict(B=Bc, u_T=float(np.median(list(uB.values()))), obs=sB, err=eB, pred=r[1.0],
                                   pred13=r[1.3], pred16=r[1.6]))

    # ------------------------------------------------------------------ calibrations and prediction per muon
    Gs = np.array([0.4, 0.3])

    def calibrate(T_, mode, delta=DELTA):
        """threshold uT and largest-hit amplitude uA in VMM charge units, and k from the quantile matching.
        'nominal': pedestal B_ADC for every channel, threshold = C x dist_mV;
        'measured': threshold edge of the channel's noise spike and pedestal = lever pedestal - delta (calib/)."""
        if mode == 'nominal':
            uT = C_ADC_MV * T_.dist / T_.geff
            uA = (T_.a_any - B_ADC) / T_.geff
        elif mode == 'direct':                 # measured pedestal (delta = shift of it, ADC; + lowers the pedestal)
            bp = T_.pd_pred.fillna(T_.bl_pred - DELTA)
            bh = T_.pd_hit.fillna(T_.bl_hit - DELTA)
            uT = (T_.edge - (bp - delta)) / T_.geff
            uA = (T_.a_any - (bh - delta)) / T_.geff
        else:
            uT = (T_.edge - (T_.bl_pred - delta)) / T_.geff
            uA = (T_.a_any - (T_.bl_hit - delta)) / T_.geff
        uT = uT.fillna(uT.median())
        sel = (T_.gain <= 6) & ~T_.badch
        w_ = DR.weights(T_.tb[sel].to_numpy())
        zq = wq(DR.t.z.to_numpy(), w_, 1 - Gs)
        ks_ = []
        for g in (3.0, 4.5, 6.0):
            m = sel & (T_.gain == g)
            q = (uA[m] / T_.m_hit[m]).fillna(-1).to_numpy()
            ks_.append(np.quantile(q, 1 - Gs) / zq)
        return uT, uA, float(np.mean(ks_)), np.array(ks_)

    out('scale k (VMM charge unit per DREAM ADC): ratio of the pad-normalised quantiles at survival 0.4 and 0.3, gains 3 / 4.5 / 6')
    CAL = {}
    VARS = [('measured edges, pedestal = lever - 4.5 ADC', 'measured', DELTA), ('measured edges, lever - 1 ADC', 'measured', 1.0),
            ('measured edges, lever - 8 ADC', 'measured', 8.0), ('nominal: 46 ADC, 1.07 ADC/mV x dist_mV', 'nominal', 0.0)]
    RES['primary'] = VARS[0][0]
    RES['range_labels'] = [VARS[1][0], VARS[2][0]]
    if PEDCSV and not T.pd_pred.isna().all():
        S_ = a.ped_syst
        VARS = [('measured edges, pedestal measured with the pulser (29 Nov)', 'direct', 0.0),
                (f'measured edges, pulser pedestal + {S_:g} ADC', 'direct', -S_),
                (f'measured edges, pulser pedestal - {S_:g} ADC', 'direct', S_)] + VARS
        RES['primary'] = VARS[0][0]
        RES['range_labels'] = [VARS[1][0], VARS[2][0]]
        n_d = int(((T.gain <= 6) & T.pd_pred.notna()).sum())
        out(f'   direct pedestals from {PEDCSV}: {n_d} of {int((T.gain <= 6).sum())} gain<=6 muons on a channel or chip with a measured pedestal; '
            f'range +- {S_:g} ADC')
    for lab, mode, dl in VARS:
        if mode == 'measured' and T.edge.isna().all():
            continue
        uT, uA, k_, ks_ = calibrate(T, mode, dl)
        CAL[lab] = (uT, uA, k_)
        sel = (T.gain <= 6) & ~T.badch
        out(f'   {lab:45s}: k = {k_:.4f} ({1000 * ks_.min():.1f}-{1000 * ks_.max():.1f} x 1e-3); median threshold {uT[sel].median():.2f} units, '
            f'median recorded amplitude {uA[sel & (uA > 0)].median():.1f} units -> threshold / median recorded = {uT[sel].median() / uA[sel & (uA > 0)].median():.3f}')
    PRIM = list(CAL)[0]
    out(f'   PRIMARY calibration: {PRIM}')
    _sel = (T.gain <= 6) & ~T.badch
    RES['calibrations'] = {lab: dict(k=v[2], uT_med=float(v[0][_sel].median()), uA_med=float(v[1][_sel & (v[1] > 0)].median()),
                                     x=float(v[0][_sel].median() / v[1][_sel & (v[1] > 0)].median())) for lab, v in CAL.items()}

    def add_pred(G_, cal=PRIM, ref=DR, name='pred', scale=1.0, kfac=1.0):
        uT, uA, k_ = CAL[cal]
        zT = uT.reindex(G_.index) / (k_ * kfac) / G_.m_pred
        G_[name] = ref.F(scale * zT.to_numpy(), G_.tb.to_numpy())
        return zT

    T['zT'] = add_pred(T)
    T['zV'] = (CAL[PRIM][1] / CAL[PRIM][2] / T.m_hit).fillna(-1)
    T['pred0'] = DR.F(np.full(len(T), 28.0 / 1142.0), T.tb.to_numpy())
    add_pred(T, name='pred_near', ref=DRn)
    add_pred(T, name='pred_align', ref=DRa)
    add_pred(T, name='pred13', scale=1.3)
    add_pred(T, name='pred16', scale=1.6)
    for i, lab in enumerate(CAL):
        add_pred(T, cal=lab, name=f'pred_c{i}')
    G = T[~T.badch & (T.gain <= 6)].copy()
    out('\n=== 3. Silent share against the DREAM prediction at the MEASURED thresholds (bad channels excluded)')
    out('pred_DREAM0 = DREAM sees nothing either (28 ADC); pred = DREAM z spectrum (largest pad anywhere) cut at')
    out('z_T = threshold of the predicted channel / (gain x k x local median); residual = silent - pred')
    pc = [('pred0', 'pred_DREAM0'), ('pred', 'pred')]
    RES['by_cfg'] = table(T[~T.badch], 'cfg', pc, 'per configuration', out, [('zT', 'zT_med')]).to_dict('records')
    tanb = pd.cut(G.tan, [0, .05, .1, .15, .2, .25, .3, .4, .6])
    o = table(G, tanb, pc, 'gain <= 6, by tan(theta)', out)
    o['tan'] = o['tan'].astype(str)
    dn = np.array([DR.n[i] for i in range(7)] + [DR.n[7]])
    o['dream_err'] = 100 * np.sqrt(np.clip(o.pred / 100 * (1 - o.pred / 100), 0, None) / dn[:len(o)])
    RES['by_tan'] = o.to_dict('records')
    RES['by_chip'] = table(G, 'pv', pc, 'gain <= 6, by chip', out).to_dict('records')
    o = table(G, pd.cut(G.m_pred, [0, 850, 1000, 1150, 1300, 1500, 3000]), pc, 'gain <= 6, by local DREAM gain (pad median, ADC)', out)
    o['m_pred'] = o['m_pred'].astype(str)
    RES['by_gain'] = o.to_dict('records')
    o = table(G, pd.cut(G.zT, [0, 0.1, 0.13, 0.15, 0.17, 0.2, 0.24, 0.3, 1]), pc,
              'gain <= 6, by threshold in units of the local median signal', out, [('zT', 'zT_med')])
    o['zT'] = o['zT'].astype(str)
    RES['by_zT'] = o.to_dict('records')
    tot = dict(n=int(len(G)), silent=G.sil.mean(), pred0=G.pred0.mean(), pred=G.pred.mean(),
               pred_near=G.pred_near.mean(), pred_align=G.pred_align.mean(), pred13=G.pred13.mean(), pred16=G.pred16.mean())
    out(f'\ntotal gain <= 6 (n {tot["n"]}): silent {pct(tot["silent"])} %; DREAM nothing {pct(tot["pred0"])}; measured threshold on '
        f'the long-run spectrum {pct(tot["pred"])} (pad within 22 mm instead of anywhere: {pct(tot["pred_near"])}; 24 Nov '
        f'spectrum: {pct(tot["pred_align"])}); thresholds x 1.3: {pct(tot["pred13"])}, x 1.6: {pct(tot["pred16"])}')
    RES['total'] = tot

    # joint fit of a threshold scale s and an additive constant c0
    out('\n=== 4. Threshold scale against an additive constant (gain <= 6; cells of z_T x tan with >= 150 muons)')
    tbv = G.tb.to_numpy(); sil = G.sil.to_numpy()

    def fit(zT, ref):
        cell = np.digitize(zT, np.quantile(zT, [1 / 7, 2 / 7, 3 / 7, 4 / 7, 5 / 7, 6 / 7])) * 4 + np.digitize(G.tan, [0.1, 0.2, 0.3])
        cells = [c for c in np.unique(cell) if (cell == c).sum() >= 150]

        def chi2(s, c0):
            p = np.clip(ref.F(s * zT, tbv) + c0, 1e-4, 1)
            x = 0.0
            for c in cells:
                m = cell == c
                pm = p[m].mean()
                x += (sil[m].mean() - pm) ** 2 / (pm * (1 - pm) / m.sum())
            return x
        grid = np.array([(s, c0, chi2(s, c0)) for s in np.arange(0.5, 2.41, 0.05) for c0 in np.arange(-0.03, 0.1001, 0.0025)])
        j = np.argmin(grid[:, 2])
        one = grid[np.isclose(grid[:, 0], 1.0)]
        j1 = np.argmin(one[:, 2])
        e1 = one[one[:, 2] <= one[j1, 2] + 1]
        zero = grid[np.isclose(grid[:, 1], 0.0)]
        j0 = np.argmin(zero[:, 2])
        return dict(c0_s1=one[j1, 1], c0_lo=e1[:, 1].min(), c0_hi=e1[:, 1].max(), chi2_s1=one[j1, 2], s_only=zero[j0, 0],
                    chi2_s_only=zero[j0, 2], s_free=grid[j, 0], c0_free=grid[j, 1], chi2_free=grid[j, 2], ncell=len(cells))

    RES['fit'] = {}
    for i, lab in enumerate(CAL):
        uT, uA, k_ = CAL[lab]
        zT_ = (uT.reindex(G.index) / k_ / G.m_pred).to_numpy()
        for ref, rl in ((DR, 'largest pad anywhere'), (DRn, 'pad within 22 mm'), (DRa, '24 Nov spectrum')):
            if i > 0 and rl != 'largest pad anywhere':
                continue
            f_ = fit(zT_, ref)
            f_['mean_resid'] = float(G.sil.mean() - ref.F(zT_, tbv).mean())
            RES['fit'][f'{lab} | {rl}'] = f_
            out(f'   {lab:45s} | DREAM {rl:20s}: thresholds as measured + constant: c0 = {pct(f_["c0_s1"])} % (mean residual {pct(f_["mean_resid"])}), '
                f'chi2 {f_["chi2_s1"]:.1f}/{f_["ncell"] - 1} | scale only: s = {f_["s_only"]:.2f}, chi2 {f_["chi2_s_only"]:.1f} | both free: '
                f's = {f_["s_free"]:.2f}, c0 = {pct(f_["c0_free"])} %, chi2 {f_["chi2_free"]:.1f}')
    sysd = {}
    for lab, kw in (('k x 0.93', dict(kfac=0.93)), ('k x 1.07', dict(kfac=1.07))):
        Gx = G.copy()
        add_pred(Gx, name='px', **kw)
        sysd[lab] = G.sil.mean() - Gx.px.mean()
        out(f'      {lab}: mean residual {pct(sysd[lab])} %')
    for i, lab in enumerate(CAL):
        sysd[lab] = G.sil.mean() - G[f'pred_c{i}'].mean()
    sysd['pad within 22 mm'] = tot['silent'] - tot['pred_near']
    sysd['24 Nov spectrum'] = tot['silent'] - tot['pred_align']
    RES['residual_syst'] = sysd

    # ------------------------------------------------------------------ spectra
    out('\n=== 5. Pulse-height spectrum, pad-normalised (fraction of tested muons / tracks per z bin, gain <= 6)')
    ed = np.array([0, 0.06, 0.1, 0.15, 0.22, 0.3, 0.4, 0.55, 0.75, 1.0, 1.5, 2.2, 3.2, 100])
    Gg = G.copy()
    w = DR.weights(Gg.tb.to_numpy())
    zD = DR.t.z.to_numpy()
    nD = np.array([(w * ((zD >= lo_) & (zD < hi_))).sum() for lo_, hi_ in zip(ed[:-1], ed[1:])])
    nV = np.array([((Gg.zV >= lo_) & (Gg.zV < hi_)).mean() for lo_, hi_ in zip(ed[:-1], ed[1:])])
    out('   z bin      ' + ' '.join(f'{lo_:g}-{hi_:g}' for lo_, hi_ in zip(ed[:-1], ed[1:])))
    out('   DREAM %    ' + ' '.join(f'{100 * x:6.2f}' for x in nD))
    out('   VMM %      ' + ' '.join(f'{100 * x:6.2f}' for x in nV))
    out('   ratio      ' + ' '.join(f'{x:6.2f}' for x in nV / nD))
    out('   survival (fraction above z): ' + ' '.join(f'z>{z:g}: VMM {pct(nV[i:].sum(), 1)} DREAM {pct(nD[i:].sum(), 1)}' for i, z in list(enumerate(ed[:-1]))[2:10]))
    zz = np.r_[np.linspace(0, 0.5, 51), np.linspace(0.55, 3.5, 60)]
    surv = {'z': zz.tolist(), 'dream': [float((w * (zD >= x)).sum()) for x in zz]}
    for g in (3.0, 4.5, 6.0):
        V = Gg[Gg.gain == g]
        surv[f'g{g:g}'] = [float((V.zV >= x).mean()) for x in zz]
    RES['spectrum'] = dict(edges=ed.tolist(), dream=nD.tolist(), vmm=nV.tolist(), survival=surv)

    # ------------------------------------------------------------------ pads
    out('\n=== 6. Pad by pad (gain <= 6, all pads)')
    Ga = T[T.gain <= 6]
    gp = Ga.groupby(['pv', 'pc'])
    P = pd.DataFrame({'n': gp.size(), 'k': gp.sil.sum(), 'pred': gp.pred.mean(), 'cx': gp.pcx.first(), 'cy': gp.pcy.first(),
                      'm': gp.m_pred.first(), 'zT': gp.zT.median(), 'bad': gp.badch.first(), 'cid': gp.cid.first()}).reset_index()
    P['sil'] = P.k / P.n
    c0 = RES['fit'][f'{PRIM} | largest pad anywhere']['c0_s1']
    P['exp'] = np.clip(P.pred + c0, 0.01, 0.99)
    P['zsc'] = (P.sil - P.exp) / np.sqrt(P.exp * (1 - P.exp) / P.n)
    Q = P[P.n >= 50]
    st = pd.read_csv(os.path.join(D, 'dream_emu', 'dream_c345_status.csv')).set_index('channel_id').dream_status
    P['dream_status'] = P.cid.map(st)
    hi = P[(P.n >= 50) & (P.zsc > 3)].sort_values('zsc', ascending=False)
    out(f'pads with >= 50 muons: {len(Q)}; chi2/ndf against (prediction + {pct(c0)} %): {np.mean(Q.zsc ** 2):.2f}, without the pads '
        f'above 3 sigma: {np.mean(Q.zsc[Q.zsc <= 3] ** 2):.2f}')
    out('pads more than 3 sigma above (chip, channel, n, silent, predicted, z, x, y, DREAM status of the pad):')
    for r in hi.itertuples():
        out(f'   {r.pv:2d}:{r.pc:<2d} n {r.n:4d} silent {pct(r.sil, 1)} % pred {pct(r.pred, 1)} z {r.zsc:5.1f} ({r.cx:.0f}, {r.cy:.0f}) {r.dream_status}')
    exc = lambda d: (d.k.sum() - ((d.pred + c0) * d.n).sum()) / P.n.sum()
    out(f'excess over (prediction + constant) carried by these {len(hi)} pads: {pct(exc(hi))} % of the tested muons, of which the six '
        f'above 40 % silent: {pct(exc(P[P.bad]))} %')
    RES['pads'] = P.assign(dream_status=P.dream_status.fillna('?')).round(4).to_dict('records')
    RES['bad_excess'] = dict(n_pads=int(len(hi)), excess=exc(hi), excess_six=exc(P[P.bad]),
                             silent_all=Ga.sil.mean(), silent_wo_six=Ga[~Ga.badch].sil.mean())
    out(f'silent, all pads {pct(Ga.sil.mean())} %; without the six bad channels {pct(Ga[~Ga.badch].sil.mean())} %')

    # ------------------------------------------------------------------ negative tests
    out('\n=== 7. What the constant is not (gain <= 6, bad channels excluded)')
    NT = {}
    ex = (G.dt_chip < 1e3) | (G.dt_chan < 1e4)
    p0 = G.sil[~ex].mean()
    NT['dead_time'] = dict(frac=ex.mean(), silent=G.sil[ex].mean(), base=p0, excess=(G.sil[ex].sum() - p0 * ex.sum()) / len(G))
    out(f'dead time (previous hit of the chip < 1 us or of the channel < 10 us before): {pct(ex.mean())} % of the muons, silent '
        f'{pct(G.sil[ex].mean(), 1)} % -> {pct(NT["dead_time"]["excess"])} % of the tested muons')
    G2 = G.sort_values(['run', 'ts'])
    s_ = G2.sil.to_numpy().astype(bool)
    same = G2.run.to_numpy()[1:] == G2.run.to_numpy()[:-1]
    NT['time_cluster'] = dict(after_silent=s_[1:][same & s_[:-1]].mean(), after_other=s_[1:][same & ~s_[:-1]].mean(),
                              dt_median=float(np.median(np.diff(G2.wall.to_numpy())[same])))
    out(f'time clustering: P(silent | previous tested muon silent) {pct(NT["time_cluster"]["after_silent"])} %, otherwise '
        f'{pct(NT["time_cluster"]["after_other"])} % (median spacing {NT["time_cluster"]["dt_median"]:.1f} s)')
    ref = G[G.fam == 'REF']
    gr = ref.groupby('run').sil.agg(['size', 'mean'])
    pr_ = ref.sil.mean()
    NT['runs'] = dict(chi2=float((((gr['mean'] - pr_) ** 2) / (pr_ * (1 - pr_) / gr['size'])).sum() / (len(gr) - 1)),
                      lo=float(gr['mean'].min()), hi=float(gr['mean'].max()), n=int(len(gr)))
    out(f'REF runs: {len(gr)}, silent {pct(gr["mean"].min(), 1)}-{pct(gr["mean"].max(), 1)} %, chi2/ndf {NT["runs"]["chi2"]:.2f}')
    # HV
    hvd = os.path.join(D, 'hv')
    if os.path.isdir(hvd):
        rows = []
        for r, g in G.groupby('run'):
            p = os.path.join(hvd, f'ak_hv_run{r}.csv')
            if not os.path.exists(p):
                continue
            h = pd.read_csv(p)
            ht = (pd.to_datetime(h.timestamp).dt.tz_localize('Europe/Paris') - pd.Timestamp('1970-01-01', tz='UTC')).dt.total_seconds().to_numpy()
            im, vm = h['P2_MID_Mesh imon'].to_numpy(), h['P2_MID_Mesh vmon'].to_numpy()
            ev = ht[(im - np.median(im) > 0.1) | (np.abs(vm - np.median(vm)) > 1.0)]
            wl = g.wall.to_numpy()
            k = np.searchsorted(ev, wl) - 1
            dt = np.where(k >= 0, wl - ev[np.maximum(k, 0)], np.inf) if len(ev) else np.full(len(wl), np.inf)
            kn = np.searchsorted(ev, wl)
            dn_ = np.where(kn < len(ev), ev[np.minimum(kn, len(ev) - 1)] - wl, np.inf) if len(ev) else np.full(len(wl), np.inf)
            rows.append(pd.DataFrame({'dt': dt, 'dn': dn_, 'sil': g.sil.to_numpy(), 'nev': len(ev), 'dur': ht[-1] - ht[0], 'run': r,
                                      'vmed': np.median(vm), 'vmin': vm.min()}))
        Hv = pd.concat(rows)
        near = (Hv.dt < 10) | (Hv.dn < 5)
        pf = Hv.sil[~near].mean()
        NT['hv'] = dict(rate_h=3600 * Hv.groupby('run').nev.first().sum() / Hv.groupby('run').dur.first().sum(), frac=near.mean(),
                        silent=Hv.sil[near].mean(), base=pf, excess=(Hv.sil[near].sum() - pf * near.sum()) / len(Hv),
                        vmed=float(Hv.vmed.median()), vmin=float(Hv.vmin.min()))
        out(f'HV (P2_MID mesh, iseg, 5 s samples; event = current +0.1 uA or |dV| > 1 V; {NT["hv"]["rate_h"]:.1f} per hour): muons within '
            f'10 s after / 5 s before an event {pct(near.mean())} %, silent {pct(Hv.sil[near].mean(), 1)} % against {pct(pf, 1)} % -> '
            f'{pct(NT["hv"]["excess"])} % of the tested muons; mesh median {NT["hv"]["vmed"]:.2f} V')
    # frame phase
    NT['phase'] = {}
    Call = C[C.gain <= 6]
    for pr in (2, 3, 1):
        V = Call[Call.probe == pr]
        V = V[~V.badch]
        ph = np.minimum((np.mod(V.ts, FRAME) / FRAME * 16).astype(int), 15)
        n = np.bincount(ph, minlength=16)
        k = np.bincount(ph, weights=V.sil, minlength=16)
        p = k.sum() / n.sum()
        NT['phase'][L.NAME[pr]] = dict(chi2=float((((k / n - p) ** 2) / (p * (1 - p) / n)).sum() / 15), silent=(k / n).tolist())
        out(f'BCID frame phase (16 bins of the 92.16 us frame), {L.NAME[pr]}: chi2/ndf {NT["phase"][L.NAME[pr]]["chi2"]:.2f}, silent '
            f'{pct((k / n).min(), 1)}-{pct((k / n).max(), 1)} %')
    Vi = Call[Call.probe == 3]
    NT['phase_in_chip'] = {}
    for chip, g in Vi.groupby('pv'):
        ph = np.minimum((np.mod(g.ts, FRAME) / FRAME * 8).astype(int), 7)
        n = np.bincount(ph, minlength=8); k = np.bincount(ph, weights=g.sil, minlength=8); p = k.sum() / n.sum()
        NT['phase_in_chip'][int(chip)] = dict(n=int(len(g)), chi2=float((((k / n - p) ** 2) / (p * (1 - p) / n)).sum() / 7), silent=(k / n).tolist())
    out('   P2_IN by chip (chi2/ndf over 8 phase bins): ' + ', '.join(f'{c}: {v["chi2"]:.1f}' for c, v in NT['phase_in_chip'].items()))
    # wrong tags
    for col, lab in (('n_in', 'P2_IN'), ('n_out', 'P2_OUT')):
        a1, a2 = G[G[col] == 1], G[G[col] >= 2]
        NT['multi_' + col] = dict(n1=int(len(a1)), n2=int(len(a2)), sil1=a1.sil.mean(), sil2=a2.sil.mean(),
                                  far1=(a1.cls == 4).mean(), far2=(a2.cls == 4).mean())
        out(f'second particles: events with >= 2 hits in {lab} within -200..+600 ns ({len(a2)}): far {pct((a2.cls == 4).mean(), 1)} % against '
            f'{pct((a1.cls == 4).mean(), 1)} %, silent {pct(a2.sil.mean(), 1)} +- {pct(np.sqrt(a2.sil.mean() * (1 - a2.sil.mean()) / len(a2)), 1)} % against {pct(a1.sil.mean(), 1)} %')
    # tag ADC, paddle
    o = G.assign(amin=np.minimum(G.amax_a, G.amax_b) / G.gain)
    NT['tag_adc'] = [(str(k), int(len(v)), v.sil.mean()) for k, v in o.groupby(pd.cut(o.amin, [0, 20, 30, 40, 60, 400]), observed=True)]
    out('smaller tag pulse height / gain: ' + ', '.join(f'{k}: {pct(s, 1)} %' for k, n, s in NT['tag_adc']))
    NT['pmiss'] = [(str(k), int(len(v)), v.sil.mean(), (v.cls == 4).mean()) for k, v in G.groupby(pd.cut(G.pmiss, [-400, -60, -30, -15, 0, 15, 200]), observed=True)]
    out('paddle miss distance [mm] (silent / far): ' + ', '.join(f'{k}: {pct(s, 1)} / {pct(f, 1)}' for k, n, s, f in NT['pmiss']))
    # edges
    ptree = cKDTree(pads_xy[['pad_cx', 'pad_cy']].to_numpy())
    ang = np.linspace(0, 2 * np.pi, 24, endpoint=False)

    def edge(x, y):
        o_ = np.zeros(len(x)); alive = np.ones(len(x), bool)
        for R in range(5, 85, 5):
            pts = np.c_[np.repeat(x, 24) + R * np.tile(np.cos(ang), len(x)), np.repeat(y, 24) + R * np.tile(np.sin(ang), len(x))]
            d, _ = ptree.query(pts)
            alive &= (d.reshape(len(x), 24) < 9.0).all(1)
            o_[alive] = R
        return o_
    G['e_tag'] = np.minimum(edge(G.xa.to_numpy(), G.ya.to_numpy()), edge(G.xb.to_numpy(), G.yb.to_numpy()))
    G['e_pred'] = edge(G.px.to_numpy(), G.py.to_numpy())
    NT['edge_tag'] = [(str(k), int(len(v)), v.sil.mean() - v.pred.mean(), np.sqrt(v.sil.mean() * (1 - v.sil.mean()) / len(v)), (v.cls == 4).mean())
                      for k, v in G.groupby(pd.cut(G.e_tag, [5, 15, 30, 50, 100], right=False), observed=True)]
    NT['edge_pred'] = [(str(k), int(len(v)), v.sil.mean() - v.pred.mean(), np.sqrt(v.sil.mean() * (1 - v.sil.mean()) / len(v)))
                       for k, v in G.groupby(pd.cut(G.e_pred, [5, 10, 15, 20, 30, 100], right=False), observed=True)]
    out('residual vs distance of the nearer-to-edge TAG from the edge of its read-out area [mm]: ' +
        ', '.join(f'{k}: {pct(r)} +- {pct(e)}' for k, n, r, e, f in NT['edge_tag']))
    out('residual vs distance of the MID prediction from the edge [mm]: ' + ', '.join(f'{k}: {pct(r)} +- {pct(e)}' for k, n, r, e in NT['edge_pred']))
    sl = G[G.cls == 3]; fo = G[G.cls == 6]
    NT['window'] = dict(sil_pre=(sl.n_pre > 0).mean(), fo_pre=(fo.n_pre > 0).mean(), sil_post=(sl.n_post > 0).mean(), fo_post=(fo.n_post > 0).mean())
    wexc = ((sl.n_pre > 0).mean() - (fo.n_pre > 0).mean() + (sl.n_post > 0).mean() - (fo.n_post > 0).mean()) * G.sil.mean()
    NT['window']['excess'] = wexc
    out(f'time window: silent muons with a chamber hit -1000..140 ns {pct(NT["window"]["sil_pre"], 1)} % (found: {pct(NT["window"]["fo_pre"], 1)}), '
        f'310..3000 ns {pct(NT["window"]["sil_post"], 1)} % (found: {pct(NT["window"]["fo_post"], 1)}) -> {pct(wexc)} % of the tested muons')
    RES['tests'] = NT

    # wrong-time hits
    sh = sorted(glob.glob(os.path.join(D, 'shift', 'run*.npz')))
    if sh:
        Hs = {k: 0 for k in ('h_silent', 'h_found', 'f_silent', 'f_found')}
        Ns = {'silent': 0, 'found': 0, 'far': 0}
        cand = []
        for p in sh:
            d = np.load(p)
            for k in Hs:
                Hs[k] = Hs[k] + d[k]
            n = json.loads(str(d['n']))
            for k in Ns:
                Ns[k] += n[k]
            cand.append(d['cand'])
            binw, span = float(d['bin']), float(d['span'])
        cand = np.concatenate(cand)
        nf = len(Hs['f_silent'])
        cen = nf // 2
        pk = slice(cen - 4, cen + 5)                        # +-1 us around a multiple of the frame
        rest = np.r_[0:cen - 40, cen + 40:nf]
        RS = {}
        for k in ('silent', 'found'):
            f = Hs['f_' + k]
            exp = f[rest].mean() * 9
            RS[k] = dict(n=Ns[k], peak=int(f[pk].sum()), expected=float(exp), per_muon=float((f[pk].sum() - exp) / Ns[k]),
                         random_per_muon_ms=float(f[rest].sum() / len(rest) * 4 / Ns[k] * 1000))
        out(f'\nwrong-time search ({len(sh)} runs): hits of live pads within 14.4 mm of the prediction, +-3.2 ms around the muon, folded on '
            f'the 92.16 us frame, |dt| > 5 us:')
        for k in ('silent', 'found'):
            out(f'   {k}: {RS[k]["n"]} muons; hits within +-1 us of a multiple of the frame: {RS[k]["peak"]} for {RS[k]["expected"]:.1f} expected '
                f'from the flat level -> {100 * RS[k]["per_muon"]:.3f} % of the muons; random level {RS[k]["random_per_muon_ms"]:.4f} hits per muon per ms')
        RES['shift'] = RS
        RES['shift_hist'] = dict(bin=binw, span=span, silent=Hs['h_silent'].tolist(), found=Hs['h_found'].tolist(),
                                 fold_silent=Hs['f_silent'].tolist(), fold_found=Hs['f_found'].tolist(), n=Ns)

    # asynchronous logic pulses of the scintillator channels
    sc = sorted(glob.glob(os.path.join(D, 'scint', 'run*.json')))
    if sc:
        from collections import Counter
        n40 = 0; pres = Counter(); miss = []; ntri = 0; tri40 = 0; span = 0.0
        for f in sc:
            J = json.load(open(f))
            n40 += J['n40']; ntri += J['n_triple']; tri40 += J['triple_with40']; span += J['span_s']
            for k_, v in J['present'].items():
                pres[k_] += v
            miss += J['missing']
        ev = {}
        for m in miss:
            ev.setdefault((m['title'], m['t']), []).append(m)
        one = [v[0] for v in ev.values() if len(v) == 1]
        glitch = sum(1 for v in ev.values() if len(v) == 3)

        def where(m):
            near = np.array(m['near'])
            if len(near) == 0:
                return 'none'
            kk = np.rint(near / FRAME)
            if np.any((np.abs(near - kk * FRAME) < 200) & (kk != 0)):
                return 'frame'
            return 'near' if np.any(np.abs(near) < 2000) else 'random'
        wh = Counter(where(m) for m in one)
        loss = {c: 1 - pres[c] / n40 for c in ('41', '44', '45')}
        SC = dict(runs=len(sc), n40=n40, hours=span / 3600, loss=loss, single_missing=len(one), where=dict(wh), glitch40=glitch,
                  triples=ntri, triples_without40=ntri - tri40, mean_loss=float(np.mean(list(loss.values()))))
        out(f'\nasynchronous logic pulses (scintillator channels of VMM 0, {len(sc)} runs, {n40} coincidence hits 0:40, {span / 3600:.0f} h):')
        out('   P(single paddle hit missing | coincidence hit recorded): ' + ', '.join(f'0:{c} {100 * v:.3f} %' for c, v in loss.items()) +
            f' -> {100 * SC["mean_loss"]:.2f} % per hit')
        out(f'   of the {len(one)} single losses: no hit of that channel within 2 ms {wh.get("none", 0)}, a hit 60 ns - 2 us away {wh.get("near", 0)}, '
            f'at a multiple of the frame {wh.get("frame", 0)}, random {wh.get("random", 0)}; coincidence hits with a glitched time stamp '
            f'(all three singles away): {glitch} ({100 * glitch / n40:.3f} %); triples of singles without a 0:40 hit: {ntri - tri40} of {ntri}')
        RES['scint'] = SC

    # ------------------------------------------------------------------ K scan
    kp = os.path.join(D, 'wk2', 'class_table_K.csv')
    if os.path.exists(kp):
        K = pd.read_csv(kp)
        sels = K.sel.unique()
        out(f'\n=== 8. Global threshold scan of 3-5 Nov (det2_audit_wk2_table.py; selections {list(sels)})')
        Kc = K[(K.probe == 'P2_MID') & (K.sel == ('clean' if 'clean' in sels else sels[0]))].copy()
        # prediction: REF thresholds shifted by (K - K_REF) x 0.8 mV on every channel (wk2 has no trims: indicative)
        Rf = T[(T.fam == 'REF') & ~T.badch]
        RES['kscan'] = []
        for r in Kc.sort_values('K').itertuples():
            if r.n < 150:
                continue
            dz = (r.K + 12) * 0.8 * 1.11 / 4.5 / CAL[PRIM][2] / Rf.m_pred
            p = DR.F((Rf.zT + dz).clip(lower=0).to_numpy(), Rf.tb.to_numpy()).mean()
            out(f'   K {int(r.K):+4d} (n {int(r.n):5d}): silent {100 * r.silent:5.1f} +- {100 * r.silent_err:.1f} % | DREAM at REF thresholds '
                f'{(r.K + 12) * 0.8:+.0f} mV: {pct(p, 1)} % | difference {100 * (r.silent - p):+.1f}')
            RES['kscan'].append(dict(K=int(r.K), n=int(r.n), silent=r.silent, err=r.silent_err, pred=p, found=r.found))
        out('   (K is a DAC offset of the global threshold, 0.8 mV per count from the logbook; REF sits at K = -12 on the MID chips;')
        out('    clean = no masked, dead or blind pad within the probe radius; wk2 has no per-channel trims: indicative)')

    # ------------------------------------------------------------------ det5 control
    d5 = os.path.join(D, 'det5', 'ntuple')
    if os.path.isdir(d5) and glob.glob(os.path.join(d5, 'run*.npz')):
        out('\n=== 9. Control: det5 at the same stand position (P2_MID, runs 391-406, 23-24 Nov), DREAM det5_long1 (9 Sep)')
        M5, H5, _ = L.load(d5, os.path.join(D, 'det5', 'chunks.json'))
        M5 = L.add_hit_summary(M5, H5)
        M5['sil'] = (M5.cls == 3).astype(float)
        T5 = M5[~M5.tp & M5.tested & (M5.probe == 2)]
        RES['det5'] = {}
        for cfg, g in T5.groupby('cfg'):
            u = (g.a_any - (B_ADC - DELTA)) / g.gain
            med = u[u > 0].median()
            ct = {k: (g.cls == c).mean() for k, c in (('found', 6), ('silent', 3), ('far', 4), ('late', 5))}
            out(f'   {cfg}: n {len(g)}, found {pct(ct["found"], 1)} silent {pct(ct["silent"], 1)} far {pct(ct["far"], 1)} late {pct(ct["late"], 1)} %; '
                f'median recorded amplitude {med:.1f} units (det2: {((Tg.a_any - (B_ADC - DELTA)) / Tg.gain)[Tg.a_any > 0].median():.1f}); 5 % quantile {u[u > 0].quantile(0.05):.1f}')
            RES['det5'][cfg] = dict(n=int(len(g)), median_u=float(med), q05=float(u[u > 0].quantile(0.05)), **ct)
        p5 = os.path.join(D, 'det5', 'dream_det5_c345_clean.pkl')
        if os.path.exists(p5):
            t5 = pd.read_pickle(p5)
            med5 = np.median(t5.a_near[t5.a_near >= 28])
            ref5 = T5[T5.fam == 'REF']
            u5 = ((ref5.a_any - (B_ADC - DELTA)) / ref5.gain)
            thr5 = pd.read_csv(os.path.join(D, 'det5', 'thr_cfg.csv')) if os.path.exists(os.path.join(D, 'det5', 'thr_cfg.csv')) else None
            uT = ((np.median(thr5[thr5.cfg.str.contains('trimmed_Km18_v1_hvm$') & thr5.vmm.isin(range(8, 14))].dist_mV) if thr5 is not None else 17.0) * 1.11 + DELTA) / 4.5
            out(f'   DREAM det5 (tracks > 10 mm from bench-dead pads, connectors 3-5, n {len(t5)}): median {med5:.0f} ADC, no hit anywhere {pct(1 - t5.hit_any.mean())} %')
            RES['det5']['dream'] = dict(n=int(len(t5)), median=float(med5), nohit=float(1 - t5.hit_any.mean()), x=[], loss=[])
            for x in (0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8):
                RES['det5']['dream']['x'].append(x)
                RES['det5']['dream']['loss'].append(float((t5.a_any < x * np.median(t5.a_near[t5.a_near >= x * med5])).mean()))
            # threshold in units of the median of the found, iterated on the DREAM spectrum
            mu = u5[u5 > 0].median()
            x_T = uT / mu
            loss = float((t5.a_any < x_T * np.median(t5.a_near[t5.a_near >= x_T * med5])).mean())
            out(f'   REF: nominal threshold {uT:.1f} units = {x_T:.2f} of the median recorded amplitude ({mu:.1f}) -> DREAM det5 loses {pct(loss, 1)} % '
                f'at that fraction of its own median; stand silent {pct(ref5.sil.mean(), 1)} % -> difference {pct(ref5.sil.mean() - loss, 1)}')
            RES['det5']['REF_pred'] = dict(uT=float(uT), median_u=float(mu), x_T=float(x_T), dream_loss=loss, silent=float(ref5.sil.mean()), n=int(len(ref5)))

    # ------------------------------------------------------------------ budget
    out('\n=== 10. Budget of the silent muons of det2 on the stand (gain <= 6, all pads; % of the tested muons)')
    s_all = Ga.sil.mean()
    Gb = T[(T.gain <= 6)]
    b0 = Gb.pred0.mean()
    b1 = Gb.pred.mean() - b0
    bbad = RES['bad_excess']['excess']
    bdt = NT['dead_time']['excess']
    bhv = NT.get('hv', {}).get('excess', 0.0)
    bwin = NT['window']['excess']
    bro = RES.get('scint', {}).get('mean_loss', 0.0)
    rest = s_all - b0 - b1 - bbad - bdt - max(bhv, 0) - bwin - bro
    bud = [('nothing for DREAM either (pillars, big pillars, zero-signal floor)', b0),
           ('VMM threshold on the low-amplitude tail (measured thresholds on the DREAM spectrum)', b1),
           (f'VMM channels far above their neighbours ({RES["bad_excess"]["n_pads"]} pads > 3 sigma)', bbad),
           ('dead time (channel / chip busy)', bdt), ('hit lost in the read-out chain (asynchronous logic pulses)', bro),
           ('HV events', max(bhv, 0)), ('hit outside the 140-310 ns window', bwin),
           ('not attributed: uniform, independent of pulse height, angle, pad', rest)]
    for lab, v in bud:
        out(f'   {lab:86s} {pct(v):>6s}')
    out(f'   {"total silent":86s} {pct(s_all):>6s}')
    RES['budget'] = [dict(label=l_, value=v) for l_, v in bud] + [dict(label='total silent', value=s_all)]
    out('   the threshold term and the unattributed term under other assumptions (their sum is fixed):')
    RES['budget_variants'] = []
    fixed = s_all - b0 - b1 - rest
    for i, lab in enumerate(CAL):
        bv = Gb[f'pred_c{i}'].mean() - b0
        out(f'      {lab:45s}: threshold {pct(bv)}, not attributed {pct(s_all - b0 - bv - fixed)}')
        RES['budget_variants'].append(dict(label=lab, threshold=bv, rest=s_all - b0 - bv - fixed))
    for lab, col in (('DREAM pad within 22 mm (not anywhere in the event)', 'pred_near'), ('DREAM spectrum of 24 Nov (same voltages, other day)', 'pred_align')):
        bv = Gb[col].mean() - b0
        out(f'      {lab:45s}: threshold {pct(bv)}, not attributed {pct(s_all - b0 - bv - fixed)}')
        RES['budget_variants'].append(dict(label=lab, threshold=bv, rest=s_all - b0 - bv - fixed))
    # DREAM anatomy of the threshold part (stage 59 budget.csv)
    bp = os.path.join(D, 'dream_emu', 'budget.csv')
    if os.path.exists(bp):
        RES['dream_budget'] = pd.read_csv(bp).to_dict('records')
    sp = os.path.join(D, 'dream_emu', 'stability.csv')
    if os.path.exists(sp):
        RES['dream_stability'] = pd.read_csv(sp).to_dict('records')

    json.dump(RES, open(os.path.join(O, 'results.json'), 'w'), default=lambda o_: float(o_) if isinstance(o_, (np.floating, np.integer)) else str(o_))
    T.drop(columns=[c for c in ('hits',) if c in T]).to_pickle(os.path.join(O, 'mid_muons.pkl'))
    out(f'\nwritten: {O}/summary.txt, results.json, mid_muons.pkl')


if __name__ == '__main__':
    sys.exit(main())
