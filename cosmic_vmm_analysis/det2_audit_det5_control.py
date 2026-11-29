#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Control of the det2 VMM audit: det5 at the SAME stand position (P2_MID, VMM 8-13, runs 391-406, 23-24 Nov 2026)
against the DREAM bench data of det5 (det5_long1, 9 Sep 2026, 420/820 V), with the same pad-normalised method as
det2_audit_breakdown.py: is the silent share of another chamber at that position also what its own DREAM spectrum and
the VMM threshold predict?

Differences from det2, all written to the summary: the DREAM reference is 2.5 months older and its voltages are the
bench ones (the stand HV of det5 is read from the run config, not assumed equal); the bench had a dead pin row on det5
connector 4 (tracks within 10 mm of a bench-dead pad are left out of the reference); no measured threshold edges for
these runs (threshold = 1.11 ADC/mV x dist_mV + Delta above the pedestal). Primary since 29 Nov: the pedestal of each channel
measured with the test pulser on 29 Nov (det5 was read by the same VMM 8-13) and Delta = lever - direct of its chip; the
older fixed pedestal 46 - DELTA ADC is kept as variants.

Usage: det2_audit_det5_control.py [--dir AUDIT_DIR]
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import det2_audit_lib as L                      # noqa: E402
import det2_audit_breakdown as B                # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--dir', default=B.DEF_DIR)
    a = ap.parse_args()
    D = a.dir
    O = os.path.join(D, 'breakdown')
    out = B.Out(os.path.join(O, 'summary_det5.txt'))
    pd.set_option('display.width', 250)
    mp = pd.read_csv(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'Detector_Mapping', 'P2_BASKET',
                                  'P2_BASKET_mapping.csv'))
    lo = mp.connector_number.min()
    pads_xy = mp[mp.connector_number.isin([3 + lo - 1, 4 + lo - 1, 5 + lo - 1])][['channel_id', 'pad_cx', 'pad_cy']].reset_index(drop=True)
    t5 = pd.read_pickle(os.path.join(D, 'det5', 'dream_det5_c345_clean.pkl')).copy()
    t5['tan_theta'] = t5.tan
    t5['is_hit_any'] = t5.hit_any
    gm = B.gain_map(t5, pads_xy)
    DR = B.Dream(t5, gm)
    out('det5 control (det2_audit_det5_control.py)')
    out(f'DREAM det5_long1 (9 Sep, 420/820 V), connectors 3-5, tracks >= 2 mm inside the live area and > 10 mm from a bench-dead pad: {len(t5)} '
        f'tracks, median {np.median(t5.a_near[t5.a_near >= 28]):.0f} ADC, no hit anywhere {100 * (1 - t5.hit_any.mean()):.2f} %; gain map rms of ln {np.std(np.log(gm)):.3f}')
    M, H, metas = L.load(os.path.join(D, 'det5', 'ntuple'), os.path.join(D, 'det5', 'chunks.json'))
    M = L.add_hit_summary(M, H)
    M = M[~M.tp & M.tested & (M.probe == 2)].copy()
    M['sil'] = (M.cls == 3).astype(float)
    M['geff'] = M.gain.map(B.GEFF)
    i0, i1 = M.h_i0.to_numpy(), M.h_i1.to_numpy()
    hx = np.full(len(M), np.nan); hy = np.full(len(M), np.nan)
    for k in range(len(M)):
        s = slice(i0[k], i1[k])
        tm = H['t'][s]
        w = (tm >= L.LO) & (tm <= L.HI) & (H['f'][s] == 1)
        if w.any():
            j = np.nonzero(w)[0][np.argmax(H['a'][s][w])]
            hx[k], hy[k] = H['x'][s][j], H['y'][s][j]
    tree = cKDTree(pads_xy[['pad_cx', 'pad_cy']].to_numpy())
    d, i = tree.query(M[['pcx', 'pcy']].to_numpy())
    M['m_pred'] = pads_xy.channel_id.map(gm).to_numpy()[i]
    okh = np.isfinite(hx)
    dd, ii = tree.query(np.c_[np.where(okh, hx, 0), np.where(okh, hy, 0)])
    M['m_hit'] = np.where(okh & (dd < 8), pads_xy.channel_id.map(gm).to_numpy()[ii], np.nan)
    thr = pd.read_csv(os.path.join(D, 'det5', 'thr_cfg.csv'))
    M['dist'] = np.nan
    for lab in M.cfg.unique():
        g = M.gain[M.cfg == lab].iloc[0]
        key = lab.split()[1]
        full = [c for c in thr.cfg.unique() if f'gain{g:.1f}' in c and c.split('opt_cosmic_')[1].replace('_hvm', '').replace('_v1', '') == key
                and not c.endswith('_tpA')]
        s = thr[thr.cfg == full[0]].set_index(['vmm', 'ch']).dist_mV
        m = M.cfg == lab
        M.loc[m, 'dist'] = [s.get((v, c), np.nan) for v, c in zip(M.pv[m], M.pc[m])]
    M['tb'] = np.clip(np.digitize(M.tan, B.TB) - 1, 0, 7)
    R = {}
    # measured pedestals (pulser run of 29 Nov, det2_audit_pedestal_run.py): det5 was read by VMM 8-13 on 23-24 Nov,
    # the chips measured; per channel for the amplitude, chip-median (lever - direct) in the threshold
    pp = os.path.join(D, 'pedestal', 'pedestal_direct.csv')
    dp = os.path.join(D, 'pedestal', 'delta.csv')
    variants = [B.DELTA, 1.0, 8.0]
    if os.path.exists(pp) and os.path.exists(dp):
        P = pd.read_csv(pp)
        pc_ = {(round(g, 1), int(v), int(c)): x for g, v, c, x in zip(P.gain, P.vmm, P.ch, P.ped)}
        pm_ = {(round(g, 1), int(v)): x for (g, v), x in P.groupby(['gain', 'vmm']).ped.median().items()}
        DLt = pd.read_csv(dp)
        DLt = DLt[DLt.set.str.startswith('hv0')]
        dm_ = {(round(g, 1), int(v)): x for (g, v), x in DLt.groupby(['gain', 'vmm']).delta.median().items()}
        g_ = M.gain.round(1).to_numpy()
        M['ped_m'] = [pc_.get((g, v, c), pm_.get((g, v), np.nan)) for g, v, c in zip(g_, M.pv, M.pc)]
        M['dlt_m'] = [dm_.get((g, v), np.nan) for g, v in zip(g_, M.pv)]
        if M.ped_m.notna().any():
            variants = ['pulser'] + variants
    R['primary'] = str(variants[0])
    for delta in variants:
        if delta == 'pulser':
            uT = ((1.11 * M.dist + M.dlt_m.fillna(B.DELTA)) / M.geff)
            uA = (M.a_any - M.ped_m.fillna(B.B_ADC - B.DELTA)) / M.geff
        else:
            uT = ((1.11 * M.dist + delta) / M.geff)
            uA = (M.a_any - (B.B_ADC - delta)) / M.geff
        uT = uT.fillna(uT.median())
        w = DR.weights(M.tb.to_numpy())
        Gs = np.array([0.4, 0.3])
        zq = B.wq(DR.t.z.to_numpy(), w, 1 - Gs)
        k = float(np.mean(np.quantile((uA / M.m_hit).fillna(-1), 1 - Gs) / zq))
        M['zT'] = uT / k / M.m_pred
        M['pred'] = DR.F(M.zT.to_numpy(), M.tb.to_numpy())
        M['pred0'] = DR.F(np.full(len(M), 28.0 / np.median(t5.a_near[t5.a_near >= 28])), M.tb.to_numpy())
        out(f'\npedestal = {"measured per channel (29 Nov pulser)" if delta == "pulser" else f"46 - {delta} ADC"}: k = {k:.4f} VMM units per DREAM ADC (det2: 0.027-0.029 -> det5 stand signal / bench signal is '
            f'{k / 0.028:.2f} of det2\'s); median threshold {uT.median():.2f} units, median recorded amplitude {uA[uA > 0].median():.1f} units, '
            f'median z_T {M.zT.median():.3f}')
        out(f'   all: n {len(M)}, silent {100 * M.sil.mean():.2f} %, DREAM nothing {100 * M.pred0.mean():.2f}, predicted at the threshold '
            f'{100 * M.pred.mean():.2f} -> residual {100 * (M.sil.mean() - M.pred.mean()):+.2f}')
        R[str(delta)] = dict(k=k, n=int(len(M)), silent=float(M.sil.mean()), pred0=float(M.pred0.mean()), pred=float(M.pred.mean()),
                             zT=float(M.zT.median()), u_med=float(uA[uA > 0].median()))
        if str(delta) == R['primary']:
            pc = [('pred0', 'pred_DREAM0'), ('pred', 'pred')]
            R['by_cfg'] = B.table(M, 'cfg', pc, 'per configuration', out, [('zT', 'zT_med')]).to_dict('records')
            R['by_chip'] = B.table(M, 'pv', pc, 'by chip', out, [('zT', 'zT_med'), ('m_pred', 'm_local')]).to_dict('records')
            o = B.table(M, pd.cut(M.tan, [0, .1, .2, .3, .45]), pc, 'by tan(theta)', out)
            o['tan'] = o['tan'].astype(str)
            R['by_tan'] = o.to_dict('records')
            o = B.table(M, pd.cut(M.zT, [0, 0.2, 0.3, 0.4, 0.5, 0.7, 5]), pc, 'by threshold in units of the local median signal', out, [('zT', 'zT_med')])
            o['zT'] = o['zT'].astype(str)
            R['by_zT'] = o.to_dict('records')
            gp = M.groupby(['pv', 'pc'])
            P = pd.DataFrame({'n': gp.size(), 'sil': gp.sil.mean(), 'pred': gp.pred.mean()}).reset_index()
            P = P[P.n >= 30]
            P['z'] = (P.sil - P.pred) / np.sqrt(np.clip(P.pred * (1 - P.pred), 1e-3, None) / P.n)
            hi = P[P.z > 4].sort_values('z', ascending=False)
            out(f'pads (>= 30 muons) more than 4 sigma above the prediction: {len(hi)}: ' +
                ', '.join(f'{r.pv}:{r.pc} {100 * r.sil:.0f} % (n {r.n})' for r in hi.itertuples()))
            exc = ((hi.sil - hi.pred) * hi.n).sum() / len(M)
            out(f'   they carry {100 * exc:.2f} % of the tested muons')
            R['bad_pads'] = dict(n=int(len(hi)), excess=float(exc), pads=[(int(r.pv), int(r.pc), float(r.sil), int(r.n)) for r in hi.itertuples()])
            bad = set(zip(hi.pv, hi.pc))
            M['flag'] = [(v, c) in bad for v, c in zip(M.pv, M.pc)]
            R['groups'] = {}
            for lab, m in (('connector 5 (chips 12, 13), all pads', M.pv.isin([12, 13])),
                           ('connectors 3-4 (chips 8-11), all pads', M.pv.isin([8, 9, 10, 11])),
                           ('connectors 3-4 without the flagged pads', M.pv.isin([8, 9, 10, 11]) & ~M.flag),
                           ('all, without the flagged pads', ~M.flag)):
                g = M[m]
                e = np.sqrt(g.sil.mean() * (1 - g.sil.mean()) / len(g))
                out(f'   {lab:42s}: n {len(g):5d}, silent {100 * g.sil.mean():5.2f} +- {100 * e:.2f} %, predicted {100 * g.pred.mean():5.2f} -> {100 * (g.sil.mean() - g.pred.mean()):+.2f}')
                R['groups'][lab] = dict(n=int(len(g)), silent=float(g.sil.mean()), err=float(e), pred=float(g.pred.mean()))
    json.dump(R, open(os.path.join(O, 'results_det5.json'), 'w'))


if __name__ == '__main__':
    sys.exit(main())
