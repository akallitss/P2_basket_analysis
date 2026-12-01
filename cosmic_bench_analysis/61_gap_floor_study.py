#!/usr/bin/env python3
"""61_gap_floor_study.py -- det2 efficiency against the local drift gap, and what a 4 mm floor on the gap would change.

Question (weekly meeting prep, 1 Dec 2026): the det2 drift gap is not uniform (3.3-3.7 mm in the centre, ~4.4 mm over
most of the area, ~7 mm in a ridge). (1) Show the efficiency against the local gap. (2) If the chamber were built so
that no spot is thinner than 4 mm (everything else unchanged), how would signal size, timing and efficiency change,
and how much would their variation over the chamber shrink?

A. Data: det2 long run 430/730 V (25 Nov), tracks >= 2 mm inside the live area (stage 59/60 track table, 40,625
   tracks), local gap from the stage-49 map x 1.11 (true mm, wet-gas drift velocity). Per gap bin: lost share at the
   DREAM threshold (no hit within the matching radius, the 96 % definition) and at a VMM-like threshold (signal of the
   pad nearest the track below 0.140 of the chamber median, the measured-pedestal VMM threshold), median signal.
B. Logistic fit per threshold: logit P(lost) = b0 + b_gap ln(gap/4.4) + b_G lnG + b_t tan(theta) + pillar-distance
   terms, fitted on the tracks away from the 5 big pillars (0.3 %; these are added back unchanged). It holds the gain, the angle and the pillar position fixed while the gap changes. Curve at the
   median gain over the bench mix of angles and pillar positions; 4 mm floor = every track's gap replaced by
   max(gap, 4.0) and the predictions averaged. Errors: 400 parameter draws from the fit covariance.
C. Charge model of stage 60 (p2_charge_mc, both variants 'part' / 'tail', calibrated on today's map): the same
   floor on the det2 gap map; VMM stand thresholds (stand angles) and P2 signal-electron angles; today's pillars and
   the new board (0.5 mm on 4.11 mm hex, both pillar-scaling rules).
D. Per pad (stage-49 pads.csv): signal ~ gap x collection(E), drift time T_d = gap / v_d(E) with the drift velocity
   measured in det2 (stage 49), time spread = 0.166 x T_d (stage 52, 10-15 deg; k is defined on the stage-49 time
   scale, nominal zone ~127 ns, so it is applied there); same drift voltage (300 V) so a thicker spot has a lower
   field. Quoted drift times are scaled so that the nominal zone is 118 ns (stages 48/51).

Out: <data>/Cosmic_Bench/Analysis/det2/gap_floor_20261201/ summary.txt, results.json, eff_vs_gap.csv
Usage: python 61_gap_floor_study.py [--floor 4.0] [--no-mc]
"""
import importlib.util
import json
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('s60', os.path.join(HERE, '60_vmm_design_study.py'))
s60 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s60)

BASE = s60.BASE
OUT = os.path.join(BASE, 'gap_floor_20261201')
RUN = os.path.join(BASE, 'p2_det2_long_run_430_repositioned_11-25-26', 'long_run_det2_430_730')
GS = s60.GAP_SCALE
X_VMM = s60.X_VMM
DV = 300.0                       # drift - mesh voltage at 430/730 V
T_NOM = 118.0                    # ns, nominal-zone drift time (pad pairs with wet diffusion, spread scaling)
K_T = 0.166                      # s68 / T_d at 10-15 deg (stage 52)
BINS = [3.0, 3.5, 3.75, 4.0, 4.25, 4.5, 4.75, 5.0, 5.5, 6.0, 6.5, 7.0, 8.5]
# measured drift velocity in det2 (stage 49 summary; dry-scale field, anchored to Magboltz at 750 V/cm)
VD_E = np.array([250, 312, 375, 437, 500, 562, 624, 687, 750, 812, 875, 937, 1000, 1062, 1125, 1187, 1250, 1312.])
VD_V = np.array([26.1, 30.8, 33.8, 33.4, 33.5, 33.1, 32.7, 31.5, 31.2, 30.6, 29.3, 29.2, 29.4, 29.5, 27.8, 28.4, 27.5, 27.5])
# collection vs field (stage 49 summary, chamber amplitude curve of stage 44), relative to 750 V/cm
COL_E = np.array([450., 750., 900., 1200.])
COL_F = np.array([0.984, 1.0, 0.963, 0.841])

lines = []


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    lines.append(s)


def vd(E):
    return np.interp(E, VD_E, VD_V)


def col(E):
    return np.interp(np.log(E), np.log(COL_E), COL_F)


# ------------------------------------------------------------------ logistic regression (IRLS)
def design_matrix(d, gap):
    ds = d.d_sp.to_numpy()
    return np.column_stack([np.ones(len(d)), np.log(gap / 4.4), d.lnG.to_numpy() - LNG_MED, d.tan_theta.to_numpy(),
                            (ds < 0.6).astype(float), ((ds >= 0.6) & (ds < 1.2)).astype(float)])


NAMES = ['b0', 'ln(gap/4.4)', 'lnG', 'tan(theta)', 'pillar < 0.6 mm', 'pillar 0.6-1.2 mm']


def logit_fit(X, y, it=30):
    b = np.zeros(X.shape[1])
    b[0] = np.log(y.mean() / (1 - y.mean()))
    for _ in range(it):
        p = 1 / (1 + np.exp(-X @ b))
        W = p * (1 - p)
        H = X.T @ (X * W[:, None])
        step = np.linalg.solve(H, X.T @ (y - p))
        step *= min(1.0, 2.0 / np.max(np.abs(step)))
        b += step
        if np.max(np.abs(step)) < 1e-8:
            break
    p = 1 / (1 + np.exp(-X @ b))
    H = X.T @ (X * (p * (1 - p))[:, None])
    return b, np.linalg.inv(H)


def mean_p(X, B):
    """mean predicted probability for each parameter vector in B (n_draw x k)."""
    return (1 / (1 + np.exp(-(X @ B.T)))).mean(axis=0)


def main():
    global LNG_MED
    args = sys.argv[1:]
    floor = float(args[args.index('--floor') + 1]) if '--floor' in args else 4.0
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    R = dict(floor=floor)
    g = s60.load_long()
    g = g[g.gap.notna() & g.lnG.notna()].copy()
    g['gT'] = g.gap * GS
    M = s60.median_found(g.a_near.values)
    LNG_MED = float(g.lnG.median())
    g['lost_dream'] = ~g.is_hit_near.astype(bool)
    g['lost_vmm'] = g.a_near < X_VMM * M
    log(f'61_gap_floor_study: det2 long run 430/730 V (25 Nov), tracks >= 2 mm inside the live area with a gap and gain '
        f'from the stage-49 map: {len(g)}; chamber median signal {M:.0f} ADC')
    log(f'ASSUMPTIONS: gap = stage-49 map x {GS} (true mm, wet gas); DREAM lost = no hit within the matching radius (the '
        f'96 % definition, before accidental subtraction); VMM-like lost = nearest-pad signal < {X_VMM} x chamber median '
        f'(measured pedestals, 29 Nov); measured 3.0 mm pillar lattice (stage 41); same drift voltage {DV:.0f} V everywhere, '
        f'so the local field is {DV:.0f} V / gap; floor = {floor} mm true.')
    log(f'overall: lost DREAM {100 * g.lost_dream.mean():.2f} %, VMM-like {100 * g.lost_vmm.mean():.2f} %; '
        f'tracks below {floor} mm: {100 * (g.gT < floor).mean():.1f} % (pads {g[g.gT < floor].channel_id.nunique()} of '
        f'{g.channel_id.nunique()}), mean gap there {g.gT[g.gT < floor].mean():.2f} mm')

    # ---------------- A. data per gap bin
    g['bin'] = pd.cut(g.gT, BINS)
    rows = []
    for b, d in g.groupby('bin', observed=True):
        n = len(d)
        pdm, pvm = d.lost_dream.mean(), d.lost_vmm.mean()
        rows.append(dict(lo=b.left, hi=b.right, n=n, gap=d.gT.mean(), dream=100 * pdm, e_dream=100 * np.sqrt(pdm * (1 - pdm) / n),
                         vmm=100 * pvm, e_vmm=100 * np.sqrt(pvm * (1 - pvm) / n), lnG=d.lnG.mean(), theta=d.theta.mean(),
                         near=(d.d_sp < 1.0).mean(), med_sig=float(np.median(d.a_near[d.a_near >= 28])) / M))
    A = pd.DataFrame(rows)
    A.to_csv(os.path.join(OUT, 'eff_vs_gap.csv'), index=False)
    log('A. per gap bin (true mm): n, lost DREAM, lost VMM-like [%], median signal / chamber median, mean lnG, mean angle, share within 1 mm of a pillar')
    for r in rows:
        log(f'   {r["lo"]:.2f}-{r["hi"]:.2f}  n {r["n"]:5d}  gap {r["gap"]:.2f}  DREAM {r["dream"]:5.2f} +- {r["e_dream"]:.2f}  '
            f'VMM {r["vmm"]:5.2f} +- {r["e_vmm"]:.2f}  signal {r["med_sig"]:.2f}  lnG {r["lnG"]:+.3f}  theta {r["theta"]:.1f}  near {r["near"]:.2f}')
    R['bins'] = rows

    # ---------------- B. logistic fits, curves and floor
    rng = np.random.default_rng(20261201)
    gcurve = np.linspace(3.2, 7.6, 45)
    bp = g.near_bp.to_numpy().astype(bool)
    gb, g = g[bp], g[~bp]
    fb = len(gb) / (len(g) + len(gb))
    X0 = design_matrix(g, g.gT.to_numpy())
    Xf = design_matrix(g, np.maximum(g.gT.to_numpy(), floor))
    thin = (g.gT < floor).to_numpy()
    log(f'B. fits on {len(g)} tracks away from the big pillars ({len(gb)} near them: lost DREAM {100 * gb.lost_dream.mean():.1f} %, '
        f'VMM-like {100 * gb.lost_vmm.mean():.1f} %, added back unchanged to whole-chamber numbers)')
    R['fit'] = {}
    for key in ('dream', 'vmm'):
        y = g[f'lost_{key}'].to_numpy().astype(float)
        b, C = logit_fit(X0, y)
        B = rng.multivariate_normal(b, C, 400)
        Bc = np.vstack([b, B])
        log(f'B. logistic fit, lost {key}: ' + ', '.join(f'{n} {v:+.3f} +- {np.sqrt(C[i, i]):.3f}' for i, (n, v) in enumerate(zip(NAMES, b))))
        # curve: every track at the same gap, at the median gain (lnG column 0), keeping angle and pillar position
        Xc = X0.copy()
        Xc[:, 2] = 0.0
        cur = []
        for gp in gcurve:
            Xc[:, 1] = np.log(gp / 4.4)
            v = 100 * mean_p(Xc, Bc)
            cur.append(dict(gap=float(gp), p=float(v[0]), lo=float(np.percentile(v[1:], 16)), hi=float(np.percentile(v[1:], 84))))
        yb = 100 * float(gb[f'lost_{key}'].mean())
        p_now = (1 - fb) * 100 * mean_p(X0, Bc) + fb * yb
        p_flr = (1 - fb) * 100 * mean_p(Xf, Bc) + fb * yb
        p_now_t = 100 * mean_p(X0[thin], Bc)
        p_flr_t = 100 * mean_p(Xf[thin], Bc)
        dd, dt_ = p_now - p_flr, p_now_t - p_flr_t
        res = dict(coef=dict(zip(NAMES, map(float, b))), err=dict(zip(NAMES, map(float, np.sqrt(np.diag(C))))), curve=cur,
                   data_all=(1 - fb) * 100 * float(y.mean()) + fb * yb, data_thin=100 * float(y[thin].mean()),
                   model_all=float(p_now[0]), floor_all=float(p_flr[0]), gain_all=float(dd[0]),
                   gain_all_lo=float(np.percentile(dd[1:], 16)), gain_all_hi=float(np.percentile(dd[1:], 84)),
                   model_thin=float(p_now_t[0]), floor_thin=float(p_flr_t[0]), gain_thin=float(dt_[0]),
                   gain_thin_lo=float(np.percentile(dt_[1:], 16)), gain_thin_hi=float(np.percentile(dt_[1:], 84)))
        R['fit'][key] = res
        c4 = [c for c in cur if abs(c['gap'] - 4.0) < 0.06][0]
        log(f'   curve at median gain (bench angles): ' + ', '.join(f'{c["gap"]:.1f}: {c["p"]:.2f}' for c in cur[::5]))
        log(f'   whole chamber: data {res["data_all"]:.2f}, fit {res["model_all"]:.2f} -> with the {floor} mm floor {res["floor_all"]:.2f} '
            f'(gain {res["gain_all"]:.2f}, 68 % {res["gain_all_lo"]:.2f}-{res["gain_all_hi"]:.2f} points)')
        log(f'   tracks below {floor} mm ({100 * thin.mean():.1f} %): data {res["data_thin"]:.2f}, fit {res["model_thin"]:.2f} -> '
            f'{res["floor_thin"]:.2f} (gain {res["gain_thin"]:.2f}, {res["gain_thin_lo"]:.2f}-{res["gain_thin_hi"]:.2f}); '
            f'at exactly {c4["gap"]:.2f} mm and median gain: {c4["p"]:.2f}')

    # ---------------- D. per pad: signal, drift time, time spread
    P = pd.read_csv(os.path.join(RUN, '49_deform_decomposition', 'pads.csv'))
    P = P[P.gap.notna() & np.isfinite(P.gap)].copy()
    gd = P.gap.to_numpy()                       # dry-scale mm (stage 49)
    gt = gd * GS
    E0 = DV / (gd / 10)                         # dry-scale field, as in stage 49
    gd_f = np.maximum(gt, floor) / GS
    E1 = DV / (gd_f / 10)
    T0 = gd / vd(E0) * 1000                     # ns, stage-49 scale
    T1 = gd_f / vd(E1) * 1000
    tn = np.median(T0[(gt >= 4.0) & (gt < 4.9)])
    sc_t = T_NOM / tn
    T0, T1 = T0 * sc_t, T1 * sc_t
    S0 = gt * col(E0)
    S1 = np.maximum(gt, floor) * col(E1)
    s_ref = np.median(S0)
    S0, S1 = S0 / s_ref, S1 / s_ref
    th = gt < floor
    q = lambda a: np.percentile(a, [5, 50, 95])
    D = dict(n_pads=int(len(P)), n_thin=int(th.sum()), time_scale=float(sc_t),
             thin=dict(gap=[float(gt[th].mean()), float(np.maximum(gt, floor)[th].mean())],
                       E_true=[float(np.mean(DV / (gt[th] / 10))), float(DV / (floor / 10))],
                       signal=[float(S0[th].mean()), float(S1[th].mean())],
                       T_d=[float(T0[th].mean()), float(T1[th].mean())],
                       sigma_t=[float(K_T * T0[th].mean() / sc_t), float(K_T * T1[th].mean() / sc_t)]),
             chamber=dict(signal_q=[list(map(float, q(S0))), list(map(float, q(S1)))],
                          signal_rms=[float(np.std(np.log(S0))), float(np.std(np.log(S1)))],
                          T_q=[list(map(float, q(T0))), list(map(float, q(T1)))],
                          sigma_t_q=[list(map(float, K_T * q(T0) / sc_t)), list(map(float, K_T * q(T1) / sc_t))],
                          gap_q=[list(map(float, q(gt))), list(map(float, q(np.maximum(gt, floor))))]))
    R['pads'] = D
    t = D['thin']
    log(f'D. per pad (stage 49, {D["n_pads"]} pads; {D["n_thin"]} below {floor} mm), same drift voltage {DV:.0f} V, drift times x {sc_t:.3f} '
        f'(nominal zone {T_NOM:.0f} ns):')
    log(f'   thin pads: gap {t["gap"][0]:.2f} -> {t["gap"][1]:.2f} mm, field {t["E_true"][0]:.0f} -> {t["E_true"][1]:.0f} V/cm, '
        f'signal {t["signal"][0]:.2f} -> {t["signal"][1]:.2f} of the chamber median ({100 * (t["signal"][1] / t["signal"][0] - 1):+.0f} %), '
        f'drift time {t["T_d"][0]:.0f} -> {t["T_d"][1]:.0f} ns, time spread {t["sigma_t"][0]:.1f} -> {t["sigma_t"][1]:.1f} ns')
    c = D['chamber']
    log(f'   chamber 5/50/95 %: gap {c["gap_q"][0]} -> {c["gap_q"][1]}; signal {c["signal_q"][0]} -> {c["signal_q"][1]} '
        f'(rms of ln {c["signal_rms"][0]:.3f} -> {c["signal_rms"][1]:.3f}); drift time {c["T_q"][0]} -> {c["T_q"][1]}; '
        f'time spread {c["sigma_t_q"][0]} -> {c["sigma_t_q"][1]}')

    # ---------------- C. charge model of stage 60
    if '--no-mc' not in args:
        gf = s60.fit_sample(s60.load_long())
        muons = s60.stand_muons()
        gfl = gf.copy()
        gfl['gap'] = np.maximum(gfl.gap, floor / GS)
        R['mc'] = {}
        for var in ('part', 'tail'):
            p = json.load(open(os.path.join(s60.OUT, f'params_{var}.json')))
            sc = s60.Scorer(p, gf, muons, n=150000, n_p2=120000)
            out = {}
            for lab, kw in [('det2 pillars', {}), ('new board const', dict(pitch=4.11, diam=0.5, rule='const')),
                            ('new board prop', dict(pitch=4.11, diam=0.5, rule='prop'))]:
                sc.g = gf
                a = sc.design(**kw)
                sc.g = gfl
                b = sc.design(**kw)
                out[lab] = dict(stand_now=100 * a['chamber'], stand_floor=100 * b['chamber'], p2_now=100 * a['chamber_p2'],
                                p2_floor=100 * b['chamber_p2'])
                log(f'C. [{var}] {lab}: chamber+threshold share at the VMM stand thresholds, stand angles {100 * a["chamber"]:.2f} -> '
                    f'{100 * b["chamber"]:.2f} %, P2 angles {100 * a["chamber_p2"]:.2f} -> {100 * b["chamber_p2"]:.2f} %')
            R['mc'][var] = out
    json.dump(R, open(os.path.join(OUT, 'results.json'), 'w'), indent=1, default=float)
    log(f'done in {time.time() - t0:.0f} s')
    open(os.path.join(OUT, 'summary.txt'), 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
