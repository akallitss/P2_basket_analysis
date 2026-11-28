#!/usr/bin/env python3
"""56_deform_delay_map.py -- what is the smooth +-6 ns "fitted delay" map of det2 (stage 49, sl_dt0)?

The stage-47/49 cross-convolution fit gives per pad (sliding 18 mm) a shift dt0 of the mean pulse, after the
drift box and the ion tail are accounted for. delay = -dt0 (positive = the pad's pulse starts LATER). The map
is smooth (5-95 % -5 .. +6 ns), not connector-shaped. The audit's candidate was the light path in the trigger
scintillators (every time is measured from the scintillator trigger). This stage tests that and the chamber
alternatives.

RESULT (det2_long_repos, 25 Nov, 430/730 V; numbers from summary.txt of the run of 28 Nov):
  The map is a real start-time shift with (at least) two parts that run the same way across this board, plus
  fit leakage. Solid: (1) it is a time offset, not a fit artefact: the 24 Nov zero-drift-field peak times follow
  it with slope 0.75 +- 0.20 (reg24; 0.76 +- 0.27 reg8) once the ion-tail / gain term of the same regions is
  regressed out, and it is the same map on 24 and 25 Nov (r = 0.78 reg24, 0.77 reg48). (2) The trigger light
  path is real and measured event by event: at a FIXED place the P2 and M3 times depend on the track slope as
  a bottom-counter effect would, beta(z) = a (z - z0) with a = 9.2 +- 1.0 ns/m along M3 y, z0 = 55 +- 72 mm
  (bottom counter assumed at -76 mm); joint fit a_bot = 8.4 +- 0.7 ns/m (y), 1.2 +- 0.7 (x), top counter
  0.8 +- 0.5 / 0.4 +- 0.5 ns/m (chi2 3.5/7 and 8.1/7 over 8 M3 planes + P2). Second handle: the M3 position
  gradient at fixed slope, 8.1 +- 0.7 ns/m (y). Independent confirmation on other boards and months: det1 (P2
  at z 709, July) d t/d ty = +5.9 +- 0.7 ns per unit slope, model +6.0; det5 (Sept) +3.5 +- 1.1, model +1.8.
  So the coincidence time is set by the bottom counter (the later signal), with its light read out at the low-y
  end, effective light speed ~12 cm/ns (11-13). (3) Its share of the det2 map: sd 1.2 ns (5-95 % +-1.9 ns), about
  half the main gradient (-1.0 of -2.1 ns/100 mm along pad x = M3 y); map sd 3.50 -> 2.81 ns once removed.
  (4) Its share of the time spread is negligible: model rms 1.1 ns, single-pad s68 21.62 -> 21.50 ns (gap
  classes 19.37 -> 19.32, 21.00 -> 20.92, 24.78 -> 24.43, 33.3 -> 32.1); the event-by-event time common to P2 and
  M3 (any trigger jitter incl. the light path) is 11 +- 3.5 ns^2 (3.3 ns rms, < 4.3 ns at 2 sigma), < 0.45 ns
  of a 20 ns spread in quadrature. Stage 52 / audit timing numbers need no trigger correction.
  Not settled: the remainder (sd 2.8 ns) grows with the routed readout-trace length within connectors,
  8.0 +- 0.6 ns/m (6.9 +- 0.6 with drift time and gain held fixed), near the 5.9 ns/m signal propagation of the
  0.125 mm trace on 0.2 mm FR4 (Gerber lengths 39-531 mm, routed = 1.04 x straight, so no hidden detour); it
  also carries ion-tail leakage (+4.1 +- 0.2 ns per e-fold of lnG; drift-time leakage -0.02 ns/ns) and
  connector offsets -1.9 .. +2.6 ns. On det1 / det5 the same regression gives +2.7 +- 0.7 / -3.4 +- 1.0 ns/m and
  their maps are dominated by fit leakage (lnG +7 ns/e-fold on det1, drift time -0.32 ns/ns on det5), so a
  board term beyond the physically required ~3 ns of propagation is NOT established. The map alone cannot split
  trigger / trace / position (r(trigger part, trace) = 0.84); only the per-event slope test fixes the trigger
  part. What happens with the trace length is a pure shift (within connectors, t_l10 +19, t_t50 +21 ns/m;
  r2050 / rise / fwhm +1..+2 ns/m), not a slower edge. What would settle it: a board turned by 90 or 180 deg on
  the bench (trigger stays, trace map turns), or a pulser injected on pads at different trace lengths.

METHOD
  A  the map: plane fit, per connector, vs routed trace length (Gerber), radius, pad position, ion tail S and
     intrinsic gain lnG (stage 49); with and without connector offsets; edge times vs trace (shift or slower edge).
  B  zero drift field (24 Nov 430/430, stage 44 regional t0 offsets, tom): weighted regression
     off0 ~ delay + S + lnG over reg8 / reg24 regions (a real start shift has slope 1).
  C  P2 within-pad slope test. Leading pad of tracked single-pad events (stage-47 sample, track within 8 mm
     of the pad centre), r = t_l20 - pad median, robust fit r ~ 1 + tx + ty + even slope terms + position in
     the pad. A trigger time T = a_top . p_top + a_bot . p_bot (p = track position at the scintillator plane,
     M3 frame) gives d r / d t = -(a_top (z_top - z) + a_bot (z_bot - z)) at fixed pad.
  D  M3 planes (FEU 1, decoded from the raw fdf; per plane the summed waveform of the hit channels, 10/20 %
     leading edge): r_k ~ own position (x, y, x^2, y^2) + even slope terms + tx + ty. All planes + P2 give
     beta(z) = -(a_top (z_top - z) + a_bot (z_bot - z)); weighted LS for a_top, a_bot (x and y).
  E  common mode: cov(P2 residual, M3 plane residuals) over events = variance of everything common to the
     two detectors (the trigger time, whatever its origin).
  F  correction: the fitted light-path model applied to the P2 times; change of the single-pad time spread
     per drift-gap class and of the delay map. Plus the trigger-phase (ftst) bin table.
  G  days: dt0 per region (reg24, reg48) on 25 Nov and on 24 Nov (alignment + drift-scan 430_730 sub-runs,
     stage-51 waveforms), same recipe (stage-47 functions, reference connectors 4-7, T_ref 125 ns).
  H  other boards (det1_long5, det5_long1; same pad / trace design): test C with the det2 light-path model as
     prediction (other z, other month), and their stage-49 maps vs trace length with the predicted trigger part
     removed. Trace lengths: routed copper per net from the KiCad Gerbers (X2 net attributes; net
     /Sector<sector>/Sig<strip>, checked: the mapping's pad via lies on that net's B.Cu trace for all 1280 pads).

ASSUMPTIONS (written to summary.txt): alignment = stage 34 trimmed fit (P2 plane z from alignment.npz, M3
frame); scintillators centred at (0, 0), 600 x 600 mm ("roughly", run_config.py), z = 1412 / -76 mm (from the
bench geometry diagram as quoted in run_config.py; not measured); PMT positions unknown (the test does not need
them: any light-path or walk effect that depends on the crossing point enters as a gradient); M3 planes at
z = 1302, 1185, 144, 24 mm, DREAM d -> plane from cosmic_bench_m3_tracking config (asic_n = 96 + d; even d
measure y, odd d measure x; checked by the micro-TPC quadratic term); gap classes and lnG/S from stage 49
(dry-gas scale); lattice / guard not used (timing only); run det2_long_repos, 430/730 V; day check on
det2_initial2 sub-runs at 430/730; det1 / det5 assume the same trigger counters as in Nov (their slope test checks it).

Out (<run>/56_deform_delay_map/): m3_times.pkl (cache of the FEU-1 plane times), slope_terms.csv (beta per
plane), map_terms.csv (per pad: delay, trigger part d_trig, corrected dc, trace), routed_traces.csv (Gerber
lengths per channel), regions_days.csv, other_boards_slopes.csv, delay_map.png, slope_test.png, summary.txt;
m3_raw/ holds the decoded FEU-1 files (*_01.root, ~0.55 GB each, not in git).
Usage: python3 56_deform_delay_map.py [run_key] [--m3-dir DIR] [--rebuild-m3]
       The FEU-1 files: copy raw_daq_data/*_01.fdf of the run from the bench server and run
       mm_dream_reconstruction/build/decoder/decode <f>.fdf <f>.root into <run>/56_deform_delay_map/m3_raw/.
"""
import argparse
import glob
import importlib.util
import math
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p2_qa_config as qa       # noqa: E402
import p2_deform as pdf         # noqa: E402
import p2_waveforms as pw       # noqa: E402

_spec = importlib.util.spec_from_file_location('s47', os.path.join(HERE, '47_deform_pulse_maps.py'))
s47 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(s47)

Z_TOP, Z_BOT = 1412.0, -76.0                       # trigger scintillators (run_config.py, "from geometry diagram")
M3Z = {0: 1302, 1: 1302, 2: 1185, 3: 1185, 4: 144, 5: 144, 6: 24, 7: 24}
M3K = {d: ('y' if d % 2 == 0 else 'x') for d in M3Z}  # coordinate measured by the plane
MAPPING = os.path.join(HERE, '..', 'Detector_Mapping', 'P2_BASKET', 'P2_BASKET_mapping.csv')
GERBER = os.path.join(HERE, '..', '..', 'Detector_Drawings', 'Version_Apr26', 'FABRICATION_P2', 'Gerber')
OTHER_KEYS = ('det1_long5', 'det5_long1')         # same board design, same bench, other months / z
SCAN_KEY = 'det2_initial2'
SCAN_SUBS = ('alignment_det2_430_730', 'drift_scan_det2_430_730')
RNG = np.random.default_rng(20261128)


def robust_fit(X, y, it=6, k=3.0):
    """Iteratively trimmed LS (|r| < k s68). Returns b, e, mask."""
    w = np.isfinite(y) & np.isfinite(X).all(1)
    ok = w.copy()
    for _ in range(it):
        b, *_ = np.linalg.lstsq(X[w], y[w], rcond=None)
        r = y - X @ b
        sc = pdf.s68(r[w])
        w = ok & (np.abs(r) < k * sc)
    r = y - X @ b
    cov = np.var(r[w]) * np.linalg.inv(X[w].T @ X[w])
    return b, np.sqrt(np.diag(cov)), w


def routed_lengths(out):
    """Routed copper length per pad net from the KiCad Gerbers (X2 net attributes; 0.125 mm conductor
    apertures on B.Cu and F.Cu, lines and arcs). Net /Sector<sector>/Sig<strip> of the mapping (checked: the
    mapping's pad via lies on a B.Cu point of that net for all 1280 pads). Cached in <out>/routed_traces.csv."""
    f = os.path.join(out, 'routed_traces.csv')
    if os.path.isfile(f):
        return pd.read_csv(f)
    tot = {}
    for layer in ('B_Cu', 'F_Cu'):
        lines = open(os.path.join(GERBER, f'P2_BASKET-{layer}.gbr')).read().split('\n')
        func, pend = {}, None
        for ln in lines:
            mm = re.match(r'%TA\.AperFunction,([^*]+)\*%', ln)
            if mm:
                pend = mm.group(1).split(',')[0]
            mm = re.match(r'%ADD(\d+)', ln)
            if mm:
                func[int(mm.group(1))] = pend; pend = None
        cond = {k for k, v in func.items() if v == 'Conductor'}
        ap = net = None; x = y = 0.0; mode = 'G01'; region = False
        for ln in lines:
            if ln.startswith('%TO.N,'):
                net = ln[6:].rstrip('*%'); continue
            if ln.startswith('%TD*%') or ln.startswith('%TD.N'):
                net = None; continue
            if ln.startswith('G36'):
                region = True; continue
            if ln.startswith('G37'):
                region = False; continue
            if ln in ('G01*', 'G02*', 'G03*'):
                mode = ln[:3]; continue
            mm = re.match(r'^D(\d+)\*$', ln)
            if mm and int(mm.group(1)) >= 10:
                ap = int(mm.group(1)); continue
            mm = re.match(r'^(?:X(-?\d+))?(?:Y(-?\d+))?(?:I(-?\d+))?(?:J(-?\d+))?D0([123])\*$', ln)
            if not mm:
                continue
            nx = int(mm.group(1)) / 1e6 if mm.group(1) else x
            ny = int(mm.group(2)) / 1e6 if mm.group(2) else y
            if mm.group(5) == '1' and not region and ap in cond and net:
                if mode == 'G01':
                    d = math.hypot(nx - x, ny - y)
                else:
                    i = int(mm.group(3) or 0) / 1e6; j = int(mm.group(4) or 0) / 1e6
                    a0 = math.atan2(-j, -i); a1 = math.atan2(ny - y - j, nx - x - i)
                    d = math.hypot(i, j) * (((a0 - a1) if mode == 'G02' else (a1 - a0)) % (2 * math.pi))
                tot[(net, layer)] = tot.get((net, layer), 0.0) + d
            x, y = nx, ny
    m = pd.read_csv(MAPPING)
    m['net'] = '/Sector' + m.sector.astype(str) + '/Sig' + m.strip.astype(str)
    m['L_B'] = m.net.map(lambda n: tot.get((n, 'B_Cu'), np.nan)); m['L_F'] = m.net.map(lambda n: tot.get((n, 'F_Cu'), np.nan))
    m['routed'] = m.L_B + m.L_F
    m['straight'] = np.hypot(m.via_x - m.pin_x, m.via_y - m.pin_y)
    r = m[['channel_id', 'net', 'L_B', 'L_F', 'routed', 'straight']]
    r.to_csv(f, index=False)
    return r


def wls(X, y, e):
    """Weighted LS -> b, cov, chi2."""
    w = 1 / np.asarray(e) ** 2
    A = X.T @ (X * w[:, None]); b = np.linalg.solve(A, X.T @ (w * y)); C = np.linalg.inv(A)
    return b, C, float((w * (y - X @ b) ** 2).sum())


def within_reg(Q, y, xs, conn=True):
    """OLS of Q[y] on centred Q[xs] (+ connector offsets). Returns b, e, residual sd."""
    X = [np.ones(len(Q))] + [Q[c] - Q[c].mean() for c in xs]
    if conn:
        X.append(pd.get_dummies(Q.connector_N, drop_first=True).astype(float).to_numpy())
    X = np.column_stack(X)
    b, *_ = np.linalg.lstsq(X, Q[y].to_numpy(), rcond=None); res = Q[y].to_numpy() - X @ b
    e = np.sqrt(np.diag(np.var(res) * np.linalg.inv(X.T @ X)))
    return b[1:1 + len(xs)], e[1:1 + len(xs)], float(res.std())


def fmt_reg(xs, b, e, sd):
    sc = {'routed': 1000.0}
    un = {'routed': 'ns/m', 'T_d': 'ns/ns', 'lnG': 'ns/e-fold', 'S': 'ns/ns', 'd_trig': 'x'}
    return ', '.join(f'{c} {b[i]*sc.get(c, 1):+.2f} +- {e[i]*sc.get(c, 1):.2f} {un.get(c, "")}' for i, c in enumerate(xs)) + f'  (resid sd {sd:.2f} ns)'


def trig_model(df, ZP, ax_, ay_):
    """Trigger time (ns, later = positive) of the light-path model for tracks df (x, y, tx, ty at z = ZP, M3 frame)."""
    T = 0.0
    for c, (at, ab) in (('x', ax_), ('y', ay_)):
        T = T + at * (df[c] + (Z_TOP - ZP) * df['t' + c]) + ab * (df[c] + (Z_BOT - ZP) * df['t' + c])
    return T


def slope_test(key, ax_, ay_):
    """Section C on another run: odd slope terms of the P2 leading-edge time at fixed pad, vs the model."""
    R, WF, cfg = pdf.load(key)
    Al = np.load(cfg.out_dir('34_clustering_matching') + '/alignment.npz'); ZP = float(Al['z'])
    ra = pd.read_pickle(cfg.out_dir('34_clustering_matching') + '/rays_aligned.pkl').drop_duplicates('eventId').set_index('eventId')
    s = leading(R.copy()).join(ra[['x', 'y', 'tx', 'ty']], on='eventId')
    s['r'] = s.t_l20 - s.groupby('channel_id').t_l20.transform('median')
    t = s[s.x.notna() & (s.d_trk < 8) & (s.nh == 1)]
    X = np.column_stack([np.ones(len(t)), t.tx, t.ty, t.tx ** 2, t.ty ** 2, t.tx * t.ty, t.xp - t.pad_cx, t.yp - t.pad_cy])
    b, e, w = robust_fit(X, t.r.to_numpy())
    pred = [-(a[0] * (Z_TOP - ZP) + a[1] * (Z_BOT - ZP)) for a in (ax_, ay_)]
    return cfg, ZP, int(w.sum()), b, e, pred, ra, Al


def leading(R, WF=None):
    """Stage-47 leading-pulse sample (+ nh = pads above 100 ADC within 25 mm)."""
    if WF is not None:
        F = pdf.features(WF, R.ftst.to_numpy())
        for c in F.columns:
            R[c] = F[c].to_numpy()
    R['row'] = np.arange(len(R))
    h = R[R.is_hit & R.good & ~R.saturated].sort_values('amp', ascending=False).drop_duplicates('eventId')
    o = R.loc[R.is_hit & R.good & (R.amp > 100), ['eventId', 'pad_cx', 'pad_cy']].merge(
        h[['eventId', 'pad_cx', 'pad_cy']], on='eventId', suffixes=('', '_L'))
    o = o[np.hypot(o.pad_cx - o.pad_cx_L, o.pad_cy - o.pad_cy_L) < 25.0]
    h = h.join(o.groupby('eventId').size().rename('nh'), on='eventId')
    h['nh'] = h.nh.fillna(1)
    return h[(h.amp > 300) & (h.amp < 3500) & (h.imax >= 4) & (h.imax <= 12)].copy()


def m3_extract(files):
    """Per event and M3 DREAM (plane): summed waveform of the hit channels -> leading-edge times."""
    tabs = []
    for path in files:
        ped = pw.pedestal_from_data(path); rms = pw.noise_rms_from_data(path, ped)
        for evs, ts, ft, wf in pw.iter_decoded_events(path, step=2000):
            w = pw.subtract_common_noise(wf - ped[None, :, None])
            n = len(evs)
            peak = w.max(axis=2)
            nab = (w > (3.0 * rms)[None, :, None]).sum(axis=2)
            hit = (peak > 5.0 * rms[None, :]) & (nab >= 3)
            hb = hit.reshape(n, 8, 64)
            nh = hb.sum(axis=2)
            sat = ((wf >= 4091).any(axis=2) & hit).reshape(n, 8, 64).any(axis=2)
            ie, idr = np.nonzero(nh > 0)
            S = (w.reshape(n, 8, 64, 32) * hb[..., None]).sum(axis=2)[ie, idr, :]
            G = pdf.features(S, ft[ie])
            tabs.append(pd.DataFrame({'eventId': evs[ie].astype(np.int64), 'dream': idr, 'ftst1': ft[ie],
                                      'nh': nh[ie, idr], 'sat': sat[ie, idr], 'samp': G.amp.to_numpy(),
                                      's_imax': G.imax.to_numpy(), 's_l10': G.t_l10.to_numpy(),
                                      's_l20': G.t_l20.to_numpy()}))
        print(f'  {os.path.basename(path)}: {sum(len(t) for t in tabs):,} plane rows', flush=True)
    return pd.concat(tabs, ignore_index=True)


def day_regions(R, WF, reg):
    s = leading(R.drop(columns=[c for c in ('reg8', 'reg24', 'reg48') if c in R.columns]), WF)
    s = s.merge(reg[['channel_id', 'reg24', 'reg48']], on='channel_id', how='left')
    ref = s[s.connector_N.isin([4, 5, 6, 7])]
    m_ref = s47.mean_pulse(WF, ref.row.to_numpy(), ref.ftst.to_numpy(), ref.amp.to_numpy())
    k_ref = s47.cumulants(m_ref)
    r1 = ref[ref.nh == 1]
    s_ref = float(pdf.s68(r1.t_l20 - r1.groupby('channel_id').t_l20.transform('median')))
    rows = []
    for K in (24, 48):
        for r, g in s.groupby(f'reg{K}'):
            o = s47.measure(g, WF, m_ref, k_ref, s_ref, 125.0, nboot=20)
            rows.append(dict(K=K, region=int(r), n=o['n'], dt0=o['dt0'], e_dt0=o['e_dt0'], T_fit=o['T_fit']))
    return pd.DataFrame(rows), len(s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run_key', nargs='?', default='det2_long_repos')
    ap.add_argument('--m3-dir', default=None, help='decoded FEU-1 files (*_01.root); default <out>/m3_raw')
    ap.add_argument('--rebuild-m3', action='store_true')
    a = ap.parse_args()
    cfg = qa.get_config(a.run_key)
    out = cfg.out_dir('56_deform_delay_map')
    L = [f'56_deform_delay_map  run {a.run_key} ({cfg.RUN}/{cfg.SUB_RUN})']

    # ---------------- inputs ----------------
    R, WF, _ = pdf.load(a.run_key)
    Al = np.load(cfg.out_dir('34_clustering_matching') + '/alignment.npz')
    ZP = float(Al['z'])
    ra = pd.read_pickle(cfg.out_dir('34_clustering_matching') + '/rays_aligned.pkl').drop_duplicates('eventId').set_index('eventId')
    s = leading(R.copy())
    s = s.join(ra[['x', 'y', 'tx', 'ty']], on='eventId')
    s['r'] = s.t_l20 - s.groupby('channel_id').t_l20.transform('median')
    P = pd.read_csv(cfg.out_dir('49_deform_decomposition') + '/pads.csv')
    P = P[np.isfinite(P.sl_dt0)].copy()
    P['delay'] = -P.sl_dt0
    m = pd.read_csv(MAPPING)
    rt = routed_lengths(out)
    m = m.merge(rt[['channel_id', 'routed', 'straight']], on='channel_id')
    m['trace'] = m.routed                     # routed copper length pad via -> connector pin (Gerber)
    P = P.merge(m[['channel_id', 'trace', 'straight', 'radius', 'pad_area']], on='channel_id', how='left')
    L.append(f'assumptions: alignment 34 trimmed fit, P2 plane z = {ZP:.1f} mm (M3 frame); scintillators 600 x 600 mm at '
             f'z = {Z_TOP:g} / {Z_BOT:g} mm (run_config.py, from the bench diagram, not measured), PMT positions unknown; '
             f'M3 planes z 1302/1185/144/24 (DREAM d: even = y, odd = x); gap classes, S, lnG from stage 49 (dry scale); '
             f'leading pad 300-3500 ADC, not saturated, peak sample 4-12 (stage 47); no lattice or guard used.')

    # ---------------- A: the map ----------------
    L.append('')
    L.append('A. THE MAP (delay = -sl_dt0 of stage 49, sliding 18 mm; positive = pulse starts later)')
    L.append(f'  {len(P)} pads: 5/50/95 % {P.delay.quantile(.05):+.1f} / {P.delay.median():+.1f} / {P.delay.quantile(.95):+.1f} ns, '
             f'sd {P.delay.std():.2f} ns')
    X = np.column_stack([np.ones(len(P)), P.pad_cx - P.pad_cx.mean(), P.pad_cy - P.pad_cy.mean()])
    b, *_ = np.linalg.lstsq(X, P.delay, rcond=None)
    L.append(f'  plane fit: {b[1]*100:+.2f} ns/100 mm along pad x, {b[2]*100:+.2f} along pad y (pad x ~ M3 y); '
             f'residual sd {np.std(P.delay - X @ b):.2f} ns')
    for c in ('trace', 'radius', 'pad_cx', 'pad_cy', 'S', 'lnG', 'T_d', 'pad_area'):
        ok_ = P[c].notna()
        L.append(f'  r(delay, {c:8s}) = {np.corrcoef(P.delay[ok_], P[c][ok_])[0, 1]:+.2f}')
    cg = P.groupby('connector_N').agg(delay=('delay', 'median'), trace=('trace', 'median'), cx=('pad_cx', 'mean'), n=('delay', 'size'))
    L.append(f'  readout trace (Gerber, routed B.Cu + F.Cu, 0.125 mm on 0.2 mm FR4): {rt.routed.min():.0f}-{rt.routed.max():.0f} mm, '
             f'median {rt.routed.median():.0f}; routed / straight via->pin = {(rt.routed / rt.straight).median():.3f} (r = '
             f'{np.corrcoef(rt.routed, rt.straight)[0, 1]:.3f}): the traces run nearly straight')
    L.append('  per connector: ' + ', '.join(f'{int(k)}: {r.delay:+.1f} ns (trace {r.trace:.0f} mm)' for k, r in cg.iterrows()))
    Xw = np.concatenate([g.trace - g.trace.mean() for _, g in P.groupby('connector_N')])
    Yw = np.concatenate([g.delay - g.delay.mean() for _, g in P.groupby('connector_N')])
    bw = np.polyfit(Xw, Yw, 1)
    L.append(f'  within connectors: delay vs routed trace length {bw[0]*1000:.1f} ns/m, r = {np.corrcoef(Xw, Yw)[0,1]:.2f} '
             f'(a microstrip 0.125 mm on 0.2 mm FR4, eps 4.5: eps_eff 3.14, 5.9 ns/m; no LC line on eps 4.5 is slower than 7.1 ns/m)')
    Xw2 = np.concatenate([g.pad_cx - g.pad_cx.mean() for _, g in P.groupby('connector_N')])
    L.append(f'  within connectors: r(delay, pad x) = {np.corrcoef(Xw2, Yw)[0,1]:+.2f}, r(trace, pad x) = {np.corrcoef(Xw2, Xw)[0,1]:+.2f} '
             '(trace length and position are collinear on this board)')
    Pq = P.dropna(subset=['S', 'lnG'])
    Xm = np.column_stack([np.ones(len(Pq)), Pq.trace - 222, Pq.S, Pq.lnG])
    bm, *_ = np.linalg.lstsq(Xm, Pq.delay, rcond=None)
    L.append(f'  delay ~ trace + S + lnG: {bm[1]*1000:.1f} ns/m, {bm[2]:+.3f} ns/ns, {bm[3]:+.2f} ns/e-fold; residual sd '
             f'{np.std(Pq.delay - Xm @ bm):.2f} ns (pad level; neighbouring pads share the 18 mm window)')
    # pure shift or slower edge? within connectors, with the local drift time and gain held fixed
    Qs = P.dropna(subset=['T_d', 'lnG', 'sl_med_t_l10', 'sl_med_t_t50', 'sl_med_r2050', 'sl_med_rise', 'sl_med_fwhm'])
    L.append('  edge times vs trace length within connectors (+ T_d + lnG held fixed): ' + ', '.join(
        f'{c.replace("sl_med_", "")} {within_reg(Qs, c, ["trace", "T_d", "lnG"])[0][0]*1000:+.1f}' for c in
        ('delay', 'sl_med_t_l10', 'sl_med_t_t50', 'sl_med_r2050', 'sl_med_rise', 'sl_med_fwhm')) + ' ns/m '
        '(a pure shift moves l10 and t50 alike and leaves r2050 / rise / fwhm unchanged)')

    # ---------------- B: zero drift field ----------------
    L.append('')
    L.append('B. ZERO DRIFT FIELD (24 Nov 430/430, stage 44 regional t0 offsets of the time of max)')
    scan_cfg = qa.get_config(SCAN_KEY)
    scan_run = os.path.join(scan_cfg.ANALYSIS_ROOT, 'det2', scan_cfg.RUN)   # run-level folder of stages 44 and 51
    z0 = pd.read_csv(os.path.join(scan_run, '44_deform_scan_regions', 'zero_drift_t0.csv'))
    zrows = []
    for sch in ('reg8', 'reg24'):
        for amin in (0, 100):
            zz = z0[(z0.scheme == sch) & (z0.amin == amin)].set_index('region')
            mm = P.dropna(subset=['S', 'lnG']).groupby(sch).agg(delay=('delay', 'mean'), S=('S', 'mean'), lnG=('lnG', 'mean'))
            j = mm.join(zz[['off0', 't0_e']]).dropna()
            w = 1 / j.t0_e.to_numpy() ** 2
            for cols in (['delay'], ['delay', 'S', 'lnG']):
                Xz = np.column_stack([np.ones(len(j))] + [j[c] for c in cols])
                A_ = Xz.T @ (Xz * w[:, None]); bz = np.linalg.solve(A_, Xz.T @ (w * j.off0)); ez = np.sqrt(np.diag(np.linalg.inv(A_)))
                chi = float((w * (j.off0 - Xz @ bz) ** 2).sum())
                zrows.append(dict(scheme=sch, amin=amin, model='+'.join(cols), n=len(j), slope=bz[1], e=ez[1], chi2=chi))
                L.append(f'  {sch} amin {amin:3d}: off0 ~ {" + ".join(cols):15s} delay slope {bz[1]:+.2f} +- {ez[1]:.2f}'
                         + (f', S {bz[2]:+.2f} +- {ez[2]:.2f}, lnG {bz[3]:+.1f} +- {ez[3]:.1f}' if len(cols) > 1 else '')
                         + f'   chi2 {chi:.1f} / {len(j) - len(cols) - 1}')

    # ---------------- C: P2 within-pad slope test ----------------
    t = s[s.x.notna() & (s.d_trk < 8) & (s.nh == 1)].copy()
    Xc = np.column_stack([np.ones(len(t)), t.tx, t.ty, t.tx ** 2, t.ty ** 2, t.tx * t.ty, t.xp - t.pad_cx, t.yp - t.pad_cy])
    bc, ec, wc = robust_fit(Xc, t.r.to_numpy())
    beta = [dict(det='P2', plane=-1, z=ZP, coord='x', b=bc[1], e=ec[1], own=False),
            dict(det='P2', plane=-1, z=ZP, coord='y', b=bc[2], e=ec[2], own=False)]
    L.append('')
    L.append('C. P2 WITHIN-PAD SLOPE TEST (tracked single-pad leading pulses, track < 8 mm from the pad centre)')
    L.append(f'  n = {len(t):,} (kept {wc.sum():,});  d r / d tx = {bc[1]:+.2f} +- {ec[1]:.2f},  d r / d ty = {bc[2]:+.2f} +- {ec[2]:.2f} '
             f'ns per unit slope (M3 frame); even terms tx2 {bc[3]:+.1f}, ty2 {bc[4]:+.1f}')
    # what the map would need if it were the trigger: map gradient -> scintillator gradient via the acceptance
    T = np.load(cfg.out_dir('34_clustering_matching') + '/alignment.npz')
    Rm = T['R']                        # pad = ((m3 - m3_mean)/s) @ R + pad_mean  ->  d pad / d m3 = R^T / s
    gpad = np.array([b[1], b[2]])      # d delay / d (pad x, pad y)
    gm3 = Rm @ gpad / float(T['s'])    # d delay / d (M3 x, M3 y)
    need = {}
    for k, c in enumerate(('x', 'y')):
        sl = np.polyfit(t[c], t['t' + c], 1)[0]           # <t> vs position (acceptance)
        ft_, fb_ = 1 + (Z_TOP - ZP) * sl, 1 + (Z_BOT - ZP) * sl
        # map = -(a . <p_scint>) -> a_top = -g / f_top (top only), a_bot = -g / f_bot (bottom only)
        at, ab = -gm3[k] / ft_, -gm3[k] / fb_
        need[c] = (at, ab)
        L.append(f'  map gradient along M3 {c}: {gm3[k]*100:+.2f} ns/100 mm; acceptance d<p_top>/d{c} = {ft_:.2f}, d<p_bot>/d{c} = {fb_:.2f}; '
                 f'if all trigger: top counter only -> d r/d t{c} = {-(at*(Z_TOP-ZP)):+.1f}, bottom only -> {-(ab*(Z_BOT-ZP)):+.1f} ns/unit '
                 f'(measured {bc[1+k]:+.2f} +- {ec[1+k]:.2f})')

    # ---------------- D: M3 planes ----------------
    m3dir = a.m3_dir or os.path.join(out, 'm3_raw')
    cache = os.path.join(out, 'm3_times.pkl')
    if a.rebuild_m3 or not os.path.isfile(cache):
        files = sorted(glob.glob(os.path.join(m3dir, '*_01.root')))
        if not files:
            sys.exit(f'no decoded FEU-1 files in {m3dir} (see Usage)')
        m3_extract(files).to_pickle(cache)
    M = pd.read_pickle(cache)
    M = M[(M.samp > 150) & ~M.sat & (M.s_imax >= 6) & (M.s_imax <= 20)].join(ra[['x', 'y', 'tx', 'ty']], on='eventId', how='inner')
    M['rm'] = M.s_l20 - M.groupby('dream').s_l20.transform('median')
    L.append('')
    L.append(f'D. M3 PLANES (FEU 1, summed waveform of the hit channels of a plane, 20 % edge; {M.eventId.nunique():,} tracked events)')
    resid = {}
    owng = []
    for d in range(8):
        g = M[M.dream == d]
        z = M3Z[d]
        xq = g.x + g.tx * (z - ZP); yq = g.y + g.ty * (z - ZP)
        Xd = np.column_stack([np.ones(len(g)), xq, yq, xq ** 2, yq ** 2, xq * yq, g.tx ** 2, g.ty ** 2, g.tx * g.ty, g.tx, g.ty])
        bd, ed, wd = robust_fit(Xd, g.rm.to_numpy())
        owng.append((bd[1], ed[1], bd[2], ed[2]))
        L.append(f'  dream {d} (z {z:4d}, {M3K[d]}): n {len(g):6,}  s68 {pdf.s68(g.rm):5.1f} ns  own x {bd[1]*100:+.2f}  y {bd[2]*100:+.2f} '
                 f'ns/100 mm;  d r/d tx {bd[9]:+6.1f} +- {ed[9]:.1f}, d r/d ty {bd[10]:+6.1f} +- {ed[10]:.1f} ns/unit; '
                 f'tx2 {bd[6]:+.0f}, ty2 {bd[7]:+.0f}')
        for k, c in ((9, 'x'), (10, 'y')):
            beta.append(dict(det='M3', plane=d, z=z, coord=c, b=bd[k], e=ed[k], own=(M3K[d] == c)))
        # residual without the odd terms (for the common-mode test)
        rr = g.rm.to_numpy() - Xd[:, :9] @ bd[:9]
        resid[d] = pd.Series(np.where(wd, rr, np.nan), index=g.eventId.to_numpy())
    B = pd.DataFrame(beta)
    B.to_csv(os.path.join(out, 'slope_terms.csv'), index=False)
    fits = {}
    L.append('  joint fit  beta(z) = -(a_top (z_top - z) + a_bot (z_bot - z))  [a in ns/m: trigger LATER by a per m of crossing position]')
    for c in ('x', 'y'):
        for sel_name, sel in (('all planes + P2', B.coord == c), ('cross-coordinate M3 planes + P2', (B.coord == c) & ~B.own)):
            q = B[sel]
            Xj = -np.column_stack([Z_TOP - q.z, Z_BOT - q.z])
            wj = 1 / q.e.to_numpy() ** 2
            Aj = Xj.T @ (Xj * wj[:, None]); bj = np.linalg.solve(Aj, Xj.T @ (wj * q.b)); Cj = np.linalg.inv(Aj)
            chi = float((wj * (q.b - Xj @ bj) ** 2).sum())
            fits[(c, sel_name)] = (bj, Cj)
            L.append(f'    {c}, {sel_name:32s}: a_top {bj[0]*1000:+6.2f} +- {np.sqrt(Cj[0,0])*1000:.2f}, a_bot {bj[1]*1000:+6.2f} +- '
                     f'{np.sqrt(Cj[1,1])*1000:.2f} ns/m   chi2 {chi:.1f} / {len(q) - 2}')
        at, ab = need[c]
        L.append(f'    map as trigger would need (along M3 {c}): a_top {at*1000:+.1f} ns/m (top counter only) or a_bot {ab*1000:+.1f} ns/m (bottom only)')
        # free zero crossing: beta = c1 (z - z0); a pure bottom-counter effect has z0 = z_bot
        q = B[B.coord == c]
        bz, Cz, chz = wls(np.column_stack([np.ones(len(q)), q.z]), q.b.to_numpy(), q.e.to_numpy())
        z0 = -bz[0] / bz[1]; J = np.array([-1 / bz[1], bz[0] / bz[1] ** 2])
        L.append(f'    free line beta = c (z - z0): c = {bz[1]*1000:+.2f} +- {np.sqrt(Cz[1,1])*1000:.2f} ns/m, z0 = {z0:.0f} +- {np.sqrt(J @ Cz @ J):.0f} mm '
                 f'(bottom counter assumed at {Z_BOT:g}, top at {Z_TOP:g})  chi2 {chz:.1f} / {len(q) - 2}')
        # second handle: the position gradient of the M3 plane times at FIXED slope is a_top + a_bot
        k = 0 if c == 'x' else 2
        gv = np.array([o[k] for o in owng]); ge = np.array([o[k + 1] for o in owng])
        gm = float((gv / ge ** 2).sum() / (1 / ge ** 2).sum()); gme = float(1 / np.sqrt((1 / ge ** 2).sum()))
        bj, Cj = fits[(c, 'all planes + P2')]
        L.append(f'    M3 own-position gradient at fixed slope (8 planes, weighted mean): {-gm*1000:+.2f} +- {gme*1000:.2f} ns/m trigger-later '
                 f'vs a_top + a_bot from the slopes {(bj[0] + bj[1])*1000:+.2f} +- {np.sqrt(Cj.sum())*1000:.2f} ns/m '
                 f'(spread of the planes {np.std(gv)*1000:.2f} ns/m; contains the M3 boards\' own terms)')

    # ---------------- E: common mode ----------------
    L.append('')
    L.append('E. COMMON TIME OF P2 AND M3 (same trigger, independent detectors): cov over events')
    tt = t[wc].set_index('eventId')
    # P2 residual with the fitted even terms removed (odd slope terms kept: they would be trigger)
    rp = pd.Series(tt.r.to_numpy() - (Xc[wc][:, [0, 3, 4, 5, 6, 7]] @ bc[[0, 3, 4, 5, 6, 7]]), index=tt.index)
    W = pd.DataFrame(resid)
    rows = []
    for d in range(8):
        v = pd.concat([rp.rename('p'), W[d].rename('m')], axis=1, join='inner').dropna().to_numpy()
        cv = np.cov(v[:, 0], v[:, 1])[0, 1]
        bs = [np.cov(*v[RNG.integers(0, len(v), len(v))].T)[0, 1] for _ in range(200)]
        rows.append((d, len(v), cv, np.std(bs)))
        L.append(f'  cov(P2, M3 dream {d}) = {cv:+6.1f} +- {np.std(bs):4.1f} ns^2   (n {len(v):,})')
    cvs = np.array([r[2] for r in rows]); evs = np.array([r[3] for r in rows])
    # dreams 2k, 2k+1 are one chamber (strongly correlated): average chamber-wise, then over the 4 chambers
    ch = [(cvs[2*i] / evs[2*i]**2 + cvs[2*i+1] / evs[2*i+1]**2) / (1 / evs[2*i]**2 + 1 / evs[2*i+1]**2) for i in range(4)]
    che = [np.mean([evs[2*i], evs[2*i+1]]) for i in range(4)]
    wch = 1 / np.array(che) ** 2
    cmean = float((np.array(ch) * wch).sum() / wch.sum()); cerr = float(1 / np.sqrt(wch.sum()))
    up = max(cmean, 0) + 2 * cerr
    L.append(f'  chamber-averaged common variance {cmean:+.1f} +- {cerr:.1f} ns^2 (X/Y of one chamber treated as one measurement) '
             f'-> common (trigger) jitter < {np.sqrt(up):.1f} ns rms (2 sigma); in quadrature with 20 ns it is < '
             f'{np.sqrt(400 + up) - 20:.2f} ns of the time spread')
    Mm = W.copy()
    top = Mm[[0, 1, 2, 3]].mean(1); bot = Mm[[4, 5, 6, 7]].mean(1)
    v = pd.concat([top, bot], axis=1).dropna().to_numpy()
    cv = np.cov(v[:, 0], v[:, 1])[0, 1]
    bs = [np.cov(*v[RNG.integers(0, len(v), len(v))].T)[0, 1] for _ in range(200)]
    L.append(f'  cov(M3 top pair, M3 bottom pair) = {cv:+.1f} +- {np.std(bs):.1f} ns^2 (n {len(v):,}; contains the trigger AND any '
             f'M3-internal common term)')

    # ---------------- F: correction ----------------
    L.append('')
    L.append('F. CORRECTION: light-path model of D (all planes + P2) applied to the P2 times')
    ax_, Cx = fits[('x', 'all planes + P2')]; ay_, Cy = fits[('y', 'all planes + P2')]
    L.append(f'  model: trigger later by a_top . p_top + a_bot . p_bot, a_x = ({ax_[0]*1000:+.2f}, {ax_[1]*1000:+.2f}), '
             f'a_y = ({ay_[0]*1000:+.2f}, {ay_[1]*1000:+.2f}) ns/m (top, bottom); bottom counter along M3 y -> effective light '
             f'speed {1 / ay_[1] / 10:.1f} cm/ns if one PMT at the low-y end sets the time')
    t['trig'] = trig_model(t, ZP, ax_, ay_)
    t['trig'] -= t.trig.mean()
    L.append(f'  model trigger time over the tracked sample: rms {t.trig.std():.2f} ns, 5-95 % {t.trig.quantile(.05):+.1f} .. {t.trig.quantile(.95):+.1f} ns')
    t['rc'] = t.t_l20 + t.trig
    t['rc'] = t.rc - t.groupby('channel_id').rc.transform('median')
    gc = P.set_index('channel_id').gclass
    t['gclass'] = t.channel_id.map(gc)
    for k, g in t.groupby('gclass'):
        L.append(f'  gap class {int(k)}: single-pad s68 {pdf.s68(g.r):.2f} -> {pdf.s68(g.rc):.2f} ns  (n {len(g):,})')
    L.append(f'  all: {pdf.s68(t.r):.2f} -> {pdf.s68(t.rc):.2f} ns')
    dmap = t.groupby('channel_id').trig.mean()
    P['d_trig'] = -P.channel_id.map(dmap)       # what the trigger model adds to the pad's delay
    ok = P.d_trig.notna()
    L.append(f'  trigger part of the delay map (per-pad mean of the model): sd {P.d_trig[ok].std():.2f} ns, r with the map '
             f'{np.corrcoef(P.delay[ok], P.d_trig[ok])[0,1]:+.2f}; map sd {P.delay[ok].std():.2f} -> {(P.delay[ok] - P.d_trig[ok]).std():.2f} ns after removing it')
    P['dc'] = P.delay - P.d_trig
    Qc = P.dropna(subset=['T_d', 'lnG', 'd_trig'])
    L.append(f'  trigger-corrected map dc = delay - trigger part: 5/50/95 % {Qc.dc.quantile(.05):+.1f} / {Qc.dc.median():+.1f} / '
             f'{Qc.dc.quantile(.95):+.1f} ns; per connector ' + ', '.join(f'{int(k)}: {v:+.1f}' for k, v in Qc.groupby('connector_N').dc.median().items()))
    for y_, xs, cn in (('delay', ['trace'], True), ('dc', ['trace'], True), ('dc', ['trace', 'T_d', 'lnG'], True),
                       ('dc', ['trace', 'T_d', 'lnG'], False), ('delay', ['d_trig'], False), ('delay', ['d_trig', 'trace', 'T_d', 'lnG'], False),
                       ('delay', ['d_trig', 'trace', 'T_d', 'lnG'], True)):
        L.append(f'    {y_:5s} ~ {" + ".join(xs):24s} {"+ connector offsets" if cn else "                   "}: '
                 + fmt_reg([c if c != 'trace' else 'routed' for c in xs], *within_reg(Qc, y_, xs, cn)))
    L.append('    (d_trig, trace length and pad x run the same way on this board: the map alone cannot split them; the trigger part is '
             'fixed by the per-event slopes above, not by the map)')
    # trigger-phase bins
    for feu, g in s.groupby('feu'):
        med = g.groupby('ftst').r.median()
        L.append(f'  FEU {feu}: median residual per ftst bin ' + ' '.join(f'{int(k)}:{v:+.1f}' for k, v in med.items())
                 + f' ns (rms {med.std():.2f}); removing it: s68 {pdf.s68(g.r):.2f} -> {pdf.s68(g.r - g.ftst.map(med)):.2f} ns (all leading pulses)')

    # ---------------- G: days ----------------
    L.append('')
    L.append('G. DAYS: dt0 per region, 25 Nov (long run) vs 24 Nov (alignment + drift scan 430_730), stage-47 recipe')
    reg = pd.read_csv(cfg.out_dir('43_deformation') + '/regions.csv')
    D25, n25 = day_regions(R.copy(), WF, reg)
    scan_dir = os.path.join(scan_run, '51_deform_scan_waveforms')
    Rs, Ws, off = [], [], 0
    for sub in SCAN_SUBS:
        Rx = pd.read_pickle(f'{scan_dir}/{sub}/wf_table.pkl'); Wx = np.load(f'{scan_dir}/{sub}/wf.npy')
        Rx['eventId'] = Rx.eventId + off; off += 10_000_000
        Rs.append(Rx); Ws.append(Wx)
    D24, n24 = day_regions(pd.concat(Rs, ignore_index=True), np.vstack(Ws), reg)
    DD = D25.merge(D24, on=['K', 'region'], suffixes=('_25', '_24'))
    DD.to_csv(os.path.join(out, 'regions_days.csv'), index=False)
    L.append(f'  leading pulses {n25:,} (25 Nov) / {n24:,} (24 Nov)')
    for K, g in DD.groupby('K'):
        L.append(f'  reg{K}: r(dt0) = {np.corrcoef(g.dt0_25, g.dt0_24)[0,1]:.2f}, slope {np.polyfit(g.dt0_25, g.dt0_24, 1)[0]:.2f}, '
                 f'sd {g.dt0_25.std():.2f} / {g.dt0_24.std():.2f} ns, median errors {g.e_dt0_25.median():.2f} / {g.e_dt0_24.median():.2f} ns')
    # ---------------- H: other chambers, same bench ----------------
    L.append('')
    L.append('H. OTHER P2 BOARDS ON THE SAME BENCH (same pad / trace design): the det2 light-path model predicts their odd slope terms')
    L.append('   (an independent test: other chamber, other z, other month) and their trigger map; their stage-49 maps vs the trace')
    from scipy.spatial import cKDTree
    hrows = []
    for key in OTHER_KEYS:
        try:
            ocfg, oz, on, ob, oe, opred, ora, oAl = slope_test(key, ax_, ay_)
        except Exception as ex:                               # noqa: BLE001
            L.append(f'  {key}: not available ({ex})'); continue
        L.append(f'  {key} ({ocfg.RUN}/{ocfg.SUB_RUN}), P2 plane z {oz:.0f}: n {on:,}; d r/d tx {ob[1]:+.2f} +- {oe[1]:.2f} (model {opred[0]:+.2f}), '
                 f'd r/d ty {ob[2]:+.2f} +- {oe[2]:.2f} (model {opred[1]:+.2f}) ns/unit')
        hrows.append(dict(key=key, z=oz, b_tx=ob[1], e_tx=oe[1], pred_tx=opred[0], b_ty=ob[2], e_ty=oe[2], pred_ty=opred[1]))
        OP = pd.read_csv(ocfg.out_dir('49_deform_decomposition') + '/pads.csv')
        OP = OP[np.isfinite(OP.sl_dt0)].copy(); OP['delay'] = -OP.sl_dt0
        OP = OP.merge(m[['channel_id', 'trace']], on='channel_id', how='left')
        tr_ = ora.reset_index(); tr_['trig'] = trig_model(tr_, oz, ax_, ay_); tr_['trig'] -= tr_.trig.mean()
        pxy = ((tr_[['x', 'y']].to_numpy() - oAl['m3_mean']) / float(oAl['s'])) @ oAl['R'] + oAl['pad_mean']
        kt = cKDTree(pxy); tv = tr_.trig.to_numpy()
        OP['d_trig'] = [-tv[ii].mean() if len(ii) else np.nan for ii in kt.query_ball_point(OP[['pad_cx', 'pad_cy']].to_numpy(), 9.0)]
        OP['dc'] = OP.delay - OP.d_trig
        Qo = OP.dropna(subset=['T_d', 'lnG', 'd_trig'])
        L.append(f'    map sd {Qo.delay.std():.2f} ns, trigger part sd {Qo.d_trig.std():.2f}, r {np.corrcoef(Qo.delay, Qo.d_trig)[0, 1]:+.2f}')
        for y_, xs, cn in (('delay', ['trace'], True), ('dc', ['trace'], True), ('dc', ['trace', 'T_d', 'lnG'], True),
                           ('delay', ['d_trig', 'T_d', 'lnG'], False)):
            L.append(f'    {y_:5s} ~ {" + ".join(xs):20s} {"+ conn" if cn else "      "}: '
                     + fmt_reg([c if c != 'trace' else 'routed' for c in xs], *within_reg(Qo, y_, xs, cn)))
    if hrows:
        pd.DataFrame(hrows).to_csv(os.path.join(out, 'other_boards_slopes.csv'), index=False)
    P.to_csv(os.path.join(out, 'map_terms.csv'), index=False)

    # ---------------- figures ----------------
    fig, ax = plt.subplots(1, 5, figsize=(26, 4.8))
    for a_, c, ttl, lim in ((ax[0], 'delay', 'fitted delay -dt0 [ns] (stage 49)', 7), (ax[1], 'd_trig', 'trigger light-path part [ns] (model D)', 7),
                            (ax[2], 'dc', 'delay - trigger part [ns]', 7), (ax[3], 'trace', 'routed readout trace [mm] (Gerber)', None)):
        kw = dict(vmin=-lim, vmax=lim) if lim else {}
        sc_ = a_.scatter(P.pad_cx, P.pad_cy, c=P[c], s=16, marker='s', cmap='coolwarm', **kw)
        a_.set_aspect('equal'); a_.set_title(ttl); a_.set_xlabel('pad x [mm]'); a_.set_ylabel('pad y [mm]'); plt.colorbar(sc_, ax=a_, fraction=0.04)
    for k, g in P.groupby('connector_N'):
        ax[4].plot(g.trace, g.dc, '.', ms=3, label=f'conn {int(k)}')
    xx = np.array([30, 540]); ax[4].plot(xx, (xx - 230) * 5.9e-3, 'k--', lw=1, label='5.9 ns/m (microstrip)')
    ax[4].set(xlabel='routed trace length [mm]', ylabel='delay - trigger part [ns]', title='corrected map vs trace length')
    ax[4].legend(fontsize=7, ncol=2, frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(out, 'delay_map.png'), dpi=130); plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    zz = np.linspace(-100, 1450, 50)
    for k, c in enumerate(('x', 'y')):
        q = B[B.coord == c]
        for own, mk in ((False, 'o'), (True, 's')):
            qq = q[q.own == own]
            ax[k].errorbar(qq.z, qq.b, qq.e, fmt=mk, label='measured coordinate = slope direction' if own else 'cross / P2')
        bj, _ = fits[(c, 'all planes + P2')]
        ax[k].plot(zz, -(bj[0] * (Z_TOP - zz) + bj[1] * (Z_BOT - zz)), '-', label='light-path fit')
        at, ab = need[c]
        ax[k].plot(zz, -(at * (Z_TOP - zz)), ':', label='map = top counter')
        ax[k].plot(zz, -(ab * (Z_BOT - zz)), '--', label='map = bottom counter')
        ax[k].axhline(0, color='0.6', lw=0.8)
        ax[k].set(xlabel='plane z [mm]', ylabel=f'd t / d t{c} at fixed position [ns per unit slope]', title=f'odd slope term, {c}', ylim=(-60, 60))
        ax[k].legend(fontsize=7, frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(out, 'slope_test.png'), dpi=130); plt.close(fig)

    with open(os.path.join(out, 'summary.txt'), 'w') as f:
        f.write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
