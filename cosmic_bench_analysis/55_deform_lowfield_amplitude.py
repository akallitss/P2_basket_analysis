#!/usr/bin/env python3
"""55_deform_lowfield_amplitude.py -- why the det2 muon pulse height drops at low drift field.

RESULT ON det2 (28 Nov 2026, det2_initial2 drift scan, mesh 430 V; full numbers in summary.txt):
The low-field loss is a real loss of CHARGE (pulse integral, not only peak). It is static (not a gain transient), not
attachment, not mesh transparency, not charge spread to neighbours, not hit selection. At 125-250 V/cm it sits entirely
around the small pillars of the measured 3.0 mm lattice; at 62 V/cm mostly there, with up to ~40 % allowed elsewhere.
- Nominal zone, all pad-centred tracks (with or without a hit), relative to 750 V/cm, at 62 / 125 / 188 / 250 V/cm:
  mean amplitude 0.31 / 0.61 / 0.72 / 0.81 (+-0.02-0.03), mean charge 0.41 / 0.68 / 0.74 / 0.81 (+-0.02-0.03).
  Measured ballistic factor (amplitude / charge) 0.75 +- 0.06 / 0.90 +- 0.05 / 0.97 / 1.00; the README MC
  (0.64 / 0.86 / 0.96 / 0.99) overestimated the ballistic deficit at 62 V/cm. The hit-level median quoted in the audit
  (0.27 / 0.57 / 0.75 / 0.83) equals selection x mean amplitude with selection 0.88 / 0.94 / 1.05 / 1.02, so the
  threshold changes the quoted numbers by at most ~12 %.
- Pillars: charge vs measured distance to the nearest pillar, near (< 0.6 mm) / far (> 1.2 mm) relative to far tracks
  at 750 V/cm: 0.21 / 0.50 (62), 0.24 / 0.89 (125), 0.39 / 0.87 (188), 0.52 / 0.89 (250), 0.64 / 1.00 (750 V/cm).
  Null test on the cell centres is inverted. A soft capture disc around every pillar with no pillar-independent loss
  fits all 21 drift points 62-1312 V/cm (chi2 154 / 147); its half-capture radius is 0.44 mm at 750 V/cm and
  0.61 / 0.76 / 0.95 / 1.32 mm at 312 / 188 / 125 / 62 V/cm (pointing 0.25 mm; 0.40 mm gives +0.05-0.1 mm). The
  extra dead fraction x E is constant (33-44 V/cm, 62-438 V/cm) and fades above ~500 V/cm: dead area ~ 1/E_drift.
  Pillar-independent level Q0 (dchi2 = 4): >= 1.1 / 0.9 / 1.0 at 125 / 188 / 250 V/cm, >= 0.6 at 62 V/cm; Q0 and r50 are
  degenerate upwards. Charge quantiles of far tracks drop from the low tail (62 V/cm: 0.01 / 0.30 / 0.67 at 10 / 50 /
  90 %; 33 % of them keep < 10 % of the median) -> whole tracks are captured, not uniformly scaled.
  Flux reading (interpretation only): a fixed positive charge ~1.6e6 e per pillar would collect all drift field lines
  over A = q / (eps0 E), and over the pillar top it makes ~570 V/cm, where the extra capture fades.
- Mesh scan (gain x 0.05-1 at 750 V/cm): near/far 0.47-0.71, flat chi2 10.3/9 (slope 2 sigma): the charge capture
  is not a gain/threshold effect, unlike the no-hit r_eff of stage 42. It cannot test the field ratio (0.026-0.033 only).
- Time: no slope inside any sub-run (drift scan chi2 22 dof: 27.2); a relaxation explaining the deficits (tau 1.3 h)
  would raise the charge by +55 / +18 / +12 / +8 % per 30 min in the 62-250 V/cm sub-runs; measured / predicted
  -0.20 +- 0.24 -> <= 28 % of the deficit can be time-dependent (2 sigma). 25 Nov long run flat from the ramp-up
  (rms 0.035, stat 0.027). Zones: at the same moment, gap classes lose different amounts and collapse on the local
  field (chi2 61.7/53) better than on one factor per sub-run (76.6/50); gap exponent at equal field +0.03 +- 0.18
  (attachment of the needed size: about -0.7).
- Pulse shape (box relation on mean pulses): Q 0.40 / 0.69 / 0.74 (= the integral), depth slope kappa +0.30 +- 0.09,
  the same at 62 / 125 / 188 V/cm (attachment would need 2.2 / 0.8 / 0.6; residuals x 16 / 2.3 / 1.4 with it).
- Transparency: E_drift / E_amp 0.002-0.009 at 62-250 V/cm, on the full-transparency plateau; it can only rise at low
  field (wrong sign), and is cell-wide (excluded by Q0 at 125-250 V/cm). It shows at 1000-1312 V/cm (charge 0.96-0.82).
- Neighbours: centre-pad ratio = pad-sum ratio within 1-2 %.
NOT settled: at 62 V/cm the split capture / uniform loss (capture 0.41-0.68, uniform 0.6-1.0); the source of the
1/E capture (charge on the pillars? its sign and origin need a field simulation with a charged pillar top and a
repeated low-field point later in a run / on another day); the small kappa ~ 0.3.

Question (audit section 8, open point 8; gas_studies/water_scan/README.md "Attachment and the low-field
amplitude"): median amplitude relative to 750 V/cm 0.27 / 0.57 / 0.75 / 0.83 at 62 / 125 / 187 / 250 V/cm
(24 Nov drift scan, mesh 430 V); ballistic deficit (MC) explains 0.64 / 0.86 / 0.96 / 0.99; attachment is
excluded by the timing; was it a gain transient after the mesh scan?

Method
  1. Per-track table of every 24 Nov sub-run from the stage-51 waveforms (pad nearest to the M3 track,
     < 5 mm from its centre, in the stage-49 pad list; pad sum = all such pads within 18 mm): amplitude,
     integral (samples 3-31, pedestal/CNS-subtracted, ADC x sample), hit flag, trigger time (M3 evttime),
     distance to the nearest pillar of the stage-41 lattice (pad frame) and to the big pillars. Every track
     is kept, with or without a hit, so the means are free of the hit threshold.
  2. Run log (HV monitor, start/stop), slices of 5 min, slope of the charge inside each sub-run, the
     25 Nov long run (stage 43) in 20 min slices from the ramp-up.
  3. Charge vs amplitude per drift point and zone -> ballistic factor; box relation on the mean pulses
     box(T_ref) (x) m_k = rho_k (x) m_ref with rho_k = Q x survival exp(-kappa z/d) x diffusion: Q, T,
     kappa (depth dependence of the loss), bootstrap errors.
  4. Six drift-gap classes: one curve in the local field vs one factor per sub-run; gap exponent at equal
     field.
  5. Charge vs distance to the nearest pillar per drift point, null lattice (cell centres), mesh scan;
     soft capture-disc fit (MC of pointing, track inclination, diffusion); Fourier amplitude of the
     charge at the lattice reciprocal vectors.
  6. Decomposition per field point.

Assumptions (written to summary.txt): lattice = stage-41 3.0 mm lattice of det2_long_repos in the pad frame
(origin checked on this series by stage 42), big pillars = Gerber + (-2.07, +1.20) mm, tracks > 10 mm
from them; series alignment of stage 42/51 (trimmed fit); no edge guard needed (track within 5 mm of a
listed pad centre); gap classes from stage-49 pads.csv (dry-gas scale); E_local = dV / gap (dry scale,
x 1/1.11 on the best-estimate scale); reference = alignment 430/730 + drift 430/730 pooled.

Out (<scan run>/55_deform_lowfield_amplitude/): tracks.pkl, ws.npy, lead.pkl, long_tracks.pkl, runlog.csv,
points.csv, slices.csv, slopes.csv, zones.csv, pillar_profiles.csv, capture_fit.csv, decomposition.csv,
lowfield_amplitude.png, summary.txt
Usage: python3 55_deform_lowfield_amplitude.py [scan_key] [ref_key] [--rebuild]
"""
import glob
import importlib
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import uproot
from scipy.optimize import least_squares, minimize
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p2_qa_config as qa       # noqa: E402
import p2_deform as pdf         # noqa: E402
import p2_mapping as pmap       # noqa: E402
s42 = importlib.import_module('42_pillar_shadow_vs_field')

RNG = np.random.default_rng(20261128)
TG = np.arange(100.0, 1900.0, 10.0)
FIT = (TG > 150) & (TG < 1850)
BIG_SHIFT = np.array([-2.07, 1.20])          # stage 41: mask film offset of the big pillars (pad frame)
GAP_EDGES = [0, 3.6, 4.0, 4.4, 5.0, 5.5, 30]
DL_EDGES = np.arange(0, 1.81, 0.2)
T_REF = 118.0                                # nominal-zone drift time at dV = 300 V (stages 48/51)
# wet-gas (0.5 % H2O, Magboltz) transverse diffusion [sqrt(cm)] vs dV for a 4 mm gap (only sets the cloud size)
C = dict(blue='#257de0', orange='#f47230', aqua='#00b894', yellow='#f2a600', magenta='#ee7fac', green='#008a17',
         grey='#8a8a8a', ink='#222222')


# ------------------------------------------------------------------------------------------ build
def lattice(cfg_r):
    la = dict(np.load(os.path.join(cfg_r.out_dir('41_pillar_lattice'), 'lattice_pad.npz')))
    return la, s42.lattice_points(la, np.array([0.0, 0.0]), np.array([800.0, 800.0]), margin=15)


def build_scan(cfg, cfg_r, s51, out):
    P = pd.read_csv(cfg_r.out_dir('49_deform_decomposition') + '/pads.csv').set_index('channel_id')
    la, L = lattice(cfg_r); lt = cKDTree(L)
    pil = pmap.load_pillars(cfg.MASK_GBR_PATH)
    bp = cKDTree(pil[pil.big][['x', 'y']].to_numpy() + BIG_SHIFT)
    rows, ws, leads = [], [], []
    for sub in sorted(os.listdir(s51)):
        d = os.path.join(s51, sub)
        if not os.path.isfile(d + '/wf.npy'):
            continue
        R = pd.read_pickle(d + '/wf_table.pkl'); WF = np.load(d + '/wf.npy').astype(np.float64)
        R['row'] = np.arange(len(R)); R['good_pad'] = R.channel_id.isin(P.index)
        raw = os.path.join(cfg.run_dir, sub)
        a = uproot.open(glob.glob(f'{raw}/m3_tracking_root/*.root')[0])['T'].arrays(['evn', 'evttime'], library='np')
        tmap = pd.Series(a['evttime'] * 10e-9, index=a['evn'].astype(np.int64))
        tmap = tmap[~tmap.index.duplicated()]
        T = R[R.near_track & R.xp.notna() & R.good].sort_values(['eventId', 'd_trk'])
        c = T.drop_duplicates('eventId')
        c = c[c.good_pad & (c.d_trk < 5.0)]
        ev = c.eventId.to_numpy()
        Tn = T[T.eventId.isin(ev) & T.good_pad & (T.d_trk < 18.0)]
        iev = pd.Index(ev).get_indexer(Tn.eventId)
        W = np.zeros((len(ev), 32)); np.add.at(W, iev, WF[Tn.row.to_numpy()])
        Fc = pdf.features(WF[c.row.to_numpy()]); Fs = pdf.features(W)
        H = R[R.is_hit & R.good & R.good_pad]
        Fh = pdf.features(WF[H.row.to_numpy()])
        H = H.assign(amp=Fh.amp.to_numpy()).sort_values('amp', ascending=False).drop_duplicates('eventId')
        kind = sub.split('_det2_')[0]; mesh, drift = map(int, sub.split('_')[-2:])
        xy = c[['xp', 'yp']].to_numpy()
        df = pd.DataFrame(dict(
            sub=sub, kind=kind, mesh=mesh, drift=drift, dV=drift - mesh, eventId=ev, t_s=tmap.reindex(ev).to_numpy(),
            ch=c.channel_id.to_numpy(), d_trk=c.d_trk.to_numpy(), xp=xy[:, 0], yp=xy[:, 1], ftst=c.ftst.to_numpy(),
            th=np.degrees(np.arctan(np.hypot(c.tx_p, c.ty_p))).to_numpy(), gap=P.gap.reindex(c.channel_id).to_numpy(),
            c_hit=c.is_hit.to_numpy(), c_sat=c.saturated.to_numpy(), c_amp=Fc.amp.to_numpy(),
            c_int=WF[c.row.to_numpy()][:, 3:].sum(1), s_amp=Fs.amp.to_numpy(), s_int=W[:, 3:].sum(1),
            ev_hit=pd.Index(ev).isin(H.eventId), dl=lt.query(xy)[0], db=bp.query(xy)[0],
            ntrig=len(tmap), dur_s=float(tmap.max())))
        rows.append(df); ws.append(W.astype(np.float32))
        leads.append(pd.DataFrame(dict(sub=sub, kind=kind, mesh=mesh, drift=drift, dV=drift - mesh, eventId=H.eventId.to_numpy(),
                                       amp=H.amp.to_numpy(), sat=H.saturated.to_numpy(), t_s=tmap.reindex(H.eventId).to_numpy())))
        print(f'{sub}: {len(ev)} pad-centred tracks, {len(H)} events with a hit', flush=True)
    TR = pd.concat(rows, ignore_index=True)
    TR.to_pickle(f'{out}/tracks.pkl'); np.save(f'{out}/ws.npy', np.vstack(ws))
    pd.concat(leads, ignore_index=True).to_pickle(f'{out}/lead.pkl')


def build_long(ref_key, cfg_r, out):
    R, WF, _ = pdf.load(ref_key, with_features=False)
    P = pd.read_csv(cfg_r.out_dir('49_deform_decomposition') + '/pads.csv').set_index('channel_id')
    _, L = lattice(cfg_r)
    R['row'] = np.arange(len(R))
    T = R[R.near_track & R.xp.notna() & R.good].sort_values(['eventId', 'd_trk'])
    c = T.drop_duplicates('eventId'); c = c[c.channel_id.isin(P.index) & (c.d_trk < 5)]
    ev = c.eventId.to_numpy()
    Tn = T[T.eventId.isin(ev) & T.channel_id.isin(P.index) & (T.d_trk < 18)]
    iev = pd.Index(ev).get_indexer(Tn.eventId)
    W = np.zeros((len(ev), 32)); np.add.at(W, iev, WF[Tn.row.to_numpy()])
    Fs = pdf.features(W)
    df = pd.DataFrame(dict(eventId=ev, t_h=c.t_h.to_numpy(), th=c.theta.to_numpy(), sd=c.sd.to_numpy(),
                           gap=P.gap.reindex(c.channel_id).to_numpy(), s_int=W[:, 3:].sum(1), s_amp=Fs.amp.to_numpy(),
                           c_hit=c.is_hit.to_numpy(), sat=c.saturated.to_numpy(),
                           dl=cKDTree(L).query(c[['xp', 'yp']].to_numpy())[0]))
    df.to_pickle(f'{out}/long_tracks.pkl')


# ------------------------------------------------------------------------------------------ helpers
def bmean(x, n=200):
    x = np.asarray(x, float)
    if len(x) < 5:
        return np.nan, np.nan
    return x.mean(), float(np.std([x[RNG.integers(0, len(x), len(x))].mean() for _ in range(n)]))


def ratio(a, ea, b, eb):
    return a / b, abs(a / b) * np.hypot(ea / a, eb / b)


def mean_pulse(W, ft):
    tb = ((np.arange(32)[None, :] * 60 + ft[:, None] * 10) // 10).astype(int)
    nb = 32 * 6 + 6
    num = np.bincount(tb.ravel(), weights=W.ravel(), minlength=nb); den = np.bincount(tb.ravel(), minlength=nb)
    t = np.arange(nb) * 10.0; m = num / np.where(den > 0, den, np.nan); ok = np.isfinite(m)
    return np.interp(TG, t[ok], m[ok])


def boxc(m, T):
    n = max(int(round(T / 10.0)), 1)
    return np.convolve(m, np.ones(n) / n)[:len(m)]


_TT = np.arange(0, 2000, 10.0)
_Z = np.linspace(0, 1, 300)[:, None]


def rho(Q, T, kap, t0, a):
    """arrival density: uniform ionisation, survival exp(-kap z/d), t = t0 + T z/d, sigma_L = a T sqrt(z/d)"""
    w = np.exp(-kap * _Z); w = w / w.mean() * Q / len(_Z)
    sg = np.maximum(a * T * np.sqrt(_Z), 5.0)
    return (w * np.exp(-0.5 * ((_TT[None, :] - t0 - T * _Z) / sg) ** 2) / (np.sqrt(2 * np.pi) * sg)).sum(0) * 10.0


def box_fit(m, ref, kap_fixed=None):
    b = boxc(m, T_REF)

    def res(p):
        Q, T, kap, t0, a = p if kap_fixed is None else (p[0], p[1], kap_fixed, p[2], p[3])
        return (np.convolve(ref, rho(Q, T, kap, t0, a))[:len(ref)] - b)[FIT]
    best = None
    q0 = m[FIT].sum() / ref[FIT].sum()
    for T0 in (150, 300, 500, 800):
        for k0 in ((0.0, 1.5) if kap_fixed is None else (None,)):
            p0 = [q0, T0, k0, 0, 0.1] if kap_fixed is None else [q0, T0, 0, 0.1]
            lo = [0.05, 20, -5, -100, 0] if kap_fixed is None else [0.05, 20, -100, 0]
            hi = [2, 1500, 6, 100, 0.6] if kap_fixed is None else [2, 1500, 100, 0.6]
            r = least_squares(res, p0, bounds=(lo, hi))
            if best is None or r.cost < best.cost:
                best = r
    return best


# capture-disc model -------------------------------------------------------------------------------
class Capture:
    """Charge kept by a track vs measured distance to the nearest pillar, for a soft capture disc
    P_loss(d) = 1 / (1 + exp((d - r50) / w)) around every lattice point. MC: uniform positions in a cell,
    track inclination from the data, electron cloud (diffusion) sigma_c, pointing sigma_p."""

    def __init__(self, la, th_deg, sig_p, sig_c=0.2, gap=4.0, n=20000, ne=24):
        a1, a2 = la['a1'], la['a2']
        ii = np.arange(-8, 9); I, J = np.meshgrid(ii, ii)
        tree = cKDTree(I.ravel()[:, None] * a1 + J.ravel()[:, None] * a2)
        u = RNG.uniform(0, 1, (n, 2)); x = u[:, :1] * a1 + u[:, 1:] * a2
        th = np.radians(RNG.choice(th_deg, n)); ph = RNG.uniform(0, 2 * np.pi, n)
        z = RNG.uniform(0, 1, (n, ne)) * gap
        e = (x[:, None, :] + np.stack([np.cos(ph), np.sin(ph)], -1)[:, None, :] * (np.tan(th)[:, None] * (z - gap / 2))[:, :, None]
             + RNG.normal(0, 1, (n, ne, 2)) * sig_c * np.sqrt(2 * z / gap)[:, :, None])
        self.de = tree.query(e.reshape(-1, 2))[0].reshape(n, ne)
        self.b = np.digitize(tree.query(x + RNG.normal(0, sig_p, (n, 2)))[0], DL_EDGES) - 1

    def pred(self, r, w):
        f = (1 / (1 + np.exp(np.clip((self.de - r) / max(abs(w), 1e-3), -50, 50)))).mean(1)
        p = np.array([1 - f[self.b == k].mean() if (self.b == k).any() else np.nan for k in range(len(DL_EDGES) - 1)])
        return p, 1 - f.mean()

    def fit(self, m, e, q0=1.0):
        ok = np.isfinite(m) & np.isfinite(e) & (e > 0)

        def chi(p):
            pr, _ = self.pred(p[0], p[1]); k = ok & np.isfinite(pr)
            return np.sum(((m[k] - q0 * pr[k]) / e[k]) ** 2)
        best = min((minimize(chi, [r0, w0], method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-3))
                    for r0 in (0.4, 0.9, 1.3) for w0 in (0.05, 0.3)), key=lambda r: r.fun)
        _, live = self.pred(*best.x)
        return best.x[0], abs(best.x[1]), live, best.fun, int(ok.sum()) - 2


# ------------------------------------------------------------------------------------------ main
def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    scan_key = args[0] if args else 'det2_initial2'
    ref_key = args[1] if len(args) > 1 else 'det2_long_repos'
    cfg = qa.get_config(scan_key); cfg_r = qa.get_config(ref_key)
    s51 = os.path.abspath(os.path.join(cfg.OUT_BASE, '..', '51_deform_scan_waveforms'))
    out = os.path.abspath(os.path.join(cfg.OUT_BASE, '..', '55_deform_lowfield_amplitude')); os.makedirs(out, exist_ok=True)
    if '--rebuild' in sys.argv or not os.path.isfile(f'{out}/tracks.pkl'):
        build_scan(cfg, cfg_r, s51, out)
    if '--rebuild' in sys.argv or not os.path.isfile(f'{out}/long_tracks.pkl'):
        build_long(ref_key, cfg_r, out)
    TR = pd.read_pickle(f'{out}/tracks.pkl'); WS = np.load(f'{out}/ws.npy'); LD = pd.read_pickle(f'{out}/lead.pkl')
    LT = pd.read_pickle(f'{out}/long_tracks.pkl')
    TR['row'] = np.arange(len(TR))
    la, _ = lattice(cfg_r)
    L = [__doc__[__doc__.index('RESULT ON'):__doc__.index('Question (audit')].strip(), '']
    P = L.append
    P('ASSUMPTIONS: run det2_initial2 (24 Nov: alignment 430/730, mesh scan 420->340 V at dV 300 V, drift scan dV 0->525 V '
      'at mesh 430 V, gas Ar/iC4H10 95/5 with ~0.6 % H2O inferred); reference run det2_long_repos (25 Nov, 430/730). '
      'Tracks: M3 single tracks, series alignment (trimmed fit, stage 42/51), pad nearest to the track < 5 mm from its '
      'centre and in the stage-49 pad list (no live-area guard needed beyond that), not saturated; every track kept '
      'with or without a hit. Charge = integral of samples 3-31 of the pedestal/CNS-subtracted pad sum (pads < 18 mm '
      'from the track); amplitude = parabola peak of the same sum unless stated. Lattice: stage-41 3.0 mm triangular '
      'lattice of det2_long_repos in the pad frame (origin checked on this series by stage 42); big pillars = Gerber '
      '+ (-2.07, +1.20) mm, tracks > 10 mm from them in the pillar analysis. Gap classes and E_local = dV / gap on the '
      'dry-gas scale of stage 49 (best-estimate fields are 1/1.11 of the quoted ones). Reference point: alignment 430/730 '
      '+ drift 430/730 pooled. Fields quoted as dV / 4 mm unless E_local.')

    # ---- 1. run log -------------------------------------------------------------------------------------
    rl = []
    for sub in TR['sub'].unique():
        h = pd.read_csv(os.path.join(cfg.run_dir, sub, 'hv_monitor.csv'))
        t = pd.to_datetime(h.timestamp); s = (t - t.iloc[0]).dt.total_seconds()
        late = s > 60
        r0 = TR[TR['sub'] == sub].iloc[0]
        rl.append(dict(sub=sub, kind=r0.kind, mesh=r0.mesh, drift=r0.drift, dV=r0.dV, start=t.iloc[0], stop=t.iloc[-1],
                       mesh_vmon=h['1:0 vmon'][late].mean(), drift_vmon=h['1:1 vmon'][late].mean(),
                       drift_at_set_s=float(s[np.abs(h['1:1 vmon'] - h['1:1 v0']) > 1].max()) if (np.abs(h['1:1 vmon'] - h['1:1 v0']) > 1).any() else 0.0,
                       spark_samples=int((h['1:0 imon'] > 1.0).sum()), ntrig=int(r0.ntrig), dur_min=r0.dur_s / 60))
    RL = pd.DataFrame(rl).sort_values('start').reset_index(drop=True); RL['order'] = np.arange(len(RL))
    RL.to_csv(f'{out}/runlog.csv', index=False)
    t_day = pd.Timestamp(RL.start.min().date())
    st = RL.set_index('sub').start
    TR['wall_h'] = (TR['sub'].map(st) - t_day).dt.total_seconds() / 3600 + TR.t_s / 3600
    t_ramp = float((RL[RL.kind == 'drift_scan'].start.min() - t_day).total_seconds() / 3600)
    P(f'\n1. RUN ORDER (HV monitor): {len(RL)} sub-runs, ' + ', '.join(f'{r.sub.replace("_det2", "")} {r.start:%H:%M}' for r in RL.itertuples()))
    P(f'   mesh back to 430 V at {t_ramp:.2f} h (24 Nov) after 30 min at 340 V; drift HV at its set point after <= 4 s in every '
      f'drift sub-run (max {RL[RL.kind == "drift_scan"].drift_at_set_s.max():.0f} s, 955 V point); mesh vmon 429.70-429.75 V.')

    good = ~TR.c_sat & (TR.th < 20)
    nom = good & TR.gap.between(3.6, 4.4)
    refsel = (TR.mesh == 430) & (TR.drift == 730)

    # ---- 2. points: amplitude, charge, ballistic, hit-level medians --------------------------------------
    rows = []
    zones = {'nominal': (3.6, 4.4), 'thin': (0, 3.6), 'ridge': (5.5, 30), 'all<5.5': (0, 5.5)}
    lref = LD[(LD.mesh == 430) & (LD.drift == 730) & ~LD.sat].amp.median()
    for zn, (lo, hi) in zones.items():
        zs = good & TR.gap.between(lo, hi, inclusive='left')
        R0 = TR[zs & refsel]
        rA, erA = bmean(R0.s_amp); rQ, erQ = bmean(R0.s_int); rc, erc = bmean(R0.c_amp)
        for (kind, mesh, drift), g in TR[zs].groupby(['kind', 'mesh', 'drift']):
            A, eA = bmean(g.s_amp); Q, eQ = bmean(g.s_int); Ac, eAc = bmean(g.c_amp)
            a_r, ea_r = ratio(A, eA, rA, erA); q_r, eq_r = ratio(Q, eQ, rQ, erQ)
            ld = LD[(LD.kind == kind) & (LD.mesh == mesh) & (LD.drift == drift) & ~LD.sat]
            rows.append(dict(zone=zn, kind=kind, mesh=mesh, drift=drift, dV=drift - mesh, n=len(g), eff=g.c_hit.mean(),
                             A_mean=A, A_r=a_r, A_r_e=ea_r, Ac_r=Ac / rc, A_med_r=g.s_amp.median() / R0.s_amp.median(),
                             Q_mean=Q, Q_r=q_r, Q_r_e=eq_r, Q_med_r=g.s_int.median() / R0.s_int.median(),
                             ballistic=a_r / q_r, ballistic_e=a_r / q_r * np.hypot(eA / A, eQ / Q),
                             hitmed_r=ld.amp.median() / lref if zn == 'all<5.5' else np.nan))
    PT = pd.DataFrame(rows); PT.to_csv(f'{out}/points.csv', index=False)
    s44 = cfg.OUT_BASE + '/../44_deform_scan_regions/region_stats.csv'
    h44 = None
    if os.path.isfile(s44):
        rs = pd.read_csv(s44); rs = rs[(rs.scheme == 'all') & (rs.kind == 'drift')].copy(); rs['dV'] = rs.dV.round().astype(int)
        h44 = (rs.set_index('dV').amp_med / rs.set_index('dV').amp_med.loc[300])
    dn = PT[(PT.zone == 'nominal') & (PT.kind == 'drift_scan')].set_index('dV')
    P('\n2. AMPLITUDE AND CHARGE (pad-centred tracks, < 20 deg, all tracks incl. no-hit, nominal zone 3.6-4.4 mm; ratio to 430/730)')
    P('   dV [V] / E [V/cm]: mean amplitude | mean charge (integral) | ballistic = amp/charge | median amp | eff (pad hit) | '
      'hit-level median (leading hit, all events, gap < 5.5 / stage 44 chamber)')
    da = PT[(PT.zone == 'all<5.5') & (PT.kind == 'drift_scan')].set_index('dV')
    for dV, r in dn.iterrows():
        if dV > 300:
            continue
        P(f'   {dV:3d} / {dV / 0.4:5.0f}: {r.A_r:.3f} +- {r.A_r_e:.3f} | {r.Q_r:.3f} +- {r.Q_r_e:.3f} | {r.ballistic:.3f} +- '
          f'{r.ballistic_e:.3f} | {r.A_med_r:.3f} | {r.eff:.3f} | {da.hitmed_r.get(dV, np.nan):.3f} / '
          f'{(h44.get(dV, np.nan) if h44 is not None else np.nan):.3f}')
    P('   high field (transparency side): charge ' + ', '.join(f'{dV / 0.4:.0f}: {r.Q_r:.2f}' for dV, r in dn.iterrows() if dV >= 350))
    P('   The integral contains the full pulse in the nominal zone at every point (the positive lobe ends by sample 25 at '
      '62 V/cm); the slow undershoot (-1.3 % of the peak) costs < 2 % of the integral for a 700 ns box.')

    # ---- 3. mean-pulse box fit: Q, T, kappa -------------------------------------------------------------
    def mp(sel):
        idx = TR.row[sel].to_numpy()
        return mean_pulse(WS[idx].astype(float), TR.ftst[sel].to_numpy())
    ref_m = mp(nom & refsel)
    bf = []
    P('\n3. PULSE SHAPE: box(T_ref) (x) m_k = rho_k (x) m_ref, rho = Q x survival exp(-kappa z/d) (z from the mesh) x long. diffusion; '
      f'T_ref = {T_REF:.0f} ns; bootstrap over tracks (12)')
    for dV in (25, 50, 75):
        sel = nom & (TR.kind == 'drift_scan') & (TR.dV == dV)
        r = box_fit(mp(sel), ref_m)
        idx = np.flatnonzero(sel.to_numpy()); idr = np.flatnonzero((nom & refsel).to_numpy())
        bk = []
        for _ in range(12):
            i1 = RNG.choice(idx, len(idx)); i2 = RNG.choice(idr, len(idr))
            m1 = mean_pulse(WS[i1].astype(float), TR.ftst.to_numpy()[i1]); m2 = mean_pulse(WS[i2].astype(float), TR.ftst.to_numpy()[i2])
            bk.append(box_fit(m1, m2).x)
        bk = np.array(bk); e = bk.std(0)
        att_needed = {25: 2.2, 50: 0.8, 75: 0.6}[dV]
        rk = box_fit(mp(sel), ref_m, kap_fixed=att_needed)
        bf.append(dict(dV=dV, Q=r.x[0], Q_e=e[0], T=r.x[1], T_e=e[1], kappa=r.x[2], kappa_e=e[2], a_long=r.x[4],
                       rms=np.sqrt(2 * r.cost / FIT.sum()) / boxc(mp(sel), T_REF).max(), cost_ratio_att=rk.cost / r.cost))
        P(f'   dV {dV}: Q {r.x[0]:.3f} +- {e[0]:.3f}, T {r.x[1]:.0f} +- {e[1]:.0f} ns, kappa {r.x[2]:+.2f} +- {e[2]:.2f}, '
          f'sigma_L/T {r.x[4]:.2f}, rms {bf[-1]["rms"]:.3f} of peak; attachment alone would need kappa ~ {att_needed} '
          f'(residual sum x {rk.cost / r.cost:.1f} with kappa fixed there)')
    pd.DataFrame(bf).to_csv(f'{out}/boxfit.csv', index=False)
    kw = np.average([r['kappa'] for r in bf], weights=[1 / r['kappa_e'] ** 2 for r in bf])
    kwe = 1 / np.sqrt(sum(1 / r['kappa_e'] ** 2 for r in bf))
    P(f'   kappa is the same at the three points (weighted {kw:+.2f} +- {kwe:.2f}), not growing like the attachment (2.2 / 0.8 / 0.6 '
      f'needed): a depth-independent loss dominates. If kappa were real attachment it would cost a factor {(1 - np.exp(-kw)) / kw:.2f} '
      'at every field (it does not scale with 1/E either, so it is more likely a shape systematic of the reference box, T_ref, or of '
      'the field-dependent diffusion), well below the 0.4-0.7 loss.')

    # ---- 4. time -------------------------------------------------------------------------------------------
    tz = good & (TR.gap < 5.5)
    rq = TR[tz & refsel].s_int.mean()
    sl, slo = [], []
    for sub, g in TR[tz].groupby('sub'):
        dur = g.dur_s.iloc[0]; ns = max(int(round(dur / 300)), 1)
        b = np.clip((g.t_s / dur * ns).astype(int), 0, ns - 1)
        for k, q in g.groupby(b):
            sl.append(dict(sub=sub, kind=q.kind.iloc[0], dV=q.dV.iloc[0], mesh=q.mesh.iloc[0], slice=k, wall_h=q.wall_h.mean(),
                           n=len(q), Q_r=q.s_int.mean() / rq, Q_r_e=q.s_int.std() / np.sqrt(len(q)) / rq, eff=q.c_hit.mean()))
        y = g.s_int.to_numpy() / g.s_int.mean(); t = g.t_s.to_numpy() / 3600
        sx = t.std(); slope = np.cov(t, y)[0, 1] / sx ** 2; es = y.std() / np.sqrt(len(y)) / sx
        slo.append(dict(sub=sub, kind=g.kind.iloc[0], dV=g.dV.iloc[0], mesh=g.mesh.iloc[0], wall_h=g.wall_h.mean(),
                        Q_r=g.s_int.mean() / rq, slope_per_h=slope, slope_e=es))
    SL = pd.DataFrame(sl); SL.to_csv(f'{out}/slices.csv', index=False)
    SO = pd.DataFrame(slo).sort_values('wall_h'); SO.to_csv(f'{out}/slopes.csv', index=False)
    # transient hypothesis: deficit D = 1 - Q (low-field points) relaxing as D0 exp(-(t - t_ramp)/tau)
    lw = SO[(SO.kind == 'drift_scan') & SO.dV.between(25, 100)].sort_values('wall_h')
    D = 1 - lw.Q_r.to_numpy(); tt = lw.wall_h.to_numpy() - t_ramp
    cf = np.polyfit(tt, np.log(D), 1); tau = -1 / cf[0]
    pred = D / tau / lw.Q_r.to_numpy()                 # d ln Q / dt [1/h] if all the deficit relaxes
    w = 1 / lw.slope_e.to_numpy() ** 2
    frac = np.sum(lw.slope_per_h.to_numpy() * pred * w) / np.sum(pred ** 2 * w)
    frac_e = 1 / np.sqrt(np.sum(pred ** 2 * w))
    dsl = SO[SO.kind == 'drift_scan']
    chi_flat = np.sum((dsl.slope_per_h / dsl.slope_e) ** 2)
    P('\n4. TIME (charge of pad-centred tracks, gap < 5.5 mm, ratio to 430/730; 5 min slices in slices.csv)')
    P('   slope of the charge inside each sub-run [per hour]: ' + ', '.join(
        f'{r.kind.split("_")[0]} {r.mesh}/{r.mesh + r.dV}: {r.slope_per_h:+.2f}+-{r.slope_e:.2f}' for r in SO.itertuples()))
    P(f'   drift scan: chi2 of "no slope" {chi_flat:.1f} for {len(dsl)} sub-runs')
    P(f'   transient hypothesis: the low-field deficits (dV 25-100) 1 - Q = {", ".join(f"{x:.2f}" for x in D)} at '
      f'{", ".join(f"{x:.2f}" for x in tt)} h after the mesh came back to 430 V would be a relaxation with tau = {tau:.2f} h; '
      f'then the charge would rise inside those sub-runs by {", ".join(f"{100 * x * 0.5:+.0f}" for x in pred)} % per 30 min. '
      f'Measured / predicted slope (weighted): {frac:+.2f} +- {frac_e:.2f} -> at most {max(frac + 2 * frac_e, 0) * 100:.0f} % '
      f'of the low-field deficit can be time-dependent (2 sigma).')
    lq = LT[(LT.th < 20) & ~LT.sat & (LT.gap < 5.5) & (LT.sd >= 2) & (LT.t_h <= cfg_r.T_MAX_H if cfg_r.T_MAX_H else True)].copy()
    lq['b'] = (lq.t_h * 3).astype(int)
    lg = lq.groupby('b').agg(t=('t_h', 'mean'), n=('s_int', 'size'), q=('s_int', 'mean'), s=('s_int', 'std'))
    lg['r'] = lg.q / lq.s_int.mean(); lg['e'] = lg.s / np.sqrt(lg.n) / lq.s_int.mean()
    cl = np.polyfit(lg.t, lg.r, 1, w=1 / lg.e)
    P(f'   25 Nov long run (mesh ramped 200 -> 430 V in the first 55 s of the run): 20 min slices, charge '
      f'{", ".join(f"{x:.2f}" for x in lg.r.iloc[:6])} ... (first 2 h), rms {lg.r.std():.3f} over {len(lg)} slices '
      f'(stat {lg.e.mean():.3f}), slope {cl[0] * 100:+.1f} %/h: no transient after a ramp-up.')
    al = SL[SL['sub'].str.startswith('alignment')]
    P(f'   24 Nov alignment run (first sub-run of the day): first / last slice {al.Q_r.iloc[0]:.2f} / {al.Q_r.iloc[-1]:.2f}; '
      f'drift 430/730 at 22:25 vs alignment at 10:43: {SO[(SO.kind == "drift_scan") & (SO.dV == 300)].Q_r.iloc[0] / SO[SO.kind == "alignment"].Q_r.iloc[0]:.3f}')

    # ---- 5. zones: local field vs sub-run ----------------------------------------------------------------
    zr = []
    TR['gcl'] = pd.cut(TR.gap, GAP_EDGES, labels=[f'{a}-{b}' for a, b in zip(GAP_EDGES[:-1], GAP_EDGES[1:])])
    for z, g in TR[good & (TR.mesh == 430)].groupby('gcl', observed=True):
        q0, e0 = bmean(g[g.drift == 730].s_int)
        for dV, q in g[g.kind == 'drift_scan'].groupby('dV'):
            if dV < 25 or dV > 250:
                continue
            m, e = bmean(q.s_int)
            r_, er_ = ratio(m, e, q0, e0)
            zr.append(dict(zone=z, dV=dV, gap=q.gap.mean(), E_loc=dV / (q.gap.mean() / 10), n=len(q), Q_r=r_, Q_r_e=er_))
    ZR = pd.DataFrame(zr); ZR.to_csv(f'{out}/zones.csv', index=False)
    y = ZR.Q_r.to_numpy(); e = ZR.Q_r_e.to_numpy(); dd = ZR.dV.to_numpy(); E = ZR.E_loc.to_numpy(); gp = ZR.gap.to_numpy()
    ud = np.unique(dd); Ht = np.array([np.average(y[dd == v], weights=1 / e[dd == v] ** 2) for v in ud])
    c_t = np.sum(((y - Ht[np.searchsorted(ud, dd)]) / e) ** 2)
    kn = np.log([35, 55, 80, 120, 180, 270, 400])
    fE = least_squares(lambda p: (y - np.interp(np.log(E), kn, p)) / e, np.full(len(kn), 0.8))
    low = dd <= 50
    fG = least_squares(lambda p: (y - np.interp(np.log(E), kn, p[:-2]) * (gp / 4.0) ** np.where(low, p[-2], p[-1])) / e,
                       np.r_[fE.x, 0, 0])
    J = fG.jac; cov = np.linalg.pinv(J.T @ J) * max(1.0, 2 * fG.cost / (len(y) - len(fG.x))); eg = np.sqrt(np.diag(cov))[-2:]
    P('\n5. ZONES (6 drift-gap classes x dV 25-250 V; charge relative to each class at 430/730)')
    P(f'   one factor per sub-run (time / order hypothesis, {len(ud)} parameters): chi2 {c_t:.1f} / {len(y) - len(ud)}; '
      f'one curve in the local field ({len(kn)} knots): chi2 {2 * fE.cost:.1f} / {len(y) - len(kn)}')
    for v in (25, 50):
        m = dd == v
        P(f'   dV {v}: E_loc ' + ', '.join(f'{a:.0f}' for a in E[m]) + ' -> Q ' + ', '.join(f'{a:.2f}' for a in y[m]) +
          f' (same moment, spread {y[m].max() / y[m].min():.1f} x)')
    P(f'   gap exponent at equal local field: Q ~ f(E) (gap / 4 mm)^gamma, gamma = {fG.x[-2]:+.2f} +- {eg[0]:.2f} (dV <= 50) / '
      f'{fG.x[-1]:+.2f} +- {eg[1]:.2f} (dV 75-250). Attachment of the size needed would give about -0.7 (62 V/cm) and -0.3 '
      '(125 V/cm): the thick ridge does not lose more at equal field.')

    # ---- 6. pillars ----------------------------------------------------------------------------------------
    pz = good & TR.gap.between(3.0, 4.6) & (TR.db > 10)
    TR['b'] = np.digitize(TR.dl, DL_EDGES) - 1
    la2 = dict(la); la2['origin'] = la['origin'] + (la['a1'] + la['a2']) / 3
    L2 = s42.lattice_points(la2, np.array([0.0, 0.0]), np.array([800.0, 800.0]), margin=15)
    TR['dl_null'] = cKDTree(L2).query(TR[['xp', 'yp']].to_numpy())[0]
    far300 = TR[pz & refsel & (TR.dl > 1.2)].s_int.mean()

    def prof(g, col='b'):
        G = g.groupby(col).s_int
        m = G.mean().reindex(range(len(DL_EDGES) - 1)).to_numpy() / far300
        e_ = (G.std() / np.sqrt(G.size())).reindex(range(len(DL_EDGES) - 1)).to_numpy() / far300
        return m, e_
    thd = TR[pz].th.to_numpy()
    caps = {sp: Capture(la, thd, sp) for sp in (0.25, 0.40)}
    pr_rows, cf_rows = [], []
    groups = [('drift', v, (TR.kind != 'mesh_scan') & (TR.mesh == 430) & (TR.dV == v)) for v in sorted(TR[TR.kind == 'drift_scan'].dV.unique()) if v > 0]
    groups += [('mesh', v, (TR.mesh == v) & (TR.dV == 300)) for v in sorted(TR[TR.kind == 'mesh_scan'].mesh.unique())]
    for kind, v, sel in groups:
        g = TR[pz & sel]
        m, e_ = prof(g)
        g2 = g.assign(bn=np.digitize(g.dl_null, DL_EDGES) - 1)
        mn, en = prof(g2, 'bn')
        near = g[g.dl < 0.6].s_int.mean() / far300; far = g[g.dl > 1.2].s_int.mean() / far300
        for k in range(len(m)):
            pr_rows.append(dict(kind=kind, value=v, dl_lo=DL_EDGES[k], dl_hi=DL_EDGES[k + 1], Q=m[k], Q_e=e_[k], Q_null=mn[k], Q_null_e=en[k]))
        row = dict(kind=kind, value=v, E=(v / 0.4 if kind == 'drift' else 750.0), n=len(g), mean=g.s_int.mean() / far300,
                   near=near, far=far, near_far=near / far)
        if kind == 'drift':
            for sp, cap in caps.items():
                r50, wd, live, chi, ndf = cap.fit(m, e_)
                row.update({f'r50_{sp}': r50, f'w_{sp}': wd, f'live_{sp}': live, f'chi2_{sp}': chi, f'ndf': ndf})
            if v in (25, 50, 75, 100):
                c25 = caps[0.25]; qs = np.arange(0.3, 2.01, 0.1); ch = np.array([c25.fit(m, e_, q0=q)[3] for q in qs])
                ok = ch < ch.min() + 1.0; ok4 = ch < ch.min() + 4.0
                row.update(Q0_best=qs[np.argmin(ch)], Q0_lo=qs[ok].min(), Q0_hi=qs[ok].max(), Q0_lo4=qs[ok4].min(),
                           chi2_Q0_1=ch[np.argmin(np.abs(qs - 1.0))], chi2_Q0_min=ch.min())
        cf_rows.append(row)
    pd.DataFrame(pr_rows).to_csv(f'{out}/pillar_profiles.csv', index=False)
    CF = pd.DataFrame(cf_rows); CF.to_csv(f'{out}/capture_fit.csv', index=False)
    cd = CF[CF.kind == 'drift'].set_index('value')
    live750 = {sp: cd.loc[300, f'live_{sp}'] for sp in caps}
    P('\n6. PILLARS (tracks < 20 deg, gap 3.0-4.6 mm, > 10 mm from the big pillars; charge relative to tracks > 1.2 mm from any '
      'pillar at 430/730)')
    lv = LT[(LT.th < 20) & ~LT.sat & LT.gap.between(3.0, 4.6) & (LT.sd >= 2)]
    lv = lv.assign(b=np.digitize(lv.dl, DL_EDGES) - 1); lf = lv[lv.dl > 1.2].s_int.mean()
    P('   25 Nov long run, same selection, profile vs distance 0-1.8 mm (0.2 mm bins): ' +
      ' '.join(f'{x:.2f}' for x in (lv.groupby('b').s_int.mean() / lf).reindex(range(9))) +
      f'; 24 Nov 430/730: ' + ' '.join(f'{x:.2f}' for x in prof(TR[pz & refsel])[0]))
    P('   near (< 0.6 mm) / far (> 1.2 mm) per drift point: ' + ', '.join(f'{r.E:.0f}: {r.near:.2f}/{r.far:.2f}' for r in CF[CF.kind == 'drift'].itertuples()))
    P('   null test, distance to the cell centres instead of the pillars, dV 50 / 300: ' +
      ' '.join(f'{x:.2f}' for x in prof(TR[pz & (TR.kind == 'drift_scan') & (TR.dV == 50)].assign(bn=lambda d: np.digitize(d.dl_null, DL_EDGES) - 1), 'bn')[0]) +
      ' / ' + ' '.join(f'{x:.2f}' for x in prof(TR[pz & refsel].assign(bn=lambda d: np.digitize(d.dl_null, DL_EDGES) - 1), 'bn')[0]) +
      ' (inverted: the charge is missing at the pillars, not at any other point of the cell)')
    nf = []
    for kind, v, sel in groups:
        if kind == 'mesh' or (kind == 'drift' and v == 300):
            g = TR[pz & sel]; a_, b_ = g[g.dl < 0.6].s_int, g[g.dl > 1.2].s_int
            r_ = a_.mean() / b_.mean(); nf.append((430 if kind == 'drift' else v, r_, r_ * np.hypot(a_.sem() / a_.mean(), b_.sem() / b_.mean())))
    nf = np.array(sorted(nf)); wn = 1 / nf[:, 2] ** 2; mn_ = np.average(nf[:, 1], weights=wn)
    cs, cv = np.polyfit(nf[:, 0], nf[:, 1], 1, w=1 / nf[:, 2], cov='unscaled')
    P('   mesh scan (E_drift 750 V/cm, gain x 0.05-1, E_drift/E_amp 0.026-0.033): near/far ' +
      ', '.join(f'{m_:.0f} V: {r_:.2f}+-{e_:.2f}' for m_, r_, e_ in nf) +
      f'; flat: chi2 {np.sum(wn * (nf[:, 1] - mn_) ** 2):.1f}/{len(nf) - 1}, linear slope {10 * cs[0]:+.3f} +- {10 * np.sqrt(cv[0, 0]):.3f} '
      'per 10 V (2 sigma hint of a slightly deeper shadow at the lowest gain). A gain change x 20 moves it by at most ~25 %, so the '
      'charge capture is not a threshold or gain effect (unlike the no-hit r_eff of stage 42); the field-ratio range of the mesh scan '
      'is too small to test the ratio itself (the drift scan gives no change between 750 and 950 V/cm either).')
    tot = {sp: cd[f'chi2_{sp}'].sum() for sp in caps}
    P(f'   soft capture disc around every pillar, NO pillar-independent loss (Q0 = 1), pointing sigma 0.25 / 0.40 mm, cloud 0.2 mm: '
      f'total chi2 {tot[0.25]:.0f} / {tot[0.40]:.0f} for {int(cd.ndf.sum())} dof over {len(cd)} drift points')
    P('   E [V/cm]: r50 [mm] (edge w) live fraction | sigma 0.40: r50 live | Q0 (pillar-independent charge, 1-sigma range)')
    for v, r in cd.iterrows():
        q0s = f' | Q0 {r.Q0_best:.1f} ({r.Q0_lo:.1f}-{r.Q0_hi:.1f})' if np.isfinite(r.get('Q0_best', np.nan)) else ''
        P(f'   {r.E:5.0f}: {r["r50_0.25"]:.2f} ({r["w_0.25"]:.2f}) {r["live_0.25"]:.2f}  chi2 {r["chi2_0.25"]:.1f}/{int(r.ndf)} | '
          f'{r["r50_0.4"]:.2f} {r["live_0.4"]:.2f}{q0s}')
    P('   pillar-independent charge Q0 (far-from-pillar level relative to 750 V/cm, soft disc refitted for each Q0, grid 0.3-2.0): '
      + ', '.join(f'{r.E:.0f}: chi2 {r.chi2_Q0_1:.1f} at Q0 = 1 (min {r.chi2_Q0_min:.1f}), Q0 >= {r.Q0_lo4:.1f} (dchi2 4)'
                  for v, r in cd.iterrows() if np.isfinite(r.get('Q0_best', np.nan))) +
      '. Upwards Q0 and r50 are degenerate (a bigger disc with Q0 > 1 fits as well); Q0 > 1 would need a cell-wide gain in charge '
      'at low field, so Q0 <= 1 is taken as the physical bound: no pillar-independent loss at 125-250 V/cm, up to ~40 % allowed at 62 V/cm.')
    qq = [0.1, 0.25, 0.5, 0.75, 0.9]; q0q = np.quantile(TR[pz & refsel & (TR.dl > 1.2)].s_int, qq)
    P('   shape test, tracks > 1.2 mm from a pillar: charge quantiles (10/25/50/75/90 %) relative to the same quantiles at 750 V/cm '
      '(flat if the loss were a uniform scale factor), fraction of tracks with < 10 % of the 750 V/cm median:')
    for v in (25, 50, 75, 100, 300):
        g = TR[pz & (TR.mesh == 430) & (TR.dV == v) & (TR.dl > 1.2)]
        P(f'     {v / 0.4:5.0f} V/cm: ' + ' '.join(f'{x:.2f}' for x in np.quantile(g.s_int, qq) / q0q) +
          f'   lost {(g.s_int < 0.1 * q0q[2]).mean():.2f}')
    P('   -> the low tail goes first: whole tracks (or their pillar-side part) lose their charge, as for capture; even > 1.2 mm from a '
      'pillar at 62 V/cm (r50 above the 1.73 mm cell half-diagonal reach), with a top quantile of 0.67 that leaves room for a '
      'uniform part there.')
    ex = (1 - cd['live_0.25']) - (1 - live750[0.25])
    P('   extra dead fraction x E (constant if the dead area grows as 1/E): ' + ', '.join(
        f'{r.E:.0f}: {x * r.E:.0f}' for (v, r), x in zip(cd.iterrows(), ex) if v < 300) + ' V/cm')
    cell = abs(np.cross(la['a1'], la['a2'])) / 100.0                       # cm^2
    exE = np.mean([x * r.E for (v, r), x in zip(cd.iterrows(), ex) if v < 200])
    q_p = 8.854e-14 * exE * cell
    P(f'   flux reading: a fixed charge q on each pillar collects all drift field lines over A = q / (eps0 E_drift), i.e. A x E constant '
      f'as measured. Mean extra dead fraction x E (62-438 V/cm) {exE:.0f} V/cm x cell {100 * cell:.2f} mm^2 -> q ~ {q_p:.1e} C '
      f'= {q_p / 1.602e-19:.1e} e per pillar (positive: it must attract electrons); spread over the 0.8 mm pillar top it makes '
      f'{exE * cell / (np.pi * 0.04 ** 2):.0f} V/cm, the field at which the extra capture fades (>= 500 V/cm). Interpretation, not '
      'a measurement: the data fix A(E) ~ 1/E, not the nature of the source.')
    K = 2 * np.pi * np.linalg.inv(np.c_[la['a1'], la['a2']]); kv = [K[0], K[1], K[0] + K[1]]
    P('   Fourier amplitude of the relative charge at the lattice reciprocal vectors (tracks < 12 deg, gap < 5.5; phase 180 = '
      'deficit at the pillars):')
    for lab, sel in (('62-250 V/cm', TR.dV.between(25, 100)), ('62 V/cm', TR.dV == 25), ('125 V/cm', TR.dV == 50), ('500-1060 V/cm', TR.dV.between(200, 425))):
        q = TR[sel & (TR.mesh == 430) & (TR.th < 12) & ~TR.c_sat & (TR.gap < 5.5)]
        w_ = (q.s_int / q.groupby('sub').s_int.transform('mean')).to_numpy() - 1
        X = q[['xp', 'yp']].to_numpy() - la['origin']; s = np.sqrt((w_ ** 2).sum())
        F = [(w_ * np.exp(1j * X @ k)).sum() / s for k in kv]
        P(f'     {lab:14s} n {len(q):5d}: ' + ', '.join(f'|F| {abs(f):.1f} sigma, phase {np.degrees(np.angle(f)):+.0f}' for f in F) +
          f'   (|F|/sqrt(n) {np.mean([abs(f) for f in F]) / np.sqrt(len(q)):.3f})')

    # ---- 7. decomposition -------------------------------------------------------------------------------
    dec = []
    for dV in (25, 50, 75, 100, 125, 150, 200):
        r = dn.loc[dV]; c = cd.loc[dV]
        lr = c['live_0.25'] / live750[0.25]; lr4 = c['live_0.4'] / live750[0.4]
        resid = r.Q_r / lr
        so = SO[(SO.kind == 'drift_scan') & (SO.dV == dV)].iloc[0]
        dec.append(dict(dV=dV, E=dV / 0.4, hit_median=(h44.get(dV, np.nan) if h44 is not None else np.nan), hit_median_wf=da.hitmed_r.get(dV, np.nan),
                        amp_mean=r.A_r, amp_mean_e=r.A_r_e, selection=(h44.get(dV, np.nan) if h44 is not None else np.nan) / r.A_r,
                        ballistic=r.ballistic, ballistic_e=r.ballistic_e, charge=r.Q_r, charge_e=r.Q_r_e,
                        pillar_capture=lr, pillar_capture_s040=lr4, residual=resid, residual_e=resid * r.Q_r_e / r.Q_r,
                        transient_slope_30min=so.slope_per_h * 0.5, transient_slope_e=so.slope_e * 0.5))
    DC = pd.DataFrame(dec); DC.to_csv(f'{out}/decomposition.csv', index=False)
    P('\n7. DECOMPOSITION (nominal zone; each factor relative to 750 V/cm)')
    P('   E [V/cm] | hit-level median (stage 44) | = selection x mean amp | mean amp = ballistic x charge | charge = pillar capture '
      '(sigma 0.25 / 0.40) x residual | change inside the sub-run (per 30 min)')
    for r in DC.itertuples():
        P(f'   {r.E:5.0f} | {r.hit_median:.2f} | {r.selection:.2f} x {r.amp_mean:.2f}+-{r.amp_mean_e:.2f} | {r.ballistic:.2f}+-{r.ballistic_e:.2f} x '
          f'{r.charge:.2f}+-{r.charge_e:.2f} | {r.pillar_capture:.2f} / {r.pillar_capture_s040:.2f} x {r.residual:.2f}+-{r.residual_e:.2f} | '
          f'{100 * r.transient_slope_30min:+.0f}+-{100 * r.transient_slope_e:.0f} %')
    Ea = 430 / 0.015
    P('   at 62 V/cm the split pillar / residual is NOT fixed by the data: the fit with Q0 = 1 puts everything in the capture '
      '(residual 1 by construction); Q0 down to 0.6 is allowed, i.e. a pillar-independent factor 0.6-1.0 with the capture 0.41-0.68.')
    P(f'   mesh transparency: E_drift / E_amp = {62.5 / Ea:.4f} / {125 / Ea:.4f} / {250 / Ea:.4f} / {750 / Ea:.3f} / {1312.5 / Ea:.3f} at '
      '62 / 125 / 250 / 750 / 1312 V/cm (E_amp = 430 V / 150 um). A Micromegas mesh is fully transparent on the plateau at small '
      'ratio and loses electrons only above ~0.02-0.03: lowering the drift field can only RAISE the transparency, so it has the wrong '
      'sign for the low-field loss; and a transparency loss is cell-wide, while the far-from-pillar charge at 125-250 V/cm is 0.87-0.89 '
      '(Q0 >= 1.0-1.1). It is seen where expected: the high-field drop (0.96-0.82 at 1000-1312 V/cm, far/near both down).')
    P('   neighbour pads: the centre-pad amplitude ratio equals the pad-sum ratio within 1-2 % at every point (points.csv Ac_r vs A_r): '
      'no charge goes to the neighbours at low field. Recombination of the primary ionisation in Ar at < 1 kV/cm: negligible for '
      'minimum-ionising tracks. Loss at the drift window (electrons made near the cathode): would be depth-dependent, see kappa '
      '(section 3): at most the small kappa ~ 0.3, the same at 62, 125 and 188 V/cm.')

    # ---- figure ------------------------------------------------------------------------------------------
    fig, ax = plt.subplots(2, 3, figsize=(16, 9.5))
    a = ax[0, 0]
    d = dn[dn.index > 0]
    a.errorbar(d.index / 0.4, d.Q_r, d.Q_r_e, fmt='o-', color=C['blue'], ms=4, lw=1.5, label='charge (integral)')
    a.errorbar(d.index / 0.4, d.A_r, d.A_r_e, fmt='s-', color=C['orange'], ms=4, lw=1.5, label='amplitude (mean, all tracks)')
    if h44 is not None:
        hh = h44[(h44.index > 0)]
        a.plot(hh.index / 0.4, hh.values, '^:', color=C['grey'], ms=4, lw=1, label='hit-level median (stage 44)')
    a.plot(cd.E, cd['live_0.25'] / live750[0.25], 'd--', color=C['aqua'], ms=4, lw=1.5, label='pillar capture model (live fraction)')
    a.set_xscale('log'); a.set_xlabel('drift field dV / 4 mm [V/cm]'); a.set_ylabel('relative to 750 V/cm'); a.set_ylim(0, 1.15)
    a.legend(fontsize=8, frameon=False); a.set_title('nominal zone, pad-centred tracks', fontsize=10)
    a = ax[0, 1]
    for kind, col in (('alignment', C['green']), ('mesh_scan', C['grey']), ('drift_scan', C['blue'])):
        q = SL[SL.kind == kind]
        a.errorbar(q.wall_h, q.Q_r, q.Q_r_e, fmt='o', color=col, ms=2.5, lw=0.6, label=kind.replace('_', ' '))
    for r in SO[SO.kind == 'drift_scan'].itertuples():
        if r.dV <= 150:
            a.text(r.wall_h, min(r.Q_r + 0.12, 1.2), f'{r.dV}', fontsize=7, ha='center', color=C['ink'])
    a.axvline(t_ramp, color=C['magenta'], lw=1); a.text(t_ramp + 0.1, 1.22, 'mesh 340 -> 430 V', fontsize=7, color=C['ink'])
    a.set_xlabel('time on 24 Nov [h]'); a.set_ylabel('charge / 430-730 (5 min slices)'); a.set_ylim(0, 1.3)
    a.legend(fontsize=8, frameon=False, loc='lower right'); a.set_title('no trend inside sub-runs (labels: dV)', fontsize=10)
    a = ax[0, 2]
    cols = [C['blue'], C['orange'], C['aqua'], C['yellow'], C['magenta'], C['green']]
    for (z, g), col in zip(ZR.groupby('zone', sort=False), cols):
        a.errorbar(g.E_loc, g.Q_r, g.Q_r_e, fmt='o-', color=col, ms=3.5, lw=1, label=f'gap {z} mm')
    xx = np.exp(np.linspace(kn[0], kn[-1], 100)); a.plot(xx, np.interp(np.log(xx), kn, fE.x), color=C['ink'], lw=1, label='common curve')
    a.set_xscale('log'); a.set_xlabel('local drift field dV / gap [V/cm]'); a.set_ylabel('charge / same class at 430/730')
    a.legend(fontsize=7, frameon=False, ncol=2); a.set_title('zones collapse in the local field', fontsize=10)
    a = ax[1, 0]
    PR = pd.DataFrame(pr_rows); xc = 0.5 * (DL_EDGES[1:] + DL_EDGES[:-1])
    for v, col in zip((25, 50, 100, 300), (C['magenta'], C['orange'], C['aqua'], C['blue'])):
        q = PR[(PR.kind == 'drift') & (PR.value == v)]
        a.errorbar(xc, q.Q, q.Q_e, fmt='o', color=col, ms=4, lw=1, label=f'{v / 0.4:.0f} V/cm')
        a.plot(xc, caps[0.25].pred(cd.loc[v, 'r50_0.25'], cd.loc[v, 'w_0.25'])[0], '-', color=col, lw=1.2)
    q = PR[(PR.kind == 'drift') & (PR.value == 50)]
    a.errorbar(xc + 0.03, q.Q_null, q.Q_null_e, fmt='x', color=C['grey'], ms=4, lw=0.8, label='125 V/cm, distance to cell centre')
    a.set_xlabel('measured distance to the nearest pillar [mm]'); a.set_ylabel('charge / far tracks at 750 V/cm')
    a.set_ylim(-0.05, 1.5); a.legend(fontsize=8, frameon=False); a.set_title('missing charge sits at the pillars (lines: capture fit)', fontsize=10)
    a = ax[1, 1]
    a.plot(cd.E, cd['r50_0.25'], 'o-', color=C['blue'], ms=4, lw=1.5, label='half-capture radius, pointing 0.25 mm')
    a.plot(cd.E, cd['r50_0.4'], 's--', color=C['orange'], ms=4, lw=1.2, label='pointing 0.40 mm')
    a.axhline(0.4, color=C['grey'], lw=0.8, ls=':'); a.text(800, 0.33, 'drawn pillar radius', fontsize=7, color=C['ink'])
    a.set_xscale('log'); a.set_xlabel('drift field [V/cm]'); a.set_ylabel('r50 [mm]'); a.legend(fontsize=8, frameon=False)
    a.set_title('capture radius vs drift field', fontsize=10)
    a = ax[1, 2]
    for dV, col in zip((25, 50, 75), (C['magenta'], C['orange'], C['aqua'])):
        sel = nom & (TR.kind == 'drift_scan') & (TR.dV == dV)
        a.plot(TG, mp(sel), color=col, lw=1.5, label=f'{dV / 0.4:.0f} V/cm')
    a.plot(TG, ref_m, color=C['blue'], lw=1.5, label='750 V/cm')
    a.set_xlabel('time [ns]'); a.set_ylabel('mean pad-sum pulse, all tracks [ADC]'); a.legend(fontsize=8, frameon=False)
    a.set_title('mean pulses vs drift field (box fit in summary.txt, section 3)', fontsize=10)
    for a in ax.ravel():
        a.grid(alpha=0.25, color='#e6e6e6')
    fig.tight_layout(); fig.savefig(f'{out}/lowfield_amplitude.png', dpi=130); plt.close(fig)

    with open(f'{out}/summary.txt', 'w') as f:
        f.write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
