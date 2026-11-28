#!/usr/bin/env python3
"""58_deform_det5_gap.py -- det5 (P2_5, CERN bulk): thicker drift gap or different gas?

RESULT (28 Nov 2026). The det5 drift scan of 8-9 Sep 2026 (mesh 420 V, dV 0-400 V, 30 min per point, hits only)
cannot be described by dry Ar/iC4H10 95/5 with any gap (chi2 1747 / 5 dof), nor by det2's gas (0.6 % water) with
any gap 3-10 mm (chi2 >= 165 / 5). It needs much more water than det2: the scan alone gives a valley from 2.8 % at
4 mm to 1.0 % at 8.5 mm, and with the response scale free it prefers the thin/wet end, but only with a response
factor s = 1.9-2.1 that the pulse MC excludes (det2: 0.8-1.0); with s = 1 it gives 1.55 % water and 6.75 mm. The
operating-point drift time breaks the tie: three estimates agree on T(420/820) = 165-180 ns (pad-pair plateau
80-86 ns -> T >= 166 ns without any model; median peak time minus zero-field time 90 ns / c(0.52) = 173 ns;
time spread 28.9 ns vs det2's 21.0 ns at 118 ns -> 160-175 ns). Along the water valley T(400 V) is 98 ns at
4 mm, 150 at 6.0, 160 at 6.5, 175 at 7.0 mm. Joint (iC4H10 5 %): drift gap 6.5-6.75 mm (5.75-7.75), water 1.5 %
(1.2-1.85 %). The 1.5x drift time of det5 is GAP (about 1.6x the 4 mm design), with a wetter gas on top (the wet gas
makes the low-field curve steep; at the operating point it makes the drift faster, not slower). The gas was not
stationary: at dV = 250 V the median peak time was 565 ns in the afternoon and 542 ns at 23:32, while the 24 h
long run (9-9 from 10:33, dV 400 V) is flat to +-1 ns. No drawing or document gives det5 another frame: all say
4 mm (frame V2.0, ledge at z = 4.0 mm); a 3 mm frame variant exists; CERN only did the bulk.

FOLLOW-UP (28 Nov 2026 evening): quencher-poor gas and contamination. New Magboltz tables (lxplus, LCG_109, same
water_scan.cpp settings) for Ar/iC4H10 with 0.5, 1, 2, 3, 4 % iC4H10, each dry and with 0.5/1/1.5/2/3 % water
(0.5 %: 0 and 1 % only), plus 95/5 + 1 or 3 % CO2 and 95/5 + 2 % N2 (air 0.5-5 % existed). Less isobutane does make
the HIGH-field drift slower (dry 1 % iso: T(4 mm, 1000 V/cm) = 304 ns, 2 %: 216, 3 %: 177 ns, 5 %: 138 ns), but it
moves the velocity maximum DOWN (60-150 V/cm), so at 4 mm the drift time grows with dV over 150-400 V while det5's
falls by 3.4x: dry low-iso gas at 4 mm has scan chi2 1680-2110. Restoring the steep shape needs ~3 % water, and
water makes the high-field drift fast again: at 4.0 mm the best scan fit (iso 3.5 %, water 3 %, chi2 7.7) needs a
response factor s = 1.75 (pulse MC: 1; with s = 1 chi2 >= 331) and predicts T(400 V) = 102 ns against the measured
165-180 ns; among 4 mm gases with scan chi2 < 30 the largest T(400 V) is 111 ns. Scan + T_op at 4.0 mm: chi2 41
(s free) / 369 (s = 1) vs global minima 12 / 15. CO2, N2 and air admixtures to 95/5 fail outright (scan chi2
>= 250 at any gap 3-10 mm, >= 1650 at 4 mm). So no quencher-poor or contaminated Ar/iC4H10 (with or without water)
reproduces det5 with a 4 mm gap: the curve shape and the 170 ns cannot be had together.
With iso free (0.5-5 %), det5 alone does not fix the isobutane: scan + T_op gives iso 1-4 % (best 2 %), water
2.2 % (1.5-2.8), gap 5.75 mm (5.0-6.75) with s free; iso 1-3 %, water 2.0 % (1.7-2.3), gap 6.25 mm (6.0-6.75) with
s = 1; iso 5 % is worse by delta chi2 7 (s free) / 13 (s = 1), inside the model systematics of a non-stationary gas
(chi2 12-19 for 5 dof). det2's scan does fix it: with the same families det2 gives iso 5 % (68 %: 4.5-5.0 chamber,
4.0-5.0 reg24_good; delta chi2 +16 at 3 %, +36 at 2 %), water 0.60 % (0.50-0.75) and gap 4.4 mm (4.1-4.9): the
det2 result is unchanged. Final det5 answer: drift gap 6.0-6.75 mm (all gas hypotheses 5.0-7.75; 4.0 mm excluded),
water 1.5 % at the nominal 5 % iso (1.5-2.8 % if the iso were lower), drift time 170 ns (160-185) at 420/820 V.
Gain cross-check (Magboltz alpha - eta at 26-30 kV/cm, no Penning): 1-3 % iso gives 1.1-1.3x MORE gain than 95/5,
1.5 % water 0.84x; a quencher-poor gas would not explain det5's low gain either (weak: different bulk).
Caveats: ln v is interpolated linearly in iso between nodes (iso 2 % predicted from 1 and 3 % is off by up to
-11 % at low field), so intermediate-iso numbers are approximate (node-only results are printed too); the response
M(T) is computed with the 95/5 longitudinal diffusion; T_op is gas-independent except through the pad-pair
dilution, which grows with the larger transverse diffusion of a quencher-poor gas (it would raise T_op, not lower it).
A direct frame / gap measurement on det5 remains the cleanest check.

Assumptions: channel table of det5_initial1 (c8-top 'linear', dead connectors 9-10), spark + burst veto,
leading pad per event, clean pulses (not saturated / truncated), A >= 150 ADC (100 / 300 checked), zero-field
reference = drift_scan_det5_420_420 (A >= 0, 250 pulses, 418.1 +- 1.4 ns); drift points dV >= 150 V in the fit
(dV = 100 V has 34 % right-truncated pulses, dV = 50 V 590 events); response M(T) from gas_studies pulse_response
with det5's stage-47 mean pulse (T_ref 137.5 ns), amplitude scale = median at dV 400 V, d = 4 mm cluster count;
model y = s M(T) + dt0, dt0 prior 5 ns, 2 ns per-point syst. (as joint_gap_water.py); Magboltz family
gas_studies/water_scan/results/magboltz (0-3 % water). Follow-up: tables in <out>/magboltz_lowiso (gaslist_lowiso.txt,
logs/; amp/ = 26-30 kV/cm alpha), det5 T_op = 172 +- 12 ns at dV 400 V, det2 inputs and T(300 V) = 120 +- 6 ns as
gas_studies/water_scan/joint_gap_water.py (det2 gap grid 2.5-6.5 mm), 68 % regions at delta chi2 3.5 (3 parameters).
No pillar lattice, alignment or guard enters.
Out: <det5 scan>/drift_scan/58_deform_det5_gap/ (leading_pad_hits.csv.gz, subruns_hv.csv, region_stats.csv,
response_cut*.csv, grid_h2o_gap.csv, det5_gap_water.png, grid_lowiso_det5.csv, grid_lowiso_det2.csv,
det5_lowiso.png, magboltz_lowiso/, summary.txt)
Usage: python3 58_deform_det5_gap.py [--rebuild] [--no-lowiso]
"""
import argparse
import glob
import importlib
import os
import re
import sys
import warnings

import numpy as np
import pandas as pd
import uproot

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'gas_studies', 'water_scan'))
import p2_qa_config as qa        # noqa: E402
import p2_io as p2io             # noqa: E402
import p2_mapping as pmap        # noqa: E402
import p2_sparks as ps           # noqa: E402
import p2_study_cache as sc      # noqa: E402

warnings.filterwarnings('ignore', category=RuntimeWarning)
s44 = importlib.import_module('44_deform_scan_regions')

KEY_ALI, KEY_SCAN, KEY_LONG = 'det5_initial1', 'det5_driftscan1', 'det5_long1'
BR = s44.BR


def out_dir():
    return qa.get_config(KEY_SCAN).out_dir('58_deform_det5_gap')


def det5_regions():
    return pd.read_csv(qa.get_config(KEY_LONG).out_dir('43_deformation') + '/regions.csv')


def subruns():
    cfg = qa.get_config(KEY_ALI)
    out = []
    for d in sorted(glob.glob(os.path.join(cfg.run_dir, '*_det5_*'))):
        nm = os.path.basename(d)
        m = re.match(r'(initial_run|drift_scan|mesh_scan)_det5_(\d+)_(\d+)$', nm)
        if not m or not glob.glob(os.path.join(d, 'combined_hits_root', '*.root')):
            continue
        out.append((nm, m.group(1).split('_')[0], int(m.group(2)), int(m.group(3)), d))
    cl = qa.get_config(KEY_LONG)
    out.append(('long_run_det5_420_820', 'long', 420, 820, cl.sub_run_dir))
    return out


def build(out):
    cfg = qa.get_config(KEY_ALI)
    ct = sc.channel_table(cfg)
    reg = det5_regions()
    lead_all, runs = [], []
    for nm, kind, ms, dr, d in subruns():
        hd = os.path.join(d, 'combined_hits_root')
        drop = set(p2io.drop_pads_for(cfg, ct, hits_dir=hd))
        sv = ps.SparkVeto.from_csv(os.path.join(d, 'hv_monitor.csv'), cfg)
        bad = sv.vetoed_ids_from_hits(hd, ct.attrs['feus'], min_amp=cfg.MIN_AMP)
        parts = []
        for df in p2io.iter_hits(hd, BR, ct.attrs['feus'], progress=False, min_amp=cfg.MIN_AMP):
            h = pmap.attach_pads_to_hits(df, ct)
            h = h[h['mapped'] & h['pad_cx'].notna()]
            h = h[~h.channel_id.isin(drop) & ~h.eventId.isin(bad)]
            parts.append(h)
        h = pd.concat(parts, ignore_index=True)
        ts = h.trigger_timestamp_ns.to_numpy(np.int64) / 1e9
        nf = h.groupby('eventId').channel_id.nunique().rename('nfired')
        lead = h.sort_values('amplitude', ascending=False).drop_duplicates('eventId')
        lead = lead.merge(nf, left_on='eventId', right_index=True)
        lead = lead.merge(reg[['channel_id', 'reg8', 'reg24', 'reg48']], on='channel_id', how='left')
        nmiss = int(lead.reg24.isna().sum())
        lead = lead[lead.reg24.notna()]
        m3 = sorted(glob.glob(os.path.join(d, 'm3_tracking_root', '*.root')))
        ntrig = sum(uproot.open(f)['T'].num_entries for f in m3) if m3 else np.nan
        hv = s44.hv_info(d, sv, float(ts.min()), float(ts.max()))
        dV = hv['vdrift'] - hv['vmesh']
        st = re.search(r'datrun_(\d{6})_(\d\d)H(\d\d)', os.listdir(hd)[0])
        runs.append(dict(subrun=nm, kind=kind, mesh_set=ms, drift_set=dr, start=f'{st.group(1)} {st.group(2)}:{st.group(3)}',
                         **hv, dV=dV, ntrig=ntrig, n_lead=len(lead), n_vetoed=len(bad), n_dropped_pads=len(drop),
                         n_lead_noregion=nmiss))
        lead_all.append(pd.DataFrame(dict(
            subrun=nm, kind=kind, eventId=lead.eventId.to_numpy(), channel_id=lead.channel_id.astype(int).to_numpy(),
            reg8=lead.reg8.astype(int).to_numpy(), reg24=lead.reg24.astype(int).to_numpy(),
            pad_cx=lead.pad_cx.to_numpy(), pad_cy=lead.pad_cy.to_numpy(), amplitude=lead.amplitude.to_numpy(),
            time=lead.time.to_numpy(), tom=lead.time_of_max.to_numpy(), tot=lead.time_over_threshold.to_numpy(),
            integral=lead.integral.to_numpy(), saturated=lead.saturated.to_numpy(bool),
            trunc_left=lead.trunc_left.to_numpy(bool), trunc_right=lead.trunc_right.to_numpy(bool),
            nfired=lead.nfired.to_numpy())))
        print(f'{nm:26s} {runs[-1]["start"]} dV {dV:7.2f} trig {ntrig} lead {len(lead)} vetoed {len(bad)} '
              f'sparks {hv["n_sparks"]} live {hv["live"]:.3f} dropped {len(drop)} noregion {nmiss}', flush=True)
    L = pd.concat(lead_all, ignore_index=True); R = pd.DataFrame(runs)
    L.to_csv(os.path.join(out, 'leading_pad_hits.csv.gz'), index=False)
    R.to_csv(os.path.join(out, 'subruns_hv.csv'), index=False)
    return L, R


def load(rebuild=False):
    out = out_dir()
    fL, fR = os.path.join(out, 'leading_pad_hits.csv.gz'), os.path.join(out, 'subruns_hv.csv')
    if rebuild or not (os.path.isfile(fL) and os.path.isfile(fR)):
        return build(out)
    return pd.read_csv(fL), pd.read_csv(fR)


# ----------------------------------------------------------------------------- statistics per sub-run / region
CUTS = (100, 150, 300)


def region_table(L, R):
    s44.CUTS = CUTS
    rows = []
    for r in R.itertuples():
        g0 = L[L.subrun == r.subrun]
        for scheme in ('all', 'reg8', 'reg24'):
            groups = [(-1, g0)] if scheme == 'all' else list(g0.groupby(scheme))
            for rid, g in groups:
                o = dict(subrun=r.subrun, kind=r.kind, vmesh=r.vmesh, vdrift=r.vdrift, dV=r.dV, start=r.start,
                         scheme=scheme, region=int(rid))
                o.update(s44.cell_stats(g, r.ntrig, r.live))
                rows.append(o)
    return pd.DataFrame(rows)


def load_stats(L, R, rebuild=False):
    f = os.path.join(out_dir(), 'region_stats.csv')
    if rebuild or not os.path.isfile(f):
        T = region_table(L, R); T.to_csv(f, index=False)
    return pd.read_csv(f)


# ----------------------------------------------------------------------------- pulse response (det5 SER)
MEAN_PULSE5 = qa.get_config(KEY_LONG).out_dir('47_deform_pulse_maps') + '/mean_pulse_ref.csv'
T_REF5 = 137.515            # stage-47 argument for det5_long1 (box used to define the SER)


def response_table(cut, t0_abs, a_cal, d_mm=4.0, rebuild=False, n=20000):
    """M(T) = median(tom | A >= cut) - median(tom | T = 0) for det5's SER, via gas_studies pulse_response.PulseMC."""
    f = os.path.join(out_dir(), f'response_cut{cut:g}_d{d_mm:g}.csv')
    if os.path.isfile(f) and not rebuild:
        return f
    import pulse_response as pr
    pr.single_electron_response.__defaults__ = (MEAN_PULSE5, T_REF5, 'param')
    pr.T0_ABS = t0_abs
    mc = pr.PulseMC(n_events=n, amp_cut=float(cut), A_cal=a_cal, T_cal=175.0)
    Ts = np.concatenate([np.arange(0, 300, 20), np.arange(300, 1000, 50), np.arange(1000, 2001, 100)])
    tab = mc.table(Ts, (0.0, 1.0), d_mm=d_mm)      # two attachment values only so the 2-D interpolator works
    np.savetxt(f, tab, delimiter=',', header='T_ns,att,M_ns,S68_ns,amp_med,ioa_med,frac_sel,frac_trunc',
               comments='', fmt='%.4f')
    return f


# ----------------------------------------------------------------------------- data sets for the gas fits
def scan_data(T, L, cut, t0_amin=0):
    """chamber drift-scan curve y = median tom (clean leading pads, A >= cut) - zero-field median (A >= t0_amin)."""
    z = L[(L.subrun == 'drift_scan_det5_420_420') & ~L.saturated & ~L.trunc_left & ~L.trunc_right]
    z = z[z.amplitude >= t0_amin].tom.to_numpy()
    zb = s44.boot_q(z)
    ch = T[(T.kind == 'drift') & (T.scheme == 'all') & (T.dV > 10)].sort_values('dV')
    d = pd.DataFrame(dict(dV=ch.dV.values, y=ch[f'tom_med_{cut}'].values - zb['med'], ye=ch[f'tom_med_e_{cut}'].values,
                          s68=ch[f'tom_s68_{cut}'].values, n=ch[f'n_{cut}'].values, amp=ch.amp_med.values,
                          ampe=ch.amp_med_e.values))
    d.attrs.update(t0=zb['med'], t0e=zb['med_e'], n0=zb['n'])
    return d


# ----------------------------------------------------------------------------- follow-up: quencher-poor gas / contamination
# Magboltz tables (water_scan.cpp of gas_studies/water_scan, Garfield++ LCG_109 on lxplus, Magboltz 11.19, 293.15 K,
# 760 Torr, 1e7 collisions, the same 25 fields 20-1500 V/cm); contaminants replace argon. Copied to <out>/magboltz_lowiso.
LOWISO = {0.5: [(0.0, 'iso0p5_dry'), (1.0, 'iso0p5_h2o1p0')]}
for _x in (1, 2, 3, 4):
    LOWISO[float(_x)] = [(0.0, f'iso{_x}_dry'), (0.5, f'iso{_x}_h2o0p5'), (1.0, f'iso{_x}_h2o1p0'),
                         (1.5, f'iso{_x}_h2o1p5'), (2.0, f'iso{_x}_h2o2p0'), (3.0, f'iso{_x}_h2o3p0')]
CONTAM = (('co2_1p0', '95/5 + 1 % CO2'), ('co2_3p0', '95/5 + 3 % CO2'), ('n2_2p0', '95/5 + 2 % N2'),
          ('air_1p0', '95/5 + 1 % air'), ('air_2p0', '95/5 + 2 % air'), ('air_5p0', '95/5 + 5 % air'))
T_OP5, E_OP5 = 172.0, 12.0          # det5 operating-point drift time (dV 400 V), see the base section
T_OP2, E_OP2 = 120.0, 6.0           # det2 (dV 300 V), as gas_studies/water_scan/joint_gap_water.py


def lowiso_dir():
    return os.path.join(out_dir(), 'magboltz_lowiso')


def _read_tab(k, gas5):
    p = os.path.join(lowiso_dir(), k + '.csv')
    if os.path.isfile(p):
        d = pd.read_csv(p)
        return d.sort_values('E_Vcm').reset_index(drop=True) if len(d) >= 25 else None
    return gas5.get(k)


class Gas2D:
    """v_d(E) in (iC4H10 fraction x, water fraction f): water mix within an iso node (analyze_water.GasModel.mix),
    then linear in x of ln v, eta and D_L between the two bracketing iso nodes."""

    def __init__(self, gas5, skip=()):
        import analyze_water as aw
        self.aw = aw
        self.tabs = {}
        for x, lst in LOWISO.items():
            t = [(f, _read_tab(k, gas5)) for f, k in lst]
            t = [q for q in t if q[1] is not None]
            if len(t) >= 2 and x not in skip:
                self.tabs[x] = t
        self.tabs[5.0] = sorted([(f, gas5[k]) for k, f in aw.FAMILIES['h2o'] if k in gas5], key=lambda q: q[0])
        self.X = np.array(sorted(self.tabs))

    def fmax(self, x):
        k = np.flatnonzero(np.isclose(self.X, x))
        if k.size:                                   # on a node: that node's water range
            return self.tabs[self.X[k[0]]][-1][0]
        i = self._i(x)
        return min(self.tabs[self.X[i]][-1][0], self.tabs[self.X[i + 1]][-1][0])

    def _i(self, x):
        return int(np.clip(np.searchsorted(self.X, x) - 1, 0, len(self.X) - 2))

    def __call__(self, x, f):
        GM = self.aw.GasModel
        k = np.flatnonzero(np.isclose(self.X, x))
        if k.size:
            return GM.mix(self.tabs[self.X[k[0]]], f)
        i = self._i(x); x0, x1 = self.X[i], self.X[i + 1]; w = (x - x0) / (x1 - x0)
        a, b = GM.mix(self.tabs[x0], f), GM.mix(self.tabs[x1], f)
        m = GM.__new__(GM); m.E = a.E
        for at in ('lv', 'eta', 'dl'):
            setattr(m, at, (1 - w) * getattr(a, at) + w * np.interp(a.E, b.E, getattr(b, at)))
        return m


X_GRID = (0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0)


def grid_fit(G2, resp, data, dgrid, fstep, dvmin, Vop, s1=True):
    aw = G2.aw; rows = []
    for x in X_GRID:
        for f in np.arange(0, G2.fmax(x) + 1e-6, fstep):
            gm = G2(x, f)
            for dd in dgrid:
                r = aw.fit_one(gm, resp, data, s_free=True, sys_ns=2.0, d0=dd, dvmin=dvmin)
                o = dict(x=x, f=round(f, 3), d=round(dd, 3), chi2=r['chi2'], s=r['s'], dt0=r['dt0'],
                         Top=float((dd / 10) / gm.v(Vop / (dd / 10))))
                if s1:
                    o['chi2_s1'] = aw.fit_one(gm, resp, data, s_free=False, sys_ns=2.0, d0=dd, dvmin=dvmin)['chi2']
                rows.append(o)
    return pd.DataFrame(rows)


def _best(g, col, mask=None):
    q = g if mask is None else g[mask]
    return q.loc[q[col].idxmin()]


def lowiso_section(T, L, P, plt):
    """Can a quencher-poor gas (iC4H10 < 5 %, +- water) or an air / CO2 / N2 admixture keep det5 at 4 mm?
    And would the same freedom have changed det2's 0.6 % water / 4.4 mm?"""
    import analyze_water as aw
    out = out_dir()
    gas5 = aw.load_gases()
    G2 = Gas2D(gas5)
    P('\n=== follow-up: quencher-poor gas (Ar/iC4H10 with 0.5-5 % iC4H10, 0-3 % water) and contamination ===')
    P('Magboltz 11.19 (Garfield++ LCG_109, lxplus), 293.15 K, 760 Torr, 1e7 coll., 25 fields 20-1500 V/cm; '
      f'iso nodes {", ".join(f"{x:g}" for x in G2.X)} %; between nodes ln v linear in iso.')
    for x in G2.X:
        P(f'   iso {x:4.1f} %: water nodes ' + ', '.join(f'{f:g}' for f, _ in G2.tabs[x]))
    # velocity table at a few fields
    P('   v_d [um/ns] at 100 / 250 / 400 / 600 / 1000 V/cm, field of the maximum:')
    for x in G2.X:
        for f in (0.0, 1.0):
            if f > G2.tabs[x][-1][0]:
                continue
            gm = aw.GasModel.mix(G2.tabs[x], f); v = np.exp(gm.lv) * 1e4
            P(f'     iso {x:3.1f} % water {f:3.1f} %: ' + ' '.join(f'{gm.v(e) * 1e4:5.1f}' for e in (100, 250, 400, 600, 1000))
              + f'   vmax {v.max():5.1f} at {gm.E[v.argmax()]:.0f} V/cm;  T(4 mm, 1000 V/cm) {0.4 / gm.v(1000) :.0f} ns')
    # interpolation check: drop the 2 % node, predict it from 1 and 3 %
    if 2.0 in G2.tabs and 1.0 in G2.tabs and 3.0 in G2.tabs:
        Gs = Gas2D(gas5, skip=(2.0,))
        dev = []
        for f, tab in G2.tabs[2.0]:
            gt, gi = aw.GasModel(tab), Gs(2.0, f)
            for e in (150, 250, 400, 600, 1000):
                dev.append(gi.v(e) / gt.v(e) - 1)
        P(f'   interpolation check (iso 2 % predicted from 1 and 3 %): v_d off by {np.min(dev) * 100:+.1f} to '
          f'{np.max(dev) * 100:+.1f} % (150-1000 V/cm, all water nodes); the grid uses 1 % steps above 1 %.')
    # ---------------- det5
    rows = {}
    for cut in (150, 300, 100):
        d = scan_data(T, L, cut)
        resp = aw.Response(response_table(cut, d.attrs['t0'], float(d.amp.iloc[-1])))
        g = grid_fit(G2, resp, d, np.arange(3, 10.01, 0.25), 0.1, 140, 400.0, s1=True)
        g['cut'] = cut
        g['chi2_T'] = ((g.Top - T_OP5) / E_OP5) ** 2
        g['J'] = g.chi2 + g.chi2_T; g['J_s1'] = g.chi2_s1 + g.chi2_T
        rows[cut] = g
        if cut != 150:
            continue
        P(f'\ndet5, cut A >= {cut} ADC, dV >= 150 V, T(400 V) = {T_OP5:g} +- {E_OP5:g} ns; grid iso x water x gap '
          f'({len(g)} points), s free and s = 1')
        for col, lab in (('chi2', 'scan alone, s free'), ('chi2_s1', 'scan alone, s = 1'), ('J', 'scan + T_op, s free'),
                         ('J_s1', 'scan + T_op, s = 1')):
            b = _best(g, col); ok = g[g[col] < g[col].min() + 3.5]      # 3 parameters of interest: 68 % at 3.5
            P(f'   {lab:22s}: iso {b.x:.2f} % ({ok.x.min():.2f}-{ok.x.max():.2f}), water {b.f:.1f} % ({ok.f.min():.1f}-'
              f'{ok.f.max():.1f}), gap {b.d:.2f} mm ({ok.d.min():.2f}-{ok.d.max():.2f}), scan chi2 {b.chi2 if col in ("chi2", "J") else b.chi2_s1:.1f}, '
              f's {b.s:.2f}, T(400 V) {b.Top:.0f} ns')
        P('   at a 4.0 mm gap (best over iso and water):')
        g4 = g[np.isclose(g.d, 4.0)]
        for col, lab in (('chi2', 'scan alone, s free'), ('J', 'scan + T_op, s free'), ('J_s1', 'scan + T_op, s = 1')):
            b = _best(g4, col)
            P(f'     {lab:22s}: iso {b.x:.2f} %, water {b.f:.1f} %, scan chi2 {b.chi2:.1f} (s = 1: {b.chi2_s1:.1f}), s {b.s:.2f}, '
              f'T(400 V) {b.Top:.0f} ns, total {b[col]:.1f}  [global min {g[col].min():.1f}]')
        P(f'     largest T(400 V) at 4.0 mm anywhere on the grid: {g4.Top.max():.0f} ns '
          f'(iso {g4.loc[g4.Top.idxmax()].x:.2f} %, water {g4.loc[g4.Top.idxmax()].f:.1f} %); '
          f'with scan chi2 < 30 (s free): {g4[g4.chi2 < 30].Top.max():.0f} ns')
        P('     4.0 mm, per iso: best scan chi2 (s free) -> its water, s, T(400 V);  T(400 V) of the dry gas')
        for x in X_GRID:
            q = g4[g4.x == x]; b = _best(q, 'chi2'); q0 = q[q.f == 0].iloc[0]
            P(f'       iso {x:4.2f} %: chi2 {b.chi2:7.1f}, water {b.f:.1f} %, s {b.s:.2f}, T {b.Top:4.0f} ns | dry T {q0.Top:4.0f} ns '
              f'(chi2 {q0.chi2:.0f})')
        P('   profile in iso (best over water and gap 3-10 mm): scan + T_op  s free | s = 1')
        for x in X_GRID:
            q = g[g.x == x]; b = _best(q, 'J'); b1 = _best(q, 'J_s1')
            P(f'       iso {x:4.2f} %: J {b.J:6.1f} (water {b.f:.1f} %, gap {b.d:.2f} mm, s {b.s:.2f}, T {b.Top:.0f}) | '
              f'J {b1.J_s1:6.1f} (water {b1.f:.1f} %, gap {b1.d:.2f} mm, T {b1.Top:.0f})')
        nodes = g.x.isin(G2.X)
        for col, lab in (('J', 's free'), ('J_s1', 's = 1')):
            ok = g[nodes & (g[col] < g.loc[nodes, col].min() + 3.5)]; b = _best(g, col, nodes)
            P(f'   iso on simulated nodes only, scan + T_op, {lab}: iso {b.x:g} % ({ok.x.min():g}-{ok.x.max():g}), water {b.f:.1f} % '
              f'({ok.f.min():.1f}-{ok.f.max():.1f}), gap {b.d:.2f} mm ({ok.d.min():.2f}-{ok.d.max():.2f}), J {b[col]:.1f}')
    G = pd.concat(rows.values()); G.to_csv(os.path.join(out, 'grid_lowiso_det5.csv'), index=False)
    for cut in (100, 300):
        g = rows[cut]
        b = _best(g, 'J'); b4 = _best(g[np.isclose(g.d, 4.0)], 'J'); b1 = _best(g, 'J_s1')
        P(f'   cut {cut}: scan + T_op, s free: iso {b.x:.2f} %, water {b.f:.1f} %, gap {b.d:.2f} mm (J {b.J:.1f}); s = 1: iso '
          f'{b1.x:.2f} %, water {b1.f:.1f} %, gap {b1.d:.2f} mm (J {b1.J_s1:.1f}); best at 4.0 mm J {b4.J:.1f} '
          f'(iso {b4.x:.2f}, water {b4.f:.1f}, T {b4.Top:.0f} ns)')
    # contamination cases (single tables, 5 % iC4H10)
    d = scan_data(T, L, 150)
    resp = aw.Response(response_table(150, d.attrs['t0'], float(d.amp.iloc[-1])))
    P('   contamination (iC4H10 5 %, dry), cut 150: best gap (s free) | at 4.0 mm: scan chi2, T(400 V)')
    for k, lab in CONTAM:
        tab = _read_tab(k, gas5)
        if tab is None:
            P(f'     {lab}: table missing'); continue
        gm = aw.GasModel(tab); best = None
        for dd in np.arange(3, 10.01, 0.25):
            r = aw.fit_one(gm, resp, d, s_free=True, sys_ns=2.0, d0=dd, dvmin=140)
            Tp = (dd / 10) / gm.v(400 / (dd / 10)); J = r['chi2'] + ((Tp - T_OP5) / E_OP5) ** 2
            if best is None or J < best[0]:
                best = (J, dd, r['chi2'], r['s'], Tp)
            if np.isclose(dd, 4.0):
                at4 = (r['chi2'], r['s'], Tp)
        P(f'     {lab:16s}: scan + T_op best gap {best[1]:.2f} mm (scan chi2 {best[2]:.0f}, s {best[3]:.2f}, T {best[4]:.0f} ns) | '
          f'4.0 mm: chi2 {at4[0]:.0f}, s {at4[1]:.2f}, T {at4[2]:.0f} ns; v_d(1000 V/cm) {gm.v(1000) * 1e4:.1f} um/ns')
    # ---------------- det2 (joint_gap_water.py inputs)
    resp2 = aw.Response(); data2 = aw.load_data()
    D2 = {}
    P(f'\ndet2 drift scan 24 Nov (joint_gap_water.py inputs: A >= 300, dV >= 20 V, s free, dt0 prior 5 ns, 2 ns syst., '
      f'T(300 V) = {T_OP2:g} +- {E_OP2:g} ns), iso now free:')
    for name in ('chamber', 'reg24_good'):
        g = grid_fit(G2, resp2, data2[name], np.arange(2.5, 6.51, 0.1), 0.05, 20.0, 300.0, s1=False)
        g['data'] = name; g['J'] = g.chi2 + ((g.Top - T_OP2) / E_OP2) ** 2
        D2[name] = g
        b = _best(g, 'J'); ok = g[g.J < g.J.min() + 3.5]; b5 = _best(g, 'J', g.x == 5.0)
        P(f'   {name}: best iso {b.x:.2f} % (68 %: {ok.x.min():.2f}-{ok.x.max():.2f}), water {b.f:.2f} % ({ok.f.min():.2f}-{ok.f.max():.2f}), '
          f'gap {b.d:.1f} mm ({ok.d.min():.1f}-{ok.d.max():.1f}), J {b.J:.1f} (scan {b.chi2:.1f}, s {b.s:.2f}, T {b.Top:.0f} ns)')
        P(f'      iso fixed 5 %: water {b5.f:.2f} %, gap {b5.d:.1f} mm, J {b5.J:.1f}  (the published det2 result)')
        P('      profile in iso: ' + ', '.join(f'{x:g} %: {_best(g[g.x == x], "J").J - b.J:+.0f} '
                                           f'({_best(g[g.x == x], "J").f:.2f} % water, {_best(g[g.x == x], "J").d:.1f} mm)'
                                           for x in X_GRID))
    pd.concat(D2.values()).to_csv(os.path.join(out, 'grid_lowiso_det2.csv'), index=False)
    # amplification-field Townsend coefficients (if the small batch exists)
    fa = sorted(glob.glob(os.path.join(lowiso_dir(), 'amp', '*.csv')))
    if fa:
        A = pd.concat([pd.read_csv(f).assign(gas=os.path.basename(f)[:-4]) for f in fa])
        A['aeff'] = A.alpha_cm - A.eta_cm
        A = pd.concat([A[A.gas == 'dry_95_5'], A[A.gas != 'dry_95_5']])
        P('\nTownsend alpha - eta at amplification fields (no Penning transfer; 150 um uniform-field gain ratio to dry 95/5):')
        ref = A[A.gas == 'dry_95_5'].set_index('E_Vcm')
        for k, q in A.groupby('gas', sort=False):
            q = q.set_index('E_Vcm')
            P(f'   {k:12s}: ' + ', '.join(f'{e / 1000:.0f} kV/cm a-e {q.loc[e, "aeff"]:.0f}/cm, G/G(95/5) '
                                       f'{np.exp((q.loc[e, "aeff"] - ref.loc[e, "aeff"]) * 0.015):.2f}' for e in q.index))
    # ---------------- figure
    g = rows[150]; d = scan_data(T, L, 150)
    resp = aw.Response(response_table(150, d.attrs['t0'], float(d.amp.iloc[-1])))
    fig, ax = plt.subplots(1, 3, figsize=(18, 5))
    EE = np.geomspace(20, 1500, 200)
    for x, c in zip(G2.X, ('#9c9c9c', '#f47230', '#e0a125', '#2a9d6e', '#257de0', 'k')):
        ax[0].plot(EE, aw.GasModel.mix(G2.tabs[x], 0.0).v(EE) * 1e4, color=c, label=f'iso {x:g} % dry')
        if G2.tabs[x][-1][0] >= 1.5:
            ax[0].plot(EE, aw.GasModel.mix(G2.tabs[x], 1.5).v(EE) * 1e4, '--', color=c)
    ax[0].set(xscale='log', xlabel='E [V/cm]', ylabel='v_d [um/ns]', title='Ar/iC4H10, dry (solid) and 1.5 % water (dashed)')
    ax[0].legend(frameon=False, fontsize=8)
    ax[1].errorbar(d.dV, d.y, d.ye, fmt='o', color='k', label='det5 (A >= 150)')
    xx = np.linspace(120, 420, 100)
    g4 = g[np.isclose(g.d, 4.0)]
    for b, ls, lab in ((_best(g, 'J'), '-', 'best, scan + T_op'), (_best(g4, 'J'), '--', 'best at 4.0 mm, scan + T_op'),
                       (_best(g4, 'chi2'), ':', 'best at 4.0 mm, scan alone')):
        gm = G2(b.x, b.f)
        r = aw.fit_one(gm, resp, d, s_free=True, sys_ns=2.0, d0=b.d, dvmin=140)
        ym, _, _ = aw.model_y(gm, resp, xx, b.d, r['s'], r['dt0'])
        ax[1].plot(xx, ym, ls, color='#257de0', label=f'{lab}: iso {b.x:g} %, water {b.f:.1f} %, {b.d:.2f} mm, s {r["s"]:.2f}, '
                                                       f'T400 {b.Top:.0f} ns')
    ax[1].set(yscale='log', xlabel='dV [V]', ylabel='median peak time - zero-field time [ns]'); ax[1].legend(frameon=False, fontsize=7)
    for col, c, lab in (('J', '#257de0', 'det5 scan + T_op, s free'), ('J_s1', '#2a9d6e', 'det5 scan + T_op, s = 1')):
        pr = g.groupby('x')[col].min(); ax[2].plot(pr.index, pr - pr.min(), 'o-', color=c, label=lab)
        pr4 = g4.groupby('x')[col].min(); ax[2].plot(pr4.index, pr4 - pr.min(), 's--', color=c, label=lab + ', gap 4.0 mm')
    for name, c in (('chamber', 'k'), ('reg24_good', '#9c9c9c')):
        pr = D2[name].groupby('x').J.min(); ax[2].plot(pr.index, pr - pr.min(), 'd-', color=c, label=f'det2 {name}, scan + T_op')
    ax[2].set(yscale='symlog', xlabel='iC4H10 fraction [%]', ylabel='delta chi2 (profiled over water and gap)')
    ax[2].legend(frameon=False, fontsize=7)
    for q in ax:
        q.grid(color='#e6e6e6')
    fig.tight_layout(); fig.savefig(os.path.join(out, 'det5_lowiso.png'), dpi=110); plt.close(fig)



def main():
    import analyze_water as aw
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ap = argparse.ArgumentParser()
    ap.add_argument('--rebuild', action='store_true')
    ap.add_argument('--no-lowiso', action='store_true', help='skip the quencher-poor / contamination follow-up')
    a = ap.parse_args()
    L, R = load(a.rebuild)
    T = load_stats(L, R, a.rebuild)
    out = out_dir(); S = []
    P = lambda x='': (print(x, flush=True), S.append(x))
    gas = aw.load_gases()
    tabs = sorted([(f, gas[k]) for k, f in aw.FAMILIES['h2o'] if k in gas], key=lambda q: q[0])
    P('58_deform_det5_gap -- det5 (P2_5) drift scan 8-9 Sep 2026, mesh 420 V; see the docstring for all assumptions')
    ch = T[T.scheme == 'all'].sort_values('start')
    P('sub-runs (chamber, leading pads, A >= 150): start  dV  n  median tom  s68  median amplitude')
    for r in ch.itertuples():
        P(f'   {r.start} {r.subrun:26s} dV {r.dV:6.1f}  n {r.n_150:6.0f}  tom {r.tom_med_150:6.1f} +- {r.tom_med_e_150:4.1f}  '
          f's68 {r.tom_s68_150:6.1f}  amp {r.amp_med:5.0f}')
    G = {}
    for cut in CUTS:
        d = scan_data(T, L, cut)
        resp = aw.Response(response_table(cut, d.attrs['t0'], float(d.amp.iloc[-1])))
        rows = []
        for fr in np.arange(0, 3.001, 0.05):
            gm = aw.GasModel.mix(tabs, fr)
            for dd in np.arange(3, 10.01, 0.25):
                r = aw.fit_one(gm, resp, d, s_free=True, sys_ns=2.0, d0=dd, dvmin=140)
                r1 = aw.fit_one(gm, resp, d, s_free=False, sys_ns=2.0, d0=dd, dvmin=140)
                rows.append(dict(cut=cut, f=fr, d=dd, chi2=r['chi2'], s=r['s'], dt0=r['dt0'], chi2_s1=r1['chi2'],
                                 T400=float((dd / 10) / gm.v(400 / (dd / 10)))))
        G[cut] = pd.DataFrame(rows)
        g = G[cut]
        P(f'\ncut A >= {cut} ADC: y(dV) = ' + ', '.join(f'{x.dV:.0f} V: {x.y:.1f}+-{x.ye:.1f}' for x in d.itertuples()))
        for col, nm in (('chi2', 's free'), ('chi2_s1', 's = 1 (MC response)')):
            b = g.loc[g[col].idxmin()]; ok = g[g[col] < g[col].min() + 2.3]
            P(f'   scan alone, {nm:20s}: water {b.f:.2f} % ({ok.f.min():.2f}-{ok.f.max():.2f}), gap {b.d:.2f} mm '
              f'({ok.d.min():.2f}-{ok.d.max():.2f}), chi2 {b[col]:.1f}, s {b.s:.2f}, T(400 V) {b.T400:.0f} ns')
            for TOP, E in ((172.0, 12.0),):
                J = g[col] + ((g.T400 - TOP) / E) ** 2; b = g.loc[J.idxmin()]; ok = g[J < J.min() + 2.3]
                P(f'   + T(400 V) = {TOP:g} +- {E:g} ns     : water {b.f:.2f} % ({ok.f.min():.2f}-{ok.f.max():.2f}), gap {b.d:.2f} mm '
                  f'({ok.d.min():.2f}-{ok.d.max():.2f}), scan chi2 {b[col]:.1f}, s {b.s:.2f}')
        for fx, lab in ((0.0, 'dry'), (0.6, 'det2 gas 0.6 % water')):
            q = g[np.isclose(g.f, fx)]; b = q.loc[q.chi2.idxmin()]
            P(f'   {lab}, any gap 3-10 mm: best chi2 {b.chi2:.0f} at {b.d:.2f} mm')
        v = g.loc[g.groupby('d').chi2.idxmin()]
        P('   valley (s free): ' + ', '.join(f'{x.d:.2f} mm {x.f:.2f} % (chi2 {x.chi2:.0f}, s {x.s:.2f}, T400 {x.T400:.0f})'
                                         for x in v.itertuples() if x.d in (4.0, 5.0, 6.0, 6.5, 7.0, 8.0)))
    pd.concat(G.values()).to_csv(os.path.join(out, 'grid_h2o_gap.csv'), index=False)
    P('\noperating-point drift time (420/820 V): pad-pair plateau 80-86 ns (stage 48) -> T >= 166 ns model-free;')
    P('   y(400 V) = 90 ns / c 0.52 -> 173 ns; time spread s68 28.9 ns (stage 47) vs det2 21.0 ns at 118 ns -> 160-175 ns.')
    P('   adopted T_op = 172 +- 12 ns. Long run 24 h: median tom stable to +-1 ns (no gas change at dV 400 V).')
    P('gas drift on 8 Sep: dV 250 V median tom 565 ns (14:53-16:53 and 16:54 mesh-scan point) vs 542 ns (23:32 drift-scan point).')
    g = G[150]
    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    Z = g.pivot(index='d', columns='f', values='chi2'); z = Z.to_numpy() - Z.to_numpy().min()
    ax[0].contour(Z.columns, Z.index, z, levels=[2.3, 6.2], colors='#257de0')
    J = g.chi2 + ((g.T400 - 172) / 12) ** 2
    Zj = g.assign(J=J).pivot(index='d', columns='f', values='J'); zj = Zj.to_numpy() - Zj.to_numpy().min()
    ax[0].contour(Zj.columns, Zj.index, zj, levels=[2.3, 6.2], colors='k')
    Zt = g.pivot(index='d', columns='f', values='T400')
    cs = ax[0].contour(Zt.columns, Zt.index, Zt.to_numpy(), levels=[100, 137, 160, 172, 185, 220], colors='#f47230', linewidths=0.8)
    ax[0].clabel(cs, fmt='%d ns')
    ax[0].set(xlabel='water fraction [%]', ylabel='det5 drift gap [mm]', title='blue: scan alone, black: + T(400 V) = 172 +- 12 ns')
    d = scan_data(T, L, 150)
    ax[1].errorbar(d.dV, d.y, d.ye, fmt='o', color='k', label='det5 9-8 Sep (A >= 150)')
    resp = aw.Response(response_table(150, d.attrs['t0'], float(d.amp.iloc[-1])))
    xx = np.linspace(120, 420, 100)
    for fr, dd, ls in ((1.55, 6.75, '-'), (2.8, 4.0, '--'), (0.6, 4.0, ':')):
        r = aw.fit_one(aw.GasModel.mix(tabs, fr), resp, d, s_free=True, sys_ns=2.0, d0=dd, dvmin=140)
        ym, _, _ = aw.model_y(aw.GasModel.mix(tabs, fr), resp, xx, dd, r['s'], r['dt0'])
        ax[1].plot(xx, ym, ls, color='#5c5c5c', label=f'{fr:.2f} % water, {dd:.2f} mm (s {r["s"]:.2f})')
    ax[1].set(yscale='log', xlabel='dV [V]', ylabel='median peak time - zero-field time [ns]'); ax[1].legend(frameon=False, fontsize=8)
    for q in ax:
        q.grid(color='#e6e6e6')
    fig.tight_layout(); fig.savefig(os.path.join(out, 'det5_gap_water.png'), dpi=110); plt.close(fig)
    if not a.no_lowiso and os.path.isdir(lowiso_dir()):
        lowiso_section(T, L, P, plt)
    with open(os.path.join(out, 'summary.txt'), 'w') as fh:
        fh.write(__doc__ + '\n' + '\n'.join(S) + '\n')


if __name__ == '__main__':
    main()
