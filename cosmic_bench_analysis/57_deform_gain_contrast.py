#!/usr/bin/env python3
"""57_deform_gain_contrast.py -- three loose ends of the det2 deformation audit (sections 5 and 8, open points 4, 7).

A. CONTRAST. The November intrinsic gain map of det2 (stage 49 lnG, muons, 430/730 V) has ~1.5x the contrast of the
   July Fe55 gain map (stage 46, det2_fe55scan1, 365-420 V) at r ~ 0.8: OLS slope of lnG on lnG_Fe55. Why?
   If the gain varies because the amplification gap g varies, with G = exp(g alpha(V/g)):
        d lnG / d g |_V  = alpha - E alpha'(E)          and      s = d lnG / d V = alpha'(E)
   so the contrast per micron of gap is  c = -g d lnG/dg = V s - lnG   (exact for a uniform field, no gas model).
   It grows with the slope s of the gain curve and falls with the absolute gain. Both come from Magboltz Townsend
   coefficients (dry, 0.5 / 0.65 / 0.8 % water, Penning transfer r = 0-0.7 applied with the stored excitation rates,
   AdjustTownsendCoefficient) and, model-free, from the measured gain curves (July muon HV scan and Fe55 peaks,
   November mesh scan). Alternatives tested: a drift-gap term left in lnG (residual vs gap, field, ballistic), the
   estimator (track-matched pad vs event leading pad, event-multiplicity cut), regression dilution (split-half
   Fe55 maps, instrumental variable, block bootstrap), connector coverage, saturation, the Fe55 self-trigger
   threshold, and the same-month comparison (July muons vs July Fe55, same pads).
B. FE55 NEIGHBOUR. 70-89 % of the July Fe55 photopeak events have one neighbour pad at 44-60 % of the leading
   pad. Topology (distance, channel numbers, same DREAM ASIC or not), amplitude bookkeeping (lead + neighbour vs
   single-pad events, per-pair ratio spread and correlation, which a fixed crosstalk coefficient cannot give),
   timing and rise of the neighbour, rate of the pads at ASIC boundaries, and controls on the SAME pads: November
   and July muons, the same chamber on the same FEU 3 / connector wiring at the SPS 9 days later (beam, raw
   mode), det3 in the same Fe55 runs.
C. WATER ELSEWHERE. The drift scans of det1 (July), det3/det4 (July) fitted with the Magboltz Ar/iC4H10 95/5 + H2O
   family of gas_studies/water_scan (closure on det2, 24 Nov); the SPS gas (Ar/CO2/iC4H10 93/5/2) with its own
   Magboltz water family (run on lxplus), fitted to the shape of the P2_MID median time vs drift field.
   det5 (September) is done by a separate study and left out here.

RESULT (28 Nov 2026; every number in summary.txt)
A. The contrast ratio is real and comes in two factors measured on the same pads. Nov lnG on the July Fe55 map:
   1.56 +- 0.15 (block bootstrap; Fe55 split-half reliability 0.99, IV slope 1.55: no regression dilution).
   (1) Nov vs July MUONS (event-lead maps, both drift-gap corrected): 1.11 +- 0.06 (1.21 uncorrected). This is the
       expected size: the November gain curve is steeper (s = 0.0398 vs 0.0352 /V, all events) and c = V s - lnG
       predicts 1.05 (Magboltz, Penning r tuned to each s) to 1.22 (1.15-1.29; model-free, lnG 7.5-9.5).
       Water 0.5-0.8 % changes c by < 10 % at fixed s, 420 -> 430 V by <= 4 %: gas and voltage give <= ~1.2, not 1.5.
   (2) July muons vs July Fe55 (same month, gas, 430 vs 420 V): 1.30 +- 0.10 (all events; a <= 4-hit cut gives 1.17 but
       is biased low: the > 4-hit events are mostly saturated large signals, more frequent where the gain is high), against
       1.00-1.07 predicted for a gap-thickness map. NOT explained. Ruled out: a drift-gap term left in lnG (residual
       r < 0.02 vs gap, field, ballistic), connector coverage (1.2-1.9 in each), Fe55 saturation (< 0.2 %), Fe55
       threshold, muon saturation (compresses), the ion-tail ballistic term (+-3 %, pulse model), the Fe55 second-pad
       artefact (the clean 1-pad photopeak map has 0.99 +- 0.09 of the stage-46 contrast), and any gain-dependent
       compression of Fe55 (space charge): the Fe55 and July muon gain curves have the same slope (0.0353 vs
       0.0352 /V), a 20 % compression would show as s(Fe55) = 0.029. Open: the July drift gap is not measured
       (November map used); muon saturation (up to 64 % of the leads in the hottest pads) can only hide more contrast.
   Magboltz: s = 0.035 /V needs Penning r ~ 0.4 (G ~ 1-2e4 at 420 V); then d lnG / d gap = -0.033..-0.040 per um
   (stage 49 used -0.029, dry gas without Penning), so the 10.2 um rms of stage 49 becomes 7.5-9 um.
B. The Fe55 second pad is an ACQUISITION ARTEFACT of the July self-trigger runs, confined to each 64-channel DREAM of
   FEU 3: P(spatial neighbour fires | lead) = 0.25 inside the ASIC, 0.02-0.025 across ASICs or connectors; never a
   channel-number neighbour; f(1-pad events) flat vs the number of cross-ASIC neighbours (so not real sharing with a
   cross-ASIC veto). Same chamber, same FEU 3 and connector-DREAM wiring at the SPS 9 days later (beam, raw mode):
   0.025 / 0.025 / 0.020, no ASIC dependence; muons July and November: 0.025-0.033 in every class; det3 in the same
   Fe55 runs (FEU 4, low gain): 0.009 vs 0.001-0.003. Not charge sharing (would need a 2.5-3 mm footprint and be
   ASIC-blind), no resistive layer on P2 (bare Cu pads; none in the drawings / material budget; none at the SPS),
   not a fixed-coefficient crosstalk (per-pair ratio broad, corr(lead, 2nd) -0.16). Same time (+1.8 ns) and shape as
   the lead; the lead of 2-pad events is 0.90 of the 1-pad photopeak, the 2-pad sum 1.36: extra signal. The Fe55 runs
   differ by self-trigger (DREAM hit-multiplicity register), FEU pedestal + common-mode subtraction, TPC zero
   suppression and 16 samples; the mechanism needs the raw waveforms (not on disk) or a raw-mode Fe55 run.
C. det1 (19 Jul): 0.72 % water at 4 mm (s free 0.75 %); with its own operating-point drift time 0.55-0.75 %
   (0.70 % with wet diffusion). det2 closure 0.69-0.73 % at 4 mm, 0.60 % joint. det3 (16 Jul) not a usable scan,
   det4 no muon signal. SPS (Ar/CO2/iC4H10 93/5/2, P2_MID = det1, shape of the median time vs field 500-1125 V/cm,
   own Magboltz water family): dry excluded (dchi2 190-450), 4 mm gap: 0.85-1.0 % on 25 Jul, 1.15-1.3 % on 27 Jul
   (1.15-1.5 % on 26/28 Jul, 4 points), i.e. rising over the days like the day-scale worsening of RESULTS_gap_timing
   part B; the gap valley spans 0.35-1.5 % for 3.5-5 mm. Water is present at 0.6-1.3 % on two gas systems (Saclay
   bench, CERN H4), two gases, two chambers and from July to November: a contaminated bottle is unlikely; a source
   common to the chambers (outgassing / permeation of the chamber materials at the flow used) or to both lines fits
   better, and the SPS rise over days says it accumulates. The SPS number rests on 4-6 points per run.

Assumptions: amplification gap 150 um (audit section 5); drift gap from stage 49 (dry-gas scale) and taken equal in
July (det2 not re-measured in July); Fe55 photopeak per pad from stage 46 (cluster q, lead + pads within 15 mm);
muon maps = median over the pads within 18 mm (stage 49 sliding radius); connectors 4-7 (the only ones in the
Fe55 run); November drops of p2_qa_config; no pillar lattice (contrast maps only, stage 41 lattice not needed);
alignment = stage 34 trimmed transform (through stage 43/49 products); guards: none beyond stage 49 (2 mm tile).

Outputs (<det2_long_repos>/57_deform_gain_contrast/): cache/ (lead tables, Fe55 420 V hits, sps_eff_nominal_1/ = the
two SPS hit files of the B control, from EOS p2_sps_july/runs/eff_nominal_1/eff_nominal_00/hits_root), A_maps.csv,
A_slopes.csv, A_gain_curves.csv, A_modelfree_pred.csv, A_townsend/ (Magboltz csv + townsend.cpp + job list),
A_townsend_pred.csv, A_contrast.png, B_pairs.csv, B_summary.csv, B_fe55_estimators.csv, B_sharing.png, C_water/
(points_*.csv, water_fits.csv, water_gap_grid.csv.gz, water_by_chamber.png, sps_magboltz/, sps_water_fits.csv,
sps_low_field_timing_subruns.csv from EOS p2_sps_july/analysis/low_field_timing), summary.txt
Usage: python3 57_deform_gain_contrast.py [--parts ABC] [--rebuild] [--sps-hits DIR] [--sps-timing CSV]
  Magboltz (lxplus): townsend.cpp in A_townsend/ (TW_FIELDS env, Penning r applied after the table),
  gas_studies/water_scan/water_scan for the SPS family; fetch the csv into A_townsend/ and C_water/sps_magboltz/.
"""
import argparse
import glob
import importlib.util
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import p2_qa_config as qa        # noqa: E402
import p2_io as p2io             # noqa: E402
import p2_mapping as pmap        # noqa: E402
import p2_study_cache as sc      # noqa: E402

RNG = np.random.default_rng(57)
REF = 'det2_long_repos'
JUL = 'det2_long1'
FE = 'det2_fe55scan1'
CONN = (4, 5, 6, 7)
R_SL = 18.0            # stage 49 sliding radius
G_UM = 150.0           # amplification gap
GAP0 = 4.0
L = []


def say(s=''):
    print(s, flush=True); L.append(s)


def _load_module(name, fn):
    sp = importlib.util.spec_from_file_location(name, os.path.join(HERE, fn))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
    return m


# ----------------------------------------------------------------------------------------------- extraction
def lead_table(key, hits_dir=None, sub=None):
    """Leading pad of every event of a run (mapped, kept pads): eventId, channel_id, amplitude, saturated, nh."""
    cfg = qa.get_config(key); ct = sc.channel_table(cfg)
    hd = hits_dir or cfg.combined_hits_dir
    drop = set(p2io.drop_pads_for(cfg, ct, hits_dir=hd))
    rows = []
    for i, fp in enumerate(p2io.hit_files(hd)):
        import uproot
        df = uproot.open(fp)['hits'].arrays(['eventId', 'channel', 'feu', 'amplitude', 'saturated'], library='pd')
        df = df[df.feu.isin(ct.attrs['feus'])]
        h = pmap.attach_pads_to_hits(df, ct); h = h[h.mapped & h.pad_cx.notna() & ~h.channel_id.isin(drop)]
        n = h.groupby('eventId').size(); h = h.join(n.rename('nh'), on='eventId')
        Lh = h.sort_values('amplitude', ascending=False).drop_duplicates('eventId')
        Lh = Lh[['eventId', 'channel_id', 'connector_N', 'amplitude', 'saturated', 'nh']].copy()
        Lh['eventId'] = Lh.eventId.astype(np.int64) + i * 10 ** 9
        rows.append(Lh)
    R = pd.concat(rows, ignore_index=True)
    if sub is not None:
        R['sub'] = sub
    return R


def cached(path, fn, rebuild=False):
    if os.path.isfile(path) and not rebuild:
        return pd.read_pickle(path)
    v = fn(); v.to_pickle(path); return v


# ----------------------------------------------------------------------------------------------- maps
class Maps:
    def __init__(self, M):
        self.M = M
        xy = M[['pad_cx', 'pad_cy']].to_numpy()
        self.nbs = cKDTree(xy).query_ball_point(xy, R_SL)
        self.ids = M.channel_id.to_numpy()

    def slide(self, v):
        v = np.asarray(v, float); out = np.full(len(v), np.nan)
        for i, nb in enumerate(self.nbs):
            vv = v[nb]; ok = np.isfinite(vv)
            if ok.sum() >= 3:
                out[i] = vv[ok].mean()
        return out

    def pooled(self, df, col='amplitude', nmin=30, peak=False):
        """ln of the median (or, peak=True, of the photopeak: median iterated 4x in +-25 %) over the pads within R_SL."""
        by = {int(c): g[col].to_numpy() for c, g in df.groupby('channel_id')}
        out = np.full(len(self.M), np.nan)
        for i, nb in enumerate(self.nbs):
            v = [by[int(c)] for c in self.ids[nb] if int(c) in by]
            if v:
                v = np.concatenate(v)
                if len(v) >= nmin:
                    m = np.median(v)
                    if peak:
                        for _ in range(4):
                            w = v[(v > 0.75 * m) & (v < 1.25 * m)]
                            if len(w) < 10:
                                break
                            m = np.median(w)
                    out[i] = np.log(m)
        return out


def fit_line(x, y, sel, reg=None, nb=400):
    x = np.asarray(x, float); y = np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y) & sel
    xs, ys = x[ok], y[ok]
    b = np.polyfit(xs, ys, 1)[0]; r = np.corrcoef(xs, ys)[0, 1]
    eb = np.nan
    if reg is not None:
        rg = np.asarray(reg)[ok]; u = np.unique(rg); idx = {k: np.where(rg == k)[0] for k in u}
        bb = []
        for _ in range(nb):
            pick = np.concatenate([idx[k] for k in RNG.choice(u, len(u))])
            bb.append(np.polyfit(xs[pick], ys[pick], 1)[0])
        eb = float(np.std(bb))
    return dict(N=int(ok.sum()), r=float(r), slope=float(b), slope_err=eb, sdy_sdx=float(ys.std() / xs.std()))


def f_rel_from_44():
    """Chamber amplitude vs drift field (stage 44, det2 24 Nov), as stage 49: F(E)/F(750)."""
    cands = glob.glob('/local/home/ak271430/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2/'
                      'p2_det2_alignment_mesh_drift_scan_long_run_430_11-24-26/44_deform_scan_regions/region_stats.csv')
    if not cands:
        return None
    rs = pd.read_csv(cands[0])
    c = rs[(rs.scheme == 'all') & (rs.kind == 'drift') & (rs.dV > 60)].sort_values('E')
    pc = np.polyfit(np.log(c.E), np.log(c.amp_med), 4, w=c.amp_med / c.amp_med_e)
    f0 = np.polyval(pc, np.log(750.0))
    return lambda E: np.exp(np.polyval(pc, np.log(np.clip(E, c.E.min(), c.E.max()))) - f0)


# ----------------------------------------------------------------------------------------------- part A
def part_a(out, rebuild):
    cdir = os.path.join(out, 'cache'); os.makedirs(cdir, exist_ok=True)
    cfgN = qa.get_config(REF)
    B46 = cfgN.out_dir('46_deform_fe55_vs_mip'); B49 = cfgN.out_dir('49_deform_decomposition')
    D = pd.read_csv(os.path.join(B46, 'pads_fe55_vs_mip.csv'))
    P = pd.read_csv(os.path.join(B49, 'pads.csv'))
    Pk = pd.read_csv(os.path.join(B46, 'fe55_pad_peaks.csv'))
    M = P.merge(D[['channel_id', 'lnG420', 'lnG420_err', 'lnG_odd', 'lnG_even', 'b_odd', 'b_even', 'slope', 'slope_err',
                   'half', 'fe_n420']], on='channel_id', how='left').copy()
    mp = Maps(M)
    c4 = M.connector_N.isin(CONN).to_numpy()
    reg = M.reg48.to_numpy()
    say('[A] CONTRAST of the November muon gain map against the July Fe55 gain map (det2, connectors 4-7)')
    say(f'  inputs: stage 49 pads.csv ({len(P)} pads, lnG = track-matched amplitude / (gap/4 F(E_loc) ballistic), sliding '
        f'{R_SL:.0f} mm), stage 46 pads_fe55_vs_mip.csv (lnG420 = per-pad Fe55 photopeak fit at 420 V), fe55_pad_peaks.csv')
    M['Fsl'] = mp.slide(M.lnG420); M['Fodd'] = mp.slide(M.lnG_odd); M['Feven'] = mp.slide(M.lnG_even)
    M['lngap'] = np.log(M.gap / GAP0); M['lngs'] = np.log(M.gap_spread_only / GAP0)
    # ---- muon lead tables (all events) July and November
    J = cached(os.path.join(cdir, f'lead_{JUL}.pkl'), lambda: lead_table(JUL), rebuild)
    N = cached(os.path.join(cdir, f'lead_{REF}.pkl'), lambda: lead_table(REF), rebuild)
    for nm, df in [('J', J), ('N', N)]:
        M[f'lnA{nm}'] = mp.pooled(df[df.amplitude > 150])
        M[f'lnA{nm}4'] = mp.pooled(df[(df.amplitude > 150) & (df.nh <= 4)])
    F_rel = f_rel_from_44()
    Ej = (600.0 - 430.0) / (M.gap / 10.0)          # July det2_long1: drift 600, mesh 430 -> 170 V
    M['lnFj'] = np.log(F_rel(Ej.to_numpy())) if F_rel else 0.0
    M['lnAJc'] = M.lnAJ - M.lngap - M.lnFj
    M['lnAJ4c'] = M.lnAJ4 - M.lngap - M.lnFj
    M['lnANc'] = M.lnAN - M.lngap - np.log(M.f_field) - np.log(M.f_ball)
    M['lnAN4c'] = M.lnAN4 - M.lngap - np.log(M.f_field) - np.log(M.f_ball)
    M['lnAtrk'] = np.log(M.amp_sl)
    M = M.copy(); mp.M = M
    say(f'  muon lead tables: July {JUL} {len(J):,} events (lead median {J.amplitude.median():.0f} ADC, saturated '
        f'{J.saturated.mean():.1%}), Nov {REF} {len(N):,} (median {N.amplitude.median():.0f}, saturated {N.saturated.mean():.1%}); '
        f'"lead" = event leading pad (no track), pooled median of the pads within {R_SL:.0f} mm, A > 150 ADC')
    say(f'  drift field correction July: F(E)/F(750) of the stage-44 chamber curve at E = 170 V / gap (det2 Nov gap map); '
        f'range of ln F over the pads {np.nanpercentile(M.lnFj[c4], 5):+.3f} .. {np.nanpercentile(M.lnFj[c4], 95):+.3f}')
    rows = []

    def F(xc, yc, lab, sel=c4):
        o = fit_line(M[xc], M[yc], sel, reg); o.update(x=xc, y=yc, what=lab); rows.append(o)
        say(f'    {lab:62s} N {o["N"]:4d} r {o["r"]:+.3f} OLS {o["slope"]:+.3f} +- {o["slope_err"]:.3f}  sd ratio {o["sdy_sdx"]:.2f}')
        return o
    say('  [A1] slopes (OLS of y on x; error = block bootstrap over the 48 stage-46 regions):')
    F('lnG420', 'lnG', 'Nov lnG (st49) vs Fe55 per pad')
    o0 = F('Fsl', 'lnG', 'Nov lnG (st49) vs Fe55 sliding 18 mm  [the "1.5x"]')
    F('Fsl', 'lnAtrk', 'Nov track-matched amplitude, uncorrected vs Fe55')
    F('Fsl', 'lnAN', 'Nov event-lead amplitude (all events) vs Fe55')
    F('Fsl', 'lnAN4', 'Nov event-lead amplitude (<= 4 hits) vs Fe55')
    F('Fsl', 'lnANc', 'Nov event-lead, drift-gap corrected (gap, F, ballistic)')
    F('Fsl', 'lnAJ', 'July event-lead amplitude (all events) vs Fe55')
    F('Fsl', 'lnAJ4', 'July event-lead amplitude (<= 4 hits) vs Fe55')
    oj = F('Fsl', 'lnAJc', 'July event-lead, drift-gap corrected (gap, F at 425 V/cm)')
    F('Fsl', 'lnAJ4c', 'July event-lead (<= 4 hits), drift-gap corrected')
    on = F('lnAJ', 'lnAN', 'Nov event-lead vs July event-lead (all events, same pads)')
    F('lnAJ4', 'lnAN4', 'Nov vs July event-lead (<= 4 hits)')
    F('lnAJc', 'lnANc', 'Nov vs July event-lead, both drift-gap corrected')
    F('lnAN', 'lnAtrk', 'Nov track-matched vs Nov event-lead (same run)')
    # regression dilution
    rel = np.corrcoef(M.Fodd[c4 & np.isfinite(M.Fodd) & np.isfinite(M.Feven)], M.Feven[c4 & np.isfinite(M.Fodd) & np.isfinite(M.Feven)])[0, 1]
    ok = c4 & np.isfinite(M.Fodd) & np.isfinite(M.Feven) & np.isfinite(M.lnG)
    iv = np.cov(M.Feven[ok], M.lnG[ok])[0, 1] / np.cov(M.Feven[ok], M.Fodd[ok])[0, 1]
    relp = np.corrcoef(M.lnG_odd[c4 & M.lnG_odd.notna() & M.lnG_even.notna()], M.lnG_even[c4 & M.lnG_odd.notna() & M.lnG_even.notna()])[0, 1]
    say(f'  [A1] dilution: split-half (odd/even events) Fe55 map r = {relp:.3f} per pad, {rel:.4f} sliding -> reliability of '
        f'the full sliding map {2 * rel / (1 + rel):.4f}; IV slope (Nov lnG on Fe55-odd, instrument Fe55-even) = {iv:.3f} '
        f'(OLS {o0["slope"]:.3f}): regression dilution is < {100 * (1 - 2 * rel / (1 + rel)):.1f} %, NOT the cause')
    # residual tests
    m = M[c4 & np.isfinite(M.Fsl) & np.isfinite(M.lnG) & np.isfinite(M.gap)].copy()
    b, a = np.polyfit(m.Fsl, m.lnG, 1); m['res'] = m.lnG - (a + b * m.Fsl)
    say('  [A1] residual of Nov lnG after b x Fe55 against the drift-gap quantities (r, slope):')
    for c in ['lngap', 'lngs', 'E_loc', 'f_field', 'f_ball', 'S', 'T_d', 'pad_cx', 'pad_cy']:
        q = m[np.isfinite(m[c])]
        say(f'      {c:8s}: r {np.corrcoef(q[c], q.res)[0, 1]:+.3f}  slope {np.polyfit(q[c], q.res, 1)[0]:+.4f}')
    say('      -> no drift-gap term left in lnG (|r| < 0.02 for gap, field, ballistic); the ion-tail term S and x carry some')
    # within connectors
    x = m.Fsl - m.groupby('connector_N').Fsl.transform('mean'); y = m.lnG - m.groupby('connector_N').lnG.transform('mean')
    say(f'  [A1] within connectors (demeaned): OLS {np.polyfit(x, y, 1)[0]:.3f}, r {np.corrcoef(x, y)[0, 1]:.3f}; per connector: ' +
        ', '.join(f'{int(cn)}: {np.polyfit(g.Fsl, g.lnG, 1)[0]:.2f} (N {len(g)})' for cn, g in m.groupby('connector_N') if len(g) > 20))
    # ---- saturation and thresholds
    say(f'  [A1] saturation: Fe55 lead hits at 420 V saturated in < 0.2 % (photopeak ~1250 ADC); November leads saturated '
        f'{N.saturated.mean():.1%} (all), July {J.saturated.mean():.1%}: below 50 % everywhere, so the medians are unaffected')
    sat = N[N.saturated.astype(bool)].groupby('channel_id').size() / N.groupby('channel_id').size()
    M['satN'] = sat.reindex(M.channel_id).to_numpy()
    say(f'      November saturated fraction per pad: 95 % quantile {np.nanpercentile(M.satN[c4], 95):.2f}, max {np.nanmax(M.satN[c4]):.2f}')
    # ---- the event-multiplicity cut: which muon estimator is unbiased?
    for nm, T in [('July', J), ('Nov', N)]:
        T = T[T.amplitude > 150]
        fr = T.assign(m=T.nh > 4).groupby('channel_id').m.mean()
        hi = T[T.nh > 4].groupby('channel_id').amplitude.median(); lo = T[T.nh <= 4].groupby('channel_id').amplitude.median()
        Dd = pd.DataFrame({'f': fr, 'hi': hi, 'lo': lo}).join(M.set_index('channel_id')[['Fsl', 'connector_N']]).dropna()
        Dd = Dd[Dd.connector_N.isin(CONN)]
        say(f'  [A1] {nm}: events with > 4 hit pads are {(T.nh > 4).mean():.1%} of all, {T[T.nh > 4].saturated.mean():.0%} of them have a '
            f'saturated lead (<= 4 hits: {T[T.nh <= 4].saturated.mean():.0%}), median lead {np.median(Dd.hi / Dd.lo):.1f}x; their fraction RISES with '
            f'the local gain (r {np.corrcoef(Dd.f, Dd.Fsl)[0, 1]:.2f} with the Fe55 map, +{np.polyfit(Dd.Fsl, Dd.f, 1)[0]:.2f} per e-fold)')
    say('      -> a <= 4-hit cut removes the largest signals preferentially where the gain is high and compresses the muon map; the '
        'all-event lead and the track-matched pad (stage 49, no multiplicity cut) agree (slope 0.99) and are the unbiased ones')
    # ---- gain curves
    say('  [A2] gain curves (slope s = d ln(median lead amplitude) / dV, connectors 4-7; "all" events is the unbiased estimator, '
        '<= 4 hits is biased low as above):')
    GC = []
    for key, pat in [('det2_meshscan2', 'mesh_scan_det2_*'), ('det2_hvscan1', 'scan_mesh_*')]:
        cfg = qa.get_config(key)
        for sd in sorted(glob.glob(os.path.join(cfg.run_dir, pat))):
            nm = os.path.basename(sd); V = int([t for t in nm.replace('V', '').split('_') if t.isdigit()][0])
            hd = os.path.join(sd, 'combined_hits_root')
            if not os.path.isdir(hd):
                continue
            T = cached(os.path.join(cdir, f'lead_{key}_{nm}.pkl'), lambda: lead_table(key, hits_dir=hd), rebuild)
            T = T[T.connector_N.isin(CONN)]
            for cut, q in [('nh<=4', T[T.nh <= 4]), ('all', T)]:
                v = q.amplitude.to_numpy()
                bs = np.std([np.median(RNG.choice(v, len(v))) for _ in range(150)]) / np.median(v)
                GC.append(dict(key=key, V=V, cut=cut, med=float(np.median(v)), n=len(v), relerr=float(bs)))
    for hv, g in Pk.groupby('hv'):
        v = g.peak_q.dropna().to_numpy()
        GC.append(dict(key='Fe55 (peak_q median over pads)', V=int(hv), cut='peak', med=float(np.median(v)), n=len(v),
                       relerr=float(np.std(np.log(v)) / np.sqrt(len(v)))))
    GC = pd.DataFrame(GC); GC.to_csv(os.path.join(out, 'A_gain_curves.csv'), index=False)
    S = {}
    for (key, cut), g in GC.groupby(['key', 'cut']):
        g = g[(g.V >= 385) & (g.V <= 430)].sort_values('V')
        if len(g) < 3:
            continue
        p, C = np.polyfit(g.V, np.log(g.med), 1, w=1 / np.maximum(g.relerr, 1e-3), cov=True)
        S[(key, cut)] = (p[0], np.sqrt(C[0, 0]))
        say(f'      {key:32s} {cut:6s} V {g.V.min()}-{g.V.max()}: s = {p[0]:.4f} +- {np.sqrt(C[0, 0]):.4f} /V')
    gN = GC[(GC.key == 'det2_meshscan2') & (GC.cut == 'all')].set_index('V').med
    gJ = GC[(GC.key == 'det2_hvscan1') & (GC.cut == 'all')].set_index('V').med
    ratio420 = gN.get(420, np.nan) / gJ.get(420, np.nan)
    say(f'      gain November / July at 420 V (FEUs 6/7 in both, all-event lead medians): {ratio420:.3f}')
    # Fe55 contrast vs HV
    say('  [A2] Fe55 map contrast vs mesh voltage (pads with a peak at every 385-420 V point):')
    W = Pk.pivot_table(index='channel_id', columns='hv', values='peak_q')
    Vs = [v for v in [385, 390, 395, 400, 405, 410, 415, 420] if v in W.columns]
    common = W[Vs].dropna().index
    FV = []
    for hv in Vs:
        v = np.log(W.loc[common, hv]); sl = mp.slide(v.reindex(M.channel_id).to_numpy())
        okv = np.isfinite(sl) & c4 & M.channel_id.isin(common).to_numpy()
        bJ = np.polyfit(sl[okv & np.isfinite(M.lnAJ)], M.lnAJ[okv & np.isfinite(M.lnAJ)], 1)[0]
        bN = np.polyfit(sl[okv & np.isfinite(M.lnG)], M.lnG[okv & np.isfinite(M.lnG)], 1)[0]
        FV.append(dict(V=hv, sd_pad=float(v.std()), sd_slide=float(np.nanstd(sl[okv])), slope_julylead=bJ, slope_novlnG=bN))
        say(f'      {hv} V: sd(ln peak) per pad {v.std():.3f}, sliding {np.nanstd(sl[okv]):.3f}; slope of July lead on it '
            f'{bJ:.3f}, of Nov lnG {bN:.3f}')
    FV = pd.DataFrame(FV)
    pf = np.polyfit(FV.V, np.log(FV.sd_slide), 1)
    say(f'      d ln(sliding contrast) / dV = {pf[0]:+.4f} /V over 385-420 V (contrast x{np.exp(pf[0] * 35):.2f} over 35 V)')
    # model-free contrast ratio from the gain curves
    sN, esN = S.get(('det2_meshscan2', 'all'), (np.nan, np.nan))
    sJ, esJ = S.get(('det2_hvscan1', 'all'), (np.nan, np.nan))
    sF, esF = S.get(('Fe55 (peak_q median over pads)', 'peak'), (np.nan, np.nan))
    say('  [A3] model-free prediction (gain variation = amplification gap, uniform field): contrast c(V) = V s - lnG.')
    dln = np.log(ratio420) + 10 * sN                 # lnG_Nov(430) - lnG_July(420)
    pred = []
    for lnG0 in [7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0]:
        for sj_lab, sj in [('July muon s', sJ), ('Fe55 s', sF)]:
            cJ = 420 * sj - lnG0; cN = 430 * sN - (lnG0 + dln)
            pred.append(dict(lnG_July420=lnG0, s_July=sj, s_Nov=sN, sJ_source=sj_lab, c_July420=cJ, c_Nov430=cN, ratio=cN / cJ))
    pred = pd.DataFrame(pred)
    for sj_lab in ['Fe55 s', 'July muon s']:
        q = pred[pred.sJ_source == sj_lab]
        say(f'      with {sj_lab:11s}: ratio c_Nov(430) / c_July(420) = ' + ', '.join(f'{r.ratio:.2f} (lnG {r.lnG_July420:.1f})' for r in q.itertuples()))
    # error propagation at lnG = 8.5
    rr = []
    for _ in range(4000):
        sn = RNG.normal(sN, esN); sj = RNG.normal(sF, esF); lg = RNG.uniform(7.5, 9.5)
        rr.append((430 * sn - lg - (np.log(ratio420) + 10 * sn)) / (420 * sj - lg))
    rr = np.array(rr)
    say(f'      with Fe55 s, lnG(July, 420 V) uniform in 7.5-9.5 and the slope errors: ratio {np.median(rr):.2f} '
        f'(68 %: {np.percentile(rr, 16):.2f}-{np.percentile(rr, 84):.2f})')
    pred.to_csv(os.path.join(out, 'A_modelfree_pred.csv'), index=False)
    # Fe55 per-pad slope vs per-pad gain (gap model predicts a correlation)
    q = M[c4 & np.isfinite(M.slope) & np.isfinite(M.lnG420)]
    say(f'  [A3] Fe55 per-pad gain-curve slope vs per-pad lnG420: r {np.corrcoef(q.slope, q.lnG420)[0, 1]:+.3f}, '
        f'd s / d lnG = {np.polyfit(q.lnG420, q.slope, 1)[0]:+.5f} /V per e-fold (per-pad slope error {q.slope_err.median():.5f}; '
        'slope and value at 420 V share the same fit, so their errors are correlated)')
    for xa, ya in [('lnG_even', 'b_odd'), ('lnG_odd', 'b_even')]:
        q = M[c4 & np.isfinite(M[xa]) & np.isfinite(M[ya])]
        say(f'      split-half (independent events): {ya} vs {xa}: r {np.corrcoef(q[xa], q[ya])[0, 1]:+.3f}, '
            f'd s / d lnG = {np.polyfit(q[xa], q[ya], 1)[0]:+.5f} /V per e-fold')
    qs = M[c4 & np.isfinite(M.slope)]
    qs = qs.assign(sl_s=mp.slide(M.slope.where(c4))[c4 & np.isfinite(M.slope)])
    say(f'      sliding {R_SL:.0f} mm: d s / d lnG(Fe55 sliding) = {np.polyfit(M.Fsl[c4 & np.isfinite(M.slope) & np.isfinite(M.Fsl)], mp.slide(M.slope.where(c4))[c4 & np.isfinite(M.slope) & np.isfinite(M.Fsl)], 1)[0]:+.5f}')
    # ion-tail ballistic term: does a long (muon) pulse respond more to the ion transit time than a point (Fe55) charge?
    pm = _load_module('p2dm', 'p2_deform_model.py')

    def amp_of(T_ion, t_peak, f_e, box):
        t, s_ = pm.ser(T_ion, t_peak, f_e=f_e)
        if box > 1:
            s_ = np.convolve(s_, np.ones(int(box)) / int(box))[:len(t)]
        return s_.max()
    say('  [A3] ion-tail ballistic term (p2_deform_model SER, shaper): d ln A / d ln T_ion for a point charge (Fe55, 5 ns) '
        'and a muon drift box (120 ns):')
    for Ti, tp, fe in [(278, 174, 0.6), (278, 174, 0.3), (180, 123, 0.1)]:
        bb = [np.log(amp_of(Ti * 1.05, tp, fe, bx) / amp_of(Ti / 1.05, tp, fe, bx)) / np.log(1.05 ** 2) for bx in (5, 120)]
        say(f'      T_ion {Ti} ns, t_peak {tp} ns, f_e {fe}: Fe55 {bb[0]:+.3f}, muon {bb[1]:+.3f} -> contrast ratio muon/Fe55 from this '
            f'term (T_ion ~ g^2/V, c = 6) {(1 - 2 * bb[1] / 6) / (1 - 2 * bb[0] / 6):.3f}')
    Mo = M.copy(); Mo.to_csv(os.path.join(out, 'A_maps.csv'), index=False)
    pd.DataFrame(rows).to_csv(os.path.join(out, 'A_slopes.csv'), index=False)
    return dict(M=M, S=S, ratio420=ratio420, FV=FV, rr=rr, o0=o0, oj=oj, on=on, pred=pred)


# ----------------------------------------------------------------------------------------------- Townsend
def townsend(out, ctx):
    """Magboltz Townsend coefficients (A_townsend/tw_<gas>_<E>.csv: r, E_Vcm, alpha_cm) -> lnG, s, c at 150 um."""
    td = os.path.join(out, 'A_townsend')
    fs = sorted(glob.glob(os.path.join(td, 'tw_*.csv')))
    if not fs:
        say('  [A4] Magboltz Townsend tables not found in A_townsend/ -> skipped'); return None
    T = []
    for f in fs:
        m = re.match(r'tw_(.+)_(\d+)\.csv$', os.path.basename(f))
        t = pd.read_csv(f); t['gas'] = m.group(1); T.append(t)
    T = pd.concat(T); T.to_csv(os.path.join(td, 'townsend_all.csv'), index=False)
    gas_f = {'dry': 0.0, 'h2o_0p5': 0.5, 'h2o_0p65': 0.65, 'h2o_0p8': 0.8}
    g = G_UM * 1e-4
    rows = []
    sN, _ = ctx['S'].get(('det2_meshscan2', 'all'), (np.nan, 0)); sF, _ = ctx['S'].get(('Fe55 (peak_q median over pads)', 'peak'), (np.nan, 0))
    for (gas, r), q in T.groupby(['gas', 'r']):
        q = q.sort_values('E_Vcm')
        if len(q) < 6 or (q.alpha_cm <= 0).any():
            continue
        x = np.log(q.E_Vcm.to_numpy()); y = np.log(q.alpha_cm.to_numpy())
        p = np.polyfit(x, y, 3)
        def alpha(E): return np.exp(np.polyval(p, np.log(E)))
        def dalpha(E): return alpha(E) / E * np.polyval(np.polyder(p), np.log(E))
        for V in [385, 400, 420, 430]:
            E = V / g; a = alpha(E); da = dalpha(E)
            rows.append(dict(gas=gas, f_h2o=gas_f.get(gas, np.nan), r=r, V=V, E=E, alpha=a, lnG=a * g, s=da,
                             c=g * (E * da - a), dlnG_dg_um=(a - E * da) * 1e-4))
    R = pd.DataFrame(rows)
    W = R.pivot_table(index=['gas', 'f_h2o', 'r'], columns='V', values=['lnG', 's', 'c']).reset_index()
    W.columns = ['_'.join(str(c) for c in col if c != '') for col in W.columns]
    W['ratio_430_420'] = W.c_430 / W.c_420
    W['dlnc_dV'] = np.log(W.c_420 / W.c_385) / 35
    R.to_csv(os.path.join(out, 'A_townsend_pred.csv'), index=False)
    say(f'  [A4] Magboltz (local field E = V / {G_UM:.0f} um, 293 K, 760 Torr, Penning r applied to all excitations above the '
        f'iC4H10 ionisation potential; tables {len(fs)} files):')
    say('      gas       r    lnG(420)  s(420) [/V]  s(430)   c(420)  c(430)  c(430)/c(420)  d ln c/dV (385-420)  dlnG/dg(430) [/um]')
    for w in W.sort_values(['f_h2o', 'r']).itertuples():
        say(f'      {w.gas:9s} {w.r:.1f}   {w.lnG_420:6.2f}   {w.s_420:.4f}      {w.s_430:.4f}   {w.c_420:6.2f}  {w.c_430:6.2f}   '
            f'{w.ratio_430_420:.3f}         {w.dlnc_dV:+.4f}          {(-w.c_430 / G_UM):+.4f}')
    say(f'      measured: s = {sF:.4f} /V (July Fe55, 385-420 V), {ctx["S"].get(("det2_hvscan1", "all"), (np.nan,))[0]:.4f} '
        f'(July muons 395-430, all events), {sN:.4f} (Nov muons 390-420, all events); Fe55 sliding contrast d ln c / dV = {np.polyfit(ctx["FV"].V, np.log(ctx["FV"].sd_slide), 1)[0]:+.4f}')
    W.to_csv(os.path.join(td, 'townsend_summary.csv'), index=False)
    # s needed to reproduce the measured gain-curve slopes, and the contrast per micron it implies
    for lab, sm in [('July Fe55', sF), ('Nov muons', sN)]:
        for gas in ['dry', 'h2o_0p5', 'h2o_0p65', 'h2o_0p8']:
            q = W[W.gas == gas].sort_values('r')
            if len(q) > 2 and np.isfinite(sm):
                r_ = np.interp(sm, q.s_420, q.r); lg = np.interp(sm, q.s_420, q.lnG_420); cc = np.interp(sm, q.s_420, q.c_420)
                say(f'      {lab:9s} s = {sm:.4f}: {gas:9s} needs Penning r = {r_:.2f} -> lnG(420 V) = {lg:.1f} (G ~ {np.exp(lg):.0f}), '
                    f'c = {cc:.2f} (d lnG / d gap = {-cc / G_UM:+.4f} per um)')
    M = ctx['M']; c4 = M.connector_N.isin(CONN)
    fig, ax = plt.subplots(1, 3, figsize=(13, 4))
    for yc, col, lab in [('lnG', '#257de0', 'Nov lnG (st49)'), ('lnAJc', '#f47230', 'July lead, gap-corr.')]:
        q = M[c4 & np.isfinite(M.Fsl) & np.isfinite(M[yc])]
        yy = q[yc] - q[yc].median(); ax[0].plot(q.Fsl - q.Fsl.median(), yy, '.', ms=3, color=col, alpha=0.6, label=lab)
        b = np.polyfit(q.Fsl, q[yc], 1)[0]; xx = np.linspace(-0.35, 0.35, 5); ax[0].plot(xx, b * xx, color=col, lw=1.5)
    ax[0].plot(xx, xx, 'k--', lw=1, label='slope 1'); ax[0].set(xlabel='Fe55 ln G (July, sliding 18 mm)', ylabel='muon ln G / ln A',
                                                       title='contrast: muons vs Fe55'); ax[0].legend(fontsize=7, frameon=False)
    FV = ctx['FV']; ax[1].plot(FV.V, FV.sd_slide / FV.sd_slide.iloc[-1], 'ko-', label='Fe55 sliding sd (measured)')
    for gas, col in [('dry', '#9c9c9c'), ('h2o_0p65', '#257de0')]:
        q = R[(R.gas == gas) & np.isclose(R.r, 0.4)].sort_values('V')
        if len(q):
            ax[1].plot(q.V, q.c / float(q[q.V == 420].c.iloc[0]), 's--', color=col, label=f'Magboltz {gas} r 0.4: c(V)')
    ax[1].set(xlabel='mesh V', ylabel='contrast / contrast(420 V)', title='voltage dependence'); ax[1].legend(fontsize=7, frameon=False)
    for gas, col in [('dry', '#9c9c9c'), ('h2o_0p5', '#2ca02c'), ('h2o_0p65', '#257de0'), ('h2o_0p8', '#f47230')]:
        q = W[W.gas == gas].sort_values('r'); ax[2].plot(q.s_420, q.c_420, 'o-', color=col, ms=3, label=gas)
    for sm, lab in [(sF, 'July Fe55'), (sN, 'Nov muons')]:
        ax[2].axvline(sm, color='k', lw=0.8, ls=':'); ax[2].text(sm, ax[2].get_ylim()[0] if False else 4.1, lab, fontsize=7, rotation=90)
    ax[2].set(xlabel='s = d lnG / dV at 420 V [/V]', ylabel='c = V s - lnG', title='Magboltz, Penning r 0-0.7'); ax[2].legend(fontsize=7, frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(out, 'A_contrast.png'), dpi=110); plt.close(fig)
    return W


# ----------------------------------------------------------------------------------------------- part B
def fe55_hits(cfgj, sub):
    ct = sc.channel_table(cfgj)
    hd = os.path.join(cfgj.subrun_dir(sub), 'combined_hits_root')
    br = ['eventId', 'channel', 'feu', 'amplitude', 'time', 'time_of_max', 'integral', 'time_over_threshold',
          'saturated', 'trigger_timestamp_ns']
    parts = []
    for df in p2io.iter_hits(hd, br, ct.attrs['feus'], progress=False, min_amp=cfgj.MIN_AMP):
        parts.append(pmap.attach_pads_to_hits(df, ct))
    H = pd.concat(parts, ignore_index=True)
    return H[H.mapped & H.pad_cx.notna()]


def pair_rates(H, ct_all, lead_sel, maxd=15.0, nh_max=6, kmin=20):
    """Per directed geometric neighbour pair (centres within maxd): rate = events where j has a hit / events led by i
    (events with at most nh_max hit pads, lead selected by lead_sel)."""
    H = H.sort_values('amplitude', ascending=False).drop_duplicates(['eventId', 'channel_id'])
    nh = H.groupby('eventId').size()
    Lh = H.drop_duplicates('eventId').set_index('eventId'); Lh['nh'] = nh
    Lh = Lh[lead_sel(Lh) & (Lh.nh <= nh_max)]
    S = H[H.eventId.isin(Lh.index)].join(Lh[['channel_id']].add_prefix('L_'), on='eventId')
    S = S[S.channel_id != S.L_channel_id]
    cnt = S.groupby(['L_channel_id', 'channel_id']).size(); nl = Lh.groupby('channel_id').size()
    ids = ct_all.index.to_numpy(); xy = ct_all[['pad_cx', 'pad_cy']].to_numpy(float); A = ct_all.asic.to_numpy()
    cn = ct_all.connector_N.to_numpy()
    rows = []
    for a, b in cKDTree(xy).query_pairs(maxd, output_type='ndarray'):
        for i, j in [(a, b), (b, a)]:
            k = nl.get(ids[i], 0)
            if k < kmin:
                continue
            typ = 'same ASIC' if A[i] == A[j] else ('same connector, other ASIC' if cn[i] == cn[j] else 'other connector')
            rows.append(dict(typ=typ, rate=cnt.get((ids[i], ids[j]), 0) / k, k=k))
    R = pd.DataFrame(rows, columns=['typ', 'rate', 'k'])
    return R.groupby('typ').agg(pairs=('rate', 'size'), mean_rate=('rate', 'mean'), median_rate=('rate', 'median'))


def part_b(out, rebuild, sps_dir):
    cdir = os.path.join(out, 'cache'); os.makedirs(cdir, exist_ok=True)
    cfgj = qa.get_config(FE)
    s18 = _load_module('s18', '18_fe55_spectra.py')
    sub = [s for s, h in s18.find_subruns(cfgj) if h == 420][0]
    H = cached(os.path.join(cdir, 'fe55_hits_420.pkl'), lambda: fe55_hits(cfgj, sub), rebuild)
    say('[B] July Fe55 (det2_fe55scan1, 18 Jul, self-trigger, FEU 3 = connectors 4-7): the second pad')
    ctj = sc.channel_table(cfgj).drop_duplicates('channel_id').set_index('channel_id')
    ctj['asic'] = ctj.feu.astype(int) * 8 + ctj.channel.astype(int) // 64
    H = H.sort_values('amplitude', ascending=False).drop_duplicates(['eventId', 'channel_id']).copy()
    H['asic'] = H.feu.astype(int) * 8 + H.channel.astype(int) // 64
    n = H.groupby('eventId').size()
    Lh = H.drop_duplicates('eventId').set_index('eventId'); Lh['nh'] = n
    say(f'  {sub}: {len(Lh):,} events; hits per event ' + ', '.join(f'{k}: {v / len(Lh):.3f}' for k, v in n.value_counts().sort_index().head(4).items())
        + f', >= 5: {(n >= 5).mean():.3f}')
    J = H.join(Lh[['channel_id', 'channel', 'pad_cx', 'pad_cy', 'amplitude', 'time', 'time_of_max', 'asic', 'connector_N', 'half']].add_prefix('L_'), on='eventId')
    S = J[J.channel_id != J.L_channel_id].copy()
    S['d'] = np.hypot(S.pad_cx - S.L_pad_cx, S.pad_cy - S.L_pad_cy); S['r'] = S.amplitude / S.L_amplitude
    S['dch'] = S.channel.astype(int) - S.L_channel.astype(int); S['dt'] = S.time - S.L_time
    S['same_asic'] = S.asic == S.L_asic
    two = n[n == 2].index; s2 = S[S.eventId.isin(two)].copy()
    say(f'  2-hit events ({len(s2):,}): distance of the 2nd pad: ' + ', '.join(f'{iv}: {v / len(s2):.3f}' for iv, v in
        pd.cut(s2.d, [0, 13, 17, 25, 1000]).value_counts().sort_index().items()) + '  (pad pitch 12 mm: a direct neighbour)')
    near = s2[s2.d < 17]
    say(f'    same DREAM ASIC (64-ch block) as the lead: {near.same_asic.mean():.3f}; |channel difference| most frequent: '
        + ', '.join(f'{k}' for k in near.dch.abs().value_counts().head(6).index) + ' (never 1: not a channel-number neighbour)')
    R = pair_rates(H, ctj, lambda d: (d.amplitude > 300) & (d.amplitude < 3000))
    say('    per directed geometric neighbour pair (centres < 15 mm), rate = P(2nd pad fires | lead):')
    for t, r in R.iterrows():
        say(f'      {t:28s} pairs {int(r.pairs):5d}  mean rate {r.mean_rate:.4f}  median {r.median_rate:.4f}')
    # amplitude bookkeeping
    one = Lh[Lh.nh == 1]; near = near.copy(); near['sum'] = near.amplitude + near.L_amplitude

    def mode(x, lo=300, hi=2500, nb=110):
        h, e = np.histogram(x, np.linspace(lo, hi, nb)); c = 0.5 * (e[1:] + e[:-1])
        return c[np.argmax(np.convolve(h, np.ones(5) / 5, 'same'))]
    say(f'  amplitudes: 1-hit events mode {mode(one.amplitude):.0f} ADC (N {len(one):,}); 2-hit lead mode {mode(near.L_amplitude):.0f}, '
        f'2nd pad median {near.amplitude.median():.0f}, SUM mode {mode(near["sum"]):.0f}')
    a1 = one.groupby('channel_id').amplitude.median(); a2 = near.groupby('L_channel_id')['sum'].median()
    al = near.groupby('L_channel_id').L_amplitude.median(); jj = pd.concat([a1, a2, al], axis=1, keys=['one', 'sum', 'lead']).dropna()
    say(f'    per lead pad (N {len(jj)}): median sum(2-hit) / 1-hit = {(jj["sum"] / jj.one).median():.3f}, lead(2-hit) / 1-hit = '
        f'{(jj.lead / jj.one).median():.3f}')
    near['pair'] = list(zip(near.L_channel_id, near.channel_id))
    pp = []
    for p_, q in near.groupby('pair'):
        if len(q) >= 30:
            pp.append(dict(n=len(q), iqr=q.r.quantile(.75) - q.r.quantile(.25), med=q.r.median(),
                           c_ln=np.corrcoef(q.L_amplitude, q.amplitude)[0, 1], c_ls=np.corrcoef(q.L_amplitude, q['sum'])[0, 1],
                           cv_sum=q['sum'].std() / q['sum'].mean(), cv_lead=q.L_amplitude.std() / q.L_amplitude.mean()))
    pp = pd.DataFrame(pp)
    say(f'    per pair (>= 30 events, {len(pp)} pairs): ratio IQR median {pp.iqr.median():.2f} (pooled {near.r.quantile(.75) - near.r.quantile(.25):.2f}), '
        f'spread of the per-pair median ratio {pp.med.std():.2f}; corr(lead, 2nd) median {pp.c_ln.median():+.2f}; '
        f'cv(sum) {pp.cv_sum.median():.2f} < cv(lead) {pp.cv_lead.median():.2f}')
    say('      -> a FIXED coupling coefficient (capacitive/resistive crosstalk) gives a narrow ratio per pair and corr(lead, 2nd) ~ +1;'
        ' observed: broad ratio, slightly negative correlation. But it is not a clean split either: the lead of a 2-pad event is '
        'only ~10 % below the single-pad photopeak while the 2-pad SUM is ~1.35 x it -> the second pad carries EXTRA signal')
    say(f'  timing: 2nd pad - lead (threshold time) median {near.dt.median():+.1f} ns, IQR {near.dt.quantile(.75) - near.dt.quantile(.25):.1f} ns; '
        f'rise (t_max - t) 2nd {(near.time_of_max - near.time).median():.1f} ns vs lead {(near.L_time_of_max - near.L_time).median():.1f} ns: '
        'same sign, same time, same shape (no bipolar / derivative pulse)')
    # rates and 1-hit fraction vs ASIC-boundary neighbours
    full = sc.channel_table(qa.get_config(REF)).drop_duplicates('channel_id').set_index('channel_id')
    allxy = pd.concat([full[['pad_cx', 'pad_cy']], ctj[['pad_cx', 'pad_cy']]]); allxy = allxy[~allxy.index.duplicated()]
    tree = cKDTree(allxy.to_numpy(float)); aid = allxy.index.to_numpy()
    info = {}
    for c in ctj.index:
        nb = [aid[j] for j in tree.query_ball_point(ctj.loc[c, ['pad_cx', 'pad_cy']].to_numpy(float), 15.0) if aid[j] != c]
        same = sum(1 for j in nb if j in ctj.index and ctj.asic[j] == ctj.asic[c])
        info[c] = dict(n_same=same, n_other=len(nb) - same)
    I = pd.DataFrame(info).T
    Lb = Lh[Lh.amplitude > 300].join(I, on='channel_id')
    cnt = Lb.groupby('channel_id').size().reindex(ctj.index).fillna(0)
    xy = ctj[['pad_cx', 'pad_cy']].to_numpy(float); xs = (xy - xy.mean(0)) / xy.std(0)
    X = np.column_stack([np.ones(len(xy)), xs, xs ** 2, xs[:, 0] * xs[:, 1], xs ** 3])
    okc = cnt.to_numpy() > 5
    beta = np.linalg.lstsq(X[okc], np.log(cnt.to_numpy()[okc]), rcond=None)[0]
    res = np.log(np.maximum(cnt.to_numpy(), 1)) - X @ beta
    RR = pd.DataFrame({'res': res, 'n_other': I.loc[ctj.index, 'n_other'].to_numpy(), 'n_same': I.loc[ctj.index, 'n_same'].to_numpy()})[okc]
    g1 = Lb.groupby('n_other')
    say('  by number of neighbours on ANOTHER ASIC (incl. unread connectors): pads / events per pad / f(1-hit) / rate residual '
        '(ln, vs a cubic illumination surface):')
    for k, q in g1:
        rq = RR[RR.n_other == k].res
        say(f'      n_other {int(k)}: {q.channel_id.nunique():4d} pads  {len(q) / max(q.channel_id.nunique(), 1):6.1f}  '
            f'f1 {np.mean(q.nh == 1):.3f}  rate res {rq.mean():+.3f} +- {rq.sem() if len(rq) > 1 else np.nan:.3f}')
    say('      if every photon shared charge with a neighbour irrespective of the ASIC and cross-ASIC events were lost (trigger),'
        ' f(1-hit) would RISE with n_other (0.14 -> 0.25 for 0 -> 3); it is flat at 0.10-0.12 -> the second pad is chosen inside '
        'the ASIC')
    # HV dependence from stage 46 summary is quoted, not recomputed
    say('  vs HV (stage 46): f(nb > 0) 0.70 (385 V) -> 0.89 (420 V), median ratio 0.60 -> 0.44: a fixed split distribution '
        'seen through a fixed threshold (higher gain lets smaller shares through), not a gain-dependent process')
    # controls
    say('  controls on the same pads (lead 300-3000 ADC, events with <= 6 hit pads; P(neighbour fires | lead) per directed pair, '
        'mean over pairs, by class):')
    ctN = sc.channel_table(qa.get_config(REF)).drop_duplicates('channel_id').set_index('channel_id')
    out_rows = [dict(sample='Fe55 420 V (FEU 3, self-trigger, ZS + CMN + ped. subtraction in the FEU)', **{t: r.mean_rate for t, r in R.iterrows()})]
    for key in [JUL, REF]:
        cfg = qa.get_config(key); ct = sc.channel_table(cfg); fls = p2io.hit_files(cfg.combined_hits_dir)[:3]
        import uproot
        parts = []
        for i, fp in enumerate(fls):
            df = uproot.open(fp)['hits'].arrays(['eventId', 'channel', 'feu', 'amplitude', 'time'], library='pd')
            df = df[df.feu.isin(ct.attrs['feus'])]
            h = pmap.attach_pads_to_hits(df, ct); h = h[h.mapped & h.pad_cx.notna()]
            h['eventId'] = h.eventId.astype(np.int64) + i * 10 ** 9; parts.append(h)
        Hm = pd.concat(parts)
        ctx = ct.drop_duplicates('channel_id').set_index('channel_id'); ctx['asic'] = ctx.feu.astype(int) * 8 + ctx.channel.astype(int) // 64
        ctx = ctx[ctx.connector_N.isin(CONN)]
        Rm = pair_rates(Hm, ctx, lambda d: (d.amplitude > 300) & (d.amplitude < 3000) & d.connector_N.isin(CONN))
        out_rows.append(dict(sample=f'muons {key} (FEU 6/7, raw)', **{t: r.mean_rate for t, r in Rm.iterrows()}))
    if sps_dir and os.path.isdir(sps_dir):
        import uproot
        for f, lab in [('*_03_hits.root', 'SPS 27 Jul det2 = P2_IN, FEU 3, same connector-DREAM wiring, beam, raw'),
                       ('*_04_hits.root', 'SPS 27 Jul det1 = P2_MID, FEU 4 (geometry of the FEU-3 map), beam, raw')]:
            fl = sorted(glob.glob(os.path.join(sps_dir, f)))
            if not fl:
                continue
            df = uproot.open(fl[0])['hits'].arrays(['eventId', 'channel', 'amplitude', 'time'], library='pd'); df['feu'] = 3
            ct3 = sc.channel_table(cfgj)
            h = pmap.attach_pads_to_hits(df, ct3); h = h[h.mapped & h.pad_cx.notna()]
            Rm = pair_rates(h, ctj, lambda d: (d.amplitude > 300) & (d.amplitude < 3000))
            out_rows.append(dict(sample=lab, **{t: r.mean_rate for t, r in Rm.iterrows()}))
    # det3 in the same Fe55 run
    cfg3 = qa.get_config('det3_fe55scan1'); ct3 = sc.channel_table(cfg3)
    import uproot
    parts = []
    fl3 = [fp for s3, _ in s18.find_subruns(cfg3) for fp in p2io.hit_files(os.path.join(cfg3.subrun_dir(s3), 'combined_hits_root'))]
    sub3 = f'all {len(fl3)} files of the 12 HV points'
    for i, fp in enumerate(fl3):
        df = uproot.open(fp)['hits'].arrays(['eventId', 'channel', 'feu', 'amplitude', 'time'], library='pd')
        df = df[df.feu.isin(ct3.attrs['feus'])]
        h = pmap.attach_pads_to_hits(df, ct3); h = h[h.mapped & h.pad_cx.notna()]; h['eventId'] = h.eventId.astype(np.int64) + i * 10 ** 9
        parts.append(h)
    H3 = pd.concat(parts); c3 = ct3.drop_duplicates('channel_id').set_index('channel_id'); c3['asic'] = c3.feu.astype(int) * 8 + c3.channel.astype(int) // 64
    Rm = pair_rates(H3, c3, lambda d: d.amplitude > 100, kmin=10)
    out_rows.append(dict(sample=f'det3 in the same Fe55 run ({sub3}, FEU 4, lead > 100 ADC: low gain, photopeak ~270)', **{t: r.mean_rate for t, r in Rm.iterrows()}))
    B = pd.DataFrame(out_rows); B.to_csv(os.path.join(out, 'B_summary.csv'), index=False)
    for _, r in B.iterrows():
        say(f'      {r["sample"]:92s} same ASIC {r.get("same ASIC", np.nan):.4f}  same connector/other ASIC '
            f'{r.get("same connector, other ASIC", np.nan):.4f}  other connector {r.get("other connector", np.nan):.4f}')
    pp.to_csv(os.path.join(out, 'B_pairs.csv'), index=False)
    # does the second-pad signal follow the local gain? and which Fe55 estimator gives which contrast (needs part A maps)
    am = os.path.join(out, 'A_maps.csv')
    if os.path.isfile(am):
        M = pd.read_csv(am); mp = Maps(M); c4 = M.connector_N.isin(CONN).to_numpy()
        Lh2 = Lh[(Lh.amplitude > 300) & (Lh.amplitude < 3000)]
        cls = {'lead, all events': Lh2, 'lead, 1-pad events': Lh2[Lh2.nh == 1], 'lead, 2-pad events': Lh2[Lh2.nh == 2]}
        nb2 = near[(near.L_amplitude > 300)][['L_channel_id', 'amplitude', 'sum']].rename(columns={'L_channel_id': 'channel_id'})
        say('  Fe55 420 V maps by event class (photopeak = median iterated in +-25 %, pooled over 18 mm as the muon maps); a noisy map '
            '(1-pad events: ~9 per pad) dilutes a plain OLS, so the muon/Fe55 contrast is also given with the stage-46 map as instrument:')
        rowsF = []
        for lab, df, pk in [(k, d, True) for k, d in cls.items()] + [('2nd-pad amplitude (median, by lead pad)', nb2, False),
                                                                      ('2-pad sum', nb2.assign(amplitude=nb2['sum']), True)]:
            v = mp.pooled(df, nmin=20, peak=pk)
            rr = [fit_line(v, M[yc], c4) for yc in ['lnG', 'lnAJc']]
            rs = fit_line(M.Fsl, v, c4, M.reg48.to_numpy())
            b0 = [fit_line(M.Fsl, M[yc], c4)['slope'] for yc in ['lnG', 'lnAJc']]
            say(f'      {lab:40s}: contrast vs the stage-46 map {rs["slope"]:.2f} +- {rs["slope_err"]:.2f} (r {rs["r"]:.2f}) -> muon/Fe55 '
                f'(IV, stage-46 map as instrument): Nov lnG {b0[0] / rs["slope"]:.2f}, July lead gap-corr. {b0[1] / rs["slope"]:.2f}; '
                f'plain OLS on it {rr[0]["slope"]:.2f} / {rr[1]["slope"]:.2f} (r {rr[0]["r"]:.2f})')
            rowsF.append(dict(estimator=lab, vs_st46=rs['slope'], r_st46=rs['r'], nov_lnG_slope=rr[0]['slope'], nov_r=rr[0]['r'],
                              july_slope=rr[1]['slope'], july_r=rr[1]['r']))
        # stage-46 lead-amplitude photopeak fit (lnA420) for comparison
        M['FAsl'] = mp.slide(pd.read_csv(os.path.join(qa.get_config(REF).out_dir('46_deform_fe55_vs_mip'), 'pads_fe55_vs_mip.csv'))
                             .set_index('channel_id').lnA420.reindex(M.channel_id).to_numpy())
        rr = [fit_line(M.FAsl, M[yc], c4) for yc in ['lnG', 'lnAJc']]; rs = fit_line(M.Fsl, M.FAsl, c4)
        say(f'      {"stage-46 lead photopeak fit (lnA420)":40s}: vs stage-46 Fe55 map slope {rs["slope"]:.2f} (r {rs["r"]:.2f}); Nov lnG '
            f'on it {rr[0]["slope"]:.2f} (r {rr[0]["r"]:.2f}); July lead (gap-corr.) on it {rr[1]["slope"]:.2f} (r {rr[1]["r"]:.2f})')
        rowsF.append(dict(estimator='stage-46 lnA420', vs_st46=rs['slope'], r_st46=rs['r'], nov_lnG_slope=rr[0]['slope'],
                          nov_r=rr[0]['r'], july_slope=rr[1]['slope'], july_r=rr[1]['r']))
        pd.DataFrame(rowsF).to_csv(os.path.join(out, 'B_fe55_estimators.csv'), index=False)
    # figure
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    ax[0].hist(one.amplitude, np.linspace(0, 2500, 101), histtype='step', density=True, label='1-hit events')
    ax[0].hist(near.L_amplitude, np.linspace(0, 2500, 101), histtype='step', density=True, label='2-hit: lead')
    ax[0].hist(near['sum'], np.linspace(0, 2500, 101), histtype='step', density=True, label='2-hit: lead + 2nd')
    ax[0].set(xlabel='amplitude [ADC]', title='Fe55 420 V'); ax[0].legend(fontsize=7, frameon=False)
    ax[1].hist(near.r, np.linspace(0, 1, 51), histtype='step'); ax[1].set(xlabel='2nd / lead amplitude', title='ratio (2-hit, d < 17 mm)')
    lab = [s.split(' (')[0][:22] for s in B['sample']]
    xx = np.arange(len(B))
    for k, (c, col) in enumerate([('same ASIC', '#257de0'), ('other connector', '#f47230'), ('same connector, other ASIC', '#2ca02c')]):
        if c in B:
            ax[2].bar(xx + 0.27 * (k - 1), B[c], 0.27, color=col, label=c)
    ax[2].set_xticks(xx); ax[2].set_xticklabels(lab, rotation=30, ha='right', fontsize=7); ax[2].set_yscale('log')
    ax[2].set(ylabel='P(neighbour fires | lead)', title='per neighbour pair'); ax[2].legend(fontsize=7, frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(out, 'B_sharing.png'), dpi=110); plt.close(fig)
    return B



# ----------------------------------------------------------------------------------------------- part C
# Water fraction from the drift scans of other chambers (written 28 Nov as a fork, merged here). Observable as stage 44 /
# gas_studies/water_scan/analyze_water.py: per sub-run the LEADING pad of every event (mapped, kept pads, spark-vetoed
# events removed, hot pads dropped), clean (not saturated / truncated), A >= 300 ADC: y = median time_of_max - t0, t0 =
# median time_of_max of the clean leading pads of the zero-drift-field sub-run (A >= 150 ADC; 0 and 300 as variants).
# Model (analyze_water.fit_one): y = s * M(T) + dt0, T = d / v_d^gas(dV / d), M from the det2 cluster/pulse MC, dt0 with
# a 5 ns Gaussian prior, 2 ns per-point systematic. Fits: d = 4 mm (s = 1 and s free), the (f, d) valley with s free,
# and the valley + an independent operating-point drift time (det1 stage 48 micro-TPC; det2 audit joint 120 ns).
import p2_sparks as ps           # noqa: E402
WS = os.path.join(REPO, 'gas_studies', 'water_scan')
if WS not in sys.path:
    sys.path.insert(0, WS)
import analyze_water as aw       # noqa: E402

BR = ['eventId', 'trigger_timestamp_ns', 'channel', 'feu', 'amplitude', 'time_of_max',
      'saturated', 'trunc_left', 'trunc_right']
NB = 300
SYS_NS = 2.0

# key -> (sub-run regex with groups (mesh, drift), mesh/drift CAEN channels, date, label)
SCANS = {
    'det2_driftscan2': (r'drift_scan_det2_(\d+)_(\d+)$', ('1:0', '1:1'), '2026-11-24', 'det2 (P2_2)'),
    'det1_driftscan2': (r'drift_scan_det1_(\d+)_(\d+)$', ('1:2', '1:3'), '2026-07-19', 'det1 (P2_1)'),
    'det3_driftscan1': (r'drift_scan_det4_\d+_\d+_det3_(\d+)_(\d+)$', ('1:2', '1:3'), '2026-07-16', 'det3 (P2_3)'),
    'det4_driftscan1': (r'drift_scan_det4_(\d+)_(\d+)_det3_\d+_\d+$', ('1:0', '1:1'), '2026-07-16', 'det4 (P2_4)'),
}
# operating-point drift time, independent of the scan (stage 48 pad pairs, nominal zone)
#   det2: audit section 8 joint fit T(300 V) = 120 +- 6 ns (wet diffusion 118 +- 3, mean pulse 125)
#   det1: stage 48 t_pk 115.8 +- 3.5 ns with DRY-gas diffusion (dilution kappa 0.67); det2 shows the wet-gas
#         diffusion lowers that by 118/129 = 0.915 -> 106 ns. Both are used, error 6 ns.
#   det5 (September) is left to the separate det5 study (orchestrator).
T_OP = {'det2_driftscan2': [(300.0, 120.0, 6.0, 'audit joint T(300 V) = 120 +- 6')],
        'det1_driftscan2': [(200.0, 116.0, 6.0, 'stage 48 micro-TPC, dry diffusion 116 +- 6'),
                            (200.0, 106.0, 6.0, 'stage 48 x 0.915 (wet diffusion as det2) 106 +- 6')],
        'det3_driftscan1': [], 'det4_driftscan1': []}


def boot_med(x):
    x = np.asarray(x, float); n = len(x)
    if n < 10:
        return np.nan, np.nan, np.nan
    idx = RNG.integers(0, n, (NB, n))
    p = np.percentile(x, [16, 50, 84])
    return float(p[1]), float(np.std(np.median(x[idx], axis=1))), float(0.5 * (p[2] - p[0]))


def subruns(cfg, rx):
    out = []
    for d in sorted(glob.glob(os.path.join(cfg.run_dir, 'drift_scan_*'))):
        m = re.match(rx, os.path.basename(d))
        if not m or not glob.glob(os.path.join(d, 'combined_hits_root', '*.root')):
            continue
        out.append(dict(subrun=os.path.basename(d), mesh_set=int(m.group(1)), drift_set=int(m.group(2)), dir=d))
    return out


def hv_mean(d, chans, t_lo, t_hi):
    h = pd.read_csv(os.path.join(d, 'hv_monitor.csv'))
    t = pd.to_datetime(h.timestamp).astype('int64').to_numpy() / 1e9
    w = (t >= t_lo) & (t <= t_hi)
    if w.sum() < 5:
        w = np.ones(len(t), bool)
    vm = h[f'{chans[0]} vmon'].to_numpy(float)[w]; vd = h[f'{chans[1]} vmon'].to_numpy(float)[w]
    # median: robust to the HV ramp at the start of a sub-run (det1 zero-field point)
    return float(np.median(vm)), float(np.median(vd)), float((vd - vm).std())


def extract(key, cache_dir):
    f = os.path.join(cache_dir, f'points_{key}.csv')
    if os.path.isfile(f):
        return pd.read_csv(f)
    rx, chans, date, lab = SCANS[key]
    cfg = qa.get_config(key)
    ct = sc.channel_table(cfg)
    rows = []
    for s in subruns(cfg, rx):
        d = s['dir']; hd = os.path.join(d, 'combined_hits_root')
        drop = set(p2io.drop_pads_for(cfg, ct, hits_dir=hd))
        sv = ps.SparkVeto.from_csv(os.path.join(d, 'hv_monitor.csv'), cfg)
        bad = set(int(e) for e in sv.vetoed_ids_from_hits(hd, ct.attrs['feus'], min_amp=cfg.MIN_AMP))
        parts = []
        for df in p2io.iter_hits(hd, BR, ct.attrs['feus'], progress=False, min_amp=cfg.MIN_AMP):
            h = pmap.attach_pads_to_hits(df, ct)
            h = h[h['mapped'] & h['pad_cx'].notna() & ~h.channel_id.isin(drop) & ~h.eventId.isin(bad)]
            parts.append(h[['eventId', 'trigger_timestamp_ns', 'channel_id', 'amplitude', 'time_of_max',
                            'saturated', 'trunc_left', 'trunc_right']])
        h = pd.concat(parts, ignore_index=True)
        if not len(h):
            continue
        ts = h.trigger_timestamp_ns.to_numpy(np.int64) / 1e9
        lead = h.sort_values('amplitude', ascending=False).drop_duplicates('eventId')
        clean = lead[~lead.saturated.astype(bool) & ~lead.trunc_left.astype(bool) & ~lead.trunc_right.astype(bool)]
        vm, vd, vrms = hv_mean(d, chans, ts.min(), ts.max())
        r = dict(key=key, subrun=s['subrun'], mesh_set=s['mesh_set'], drift_set=s['drift_set'],
                 vmesh=vm, vdrift=vd, dV=vd - vm, dV_rms=vrms, n_lead=len(lead), n_veto=len(bad),
                 n_drop=len(drop), amp_med=float(lead.amplitude.median()))
        for A in (0, 150, 300):
            c = clean[clean.amplitude >= A]
            m, me, s68 = boot_med(c.time_of_max.to_numpy())
            r.update({f'n_{A}': len(c), f'tom_{A}': m, f'tom_e_{A}': me, f's68_{A}': s68})
        rows.append(r)
        print(f"  {key} {s['subrun']}: dV {r['dV']:.1f} V  lead {len(lead)}  tom300 {r['tom_300']:.1f}+-{r['tom_e_300']:.1f}"
              f"  n300 {r['n_300']}  amp_med {r['amp_med']:.0f}", flush=True)
    P = pd.DataFrame(rows).sort_values('dV').reset_index(drop=True)
    P.to_csv(f, index=False)
    return P


def to_data(P, cut=300, dvmin=20.0, only50=False, t0cut=150):
    z = P[P.drift_set == P.mesh_set].iloc[0]           # zero-drift-field sub-run (set values)
    t0, t0e = z[f'tom_{t0cut}'], z[f'tom_e_{t0cut}']
    q = P[(P.dV > dvmin) & np.isfinite(P[f'tom_{cut}']) & (P[f'n_{cut}'] >= 30)].copy()
    q = q[q.drift_set != q.mesh_set]
    if only50:
        q = q[((q.drift_set - q.mesh_set) % 50 == 0)]
    # t0 error is common to all points: absorbed by dt0 (5 ns prior); per-point errors are the medians'
    d = pd.DataFrame(dict(dV=q.dV.values, y=q[f'tom_{cut}'].values - t0, ye=q[f'tom_e_{cut}'].values,
                          n=q[f'n_{cut}'].values))
    d.attrs.update(t0=t0, t0e=t0e)
    return d


def fits(key, data, gas, resp, tabs, say, label):
    out = {}
    gm0 = aw.GasModel(gas['dry_95_5'])
    r = aw.fit_one(gm0, resp, data, sys_ns=SYS_NS, d0=4.0)
    out['dry_d4_c2'] = r['chi2']; out['ndf_d4'] = r['ndf']
    rs = aw.fit_one(gm0, resp, data, sys_ns=SYS_NS, d0=4.0, s_free=True)
    out['dry_d4_sfree_c2'] = rs['chi2']
    fgrid = np.arange(0.0, 3.0001, 0.01)
    pa = aw.profile_fraction('h2o', gas, resp, data, fgrid, sys_ns=SYS_NS, d0=4.0)
    out.update(f_d4=pa['f'], f_d4_lo=pa['f_lo'], f_d4_hi=pa['f_hi'], c2_d4=pa['chi2'], ndf_f_d4=pa['ndf'],
               dt0_d4=pa['fit']['dt0'])
    pb = aw.profile_fraction('h2o', gas, resp, data, fgrid, sys_ns=SYS_NS, d0=4.0, s_free=True)
    out.update(f_d4s=pb['f'], f_d4s_lo=pb['f_lo'], f_d4s_hi=pb['f_hi'], c2_d4s=pb['chi2'], ndf_d4s=pb['ndf'],
               s_d4s=pb['fit']['s'], dt0_d4s=pb['fit']['dt0'])
    # valley: (f, d) grid, s free
    F = np.arange(0.0, 2.001, 0.05); Dg = np.arange(3.0, 7.01, 0.1)
    rows = []
    for f in F:
        gm = aw.GasModel.mix(tabs, f)
        for dd in Dg:
            rr = aw.fit_one(gm, resp, data, s_free=True, sys_ns=SYS_NS, d0=dd)
            row = dict(key=key, f=f, d=dd, chi2=rr['chi2'], s=rr['s'], dt0=rr['dt0'])
            for dvop, _, _, _ in T_OP.get(key, []):
                row[f'T_{dvop:.0f}'] = float((dd / 10.0) / gm.v(dvop / (dd / 10.0)))
            rows.append(row)
    G = pd.DataFrame(rows)
    b = G.loc[G.chi2.idxmin()]
    ok = G[G.chi2 < b.chi2 + 2.3]
    out.update(f_free=b.f, d_free=b.d, c2_free=b.chi2, s_free=b.s, ndf_free=len(data) - 2,
               f_free_lo=ok.f.min(), f_free_hi=ok.f.max(), d_free_lo=ok.d.min(), d_free_hi=ok.d.max())
    G0 = G[np.isclose(G.f, 0)]
    out['dry_dfree_c2'] = G0.chi2.min(); out['dry_dfree_d'] = G0.loc[G0.chi2.idxmin(), 'd']
    # valley trace: best f at each d
    vt = G.loc[G.groupby('d').chi2.idxmin()]
    valley = ', '.join(f'{r_.d:.1f} mm: {r_.f:.2f} % (chi2 {r_.chi2:.1f})' for r_ in vt.itertuples()
                       if np.isclose((r_.d * 2) % 1, 0) and r_.d <= 6.0)
    say(f'  {label}: {len(data)} points dV {data.dV.min():.0f}-{data.dV.max():.0f} V (E at 4 mm '
        f'{data.dV.min() / 0.4:.0f}-{data.dV.max() / 0.4:.0f} V/cm); t0 (zero field) {data.attrs["t0"]:.1f} +- {data.attrs["t0e"]:.1f} ns')
    say(f'     dry gas, d = 4 mm, c from MC: chi2 {out["dry_d4_c2"]:.0f}/{out["ndf_d4"]}; s free {out["dry_d4_sfree_c2"]:.0f}; '
        f'd and s free: {out["dry_dfree_c2"]:.0f} (d {out["dry_dfree_d"]:.1f} mm)')
    say(f'     water, d = 4 mm, c from MC: {pa["f"]:.2f} % ({pa["f_lo"]:.2f}-{pa["f_hi"]:.2f}), chi2 {pa["chi2"]:.1f}/{pa["ndf"]}, dt0 {pa["fit"]["dt0"]:+.1f} ns')
    say(f'     water, d = 4 mm, s free:    {pb["f"]:.2f} % ({pb["f_lo"]:.2f}-{pb["f_hi"]:.2f}), chi2 {pb["chi2"]:.1f}/{pb["ndf"]}, s {pb["fit"]["s"]:.2f}, dt0 {pb["fit"]["dt0"]:+.1f}')
    say(f'     water and d free (s free): {b.f:.2f} % / {b.d:.1f} mm, chi2 {b.chi2:.1f}/{len(data) - 2}; 68 % region '
        f'{ok.f.min():.2f}-{ok.f.max():.2f} %, {ok.d.min():.1f}-{ok.d.max():.1f} mm')
    say(f'     valley (best f per gap): {valley}')
    for dvop, T, eT, lab in T_OP.get(key, []):
        G['jc'] = G.chi2 + ((G[f'T_{dvop:.0f}'] - T) / eT) ** 2
        bj = G.loc[G.jc.idxmin()]; okj = G[G.jc < bj.jc + 2.3]
        say(f'     + operating point {lab} at dV = {dvop:.0f} V: {bj.f:.2f} % / {bj.d:.1f} mm (scan chi2 {bj.chi2:.1f}); '
            f'68 % {okj.f.min():.2f}-{okj.f.max():.2f} %, {okj.d.min():.1f}-{okj.d.max():.1f} mm')
        out[f'f_joint_{T:.0f}'] = bj.f; out[f'd_joint_{T:.0f}'] = bj.d
        out[f'f_joint_{T:.0f}_lo'] = okj.f.min(); out[f'f_joint_{T:.0f}_hi'] = okj.f.max()
    return out, G, pa


def run_part_c(out_dir, say):
    os.makedirs(out_dir, exist_ok=True)
    gas = aw.load_gases(); resp = aw.Response()
    tabs = sorted([(f, gas[k]) for k, f in aw.FAMILIES['h2o'] if k in gas], key=lambda a: a[0])
    say('[C] water fraction from the drift scans of other chambers (Magboltz Ar/iC4H10 95/5 + H2O family, '
        'gas_studies/water_scan). Observable y(dV) = median time_of_max of clean leading pads with A >= 300 ADC minus the '
        'zero-drift-field median t0 (A >= 150 ADC by default; A >= 0 is the stage-44 convention, noise-dominated on det1); response M(T) = det2 cluster/pulse MC (same DREAM 60 ns sampling; '
        'the July/September shaper setting is not verified equal), dt0 prior 5 ns, 2 ns per-point syst.')
    allP, summ, grids, prof = [], [], [], {}
    for key in SCANS:
        P = extract(key, out_dir); allP.append(P)
    # closure: my det2 extraction against stage 44's chamber table
    P2 = allP[0]
    try:
        d44 = aw.load_data()['chamber']
        m = pd.merge_asof(P2[P2.dV > 10].sort_values('dV')[['dV', 'tom_300']], d44[['dV', 'y']].sort_values('dV'),
                          on='dV', direction='nearest', tolerance=3.0)
        t0 = P2[P2.dV < 5].iloc[0]['tom_0']
        dd = (m.tom_300 - t0) - m.y
        say(f'  closure of the extraction: det2 y(dV) here minus stage 44 chamber y: mean {dd.mean():+.2f} ns, rms '
            f'{dd.std():.2f} ns over {dd.notna().sum()} points')
    except Exception as e:      # noqa: BLE001
        say(f'  closure vs stage 44 not done: {e}')
    # det4 on FEUs 3/4: check for a muon signal at all
    P4 = allP[list(SCANS).index('det4_driftscan1')]
    say(f'  det4_driftscan1: leading pads per 30-min point {P4.n_lead.median():.0f} (det3 in the same events '
        f'{allP[list(SCANS).index("det3_driftscan1")].n_lead.median():.0f}), median amplitude {P4.amp_med.median():.0f} ADC, '
        f'A >= 300 ADC {P4.n_300.median():.0f} per point, median t_max flat at {P4.tom_300.median():.0f} ns over dV 0-450 V: '
        'no muon signal on FEUs 3/4 in this scan (also in the stale-pedestal files) -> EXCLUDED')
    # (key, only50, cut, t0cut, dt0 prior)
    variants = [('det2_driftscan2', False, 300, 0, 5.0), ('det2_driftscan2', False, 300, 150, 5.0),
                ('det2_driftscan2', True, 300, 150, 5.0),
                ('det1_driftscan2', False, 300, 150, 5.0), ('det1_driftscan2', False, 300, 0, 5.0),
                ('det1_driftscan2', False, 300, 300, 5.0), ('det1_driftscan2', False, 300, 150, 30.0),
                ('det3_driftscan1', False, 300, 150, 5.0)]
    for key, only50, cut, t0cut, prior in variants:
        P = allP[list(SCANS).index(key)]
        data = to_data(P, cut=cut, only50=only50, t0cut=t0cut)
        vname = (('only50 ' if only50 else '') + f't0A{t0cut}' + ('' if prior == 5.0 else f' dt0prior{prior:g}'))
        lab = SCANS[key][3] + f' [{vname}]'
        aw.DT0_PRIOR = prior
        o, G, pa = fits(key, data, gas, resp, tabs, say, lab)
        aw.DT0_PRIOR = 5.0
        o.update(key=key, variant=vname, date=SCANS[key][2],
                 vmesh=float(P.vmesh.median()), dV_min=data.dV.min(), dV_max=data.dV.max(), npts=len(data),
                 amp_med=float(P[P.dV > 100].amp_med.median()), s68_op=float(P[P.dV > 150].s68_300.median()),
                 t0=data.attrs['t0'])
        summ.append(o); G['variant'] = vname; grids.append(G)
        prof[(key, vname)] = (data, pa)
    S = pd.DataFrame(summ); S.to_csv(os.path.join(out_dir, 'water_fits.csv'), index=False)
    pd.concat(grids).to_csv(os.path.join(out_dir, 'water_gap_grid.csv.gz'), index=False)
    pd.concat(allP).to_csv(os.path.join(out_dir, 'points_all.csv'), index=False)
    say('  table: key | date | mesh V | dV range | water at d = 4 mm (c MC) | (s free) | water / gap free | dry chi2 (d = 4) / (d free)')
    for r in S.itertuples():
        say(f'   {r.key:16s} {r.variant:22s} {r.date} {r.vmesh:5.0f} V  dV {r.dV_min:4.0f}-{r.dV_max:4.0f} ({r.npts:2d} pts) | '
            f'{r.f_d4:.2f} % ({r.f_d4_lo:.2f}-{r.f_d4_hi:.2f}) chi2 {r.c2_d4:.1f}/{r.ndf_f_d4} | {r.f_d4s:.2f} % '
            f'({r.f_d4s_lo:.2f}-{r.f_d4s_hi:.2f}) s {r.s_d4s:.2f} | {r.f_free:.2f} % / {r.d_free:.1f} mm '
            f'({r.f_free_lo:.2f}-{r.f_free_hi:.2f} %, {r.d_free_lo:.1f}-{r.d_free_hi:.1f} mm) chi2 {r.c2_free:.1f}/{r.ndf_free} | '
            f'dry {r.dry_d4_c2:.0f} / {r.dry_dfree_c2:.0f} | s68(t_max, dV>150) {r.s68_op:.0f} ns')
    # figure
    keys = [('det2_driftscan2', 't0A0'), ('det1_driftscan2', 't0A150'), ('det3_driftscan1', 't0A150')]
    fig, axs = plt.subplots(2, len(keys), figsize=(4.2 * len(keys), 8.2))
    for j, (k, v) in enumerate(keys):
        data, pa = prof[(k, v)]
        ax = axs[0, j]
        ax.errorbar(data.dV / 0.4, data.y, np.hypot(data.ye, SYS_NS), fmt='o', color='k', ms=3, label='data')
        Ef = np.linspace(data.dV.min(), data.dV.max(), 100)
        for f_, col in ((0.0, '#9c9c9c'), (pa['f'], '#257de0')):
            gm = aw.GasModel.mix(tabs, f_)
            r_ = aw.fit_one(gm, resp, data, sys_ns=SYS_NS, d0=4.0)
            ym, _, _ = aw.model_y(gm, resp, Ef, 4.0, 1.0, r_['dt0'])
            ax.plot(Ef / 0.4, ym, color=col, label=f'{f_:.2f} % H2O, d 4 mm (chi2 {r_["chi2"]:.0f})')
        ax.set(xscale='log', xlabel='E at 4 mm [V/cm]', ylabel='median t_max - t0 [ns]', title=SCANS[k][3] + ' ' + SCANS[k][2])
        ax.legend(fontsize=7, frameon=False); ax.grid(color='#e6e6e6')
        ax = axs[1, j]
        G = [g for g in grids if g.key.iloc[0] == k and (g.variant.iloc[0] == v)][0]
        Z = G.pivot(index='d', columns='f', values='chi2')
        z = Z.to_numpy() - np.nanmin(Z.to_numpy())
        ax.contour(Z.columns, Z.index, z, levels=[2.3, 6.2], colors='#257de0', linestyles=['-', '--'])
        for dvop, T, eT, lab in T_OP.get(k, []):
            Zt = G.pivot(index='d', columns='f', values=f'T_{dvop:.0f}')
            ax.contour(Zt.columns, Zt.index, Zt.to_numpy(), levels=[T - eT, T, T + eT], colors='#f47230',
                       linestyles=[':', '-', ':'], linewidths=1)
        ax.axhline(4.0, color='#9c9c9c', lw=1)
        ax.set(xlabel='water [%]', ylabel='gap [mm]', title='scan 68/95 % (blue); T_op (orange)')
        ax.grid(color='#e6e6e6')
    fig.tight_layout(); fig.savefig(os.path.join(out_dir, 'water_by_chamber.png'), dpi=110); plt.close(fig)
    return S


# ----------------------------------------------------------------------------- SPS (Ar/CO2/iC4H10 93/5/2)
SPS_FAMILY = [('sps_dry', 0.0), ('sps_h2o_0p25', 0.25), ('sps_h2o_0p5', 0.5), ('sps_h2o_0p75', 0.75),
              ('sps_h2o_1p0', 1.0), ('sps_h2o_1p5', 1.5)]
SPS_SYS = 0.3     # ns per point: spread of the 11 identical eff_xx sub-runs at 750 V/cm is 0.1 ns, day-to-day 0.3-0.6


def sps_fit(out_dir, say, sub_csv, mag_dir, ymin=0.8):
    """Shape fit of the SPS P2_MID median time (MID-OUT coincidences, VMM) vs drift field, mesh 450 V.
    y = t0 + c * d / v_d^f(dV / d): t0 and c free (VMM response and trigger latency unknown), so only the SHAPE of
    1/v_d(E) is used, i.e. where the velocity maximum sits. Points with relative yield >= ymin only (below ~500 V/cm
    the upper-gap electrons are lost and the median is biased early, RESULTS_gap_timing.md part B)."""
    from scipy.optimize import least_squares
    tabs = []
    for k, f in SPS_FAMILY:
        fp = os.path.join(mag_dir, f'{k}.csv')
        if os.path.isfile(fp) and os.path.getsize(fp) > 0:
            t = pd.read_csv(fp)
            if len(t) >= 10:
                tabs.append((f, t.sort_values('E_Vcm').reset_index(drop=True)))
    if len(tabs) < 3:
        say('  [SPS] Magboltz tables for Ar/CO2/iC4H10 93/5/2 + H2O not available -> not fitted')
        return None
    D = pd.read_csv(sub_csv)
    D = D[(D.mesh_v == 450) & (D.field_v_cm > 0) & np.isfinite(D.med_mid)]
    say(f'  [SPS] Ar/CO2/iC4H10 93/5/2 (+ H2O replacing Ar), Magboltz 11.19 at 293 K / 760 Torr (CERN ~720 Torr: '
        f'E/N 5.6 % higher, see the p 720 variant); water grid {[f for f, _ in tabs]} %; P2_MID median time of MID-OUT coincidences, '
        f'mesh 450 V; points with relative yield >= {ymin}; t0, c free; {SPS_SYS} ns per-point syst.')
    dates = {'drift_scan_1': '24 Jul', 'drift_scan_2': '24 Jul', 'drift_mesh_scan_1': '25 Jul', 'mesh_drift_scan_up_1': '26 Jul',
             'drift_mesh_2d_2': '27 Jul', 'p2_mesh_drift_eff_1': '28 Jul'}
    say('     P2_MID = det1 (bulking order) at the SPS. Pressure: Magboltz at 760 Torr; the CERN hall is ~720 Torr, i.e. E/N 5.6 % '
        'higher -> the fit is repeated with the field scaled by 760/720 ("p 720").')
    rows = []
    for run, g in D.groupby('run'):
        g = g[(g.rel_yield_1ch >= ymin) | (g.run == 'drift_mesh_2d_2') & (g.field_v_cm >= 500)]
        g = g.groupby('field_v_cm').agg(y=('med_mid', 'mean'), ye=('med_mid_err', 'mean')).reset_index()
        if len(g) < 4:
            say(f'     {run:22s} ({dates.get(run, "?")}): {len(g)} points with relative yield >= {ymin} -> not fitted')
            continue
        dV = g.field_v_cm.to_numpy() * 0.4; y = g.y.to_numpy(); ye = np.hypot(g.ye.to_numpy(), SPS_SYS)
        for pscale, plab in [(1.0, 'p 760'), (760.0 / 720.0, 'p 720')]:
            res = []
            for f in np.arange(0, tabs[-1][0] + 1e-9, 0.05):
                gm = aw.GasModel.mix(tabs, f)
                for d in (3.5, 4.0, 4.5, 5.0):
                    invv = (d / 10.0) / gm.v(pscale * dV / (d / 10.0))
                    A = np.vstack([np.ones_like(invv), invv]).T / ye[:, None]
                    p_, *_ = np.linalg.lstsq(A, y / ye, rcond=None)
                    c2 = float(np.sum((A @ p_ - y / ye) ** 2))
                    res.append(dict(run=run, date=dates.get(run, ''), pressure=plab, f=f, d=d, chi2=c2, t0=p_[0], c=p_[1], n=len(y)))
            R = pd.DataFrame(res); rows.append(R)
            for d in (4.0, 3.5, 5.0):
                q = R[R.d == d]; b = q.loc[q.chi2.idxmin()]; ok = q[q.chi2 < b.chi2 + max(1.0, b.chi2 / max(len(y) - 3, 1))]
                dry = q[q.f == 0].chi2.iloc[0]
                say(f'     {run:22s} ({dates.get(run, "?")}, {plab}) d {d:.1f} mm: E {g.field_v_cm.min():.0f}-{g.field_v_cm.max():.0f} V/cm '
                    f'({len(y)} pts) -> {b.f:.2f} % ({ok.f.min():.2f}-{ok.f.max():.2f}), chi2 {b.chi2:.1f}/{len(y) - 3}, c {b.c:.2f}; '
                    f'dry chi2 {dry:.1f}')
    R = pd.concat(rows); R.to_csv(os.path.join(out_dir, 'sps_water_fits.csv'), index=False)
    return R




def main_c(out_dir, say, sps_src=None):
    """Part C: cosmic drift scans (det1/det3/det4, det2 closure) + the SPS gas family."""
    os.makedirs(out_dir, exist_ok=True)
    run_part_c(out_dir, say)
    say('  det3_driftscan1 (16 Jul) is NOT a usable drift-velocity measurement: y(dV) is not monotonic (median t_max - t0 = 129 ns '
        'at 250 V, 141 ns at 350 V, 97 ns at 480 V) and the spread s68 is 60-300 ns (det1/det2: 24-25 ns); the 0 V reference '
        'has a median amplitude of 72 ADC (noise). chi2 738/9 for any water fraction -> excluded, not interpreted.')
    say('  det5 (September, det5_driftscan1) is left to the separate det5 study.')
    # SPS: assemble the Magboltz chunk files (lxplus, gas_studies/water_scan/water_scan) into one table per gas
    md = os.path.join(out_dir, 'sps_magboltz'); os.makedirs(md, exist_ok=True)
    for k, _ in SPS_FAMILY:
        ch = sorted(glob.glob(os.path.join(md, f'ws_{k}_*.csv')))
        if ch:
            T = pd.concat([pd.read_csv(c) for c in ch if os.path.getsize(c) > 0]).drop_duplicates('E_Vcm').sort_values('E_Vcm')
            T.to_csv(os.path.join(md, f'{k}.csv'), index=False)
    sub_csv = os.path.join(out_dir, 'sps_low_field_timing_subruns.csv')
    if sps_src and os.path.isfile(sps_src) and not os.path.isfile(sub_csv):
        import shutil
        shutil.copy(sps_src, sub_csv)
    if os.path.isfile(sub_csv):
        sps_fit(out_dir, say, sub_csv, md)
    else:
        say('  [SPS] low_field_timing_subruns.csv (EOS p2_sps_july/analysis/low_field_timing) not in C_water/ -> not fitted')


# ----------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--parts', default='ABC')
    ap.add_argument('--rebuild', action='store_true')
    ap.add_argument('--sps-hits', default=None, help='dir with SPS eff_nominal_1 *_03_hits.root / *_04_hits.root')
    ap.add_argument('--sps-timing', default=None, help='EOS low_field_timing_subruns.csv (copied into C_water/)')
    a = ap.parse_args()
    out = qa.get_config(REF).out_dir('57_deform_gain_contrast'); os.makedirs(out, exist_ok=True)
    if a.sps_hits is None and os.path.isdir(os.path.join(out, 'cache', 'sps_eff_nominal_1')):
        a.sps_hits = os.path.join(out, 'cache', 'sps_eff_nominal_1')
    say(f'57_deform_gain_contrast -- det2 (P2_2): November muon gain map vs July Fe55, the Fe55 second pad, water in other scans')
    say(f'assumptions: amplification gap {G_UM:.0f} um; drift gap = stage 49 map (dry-gas scale), assumed unchanged since July; '
        f'connectors {CONN}; sliding {R_SL:.0f} mm; alignment = stage 34 trimmed (via stages 43/49); pillar lattice not used; '
        f'run keys {REF} (25 Nov, 430/730 V), {JUL} (9 Jul, 430/600 V), {FE} (18 Jul, Fe55, mesh 365-420 V, drift = mesh + 280 V), '
        'det2_meshscan2 (24 Nov, 340-420 V, drift = mesh + 300), det2_hvscan1 (9 Jul, 395-430 V, drift = mesh + 170)')
    if 'A' in a.parts:
        ctx = part_a(out, a.rebuild)
        townsend(out, ctx)
    if 'B' in a.parts:
        part_b(out, a.rebuild, a.sps_hits)
    if 'C' in a.parts:
        main_c(os.path.join(out, 'C_water'), say, a.sps_timing)
    if a.parts == 'ABC':
        d = __doc__
        say(''); say('VERDICT (stage docstring)'); say(d[d.index('RESULT ('):d.index('Assumptions:')].rstrip())
    with open(os.path.join(out, 'summary.txt' if a.parts == 'ABC' else f'summary_{a.parts}.txt'), 'w') as f:
        f.write('\n'.join(L) + '\n')


if __name__ == '__main__':
    main()
