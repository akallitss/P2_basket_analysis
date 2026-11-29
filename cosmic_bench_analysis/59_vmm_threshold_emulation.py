#!/usr/bin/env python3
"""59_vmm_threshold_emulation.py -- a VMM-like threshold emulated on the DREAM bench data of det2.

Question (VMM stand audit, 29 Nov 2026): does the VMM read-out lose muons on det2 by itself, or is every
missed muon the detector plus a threshold? The bench took det2 with DREAM (non-zero-suppressed, 32 samples
per pad, noise 5.7 ADC) and the M3 tracker (0.7 mm pointing) on 24-25 Nov, right after the VMM stand. The
stage-43 / stage-51 waveform tables hold every pad within 22 mm of an M3 track WHATEVER its amplitude, so a
threshold of any height can be applied offline to the same muons.

  1. per-track table  one row per M3 track (no cut applied; sd, good are columns): track in the pad frame,
     the pad under it (nearest live pad centre), the largest / second largest pad within 22 mm (a_near) and
     within 14.4 mm (a_r14, the VMM search radius), the largest pad anywhere in the event (a_any), the
     DREAM hit flags, the time of the maximum, distances to the small-pillar lattice and to the big pillars,
     drift gap / gap class / intrinsic gain of the pad (stage 49), saturation. Scan points carry v_mesh, v_drift.
  2. integral spectra L(thr) = fraction of tracks with a < thr, thr 20-1500 ADC, with
     x = thr / median(a_near | a_near >= thr) ("threshold over the median of the found"), split by angle,
     distance to the nearest small pillar, drift-gap class, gain tercile, single pad / shared.
  3. anatomy of the tail: who are the tracks a DREAM threshold keeps and a threshold at x = 0.15 / 0.20 / 0.25
     loses, and a loss budget in the categories of the pillar audit (small pillars, big pillars, threshold
     tail far from pillars, distant / mis-matched).
  4. per-pad map (pads_emulated.csv): tracks, DREAM no-hit, emulated loss at x = 0.11 / 0.15 / 0.20 / 0.25
     with one common threshold and with the threshold scaled to the pad's own median.
  5. stability: the same numbers for the 24 Nov alignment run (same voltages) and every mesh- and
     drift-scan point (stage-51 tables), loss at fixed x and at fixed ADC threshold per 10 V of mesh.
  6. control chamber (--control det1_long5): items 1-2, no pillar lattice / per-pad products.

AMPLITUDES. a_* = largest of the 32 stored samples (pedestal- and common-noise-subtracted), i.e. the
'peak' column of the waveform tables: this is what reproduces the check numbers. aw_* = largest sample
inside the in-time window (the contiguous range of the peak sample of clean hit pads under tracks, +-1 sample;
written to summary.txt). For a pad without signal the full-window maximum is a noise maximum (median 10 ADC, 99.9 %
below 27 ADC), so a_* below ~30 ADC is noise-biased and thresholds below ~40 ADC should use aw_* or the
DREAM hit flags. Above 100 ADC the two agree to < 0.1 point (summary.txt).

ASSUMPTIONS written to summary.txt with every number: alignment = trimmed fit (stage 34 for the long run,
stage 42/51 series alignment with slope-fitted plane z for the 24 Nov series), denominator = tracks >= 2 mm
inside the live area (dead tiles and outer edge; sd >= 2), vetoed events and t_h > cfg.T_MAX_H excluded,
small pillars on the MEASURED 3.0 mm lattice of stage 41 carried in the pad frame (not the 4 mm Gerber),
big pillars at the per-pillar fitted centres of stage 41 (film shifted ~(-2, +1) mm), drift gap / gain of
the pad under the track from stage 49 of det2_long_repos (dry-gas mm scale; the gap is not uniform).
No seed threshold, no clustering: a track is 'found at thr' if ONE pad within the radius is >= thr.

Out (<ref run>/59_vmm_threshold_emulation/): tracks_<dataset>.pkl (+ .csv.gz for the two 430/730 runs),
tracks_scan.pkl, spectra.csv, spectra_scan.csv, spectra.png, anatomy.csv, budget.csv, loss_by_angle.csv,
pads_emulated.csv (connectors 3-5), pads_emulated_allconn.csv, pads_outside_denominator.csv,
stability.csv, accidentals.csv, summary.txt. The small products are copied to --copy-to.
Usage: python3 59_vmm_threshold_emulation.py [ref_key] [scan_key] [--control det1_long5] [--copy-to DIR]
"""
import argparse
import glob
import os
import shutil
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p2_qa_config as qa       # noqa: E402
import p2_align as pa           # noqa: E402
import p2_study_cache as sc     # noqa: E402
import p2_study_common as cm    # noqa: E402
import p2_mapping as pmap       # noqa: E402
import p2_deform as pdf         # noqa: E402

RNG = np.random.default_rng(20261129)
R_NEAR, R_VMM = 22.0, 14.4
SD_MIN = 2.0
VMM_CONN = (3, 4, 5)
THR_GRID = np.r_[np.arange(20, 100, 2), np.arange(100, 1500.1, 5)].astype(float)
X_LIST = (0.11, 0.15, 0.20, 0.25)
THR_ABS = (28.0, 130.0, 200.0, 250.0, 300.0)
N_THR = (28.0, 130.0, 250.0)
TAN_BINS = [(0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.3, 0.4), (0.4, 9)]
DEG_BINS = [(0, 5), (5, 10), (10, 15), (15, 20), (20, 90)]
DSP_BINS = [(0, 0.5), (0.5, 1.0), (1.0, 9)]
DSP_FAR = 1.25                 # 'far from a small pillar' for the budget baseline (as in the pillar audit)
BIGP_RING = 1.0                # big-pillar zone = fitted R_eff + this [mm]
GAP_NAMES = ['gap < 3.6 mm', 'gap 3.6-4.4', 'gap 4.4-5.5', 'gap > 5.5']
SHARE_FRAC, SHARE_MIN = 0.20, 23.0     # shared: second pad (in-time) > 20 % of the first AND > 23 ADC (4 sigma)
DEFAULT_COPY = ('/local/home/ak271430/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2/'
                'vmm_stand_audit_20261129/dream_emu')
# figure colours: ordered classes on one blue ramp (light -> dark), identities on fixed categorical slots
RAMP5 = ['#9cc5f2', '#5fa2ea', '#257de0', '#1757a6', '#0b2f5e']
RAMP3 = ['#5fa2ea', '#257de0', '#0b2f5e']
CAT = ['#257de0', '#f47230', '#00b894']
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'


# ------------------------------------------------------------------------------------------ geometry
def inverse(T, xy):
    """M3 -> pad frame (inverse of p2_align.Transform.apply)."""
    return ((np.asarray(xy) - T.m3_mean) / T.s) @ T.R + T.pad_mean


def _grow(q, d):
    """Tiles (n, 4, 2) with every corner moved d mm away from the tile centre."""
    c = q.mean(1, keepdims=True); v = q - c
    return c + v * (1 + d / np.linalg.norm(v, axis=2, keepdims=True))


def signed_distance_pad(xy, live_q, dead_q, res=0.2, grow=0.15):
    """Signed distance [mm] to the live-area boundary in the PAD frame (+ inside): the stage-34 definition
    (union of the live tiles minus the dropped tiles, rasterised at res), without the M3 transform, and
    with the tile corners pushed out by `grow` mm so that the 0.07 mm inter-pad gaps cannot open one-pixel
    holes in the raster (they do in stage 34: see summary.txt)."""
    from PIL import Image, ImageDraw
    from scipy.ndimage import distance_transform_edt
    if grow:
        live_q = _grow(live_q, grow)
        dead_q = _grow(dead_q, grow) if len(dead_q) else dead_q
    lo = live_q.reshape(-1, 2).min(0) - 30; hi = live_q.reshape(-1, 2).max(0) + 30
    W, H = ((hi - lo) / res).astype(int) + 1
    im = Image.new('1', (int(W), int(H)), 0); dr = ImageDraw.Draw(im)
    for q in live_q:
        dr.polygon([tuple(p) for p in (q - lo) / res], fill=1)
    for q in dead_q:
        dr.polygon([tuple(p) for p in (q - lo) / res], fill=0)
    m = np.array(im, bool)
    sd = np.where(m, distance_transform_edt(m) * res, -distance_transform_edt(~m) * res)
    ij = ((np.asarray(xy) - lo) / res).astype(int)
    ok = (ij[:, 0] >= 0) & (ij[:, 0] < W) & (ij[:, 1] >= 0) & (ij[:, 1] < H)
    out = np.full(len(xy), -99.0); out[ok] = sd[ij[ok, 1], ij[ok, 0]]
    return out


def lattice_points(la, lo, hi, margin=15.0):
    ii = np.arange(-250, 251)
    I, J = np.meshgrid(ii, ii)
    L = la['origin'] + I.ravel()[:, None] * la['a1'] + J.ravel()[:, None] * la['a2']
    return L[(L > lo - margin).all(1) & (L < hi + margin).all(1)]


def big_pillars_pad(cfg, T):
    """Big pillars in the pad frame: fitted centre and R_eff of stage 41 (big_pillars.csv, M3 frame) where a
    fit exists, Gerber position + mean fitted shift and mean R_eff otherwise."""
    pil = pmap.load_pillars(cfg.MASK_GBR_PATH)
    gb = pil[pil.big][['x', 'y']].to_numpy(float) if len(pil) else np.empty((0, 2))
    f = os.path.join(cfg.out_dir('41_pillar_lattice'), 'big_pillars.csv')
    if not len(gb) or not os.path.isfile(f):
        return pd.DataFrame(columns=['x', 'y', 'R', 'fitted'])
    B = pd.read_csv(f)
    fit = inverse(T, np.column_stack([B.x_gerber + B.dx, B.y_gerber + B.dy]))
    ger = inverse(T, B[['x_gerber', 'y_gerber']].to_numpy())
    shift = (fit - ger).mean(0)
    rows = []
    for g_ in gb:
        j = int(np.argmin(np.hypot(*(ger - g_).T)))
        if np.hypot(*(ger[j] - g_)) < 0.5:
            rows.append(dict(x=fit[j, 0], y=fit[j, 1], R=float(B.R[j]), fitted=True))
        else:
            rows.append(dict(x=g_[0] + shift[0], y=g_[1] + shift[1], R=float(B.R.mean()), fitted=False))
    return pd.DataFrame(rows)


class Geo:
    """Board-fixed geometry of a chamber in the pad frame."""

    def __init__(self, ref_key, with_pillars=True):
        _, _, g, cfg = sc.load(ref_key)
        self.cfg, self.g, self.key = cfg, g, ref_key
        d34 = cfg.out_dir('34_clustering_matching')
        A = np.load(f'{d34}/alignment.npz')
        self.T = cm.make_T(g, R=A['R'], s=A['s'], pad_mean=A['pad_mean'], m3_mean=A['m3_mean'])
        self.sigma_point = float(A['sigma_point'])
        lo, hi = g['pad_xy'].min(0), g['pad_xy'].max(0)
        f = os.path.join(cfg.out_dir('41_pillar_lattice'), 'lattice_pad.npz')
        self.la = dict(np.load(f)) if (with_pillars and os.path.isfile(f)) else None
        self.ltree = cKDTree(lattice_points(self.la, lo, hi)) if self.la is not None else None
        self.big = big_pillars_pad(cfg, self.T) if with_pillars else pd.DataFrame(columns=['x', 'y', 'R', 'fitted'])
        f = os.path.join(cfg.out_dir('49_deform_decomposition'), 'pads.csv')
        self.pads = pd.read_csv(f).set_index('channel_id') if os.path.isfile(f) else None
        if self.pads is not None:
            v = self.pads.lnG.dropna()
            self.lng_edges = np.percentile(v, [100 / 3, 200 / 3])
        else:
            self.lng_edges = np.array([np.nan, np.nan])

        self.pad_median = None      # median a_near of the found tracks per pad (set from the reference run)

    def sd(self, xy):
        return signed_distance_pad(xy, self.g['tile_verts'], self.g['dead_verts'])

    def set_pad_median(self, T, min_n=10):
        D = T[denom(T) & (T.a_near >= 28.0).to_numpy()]
        g_ = D.groupby('channel_id').a_near.agg(['median', 'size'])
        self.pad_median = g_['median'][g_['size'] >= min_n]
        T['pad_median'] = self.pad_median.reindex(T.channel_id).to_numpy()
        T['a_rel'] = T.a_near / T.pad_median


# ------------------------------------------------------------------------------------------ track table
def _first(df, by, ascending):
    return df.sort_values(['eventId', by], ascending=[True, ascending], kind='stable').drop_duplicates('eventId').set_index('eventId')


def _nth(df, by, n=1):
    s = df.sort_values(['eventId', by], ascending=[True, False], kind='stable')
    return s[s.groupby('eventId').cumcount() == n].set_index('eventId')


def build_tracks(R, WF, geo, label, meta=None, L=None):
    """One row per M3 track from a stage-43 / stage-51 waveform table."""
    R = R.reset_index(drop=True).copy()
    R['row'] = np.arange(len(R))
    R['imax'] = WF.argmax(1)
    trk = R.xp.notna().to_numpy()
    if 'good' not in R:
        R['good'] = True
    # in-time window: contiguous range of the peak sample of clean hit pads under good tracks (bins above
    # 0.2 % of the modal bin), +- 1 sample
    h = (trk & R.is_hit & R.near_track & (R.d_trk < R_VMM) & (R.peak > 150) & ~R.saturated & R.good).to_numpy()
    lo, hi = 6, 9
    if h.sum() > 50:
        bc = np.bincount(R.imax.to_numpy()[h], minlength=WF.shape[1]); mo = int(bc.argmax()); lo = hi = mo
        while lo > 0 and bc[lo - 1] > 0.002 * bc[mo]:
            lo -= 1
        while hi < len(bc) - 1 and bc[hi + 1] > 0.002 * bc[mo]:
            hi += 1
    lo, hi = max(int(lo) - 1, 0), min(int(hi) + 1, WF.shape[1] - 1)
    R['aw'] = WF[:, lo:hi + 1].max(1)
    R['t_smp'] = R.imax * 60.0 + R.ftst * 10.0
    Rt = R[trk]
    N = Rt[Rt.near_track]

    base = ['eventId', 'xp', 'yp', 'tx_p', 'ty_p', 'good'] + [c for c in ('theta', 'sd', 't_h') if c in R]
    T = Rt.drop_duplicates('eventId')[base].set_index('eventId')
    if 'theta' not in T:
        T['theta'] = np.degrees(np.arctan(np.hypot(T.tx_p, T.ty_p)))
    T['tan_theta'] = np.tan(np.radians(T.theta))
    sd_pad = geo.sd(T[['xp', 'yp']].to_numpy())
    if 'sd' in T:
        T['sd_pad'] = sd_pad
    else:
        T['sd'] = sd_pad
    if 't_h' not in T:
        T['t_h'] = np.nan

    # pad under the track = nearest live pad centre; distance to the boundary with the second nearest
    u = _first(N, 'd_trk', True)
    T['channel_id'] = u.channel_id; T['connector_N'] = u.connector_N
    T['pad_cx'] = u.pad_cx; T['pad_cy'] = u.pad_cy; T['d_u'] = u.d_trk
    T['a_under'] = u.peak; T['aw_under'] = u.aw; T['rms_under'] = u.rms; T['is_hit_under'] = u.is_hit
    T['imax_under'] = u.imax; T['sat_under'] = u.saturated
    s2 = N.sort_values(['eventId', 'd_trk'], kind='stable')
    u2 = s2[s2.groupby('eventId').cumcount() == 1].set_index('eventId')
    sep = np.hypot(u2.pad_cx - T.pad_cx.reindex(u2.index), u2.pad_cy - T.pad_cy.reindex(u2.index))
    T['ch_under2'] = u2.channel_id
    T['d_bnd'] = (u2.d_trk ** 2 - T.d_u.reindex(u2.index) ** 2) / (2 * sep)   # distance to the bisector of the two centres

    # largest / second largest pad within 22 mm, counts above thresholds
    a1 = _first(N, 'peak', False)
    T['a_near'] = a1.peak; T['ch_near'] = a1.channel_id; T['d_near'] = a1.d_trk
    T['imax_near'] = a1.imax; T['t_near'] = a1.t_smp; T['sat_near'] = a1.saturated; T['row_near'] = a1.row
    a2 = _nth(N, 'peak', 1)
    T['a2_near'] = a2.peak; T['ch2_near'] = a2.channel_id; T['d2_near'] = a2.d_trk
    gb = N.groupby('eventId')
    T['n_near'] = gb.size()
    for t in N_THR:
        T[f'n{t:.0f}'] = (N.peak >= t).groupby(N.eventId).sum()
    T['n_hit_near'] = gb.is_hit.sum()
    T['is_hit_near'] = gb.is_hit.any()
    w1 = _first(N, 'aw', False)
    T['aw_near'] = w1.aw; T['chw_near'] = w1.channel_id
    T['aw2_near'] = _nth(N, 'aw', 1).aw
    # within the VMM search radius
    N14 = N[N.d_trk <= R_VMM]
    b1 = _first(N14, 'peak', False)
    T['a_r14'] = b1.peak; T['ch_r14'] = b1.channel_id
    T['aw_r14'] = N14.groupby('eventId').aw.max()
    T['is_hit_r14'] = N14.groupby('eventId').is_hit.any()
    # anywhere in the event (hit pads anywhere + the near pads)
    c1 = _first(Rt, 'peak', False)
    T['a_any'] = c1.peak; T['ch_any'] = c1.channel_id; T['d_any'] = c1.d_trk
    T['imax_any'] = c1.imax; T['sat_any'] = c1.saturated
    T['aw_any'] = Rt.groupby('eventId').aw.max()
    T['is_hit_any'] = Rt.groupby('eventId').is_hit.any()
    F = Rt[Rt.d_trk > R_NEAR]
    f1 = _first(F, 'peak', False)
    T['a_far'] = f1.peak; T['d_far'] = f1.d_trk
    T['n_hit_event'] = Rt.groupby('eventId').is_hit.sum()
    T['intime_near'] = (T.imax_near >= lo) & (T.imax_near <= hi)
    T['intime_any'] = (T.imax_any >= lo) & (T.imax_any <= hi)
    # parabola-interpolated peak time of the largest near pad (p2_deform convention, ns after the trigger)
    ok = T.row_near.notna()
    rows = T.row_near[ok].astype(int).to_numpy()
    T['t_pk_near'] = np.nan
    if len(rows):
        T.loc[ok, 't_pk_near'] = pdf.features(WF[rows], R.ftst.to_numpy()[rows]).t_pk.to_numpy()
    T = T.drop(columns='row_near')
    for c in ('a_far',):
        T[c] = T[c].fillna(0.0)
    for c in ('is_hit_near', 'is_hit_r14', 'is_hit_any', 'is_hit_under', 'sat_near', 'sat_any', 'sat_under'):
        T[c] = T[c].fillna(False).astype(bool)
    for c in ('a2_near', 'aw2_near'):
        T[c] = T[c].where(T[c].notna() | T.a_near.isna(), 0.0)
    T['shared'] = (T.aw2_near > SHARE_FRAC * T.a_near) & (T.aw2_near > SHARE_MIN)

    # pillars and the stage-49 map
    xy = T[['xp', 'yp']].to_numpy()
    T['d_sp'] = geo.ltree.query(xy)[0] if geo.ltree is not None else np.nan
    if len(geo.big):
        db, jb = cKDTree(geo.big[['x', 'y']].to_numpy()).query(xy)
        T['d_bp'] = db; T['i_bp'] = jb; T['R_bp'] = geo.big.R.to_numpy()[jb]
        T['near_bp'] = db < T.R_bp + BIGP_RING
    else:
        T['d_bp'] = np.nan; T['i_bp'] = -1; T['R_bp'] = np.nan; T['near_bp'] = False
    for c in ('gap', 'gclass', 'lnG', 'E_loc'):
        T[c] = geo.pads[c].reindex(T.channel_id).to_numpy() if geo.pads is not None and c in geo.pads else np.nan
    T['g3'] = np.where(T.lnG.notna(), np.digitize(T.lnG, geo.lng_edges), np.nan)
    T['pad_median'] = geo.pad_median.reindex(T.channel_id).to_numpy() if geo.pad_median is not None else np.nan
    T['a_rel'] = T.a_near / T.pad_median
    T['dataset'] = label
    for k, v in (meta or {}).items():
        T[k] = v
    T['win_lo'], T['win_hi'] = lo, hi
    if L is not None:
        nh = N[~N.is_hit & N.good]
        L.append(f'{label}: {len(T):,} tracks with a stored row; in-time window samples {lo}-{hi} '
                 f'({lo*60}-{hi*60+50} ns after the trigger), from {int(h.sum()):,} clean hit pads; '
                 f'non-hit near pads (n {len(nh):,}): full-window max median {nh.peak.median():.1f}, 99 % {nh.peak.quantile(.99):.1f}, '
                 f'99.9 % {nh.peak.quantile(.999):.1f} ADC, fraction >= 28 ADC {100*(nh.peak >= 28).mean():.3f} %; '
                 f'in-window max median {nh.aw.median():.1f}, 99.9 % {nh.aw.quantile(.999):.1f} ADC; '
                 f'noise rms (median over pads under tracks) {T.rms_under.median():.2f} ADC')
    return T.reset_index()


def denom(T, col='sd'):
    return np.array(T.good & (T[col] >= SD_MIN) & T.channel_id.notna() & T.a_near.notna(), dtype=bool)


# ------------------------------------------------------------------------------------------ spectra
def spec(a, grid=THR_GRID):
    """L(thr) = fraction below thr, and the median of the values >= thr."""
    a = np.sort(np.nan_to_num(np.asarray(a, float), nan=0.0)); n = len(a)
    if n == 0:
        return np.full(len(grid), np.nan), np.full(len(grid), np.nan)
    k = np.searchsorted(a, grid, side='left')
    lo_ = np.clip((k + n - 1) // 2, 0, n - 1); hi_ = np.clip((k + n) // 2, 0, n - 1)
    med = np.where(k < n, 0.5 * (a[lo_] + a[hi_]), np.nan)
    return k / n, med


def thr_at_x(a, x):
    """Threshold [ADC] at which thr / median(a | a >= thr) = x (fine grid, monotonic)."""
    g = np.arange(10.0, 1500.0, 1.0)
    _, med = spec(a, g)
    return float(np.interp(x, g / med, g))


def splits(D, geo):
    """name -> [(class label, mask)] on a denominator table D."""
    tt, th = D.tan_theta.to_numpy(), D.theta.to_numpy()
    S = {'all': [('all', np.ones(len(D), bool))]}
    S['tan_theta'] = [(f'tan {a:g}-{b:g}' if b < 9 else f'tan > {a:g}', (tt >= a) & (tt < b)) for a, b in TAN_BINS]
    S['theta_deg'] = [(f'{a}-{b} deg' if b < 90 else f'> {a} deg', (th >= a) & (th < b)) for a, b in DEG_BINS]
    if D.d_sp.notna().any():
        d = D.d_sp.to_numpy()
        S['d_small_pillar'] = [(f'{a:g}-{b:g} mm' if b < 9 else f'> {a:g} mm', (d >= a) & (d < b)) for a, b in DSP_BINS]
        S['d_small_pillar_vertical'] = [(f'{a:g}-{b:g} mm, tan < 0.1' if b < 9 else f'> {a:g} mm, tan < 0.1',
                                         (d >= a) & (d < b) & (tt < 0.1)) for a, b in DSP_BINS]
        S['big_pillar'] = [('in a big-pillar zone', D.near_bp.to_numpy()), ('outside', ~D.near_bp.to_numpy())]
    if D.gclass.notna().any():
        S['gap_class'] = [(GAP_NAMES[i], (D.gclass == i).to_numpy()) for i in range(4)]
        S['lnG_tercile'] = [(n_, (D.g3 == i).to_numpy()) for i, n_ in enumerate(['low gain', 'mid gain', 'high gain'])]
    S['sharing'] = [('single pad', ~D.shared.to_numpy()), ('shared (2nd > 20 %)', D.shared.to_numpy())]
    db = D.d_bnd.to_numpy()
    S['d_pad_boundary'] = [('< 1 mm from the boundary', db < 1), ('1-3 mm', (db >= 1) & (db < 3)), ('> 3 mm', db >= 3)]
    return S


def spectra_rows(T, geo, label, which=None):
    rows = []
    ok = denom(T)
    for sample, sel in (('conn3-5', ok & T.connector_N.isin(VMM_CONN).to_numpy()), ('all_conn', ok)):
        D = T[sel]
        if len(D) < 30:
            continue
        _, medref = spec(D.a_near)
        med28 = float(np.median(D.a_near[D.a_near >= 28.0]))
        for name, classes in splits(D, geo).items():
            if which is not None and name not in which:
                continue
            for cl, m in classes:
                d = D[m]
                if len(d) < 20:
                    continue
                Ln, med = spec(d.a_near); L14, _ = spec(d.a_r14); La, _ = spec(d.a_any); Lu, _ = spec(d.a_under)
                Lwn, _ = spec(d.aw_near); Lwa, _ = spec(d.aw_any)
                ar = np.sort(d.a_rel.dropna().to_numpy())
                Lpo = np.searchsorted(ar, THR_GRID / med28, side='left') / len(ar) if len(ar) >= 20 else np.full(len(THR_GRID), np.nan)
                rows.append(pd.DataFrame({
                    'dataset': label, 'sample': sample, 'split': name, 'cls': cl, 'n': len(d), 'thr': THR_GRID,
                    'x_ref': THR_GRID / medref, 'x_cls': THR_GRID / med, 'L_near': Ln, 'L_r14': L14, 'L_any': La,
                    'L_under': Lu, 'Lw_near': Lwn, 'Lw_any': Lwa, 'L_padown': Lpo,
                    'e_near': np.sqrt(Ln * (1 - Ln) / len(d))}))
    return rows


def accidentals(R, T, sel, grid, shifts=(1, 2, 3, 5, 8, 13)):
    """Event mixing: each selected track against the DREAM hit pads of another tracked event (shifted by
    k tracked events). Returns P(a mixed pad >= thr within 22 mm), the same within 14.4 mm."""
    ok = T.good.to_numpy()
    ev = T.eventId.to_numpy()[ok]; xy = T[['xp', 'yp']].to_numpy()[ok]; s_ = sel[ok]
    order = np.argsort(ev); ev, xy, s_ = ev[order], xy[order], s_[order]
    H = R[R.is_hit.to_numpy() & R.eventId.isin(ev).to_numpy()]
    p = np.searchsorted(ev, H.eventId.to_numpy())
    hx, hy, hp = H.pad_cx.to_numpy(), H.pad_cy.to_numpy(), H.peak.to_numpy()
    n = len(ev)
    k22 = np.zeros(len(grid)); k14 = np.zeros(len(grid)); tot = 0
    for sh in shifts:
        q = (p - sh) % n
        d = np.hypot(hx - xy[q, 0], hy - xy[q, 1])
        for r, acc in ((R_NEAR, k22), (R_VMM, k14)):
            m = s_[q] & (d <= r)
            amax = np.zeros(n); np.maximum.at(amax, q[m], hp[m])
            a = np.sort(amax[s_])
            acc += len(a) - np.searchsorted(a, grid, side='left')
        tot += int(s_.sum())
    return k22 / tot, k14 / tot


# ------------------------------------------------------------------------------------------ anatomy / budget
def budget(D, lost_near, lost_any):
    """Loss budget [fraction of the denominator] in the categories of the pillar audit (definitions in
    summary.txt). The four rows add up to lost_near.mean()."""
    n = len(D)
    bp = D.near_bp.to_numpy(); th = D.theta.to_numpy(); far = (D.d_sp >= DSP_FAR).to_numpy()
    distant = (lost_near & ~lost_any).sum() / n
    L = lost_any
    r_out = L[~bp].mean() if (~bp).any() else 0.0
    big = (L[bp].sum() - bp.sum() * r_out) / n
    small, tail = 0.0, bp.sum() * r_out / n
    for a, b in DEG_BINS:
        k = ~bp & (th >= a) & (th < b)
        if not k.any():
            continue
        kf = k & far
        r_far = L[kf].mean() if kf.sum() > 0 else L[k].mean()
        small += (L[k].sum() - k.sum() * r_far) / n
        tail += k.sum() * r_far / n
    return dict(total=lost_near.mean(), small_pillars=small, big_pillars=big, tail_far=tail, distant=distant,
                nothing_anywhere=lost_any.mean())


def budget_boot(D, lost_near, lost_any, nb=200):
    b0 = budget(D, lost_near, lost_any)
    n = len(D); res = {k: [] for k in b0}
    Dn = D[['near_bp', 'theta', 'd_sp']].reset_index(drop=True)
    for _ in range(nb):
        i = RNG.integers(0, n, n)
        b = budget(Dn.iloc[i], lost_near[i], lost_any[i])
        for k in b:
            res[k].append(b[k])
    return b0, {k: float(np.std(v)) for k, v in res.items()}


def anatomy_row(D, m, name, thr):
    d = D[m]
    r = dict(set=name, thr_adc=thr, n=int(m.sum()), pct_of_tracks=100 * m.mean())
    if not len(d):
        return r
    f = lambda v: 100 * float(np.mean(v))   # noqa: E731
    r.update(sp_lt_0p5=f(d.d_sp < 0.5), sp_lt_1p0=f(d.d_sp < 1.0), sp_gt_1p25=f(d.d_sp >= DSP_FAR),
             big_pillar_zone=f(d.near_bp), thin_gap=f(d.gclass == 0), nominal_gap=f(d.gclass == 1),
             thick_gap=f(d.gclass >= 2), low_gain=f(d.g3 == 0), mid_gain=f(d.g3 == 1), high_gain=f(d.g3 == 2),
             shared=f(d.shared), bnd_lt_1mm=f(d.d_bnd < 1.0),
             sum2_ge_thr=f(d.a_near + d.a2_near >= thr) if np.isfinite(thr) else np.nan,
             pad_elsewhere_ge_thr=f(d.a_far >= max(thr, 28.0)) if np.isfinite(thr) else f(d.is_hit_any & ~d.is_hit_near),
             out_of_time_max=f(~d.intime_near), median_a_near=float(d.a_near.median()),
             median_theta=float(d.theta.median()))
    for a, b in TAN_BINS:
        r[(f'tan_{a:g}_{b:g}' if b < 9 else f'tan_gt_{a:g}').replace('.', 'p')] = f((d.tan_theta >= a) & (d.tan_theta < b))
    return r


def logit_fit(X, y):
    """Plain logistic regression (maximum likelihood); returns coefficients and errors (intercept first)."""
    from scipy.optimize import minimize
    X = np.column_stack([np.ones(len(X)), X]).astype(float); y = np.asarray(y, float)
    f = lambda b: -(y * (X @ b) - np.logaddexp(0, X @ b)).sum()     # noqa: E731
    g = lambda b: -(X.T @ (y - 1 / (1 + np.exp(-(X @ b)))))          # noqa: E731
    r = minimize(f, np.zeros(X.shape[1]), jac=g, method='BFGS')
    pr = 1 / (1 + np.exp(-(X @ r.x)))
    cov = np.linalg.inv((X * (pr * (1 - pr))[:, None]).T @ X)
    return r.x, np.sqrt(np.diag(cov))


LOGIT_NAMES = ['const', 'small pillar < 0.5 mm', 'small pillar 0.5-1.0 mm', 'ln G (per e-fold)', 'ln(gap / 4 mm)',
               'tan(theta)', '< 1 mm of the pad boundary']


def logit_table(D, thr_ref):
    Dn = D[~D.near_bp.to_numpy() & D.lnG.notna().to_numpy() & D.gap.notna().to_numpy()]
    X = np.column_stack([Dn.d_sp < 0.5, (Dn.d_sp >= 0.5) & (Dn.d_sp < 1.0), Dn.lnG, np.log(Dn.gap / 4.0), Dn.tan_theta,
                         Dn.d_bnd < 1.0]).astype(float)
    rows = []
    targets = [('lost by DREAM (no hit pad within 22 mm)', ~Dn.is_hit_near.to_numpy())]
    for x, t in thr_ref.items():
        targets.append((f'lost at x = {x:g}', (Dn.a_near < t).to_numpy()))
        targets.append((f'kept by DREAM, lost at x = {x:g}', (Dn.a_near < t).to_numpy() & Dn.is_hit_near.to_numpy()))
    for nm, y in targets:
        b, e = logit_fit(X, y)
        r = dict(target=nm, n=len(Dn), n_lost=int(y.sum()))
        for n_, v, s_ in zip(LOGIT_NAMES, b, e):
            r[n_] = v; r['e ' + n_] = s_
        rows.append(r)
    return pd.DataFrame(rows)


DSP_PROF = [(0, 0.5), (0.5, 1.0), (1.0, 1.25), (1.25, 1.5), (1.5, 2.0)]


def pillar_profile(D, thr_ref, sample):
    """Median amplitude and loss vs distance to the nearest small pillar and angle (outside the big-pillar zones)."""
    rows = []
    X = D[~D.near_bp.to_numpy()]
    for lo, hi in DSP_PROF:
        for a, b in DEG_BINS + [(0, 90)]:
            d = X[(X.d_sp >= lo) & (X.d_sp < hi) & (X.theta >= a) & (X.theta < b)]
            if len(d) < 10:
                continue
            r = dict(sample=sample, d_sp_lo=lo, d_sp_hi=hi, th_lo=a, th_hi=b, n=len(d), median_a_near=float(d.a_near.median()),
                     dream_nohit=100 * float((~d.is_hit_near).mean()))
            for x, t in thr_ref.items():
                r[f'L_x{x:.2f}'] = 100 * float((d.a_near < t).mean())
            rows.append(r)
    return rows


# ------------------------------------------------------------------------------------------ per pad
def pad_table(T, geo, thr_x, med_ch):
    ok = denom(T)
    D = T[ok].copy()
    D['found'] = D.a_near >= 28.0
    rows = []
    for ch, d in D.groupby('channel_id'):
        a = d.a_near.to_numpy()
        fa = a[a >= 28.0]
        med_pad = float(np.median(fa)) if len(fa) >= 5 else np.nan
        r = dict(channel_id=int(ch), connector_N=int(d.connector_N.iloc[0]), pad_cx=d.pad_cx.iloc[0], pad_cy=d.pad_cy.iloc[0],
                 n_tracks=len(d), k_dream_nohit=int((~d.is_hit_near).sum()), dream_nohit=float((~d.is_hit_near).mean()),
                 k_dream_nohit_any=int((~d.is_hit_any).sum()), dream_nohit_any=float((~d.is_hit_any).mean()),
                 k_below_28=int((a < 28).sum()), median_a_near=float(np.median(a)), q10_a_near=float(np.quantile(a, 0.10)),
                 median_a_found=med_pad, mean_theta=float(d.theta.mean()), frac_sp_lt_0p5=float((d.d_sp < 0.5).mean()),
                 frac_big_pillar=float(d.near_bp.mean()))
        for x, t in thr_x.items():
            tag = f'x{x:.2f}'.replace('.', 'p')
            r[f'k_loss_{tag}'] = int((a < t).sum()); r[f'loss_{tag}'] = float((a < t).mean())
            r[f'k_loss_any_{tag}'] = int((d.a_any < t).sum())
            tp = t * med_pad / med_ch if np.isfinite(med_pad) else np.nan
            r[f'thr_own_{tag}'] = tp
            r[f'loss_own_{tag}'] = float((a < tp).mean()) if np.isfinite(tp) else np.nan
        rows.append(r)
    P = pd.DataFrame(rows)
    if geo.pads is not None:
        for c in ('gap', 'gclass', 'lnG', 'E_loc', 'amp_med'):
            if c in geo.pads:
                P[c] = geo.pads[c].reindex(P.channel_id).to_numpy()
    return P.sort_values(['connector_N', 'channel_id']).reset_index(drop=True)


def outside_denominator(cfg, live_ids):
    """Pads of the VMM-stand connectors that are NOT in the bench denominator."""
    full = pmap.build_channel_table(cfg.run_config_path, cfg.MAP_CSV_PATH, det_type=cfg.DET_TYPE, det_name=cfg.DET_NAME,
                                    strategy='reverse', strategy_overrides=cfg.STRATEGY_OVERRIDES)
    full = full[full['mapped']].drop_duplicates('channel_id') if 'mapped' in full else full
    dead = set(cfg.DEAD_CHANNELS) - set(cfg.SHORTED_CHANNELS)
    out = full[~full.channel_id.isin(live_ids)].copy()
    fc = list(zip(out.feu.astype(int), out.channel.astype(int)))
    out['reason'] = ['unplugged connector' if int(c) in cfg.DEAD_CONNECTORS else
                     'shorted group' if k in set(cfg.SHORTED_CHANNELS) else
                     'dead pin row (FEU 6 even 384-446)' if (k in dead and k[0] == 6 and 384 <= k[1] <= 446) else
                     'dead / floating pad' if k in dead else 'other'
                     for k, c in zip(fc, out.connector_N)]
    return full, out[['channel_id', 'connector_N', 'feu', 'channel', 'pad_cx', 'pad_cy', 'reason']]


# ------------------------------------------------------------------------------------------ per-dataset summary
def dataset_row(T, label, thr_ref, sample='conn3-5', extra=None, col='sd'):
    ok = denom(T, col)
    if sample == 'conn3-5':
        ok &= T.connector_N.isin(VMM_CONN).to_numpy()
    D = T[ok]
    n = len(D)
    r = dict(dataset=label, sample=sample, n=n)
    r.update(extra or {})
    if n < 30:
        return r
    a = D.a_near.to_numpy()
    r['median_found'] = float(np.median(a[a >= 28])); r['q80_all'] = float(np.quantile(a, 0.8))
    r['dream_nohit_near'] = 100 * float((~D.is_hit_near).mean()); r['dream_nohit_any'] = 100 * float((~D.is_hit_any).mean())
    r['below_28'] = 100 * float((a < 28).mean())
    for x in X_LIST:
        t = thr_at_x(a, x)
        meas = t >= 28.0            # below the DREAM 5 sigma the full-window maximum is noise: not measurable
        r[f'thr_x{x:.2f}'] = t; r[f'L_x{x:.2f}'] = 100 * float((a < t).mean()) if meas else np.nan
        r[f'Lany_x{x:.2f}'] = 100 * float((D.a_any < t).mean()) if meas else np.nan
    for x, t in thr_ref.items():
        r[f'L_ref{t:.0f}'] = 100 * float((a < t).mean())
    for t in THR_ABS[1:]:
        r[f'L_{t:.0f}adc'] = 100 * float((a < t).mean())
    r['err_L20'] = 100 * float(np.sqrt(0.12 * 0.88 / n))
    return r


# ------------------------------------------------------------------------------------------ figure
def _style(ax, xlabel, ylabel, title):
    ax.set_xlabel(xlabel, color=INK2, fontsize=8); ax.set_ylabel(ylabel, color=INK2, fontsize=8)
    ax.set_title(title, color=INK, fontsize=9, loc='left')
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.tick_params(colors=INK2, labelsize=7, length=2)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color(GRID)


def figure(S, ST, thr_ref, med_ref, out):
    fig, axs = plt.subplots(3, 3, figsize=(15.5, 12.5))
    ref = S[(S.dataset == 'long') & (S['sample'] == 'conn3-5')]
    a_ = ref[ref.split == 'all']
    ax = axs[0, 0]
    for col, lab, c in (('L_near', 'no pad >= thr within 22 mm', CAT[0]), ('L_r14', 'within 14.4 mm (VMM radius)', CAT[1]),
                        ('L_any', 'no pad >= thr anywhere in the event', CAT[2])):
        ax.plot(a_.thr, 100 * a_[col], color=c, lw=2, label=lab)
    for x, t in thr_ref.items():
        ax.axvline(t, color=INK2, lw=0.7, ls=':'); ax.text(t, 0.5, f' x={x:g}', rotation=90, fontsize=7, color=INK2, va='bottom')
    ax.set_xscale('log'); ax.set_ylim(0, None)
    _style(ax, 'threshold [ADC]  (DREAM 5 sigma = 28)', 'tracks lost [%]',
           f'Long run 25 Nov, connectors 3-5 (n {int(a_.n.iloc[0]):,}); median {med_ref:.0f} ADC')
    ax.legend(frameon=False, fontsize=7.5, loc='upper left')

    def panel(ax, split, title, ramp, xmax=0.4, src=ref):
        d = src[src.split == split]
        cls = list(dict.fromkeys(d.cls))
        cols = ramp if len(cls) <= len(ramp) else RAMP5
        for i, cl in enumerate(cls):
            e = d[d.cls == cl]
            ax.plot(e.x_ref, 100 * e.L_near, color=cols[min(i, len(cols) - 1)], lw=2, label=f'{cl} (n {int(e.n.iloc[0]):,})')
        ax.set_xlim(0.02, xmax); ax.set_ylim(0, None)
        k = d.x_ref <= xmax
        if k.any():
            ax.set_ylim(0, 105 * d.L_near[k].max())
        _style(ax, 'x = threshold / chamber median of the found', 'tracks lost [%]', title)
        ax.legend(frameon=False, fontsize=7.5, loc='upper left')
    panel(axs[0, 1], 'tan_theta', 'by track angle (VMM-stand bins)', RAMP5)
    panel(axs[0, 2], 'd_small_pillar', 'by distance to the nearest small pillar (3 mm lattice)', RAMP3[::-1])
    panel(axs[1, 0], 'gap_class', 'by drift-gap class of the pad (stage 49, dry-gas mm)', RAMP5[1:])
    panel(axs[1, 1], 'lnG_tercile', 'by intrinsic-gain tercile of the pad (stage 49 lnG)', RAMP3[::-1])
    panel(axs[1, 2], 'd_pad_boundary', 'by distance of the track to the pad boundary', RAMP3[::-1])

    ax = axs[2, 0]
    for lab, nm, c in (('long', 'long run 25 Nov 430/730', CAT[0]), ('align', 'alignment run 24 Nov 430/730', CAT[1]),
                       ('drift_430_730', 'drift-scan point 24 Nov 430/730', CAT[2])):
        d = S[(S.dataset == lab) & (S['sample'] == 'all_conn') & (S.split == 'all')]
        if len(d):
            ax.plot(d.x_cls, 100 * d.L_near, color=c, lw=2, label=f'{nm} (n {int(d.n.iloc[0]):,})')
    ax.set_xlim(0.02, 0.4); ax.set_ylim(0, 25)
    _style(ax, "x = threshold / the run's own median of the found", 'tracks lost [%]', 'same voltages, two days (all connectors)')
    ax.legend(frameon=False, fontsize=7.5, loc='upper left')

    m = ST[(ST['sample'] == 'all_conn') & ST.kind.isin(['mesh', 'alignment'])].sort_values('v_mesh')
    ax = axs[2, 1]
    for i, x in enumerate(X_LIST):
        ax.plot(m.v_mesh, m[f'L_x{x:.2f}'], 'o-', color=RAMP5[i + 1], lw=2, ms=5, label=f'x = {x:g} (own median)')
    ax.plot(m.v_mesh, m.dream_nohit_near, 's--', color=INK2, lw=1.2, ms=4, label='DREAM hit rule (5 sigma)')
    ax.set_ylim(0, None)
    _style(ax, 'mesh voltage [V] (drift - mesh = 300 V)', 'tracks lost [%]', 'mesh scan 24 Nov: loss at fixed x (all connectors)')
    ax.legend(frameon=False, fontsize=7.5)
    ax = axs[2, 2]
    for i, (x, t) in enumerate(thr_ref.items()):
        ax.plot(m.v_mesh, m[f'L_ref{t:.0f}'], 'o-', color=RAMP5[i + 1], lw=2, ms=5, label=f'{t:.0f} ADC (x = {x:g} on the long run)')
    ax.set_ylim(0, 100)
    _style(ax, 'mesh voltage [V] (drift - mesh = 300 V)', 'tracks lost [%]', 'mesh scan 24 Nov: loss at fixed ADC threshold')
    ax.legend(frameon=False, fontsize=7.5)
    fig.suptitle('det2 on the cosmic bench (DREAM + M3): muons lost by an emulated per-pad threshold; '
                 'tracks >= 2 mm inside the live area, trimmed alignment', fontsize=10, color=INK, x=0.01, ha='left')
    fig.tight_layout(rect=(0, 0, 1, 0.975))
    fig.savefig(f'{out}/spectra.png', dpi=130); plt.close(fig)


# ------------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('ref_key', nargs='?', default='det2_long_repos')
    ap.add_argument('scan_key', nargs='?', default='det2_initial2')
    ap.add_argument('--control', default='det1_long5', help="control chamber key ('' to skip)")
    ap.add_argument('--copy-to', default=DEFAULT_COPY)
    args = ap.parse_args()
    geo = Geo(args.ref_key)
    cfg = geo.cfg; cfs = qa.get_config(args.scan_key)
    out = cfg.out_dir('59_vmm_threshold_emulation')
    L = [f'59_vmm_threshold_emulation: reference {args.ref_key}, scan series {args.scan_key}',
         f'ASSUMPTIONS: denominator = M3 tracks >= {SD_MIN:g} mm inside the live area (dead tiles and outer edge), '
         f'vetoed (spark / burst) events and t_h > {cfg.T_MAX_H} h excluded; alignment = trimmed fit of stage 34 '
         f'(scale {float(geo.T.s):.4f}, plane z from the slope fit, pointing {geo.sigma_point:.2f} mm) for the long run and the '
         f'stage-42/51 series alignment (trimmed, slope-fitted z) for the 24 Nov series; small pillars on the MEASURED '
         f'lattice of stage 41 (pitch {float(geo.la["pitch"]):.3f} mm, pad frame, lattice_pad.npz of {args.ref_key}; NOT the 4 mm Gerber); '
         f'big pillars at the stage-41 fitted centres (R_eff {", ".join(f"{r:.2f}" for r in geo.big.R)} mm; '
         f'{int((~geo.big.fitted.astype(bool)).sum())} unfitted one(s) at Gerber + mean film shift), zone = R_eff + {BIGP_RING:g} mm; '
         f'drift gap / gap class / lnG of the pad under the track from stage 49 of {args.ref_key} (dry-gas mm scale; '
         f'lnG tercile edges {geo.lng_edges[0]:+.3f} / {geo.lng_edges[1]:+.3f}); '
         f'amplitude = largest of the 32 samples (a_*) or largest sample in the in-time window (aw_*); a track is found at thr '
         f'if one pad within {R_NEAR:g} mm (a_near), {R_VMM:g} mm (a_r14) or anywhere (a_any) is >= thr; no clustering, no seed.',
         f'x = thr / median(a_near | a_near >= thr) of the connector 3-5 sample unless stated ("own" = of the dataset itself). '
         f'shared = second pad within {R_NEAR:g} mm has an in-time amplitude > {100*SHARE_FRAC:.0f} % of the first and > {SHARE_MIN:g} ADC.',
         '']

    # ---- 1. track tables -------------------------------------------------------------------------
    R, WF, _ = pdf.load(args.ref_key, with_features=False)
    TL = build_tracks(R, WF, geo, 'long', dict(v_mesh=430, v_drift=730, kind='long', day='11-25'), L)
    geo.set_pad_median(TL)
    gd = TL.good & TL.a_near.notna()
    n34, npd = int((gd & (TL.sd >= SD_MIN)).sum()), int((gd & (TL.sd_pad >= SD_MIN)).sum())
    only_pad = TL[gd & (TL.sd_pad >= SD_MIN) & (TL.sd < SD_MIN)]; only_34 = TL[gd & (TL.sd_pad < SD_MIN) & (TL.sd >= SD_MIN)]
    L.append(f'   LIVE-AREA DISTANCE. The long-run numbers use the stage-34 / stage-43 sd column (as every earlier stage; {n34:,} tracks). '
             f'That raster (0.2 mm, M3 frame) has one-pixel holes along some inter-pad gaps, so its sd is often the distance to a pad '
             f'boundary (median sd of the denominator {TL.sd[gd & (TL.sd >= SD_MIN)].median():.1f} mm) and {len(only_pad):,} good interior tracks '
             f'({100*len(only_pad)/max(npd,1):.1f} %, median {only_pad.d_bnd.median():.2f} mm from a pad boundary) are left out although they are '
             f'>= 2 mm from any dead tile or edge. The column sd_pad is the same definition in the pad frame with the tiles grown by 0.15 mm '
             f'(no holes; {npd:,} tracks, median {TL.sd_pad[gd & (TL.sd_pad >= SD_MIN)].median():.1f} mm; {len(only_34)} tracks the other way, at the 0.2 mm raster). '
             f'The left-out tracks are lost like the others (DREAM no hit {100*(~only_pad.is_hit_near).mean():.2f} %), so no number moves by more than '
             f'0.05 point; the 24 Nov series has no stage-34 sd and uses sd_pad.')
    TL.to_pickle(f'{out}/tracks_long.pkl'); TL.to_csv(f'{out}/tracks_long.csv.gz', index=False)
    tabs = {'long': TL}
    acc_src = {'long': (R, TL)}

    o51 = os.path.abspath(os.path.join(cfs.OUT_BASE, '..', '51_deform_scan_waveforms'))
    subs = [('alignment', 430, 730, cfs.sub_run_dir)]
    for d in sorted(glob.glob(os.path.join(cfs.run_dir, '*_scan_*'))):
        nm = os.path.basename(d)
        try:
            a_, b_ = nm.split('_')[-2:]
            subs.append(('drift' if nm.startswith('drift') else 'mesh', int(a_), int(b_), d))
        except ValueError:
            continue
    if not os.path.isdir(cfs.run_dir):          # raw disk not mounted: take the points from the stage-51 folders
        subs = [('alignment', 430, 730, os.path.join(o51, cfs.SUB_RUN if hasattr(cfs, 'SUB_RUN') else 'alignment_det2_430_730'))]
        for d in sorted(glob.glob(os.path.join(o51, '*_scan_*'))):
            a_, b_ = os.path.basename(d).split('_')[-2:]
            subs.append(('drift' if os.path.basename(d).startswith('drift') else 'mesh', int(a_), int(b_), d))
    missing, scan_tabs = [], []
    live = set(int(c) for c in geo.g['pad_id'])
    for kind, mesh, drift, d in subs:
        f = os.path.join(o51, os.path.basename(d))
        if not os.path.isfile(f'{f}/wf.npy'):
            missing.append(os.path.basename(d)); continue
        Rs = pd.read_pickle(f'{f}/wf_table.pkl'); Ws = np.load(f'{f}/wf.npy')
        extra_ids = set(Rs.channel_id.dropna().astype(int)) - live
        if extra_ids:
            L.append(f'   WARNING {os.path.basename(d)}: {len(extra_ids)} pads not in the live set of {args.ref_key}; rows dropped')
            k = ~Rs.channel_id.isin(extra_ids).to_numpy(); Rs, Ws = Rs[k], Ws[k]
        try:
            et = pa.load_event_times(os.path.join(d, 'm3_tracking_root'))
            Rs = Rs.merge(et, on='eventId', how='left'); Rs['t_h'] = Rs.t_sec / 3600.0; Rs = Rs.drop(columns='t_sec')
        except Exception:
            pass
        lab = 'align' if kind == 'alignment' else f'{kind}_{mesh}_{drift}'
        Tt = build_tracks(Rs, Ws, geo, lab, dict(v_mesh=mesh, v_drift=drift, kind=kind, day='11-24'),
                          L if kind == 'alignment' else None)
        tabs[lab] = Tt
        if kind == 'alignment':
            Tt.to_pickle(f'{out}/tracks_align.pkl'); Tt.to_csv(f'{out}/tracks_align.csv.gz', index=False)
            acc_src['align'] = (Rs, Tt)
        else:
            scan_tabs.append(Tt)
        print(f'{lab}: {len(Tt):,} tracks, {int(denom(Tt).sum()):,} in the denominator', flush=True)
    if scan_tabs:
        pd.concat(scan_tabs, ignore_index=True).to_pickle(f'{out}/tracks_scan.pkl')
    L.append(f'24 Nov series: per-point waveform tables of stage 51 (same extraction rules as stage 43: every hit pad and every '
             f'pad within 22 mm of a track, whatever the amplitude): {len(tabs) - 1} points used'
             + (f'; no table for {", ".join(missing)}' if missing else '') +
             '. Their sd is the pad-frame signed distance (same live-area definition, dropped-pad list identical to the long run).')

    # ---- 2. spectra ------------------------------------------------------------------------------
    rows = spectra_rows(TL, geo, 'long')
    if 'align' in tabs:
        rows += spectra_rows(tabs['align'], geo, 'align')
    S = pd.concat(rows, ignore_index=True)
    rows = []
    for lab, Tt in tabs.items():
        if lab in ('long', 'align'):
            continue
        rows += spectra_rows(Tt, geo, lab, which=('all', 'tan_theta', 'd_small_pillar'))
    SS = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    S.to_csv(f'{out}/spectra.csv', index=False, float_format='%.5g')
    if len(SS):
        SS.to_csv(f'{out}/spectra_scan.csv', index=False, float_format='%.5g')

    ok = denom(TL); c345 = ok & TL.connector_N.isin(VMM_CONN).to_numpy()
    D = TL[c345].reset_index(drop=True)
    a = D.a_near.to_numpy()
    med_found = float(np.median(a[a >= 28]))
    thr_ref = {x: thr_at_x(a, x) for x in X_LIST}
    L += ['', f'CHECK ({args.ref_key}, sd >= 2, good, nearest pad on connectors 3-5): {len(D):,} tracks '
              f'({int(ok.sum()):,} on all connectors); median of the largest pad (a_near >= 28) {med_found:.0f} ADC; '
              f'noise rms {D.rms_under.median():.1f} ADC; saturated largest pad {100*D.sat_near.mean():.2f} %',
          '   thr [ADC]    x     no pad >= thr within 22 mm   within 14.4 mm   anywhere in the event   in-time window (22 mm / anywhere)']
    for t in THR_ABS:
        x = t / np.median(a[a >= t])
        L.append(f'   {t:6.0f}   {x:.3f}   {100*(a < t).mean():6.2f} %                  {100*(D.a_r14.fillna(0) < t).mean():6.2f} %         '
                 f'{100*(D.a_any < t).mean():6.2f} %                {100*(D.aw_near < t).mean():6.2f} / {100*(D.aw_any < t).mean():6.2f} %')
    L.append(f'   DREAM hit rule (peak > 5 sigma of the pad and >= 3 samples > 3 sigma): no hit pad within 22 mm '
             f'{100*(~D.is_hit_near).mean():.2f} %, within 14.4 mm {100*(~D.is_hit_r14).mean():.2f} %, anywhere {100*(~D.is_hit_any).mean():.2f} %')
    L.append('   thresholds at fixed x on this sample: ' + ', '.join(f'x = {x:g}: {t:.0f} ADC' for x, t in thr_ref.items()))

    # angle tables
    arows = []
    for lab in ('long', 'align'):
        if lab not in tabs:
            continue
        Tt = tabs[lab]; okt = denom(Tt)
        for sample, sel in (('conn3-5', okt & Tt.connector_N.isin(VMM_CONN).to_numpy()), ('all_conn', okt)):
            Dd = Tt[sel]
            for name, bins, col in (('tan_theta', TAN_BINS, 'tan_theta'), ('theta_deg', DEG_BINS, 'theta')):
                for lo_, hi_ in bins + [(0, 99)]:
                    d = Dd[(Dd[col] >= lo_) & (Dd[col] < hi_)]
                    if not len(d):
                        continue
                    r = dict(dataset=lab, sample=sample, split=name, lo=lo_, hi=hi_, n=len(d),
                             dream_nohit=100 * (~d.is_hit_near).mean(), dream_nohit_any=100 * (~d.is_hit_any).mean(),
                             below_28=100 * (d.a_near < 28).mean())
                    for x, t in thr_ref.items():
                        r[f'L_x{x:.2f}'] = 100 * (d.a_near < t).mean(); r[f'Lany_x{x:.2f}'] = 100 * (d.a_any < t).mean()
                        r[f'L14_x{x:.2f}'] = 100 * (d.a_r14.fillna(0) < t).mean()
                    r['err_x0.20'] = 100 * np.sqrt(max(r['L_x0.20'], 0.1) / 100 * (1 - r['L_x0.20'] / 100) / len(d))
                    arows.append(r)
    AT = pd.DataFrame(arows); AT.to_csv(f'{out}/loss_by_angle.csv', index=False, float_format='%.4g')
    L += ['', 'INTEGRAL SPECTRUM BY ANGLE (long run, connectors 3-5; common ADC threshold = x times the chamber median of the found; '
              'lost = no pad >= thr within 22 mm) [%]:',
          '   class            n     DREAM rule   ' + '   '.join(f'x={x:g} ({t:.0f})' for x, t in thr_ref.items()) + '   +- (x=0.2)']
    for name in ('tan_theta', 'theta_deg'):
        for _, r in AT[(AT.dataset == 'long') & (AT['sample'] == 'conn3-5') & (AT.split == name)].iterrows():
            cl = 'all' if r.hi == 99 else (f'> {r.lo:g}' if r.hi in (9, 90) else f'{r.lo:g}-{r.hi:g}')
            L.append(f'   {name:9s} {cl:8s} {int(r.n):6d}   {r.dream_nohit:6.2f}     ' +
                     '      '.join(f'{r[f"L_x{x:.2f}"]:6.2f}' for x in X_LIST) + f'      {r["err_x0.20"]:.2f}')
    L.append('   the same with "no pad >= thr ANYWHERE in the event" (a_any; DREAM column = no DREAM hit in the event):')
    for name in ('tan_theta', 'theta_deg'):
        for _, r in AT[(AT.dataset == 'long') & (AT['sample'] == 'conn3-5') & (AT.split == name)].iterrows():
            cl = 'all' if r.hi == 99 else (f'> {r.lo:g}' if r.hi in (9, 90) else f'{r.lo:g}-{r.hi:g}')
            L.append(f'   {name:9s} {cl:8s} {int(r.n):6d}   {r.dream_nohit_any:6.2f}     ' +
                     '      '.join(f'{r[f"Lany_x{x:.2f}"]:6.2f}' for x in X_LIST))
    L.append('   other splits (pillar distance, gap class, gain tercile, sharing) at the same thresholds:')
    refS = S[(S.dataset == 'long') & (S['sample'] == 'conn3-5')]
    for name in ('d_small_pillar', 'd_small_pillar_vertical', 'big_pillar', 'gap_class', 'lnG_tercile', 'sharing', 'd_pad_boundary'):
        for cl in dict.fromkeys(refS[refS.split == name].cls):
            e = refS[(refS.split == name) & (refS.cls == cl)]
            v28 = np.interp(28, e.thr, e.L_near)
            L.append(f'   {name:24s} {cl:28s} n {int(e.n.iloc[0]):6d}   below 28 ADC {100*v28:5.2f}   ' +
                     '   '.join(f'x={x:g}: {100*np.interp(t, e.thr, e.L_near):5.2f}' for x, t in thr_ref.items()))

    # accidentals (event mixing)
    acc_rows = []
    for lab, (Rr, Tt) in acc_src.items():
        okt = denom(Tt)
        for sample, sel in (('conn3-5', okt & Tt.connector_N.isin(VMM_CONN).to_numpy()), ('all_conn', okt)):
            Rg = Rr[Rr.good.to_numpy()] if 'good' in Rr else Rr
            a22, a14 = accidentals(Rg, Tt, sel, THR_GRID)
            acc_rows.append(pd.DataFrame({'dataset': lab, 'sample': sample, 'thr': THR_GRID, 'acc_22mm': a22, 'acc_14mm': a14}))
    AC = pd.concat(acc_rows, ignore_index=True); AC.to_csv(f'{out}/accidentals.csv', index=False, float_format='%.5g')
    acl = AC[(AC.dataset == 'long') & (AC['sample'] == 'conn3-5')]
    L.append('   accidental pads (event mixing: each track against the DREAM hit pads of 6 other tracked events), long run, '
             'connectors 3-5: P(pad >= thr within 22 mm / 14.4 mm) = ' +
             ', '.join(f'{t:.0f} ADC: {100*np.interp(t, acl.thr, acl.acc_22mm):.2f} / {100*np.interp(t, acl.thr, acl.acc_14mm):.2f} %'
                       for t in (28.0,) + tuple(thr_ref.values())) +
             '. The quoted losses are NOT corrected: true loss = quoted / (1 - acc), i.e. +1 % relative at most.')

    # ---- 3. anatomy and budget -------------------------------------------------------------------
    an_rows, b_rows = [], []
    for sample, Dd in (('conn3-5', D), ('all_conn', TL[ok].reset_index(drop=True))):
        aa = Dd.a_near.to_numpy()
        allm = np.ones(len(Dd), bool)
        an_rows.append(dict(sample=sample, **anatomy_row(Dd, allm, 'all tracks (reference composition)', np.nan)))
        dl = ~Dd.is_hit_near.to_numpy()
        an_rows.append(dict(sample=sample, **anatomy_row(Dd, dl, 'lost by DREAM (no hit pad within 22 mm)', np.nan)))
        b0, be = budget_boot(Dd, dl, ~Dd.is_hit_any.to_numpy())
        b_rows.append(dict(sample=sample, threshold='DREAM hit rule', thr_adc=np.nan, n=len(Dd),
                           **{k: 100 * v for k, v in b0.items()}, **{f'e_{k}': 100 * v for k, v in be.items()}))
        for x, t in thr_ref.items():
            ln = aa < t; la_ = Dd.a_any.to_numpy() < t
            an_rows.append(dict(sample=sample, **anatomy_row(Dd, ln, f'lost at x = {x:g} (all)', t)))
            an_rows.append(dict(sample=sample, **anatomy_row(Dd, ln & ~dl, f'kept by DREAM, lost at x = {x:g}', t)))
            b0, be = budget_boot(Dd, ln, la_)
            b_rows.append(dict(sample=sample, threshold=f'x = {x:g}', thr_adc=t, n=len(Dd),
                               **{k: 100 * v for k, v in b0.items()}, **{f'e_{k}': 100 * v for k, v in be.items()}))
    AN = pd.DataFrame(an_rows); AN.to_csv(f'{out}/anatomy.csv', index=False, float_format='%.4g')
    BU = pd.DataFrame(b_rows); BU.to_csv(f'{out}/budget.csv', index=False, float_format='%.4g')
    L += ['', 'ANATOMY OF THE TAIL (long run, connectors 3-5): composition [% of the set] of the tracks a DREAM threshold keeps and a '
              'threshold at x loses, against all tracks and against the DREAM-lost ones',
          '   set                                           n   % of trk | small pillar < 0.5 / < 1.0 / > 1.25 mm | big-pillar zone | '
          'gap thin / nominal / thick | gain low / mid / high | shared | < 1 mm of pad boundary | two largest pads sum >= thr | '
          'pad >= thr elsewhere | tan 0-.1 / .1-.2 / .2-.3 / .3-.4 / > .4 | median a_near']
    for _, r in AN[AN['sample'] == 'conn3-5'].iterrows():
        L.append(f'   {r["set"]:42s} {int(r.n):6d} {r.pct_of_tracks:6.2f} | {r.sp_lt_0p5:5.1f} / {r.sp_lt_1p0:5.1f} / {r.sp_gt_1p25:5.1f} | '
                 f'{r.big_pillar_zone:5.1f} | {r.thin_gap:5.1f} / {r.nominal_gap:5.1f} / {r.thick_gap:5.1f} | '
                 f'{r.low_gain:5.1f} / {r.mid_gain:5.1f} / {r.high_gain:5.1f} | {r.shared:5.1f} | {r.bnd_lt_1mm:5.1f} | '
                 f'{r.sum2_ge_thr:5.1f} | {r.pad_elsewhere_ge_thr:5.1f} | {r.tan_0_0p1:5.1f} / {r.tan_0p1_0p2:5.1f} / {r.tan_0p2_0p3:5.1f} / '
                 f'{r.tan_0p3_0p4:5.1f} / {r.tan_gt_0p4:5.1f} | {r.median_a_near:6.0f}')
    L += ['', 'LOSS BUDGET [points of the denominator] (long run). Row definitions:',
          f'   distant / mis-matched = no pad >= thr within {R_NEAR:g} mm but one >= thr elsewhere in the event (L_near - L_any);',
          '   the remaining tracks (nothing >= thr anywhere) are split into',
          f'   big pillars   = excess of the loss inside the big-pillar zones (fitted R_eff + {BIGP_RING:g} mm) over the rate outside them,',
          f'   small pillars = outside those zones, per angle class ({", ".join(f"{a}-{b}" for a, b in DEG_BINS)} deg): loss(all) - loss(>= {DSP_FAR:g} mm from a '
          'lattice point), the model-free "far baseline" method of the pillar audit (a lower bound for inclined tracks),',
          '   tail far from pillars = that far baseline applied to all tracks (Landau low tail, low-gain pads, thin gap, sharing).',
          '   sample     threshold        thr[ADC]   total   small pillars   big pillars   tail far   distant   (bootstrap errors)']
    for _, r in BU.iterrows():
        L.append(f'   {r["sample"]:9s}  {r.threshold:15s} {r.thr_adc:7.0f}   {r.total:5.2f}   {r.small_pillars:5.2f} +- {r.e_small_pillars:.2f}   '
                 f'{r.big_pillars:5.2f} +- {r.e_big_pillars:.2f}   {r.tail_far:5.2f} +- {r.e_tail_far:.2f}   {r.distant:5.2f} +- {r.e_distant:.2f}')

    prow = pillar_profile(D, thr_ref, 'conn3-5') + pillar_profile(TL[ok], thr_ref, 'all_conn')
    PP = pd.DataFrame(prow); PP.to_csv(f'{out}/pillar_profile.csv', index=False, float_format='%.4g')
    L += ['', 'WHERE THE TAIL COMES FROM. Median amplitude [ADC] / lost at x = 0.20 [%] / DREAM no hit [%] vs distance to the nearest '
              'small pillar and angle (long run, ALL connectors for statistics, outside the big-pillar zones; pillar_profile.csv has connectors 3-5):',
          '   d [mm]      ' + '   '.join(f'{a_}-{b_} deg'.ljust(20) for a_, b_ in DEG_BINS)]
    for lo_, hi_ in DSP_PROF:
        e = PP[(PP['sample'] == 'all_conn') & (PP.d_sp_lo == lo_) & ~((PP.th_lo == 0) & (PP.th_hi == 90))]
        L.append(f'   {lo_:4.2f}-{hi_:4.2f}   ' + '   '.join(f'{r.median_a_near:5.0f} / {r["L_x0.20"]:4.1f} / {r.dream_nohit:4.1f}' for _, r in e.iterrows()))
    L.append('   -> the charge is reduced out to ~1 mm from a pillar centre (pitch 3.0 mm: 40 % of the area is within 1 mm); beyond 1.25 mm the '
             'amplitude and the loss are on a plateau that does not depend on the angle.')
    LG = logit_table(TL[ok], thr_ref); LG.to_csv(f'{out}/logit.csv', index=False, float_format='%.4g')
    L.append('   logistic fits (long run, all connectors, outside the big-pillar zones; change of the log-odds per unit; logit.csv):')
    for _, r in LG[LG.target.isin(['lost by DREAM (no hit pad within 22 mm)', 'lost at x = 0.2', 'kept by DREAM, lost at x = 0.2'])].iterrows():
        L.append(f'      {r.target:40s} ' + '; '.join(f'{n_} {r[n_]:+.2f} +- {r["e " + n_]:.2f}' for n_ in LOGIT_NAMES[1:]))
    for sample, Dd in (('conn3-5', D), ('all_conn', TL[ok])):
        k = Dd.pad_median.notna().to_numpy()
        L.append(f'   gain map ({sample}): one common threshold vs the same fraction of each pad\'s own median (pads with >= 10 found tracks): ' +
                 ', '.join(f'x = {x:g}: {100*(Dd.a_near[k] < t).mean():.2f} vs {100*(Dd.a_rel[k] < t / med_found).mean():.2f} %' for x, t in thr_ref.items()) +
                 ' -> the pad-to-pad gain differences move the loss between pads but make little of the total.')
    far = TL[ok & (TL.d_sp >= DSP_FAR).to_numpy() & ~TL.near_bp.to_numpy() & TL.pad_median.notna().to_numpy()]
    q = np.nanpercentile(far.a_rel, [1, 2, 5, 10, 20, 50]); f20 = thr_ref[0.20] / med_found
    L.append(f'   plateau spectrum (>= {DSP_FAR:g} mm from a pillar, all connectors, n {len(far):,}): amplitude / pad median at the 1 / 2 / 5 / 10 / 20 / 50 % '
             f'quantiles = ' + ' / '.join(f'{v:.2f}' for v in q) + f'; i.e. {100*(far.a_rel < 0.03).mean():.1f} % of the tracks give no signal at all '
             f'and {100*((far.a_rel >= 0.03) & (far.a_rel < f20)).mean():.1f} % sit between 3 % and {100*f20:.1f} % of the pad median (the x = 0.20 threshold): '
             f'the low tail of the charge spectrum.')
    tb = [(lo_, hi_, TL[ok & (TL.a_near >= lo_).to_numpy() & (TL.a_near < hi_).to_numpy()]) for lo_, hi_ in ((0, 28), (28, 60), (60, 133), (133, 257), (257, 600), (600, 1e5))]
    L.append('   is the maximum the in-time pulse? (all connectors) a_near class: fraction with the maximum inside the in-time window / DREAM hit / '
             'largest pad = pad under the track: ' +
             '; '.join(f'{lo_:.0f}-{hi_:.0f} ADC: {100*d.intime_near.mean():.0f} / {100*d.is_hit_near.mean():.0f} / {100*(d.ch_near == d.channel_id).mean():.0f} %'
                       if hi_ < 1e4 else f'>= {lo_:.0f}: {100*d.intime_near.mean():.0f} / {100*d.is_hit_near.mean():.0f} / {100*(d.ch_near == d.channel_id).mean():.0f} %'
                       for lo_, hi_, d in tb) +
             '. Below 28 ADC the maximum is a noise sample (uniform in time); above it is always the in-time pulse.')

    # ---- 4. per-pad map --------------------------------------------------------------------------
    P = pad_table(TL, geo, thr_ref, med_found)
    P.to_csv(f'{out}/pads_emulated_allconn.csv', index=False, float_format='%.5g')
    P345 = P[P.connector_N.isin(VMM_CONN)]
    P345.to_csv(f'{out}/pads_emulated.csv', index=False, float_format='%.5g')
    full, OD = outside_denominator(cfg, live)
    OD.to_csv(f'{out}/pads_outside_denominator.csv', index=False, float_format='%.5g')
    o345 = OD[OD.connector_N.isin(VMM_CONN)]
    f345 = full[full.connector_N.isin(VMM_CONN)]
    nopad = set(f345.channel_id) - set(o345.channel_id) - set(P345.channel_id)
    L += ['', f'PER-PAD MAP (pads_emulated.csv, long run): {len(P345)} pads of connectors 3-5 with tracks in the denominator, '
              f'median {P345.n_tracks.median():.0f} tracks per pad (10 % quantile {P345.n_tracks.quantile(.1):.0f}); pad = nearest live pad centre to the track. '
              f'Common threshold = x times the chamber median ({", ".join(f"{t:.0f}" for t in thr_ref.values())} ADC); "own" = that threshold x '
              f'(pad median of the found / chamber median {med_found:.0f} ADC), NaN below 5 found tracks. k_* are counts for binomial errors.',
          f'   connectors 3-5 on the board: {len(f345)} pads; outside the bench denominator: {len(o345)} '
          f'({", ".join(f"{k}: {v}" for k, v in o345.reason.value_counts().items())}; by connector '
          f'{", ".join(f"{int(c)}: {v}" for c, v in o345.connector_N.value_counts().sort_index().items())}), list in pads_outside_denominator.csv; '
          f'live pads without any track >= 2 mm inside: {len(nopad)}',
          f'   all read-out connectors: {len(OD)} of {len(full)} pads outside the denominator '
          f'({", ".join(f"{k}: {v}" for k, v in OD.reason.value_counts().items())}), plus the pads of the unplugged connectors '
          f'{", ".join(str(c) for c in cfg.DEAD_CONNECTORS)} (not in the run mapping)']
    v = P345[P345.n_tracks >= 20]
    cc = lambda a_, b_: float(np.corrcoef(v[a_], v[b_])[0, 1]) if len(v) > 5 else np.nan   # noqa: E731
    L.append(f'   pad-by-pad correlations (connectors 3-5, pads with >= 20 tracks, n {len(v)}): loss at x = 0.20 vs lnG {cc("loss_x0p20", "lnG"):+.2f}, '
             f'vs gap {cc("loss_x0p20", "gap"):+.2f}, vs median a_near {cc("loss_x0p20", "median_a_near"):+.2f}, vs DREAM no-hit '
             f'{cc("loss_x0p20", "dream_nohit"):+.2f}; own-threshold loss vs lnG {v[["loss_own_x0p20", "lnG"]].corr().iloc[0, 1]:+.2f}; '
             f'pad-to-pad rms of the loss at x = 0.20: {100*v.loss_x0p20.std():.1f} points (binomial expectation '
             f'{100*np.sqrt((v.loss_x0p20.mean()*(1-v.loss_x0p20.mean())/v.n_tracks).mean()):.1f})')

    # ---- 5. stability ----------------------------------------------------------------------------
    srows = []
    for lab, Tt in tabs.items():
        ex = dict(kind=Tt.kind.iloc[0], v_mesh=int(Tt.v_mesh.iloc[0]), v_drift=int(Tt.v_drift.iloc[0]), day=Tt.day.iloc[0])
        for sample in ('conn3-5', 'all_conn'):
            srows.append(dataset_row(Tt, lab, thr_ref, sample, ex))
        if lab == 'long':
            for sample in ('conn3-5', 'all_conn'):
                srows.append(dataset_row(Tt, 'long (sd_pad)', thr_ref, sample, dict(ex, kind='long_sdpad'), col='sd_pad'))
    ST = pd.DataFrame(srows)
    # mesh-scan closure: is the loss at a fixed ADC threshold the 430 V spectrum of the same day with the threshold scaled by the gain?
    for sample in ('conn3-5', 'all_conn'):
        if 'align' not in tabs:
            break
        Ta = tabs['align']; ka = denom(Ta) & (Ta.connector_N.isin(VMM_CONN).to_numpy() if sample == 'conn3-5' else True)
        aa_ = Ta.a_near.to_numpy()[ka]
        q0 = float(ST.loc[(ST.dataset == 'align') & (ST['sample'] == sample), 'q80_all'].iloc[0])
        km = (ST['sample'] == sample) & ST.kind.isin(['mesh', 'alignment'])
        ST.loc[km, 'gain_rel'] = ST.loc[km, 'q80_all'] / q0
        for t in thr_ref.values():
            ST.loc[km, f'pred_ref{t:.0f}'] = [100 * float((aa_ < t / g_).mean()) for g_ in ST.loc[km, 'gain_rel']]
    ST.to_csv(f'{out}/stability.csv', index=False, float_format='%.5g')
    L += ['', 'DAY AND VOLTAGE DEPENDENCE. "x own" = threshold at x times the median of the found OF THAT DATASET (a gain-tracking '
              'threshold); "fixed ADC" = the long-run thresholds (a threshold that does not follow the gain). Lost = no pad >= thr within 22 mm [%].',
          '   dataset            sample     n      median  DREAM   | x own: ' + ' '.join(f'{x:5.2f}' for x in X_LIST) +
          '  | fixed ADC: ' + ' '.join(f'{t:5.0f}' for t in thr_ref.values()) + '  | stat. error']
    def strow(r):
        return (f'   {r.dataset:18s} {r["sample"]:9s} {int(r.n):6d}  {r.median_found:6.0f}  {r.dream_nohit_near:5.2f}   |        ' +
                ' '.join(f'{r[f"L_x{x:.2f}"]:5.1f}' if np.isfinite(r[f"L_x{x:.2f}"]) else '    -' for x in X_LIST) + '  |            ' +
                ' '.join(f'{r[f"L_ref{t:.0f}"]:5.1f}' for t in thr_ref.values()) + f'  | {r.err_L20:.1f}')
    for sample in ('conn3-5', 'all_conn'):
        for kind in ('long', 'long_sdpad', 'alignment', 'mesh', 'drift'):
            for _, r in ST[(ST['sample'] == sample) & (ST.kind == kind) & ST.n.ge(30)].sort_values(['v_mesh', 'v_drift']).iterrows():
                if 'median_found' in r and np.isfinite(r.median_found):
                    L.append(strow(r))
    m = ST[(ST['sample'] == 'all_conn') & ST.kind.isin(['mesh', 'alignment'])].sort_values('v_mesh')
    la_, al_ = ST[(ST.dataset == 'long (sd_pad)') & (ST['sample'] == 'all_conn')], ST[(ST.dataset == 'align') & (ST['sample'] == 'all_conn')]
    if len(la_) and len(al_):
        la_, al_ = la_.iloc[0], al_.iloc[0]
        e_ = lambda p_, n_: 100 * np.sqrt(p_ / 100 * (1 - p_ / 100) / n_)     # noqa: E731
        L.append(f'   DAY TO DAY at 430/730 V (all connectors, same sd_pad denominator): 25 Nov long run minus 24 Nov alignment run: median of the found '
                 f'{la_.median_found:.0f} vs {al_.median_found:.0f} ADC ({100*(la_.median_found/al_.median_found-1):+.0f} %); DREAM no hit '
                 f'{la_.dream_nohit_near - al_.dream_nohit_near:+.2f} points; at fixed x: ' +
                 ', '.join(f'{x:g}: {la_[f"L_x{x:.2f}"] - al_[f"L_x{x:.2f}"]:+.1f} +- {np.hypot(e_(la_[f"L_x{x:.2f}"], la_.n), e_(al_[f"L_x{x:.2f}"], al_.n)):.1f}' for x in X_LIST) +
                 '; at the same ADC threshold: ' +
                 ', '.join(f'{t:.0f}: {la_[f"L_ref{t:.0f}"] - al_[f"L_ref{t:.0f}"]:+.1f}' for t in thr_ref.values()) +
                 ' points. The difference is there at fixed x, so it is not only the gain: the shape of the tail (shadow depth) changed between the days.')
    L.append('   "-" = threshold below 28 ADC (not measurable: the full-window maximum is noise there). The median of the found is itself '
             'threshold-biased below ~380 V of mesh.')
    if len(m) >= 4 and 'gain_rel' in m:
        hi_ = m[m.v_mesh >= 390]
        kv = np.polyfit(hi_.v_mesh, np.log(hi_.q80_all), 1)[0]
        L.append(f'   MESH SCAN, gain: d ln(80 % quantile of a_near over all tracks) / dV = {kv:.4f} per V for 390-430 V '
                 f'({100*(np.exp(10*kv)-1):.0f} % of gain per 10 V; the medians of the found give '
                 f'{np.polyfit(hi_.v_mesh, np.log(hi_.median_found), 1)[0]:.4f}). Stage 52 fitted 0.032 and stage 51 quotes 0.033 from amplitudes with '
                 f'saturated pulses excluded and amplitude > 150 ADC, which compresses the range; the difference is not resolved here. '
                 f'The 80 % quantile is used because the median of the found is threshold-biased at low voltage; 9 % of the largest pads saturate at 430 V.')
        L.append('   MESH SCAN, closure of a pure gain scaling (all connectors): loss at a fixed ADC threshold, measured / predicted from the 430 V alignment-run '
                 'spectrum of the same day with the threshold divided by the relative gain:')
        L.append('      mesh [V]   gain / gain(430)   ' + '   '.join(f'{t:.0f} ADC'.ljust(13) for t in thr_ref.values()))
        for _, r in m.sort_values('v_mesh', ascending=False).iterrows():
            L.append(f'      {int(r.v_mesh):5d}      {r.gain_rel:6.3f}          ' +
                     '   '.join(f'{r[f"L_ref{t:.0f}"]:5.1f} / {r[f"pred_ref{t:.0f}"]:5.1f}' for t in thr_ref.values()))
        L.append('   -> at fixed x the loss is constant from 430 down to 380 V within the errors (table above), and the fixed-ADC loss follows the rescaled 430 V spectrum: '
                 'between 380 and 430 V the low tail scales with the gain. To propagate a gain difference g between a stand day and a bench day, read the bench '
                 'spectrum at thr / g (spectra.csv), i.e. keep x.')
        for x, t in thr_ref.items():
            d10 = 100 * ((a < t * np.exp(10 * kv)).mean() - (a < t).mean()); d20 = 100 * ((a < t * np.exp(20 * kv)).mean() - (a < t).mean())
            dl = 100 * ((a < t * 1.25).mean() - (a < t / 1.25).mean()) / (2 * np.log(1.25))
            L.append(f'   long run, connectors 3-5, fixed threshold {t:4.0f} ADC (x = {x:g}): -10 V of mesh {d10:+.2f} points, -20 V {d20:+.2f} '
                     f'(with the gain slope above); d loss / d ln(gain) = -{dl:.1f} points per unit, i.e. {0.1*dl:+.2f} points for 10 % less gain')

    # ---- 6. control chamber ----------------------------------------------------------------------
    if args.control:
        try:
            gc = Geo(args.control, with_pillars=False)
            Rc, Wc, cfc = pdf.load(args.control, with_features=False)
            TC = build_tracks(Rc, Wc, gc, args.control, dict(v_mesh=np.nan, v_drift=np.nan, kind='control', day=''), L)
            oc = cfc.out_dir('59_vmm_threshold_emulation')
            TC.to_pickle(f'{oc}/tracks_{args.control}.pkl')
            SC = pd.concat(spectra_rows(TC, gc, args.control), ignore_index=True)
            SC.to_csv(f'{oc}/spectra.csv', index=False, float_format='%.5g')
            shutil.copy(f'{oc}/tracks_{args.control}.pkl', f'{out}/tracks_{args.control}.pkl')
            SC.to_csv(f'{out}/spectra_{args.control}.csv', index=False, float_format='%.5g')
            L += ['', f'CONTROL {args.control} (products also in {oc}): stage-43 table, stage-34 trimmed alignment, sd >= 2, good rows; '
                      f'no pillar-lattice file for this chamber (stage 41 wrote no lattice_pad.npz), so no pillar columns; gap / lnG from its own stage 49.']
            okc = denom(TC)
            for sample, sel in (('conn3-5', okc & TC.connector_N.isin(VMM_CONN).to_numpy()), ('all_conn', okc)):
                Dc = TC[sel]; ac = Dc.a_near.to_numpy()
                if len(Dc) < 30:
                    continue
                L.append(f'   {sample}: {len(Dc):,} tracks, median of the found {np.median(ac[ac >= 28]):.0f} ADC, DREAM no hit within 22 mm '
                         f'{100*(~Dc.is_hit_near).mean():.2f} %; lost at x (own median) ' +
                         ', '.join(f'{x:g}: {100*(ac < thr_at_x(ac, x)).mean():.2f} % ({thr_at_x(ac, x):.0f} ADC)' for x in X_LIST) +
                         '; by tan theta at x = 0.20: ' +
                         ' / '.join(f'{100*(ac[(Dc.tan_theta >= lo_) & (Dc.tan_theta < hi_)] < thr_at_x(ac, 0.20)).mean():.1f}' for lo_, hi_ in TAN_BINS))
        except Exception as e:      # the control is optional
            L += ['', f'CONTROL {args.control}: not done ({type(e).__name__}: {e})']

    # ---- figure, summary, copies -----------------------------------------------------------------
    Sfig = pd.concat([S, SS[SS.dataset == 'drift_430_730']], ignore_index=True) if len(SS) else S
    figure(Sfig, ST, thr_ref, med_found, out)
    L += ['', 'LIMITATIONS: (1) a_* is a maximum over 32 samples: for a pad without signal it is a noise maximum (see the per-dataset line), '
              'so L(thr) below ~40 ADC is biased low by noise and by out-of-time pulses; use Lw_* (in-time window) or the DREAM flags there. '
              '(2) a_any only sees pads kept by the extraction: DREAM hit pads anywhere, plus every pad within 22 mm of the track. '
              '(3) Saturation (raw ADC 4095, i.e. ~3700-3870 after pedestal) only touches the top of the spectrum: L(thr) below 1500 ADC and the median '
              '(a rank statistic) are not affected. '
              '(4) The amplitude is the largest of the 60 ns samples, not a peak-detector output as in the VMM; x is a ratio of two such amplitudes, '
              'so a common scale cancels, a pulse-shape dependence of the ratio does not. '
              '(5) The emulation is a threshold on ONE pad. A VMM neighbour-logic or a cluster-charge cut is not emulated; '
              'the column sum2_ge_thr of anatomy.csv says how many lost tracks the two largest pads together would recover. '
              '(6) The small-pillar row of the budget is the model-free far-baseline difference: charge lost near a pillar by tracks whose '
              'nearest lattice point is > 1.25 mm away in projection is booked as tail.']
    with open(f'{out}/summary.txt', 'w') as f:
        f.write('\n'.join(L) + '\n')
    print('\n'.join(L))
    if args.copy_to:
        os.makedirs(args.copy_to, exist_ok=True)
        for fp in sorted(glob.glob(f'{out}/*')):
            if os.path.isfile(fp):
                shutil.copy(fp, args.copy_to)
        print(f'copied to {args.copy_to}')


if __name__ == '__main__':
    main()
