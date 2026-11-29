#!/usr/bin/env python3
"""60_vmm_design_study.py -- what efficiency to expect from a P2 chamber read by the VMM, and what moves it.

Builds on the 29 Nov VMM-against-DREAM audit (cosmic_vmm_analysis/AUDIT_det2_vmm_missed_muons_20261129.md) and the
det2 bench audits (pillar lattice, deformation). Three parts:

  A. DATA ONLY, at the VMM threshold (x = 0.140 of the median signal; 0.131-0.150): det2's DREAM tracks of the long
     run (25 Nov) and of the 24 Nov drift / mesh scans, cut at a VMM-like threshold (stage 59 tables), split by drift
     gap, gain, angle, drift field, mesh voltage; the stand's own noise-rate ladder (R2 / R10 / R50) and gain settings.
  B. A CHARGE MODEL (p2_charge_mc.py: clusters, wet-gas diffusion, pillar capture, Polya, pads, shaper) fitted to the
     det2 long run (loss at 5 thresholds and median amplitude in 5 pillar-distance x 5 angle cells), checked against
     det2's gap and gain classes, its angle dependence and against det5 (another bulk: 6.4 mm gap, 0.5 mm pillars on
     2 mm), which was not used in the fit.
  C. DESIGN SCANS with the model, read out with the stand's own thresholds: every stand muon of det2 (gain <= 6,
     good channels) carries its channel's absolute threshold t = zT x (local DREAM median / chamber median); a design
     is scored by the mean over those muons of P(amplitude < t | angle) for the stand's angle mix, and for the P2 signal
     electrons by simulating tracks with the weighted P2 incidence sample (p2_kinematics/reference: median 13 deg,
     radial; CLAUDE.md section 10) against the thresholds of all stand muons. Drift gap 3-8 mm (time spread from the
     measured 0.16-0.17 x drift time); small pillars >= 0.5 mm drawn (the shop minimum; +0.05 mm lamination growth) on
     the V3B_final test patterns (square 2.0 = CERN, hex 3.47 / 4.11 held, hex 4.91 / 5.93 detached on the test board)
     and hex 3.0 / 4.5; gain (mesh voltage), gain uniformity, threshold scale (noise), and combinations.

Two model variants are carried everywhere (they fit the det2 data about equally well and differ in what the low
tail far from pillars is): 'tail' = non-Gaussian tail of the reference pointing (the tail is pillar charge loss of
mis-pointed tracks), 'part' = a pillar-independent partial-charge population. And two pillar-scaling rules: the dead
radius r_d = D/2 + delta (delta fixed, the conservative rule of the pillar audit) and r_d proportional to D.

Out: <data>/Cosmic_Bench/Analysis/det2/vmm_design_20261129/ results.json, summary.txt, params_*.json
Usage: 60_vmm_design_study.py [--params-dir DIR] [--fast]
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p2_charge_mc as mc  # noqa: E402

BASE = os.path.expanduser('~/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2')
AUD = os.path.join(BASE, 'vmm_stand_audit_20261129')
EMU = os.path.join(AUD, 'dream_emu')
OUT = os.path.join(BASE, 'vmm_design_20261129')
GAP_SCALE = 1.11            # dry-gas mm of stage 49 -> best-estimate true mm (deformation audit section 8)
X_VMM, X_LO, X_HI = 0.140, 0.131, 0.150   # measured pdo pedestals of 29 Nov (audit section 11); was 0.166 with lever - 4.5 ADC
X_DREAM = 0.026
DET2_DIAM = 0.8             # drawn small-pillar diameter (Gerber); the pitch is the measured 3.0 mm
GROWTH = 0.05               # lamination growth of a pillar (V3B_final zone report: 0.50 drawn -> 0.55 effective)
P2_SAMPLE = os.path.join(os.path.dirname(HERE), 'p2_kinematics', 'reference', 'incidence_events_B85_baseline.csv')
# small-pillar patterns: (label, lattice, pitch, drawn diameter, status from the V3B_final test board)
V3B = [('CERN 0.5 sq 2.0', 'square', 2.0, 0.5, 'held (zone c1-2, CERN bulk layout)'),
       ('0.5 hex 3.47', 'hex', 3.47, 0.5, 'held (zone c3-4)'),
       ('0.5 hex 4.11', 'hex', 4.11, 0.5, 'held (zone c9-10)'),
       ('0.5 hex 4.91', 'hex', 4.91, 0.5, 'detached (zone c7-8)'),
       ('0.5 hex 5.93', 'hex', 5.93, 0.5, 'detached (zone c5-6)')]
DET2_PITCH = 3.003
DISTANT = 0.009             # DREAM: no pad >= thr within 22 mm but one elsewhere (0.79-0.96 pts): counts as found on the stand
BIG_PILLARS = 0.005         # big pillars at the VMM thresholds, connectors 3-5 (stage 59 budget 0.50-0.52)
# VMM-side terms of the 29 Nov budget (points / 100)
VMM_TERMS = dict(pads=0.011, pads_chamber=0.002, dead=0.0012, chain=0.0011, window=0.005, unattributed=0.016)   # measured pedestal: 1.6 (1.1-2.1)
STAND_SILENT = 0.1383       # REF + gain 3 + gain 6, 49,482 muons
STAND_PRED = float(json.load(open(os.path.join(AUD, 'breakdown', 'results.json')))['total']['pred'])   # 0.1031 with the measured pedestals
K_ANG = [(0, 5, 0.156), (5, 10, 0.160), (10, 15, 0.166), (15, 20, 0.174), (20, 90, 0.173)]   # s68 / T_d, stage 52
K_P2 = 0.168                # s68 / T_d at the P2 median of 13 deg (stage 52: 0.166 at 10-15, 0.174 at 15-20)
V_D750 = 4.0 / 120.0        # mm/ns: a true 4.0 mm gap drifts in 120 ns at 750 V/cm (stage 52)
TANB = [0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.6]
THB = [0, 5, 10, 15, 20, 90]
DB = [0, .5, 1, 1.25, 1.5, 2.0]
XS_FIT = [0.026, 0.06, 0.11, 0.2, 0.3]

log_lines = []


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    log_lines.append(s)


# ------------------------------------------------------------------ data
def load_long():
    t = pd.read_pickle(os.path.join(EMU, 'tracks_long.pkl'))
    return t[t.good & (t.sd >= 2)].copy()


def fit_sample(g):
    return g[~g.near_bp & g.lnG.notna() & g.gap.notna()].copy()


def cell_table(amp, d, th, M, xs=XS_FIT):
    df = pd.DataFrame(dict(a=amp, db=pd.cut(d, DB, labels=False), tb=pd.cut(th, THB, labels=False)))
    for x in xs:
        df[f'L{x}'] = df.a < x * M
    df['r'] = df.a / M
    return df.groupby(['db', 'tb']).agg(n=('a', 'size'), med=('r', 'median'), **{f'L{x}': (f'L{x}', 'mean') for x in xs})


def median_found(a, x=X_DREAM):
    a = np.asarray(a)
    m = np.median(a)
    for _ in range(3):
        m = np.median(a[a >= x * m])
    return m


# ------------------------------------------------------------------ model
def mc_par(p):
    q = dict(r_off=p['r_off'], s_p=abs(p['s_p']), theta=abs(p['theta']), s_smear=abs(p['s_smear']), f0=abs(p['f0']),
             soft_a=min(abs(p['soft_a']), 0.99), soft_lam=abs(p['soft_lam']) + 0.02)
    f = min(abs(p['f_x']), 0.5)
    if p['variant'] == 'tail':
        q.update(f_tail=f, s_tail=2.0)
    else:
        q.update(f_part=f)
    return q


def r_off_for(p, diam, rule):
    """offset r_d - diam/2 for a pillar of DRAWN diameter diam. The fit gives det2's dead radius r_d = 0.4 + r_off; with the
    lamination growth det2's pillars are 0.85 mm. 'const': the ring outside the (grown) pillar is the same width;
    'prop': r_d scales with the grown diameter."""
    r_det2 = DET2_DIAM / 2 + p['r_off']
    d_eff, d2_eff = diam + GROWTH, DET2_DIAM + GROWTH
    r_d = d_eff / 2 + (r_det2 - d2_eff / 2) if rule == 'const' else r_det2 * d_eff / d2_eff
    return r_d - diam / 2


def run_mc(p, seeds, geom, seed=11, rule='const', tp=180.0, gain=1.0, d_t=mc.D_T, ion=1.0):
    q = mc_par(p)
    q['gain'] = gain
    if geom.get('pitch'):
        q['r_off'] = r_off_for(p, geom['diam'], rule)
    return mc.simulate(seeds, q, geom, np.random.default_rng(seed), tp=tp, nc=abs(p['nc']) * ion, d_t=d_t)


# ------------------------------------------------------------------ stand thresholds
def stand_muons():
    m = pd.read_pickle(os.path.join(AUD, 'breakdown', 'mid_muons.pkl'))
    ok = m.tested.astype(bool) & ~m.badch.astype(bool) & (m.gain <= 6) & m.zT.notna() & m.m_pred.notna()
    ok &= ~m.cfg.str.contains('bscan')
    m = m[ok].copy()
    m['t_abs'] = m.zT * m.m_pred / 1142.0           # channel threshold in units of det2's chamber median signal
    m['tb'] = pd.cut(m.tan, TANB, labels=False)
    return m


def score(amp_rel, tan_mc, muons, scale=1.0, sel=None):
    """mean over stand muons of P(amp < scale * t_abs | tan bin); amp_rel in det2-median units."""
    tb_mc = pd.cut(tan_mc, TANB, labels=False)
    mu = muons if sel is None else muons[sel(muons)]
    out = 0.0
    n = 0
    for b in range(len(TANB) - 1):
        a = np.sort(amp_rel[tb_mc == b])
        tt = mu.t_abs.values[mu.tb.values == b] * scale
        if len(tt) == 0:
            continue
        if len(a) == 0:
            continue
        out += np.searchsorted(a, tt).sum() / len(a)
        n += len(tt)
    return out / n


_P2 = None


def p2_angles(n, rng, orient='random'):
    """P2 signal electrons on the BASKET wheels (p2_kinematics, real map P2_calc_V2_07T at B_85, wheels -2.7/-3.0/-3.3 m):
    weighted per-electron sample of the radial and tangential angle. orient='random': radial direction at a random angle
    to the pillar lattice; 'row': radial along a lattice row."""
    global _P2
    if _P2 is None:
        d = pd.read_csv(P2_SAMPLE)
        _P2 = (np.tan(np.radians(d.alpha_r_deg.values)), np.tan(np.radians(d.alpha_phi_deg.values)), d.weight.values / d.weight.sum())
    tr, tp_, w = _P2
    i = rng.choice(len(w), n, p=w)
    a, b = tr[i], tp_[i]
    if orient == 'random':
        ph = rng.random(n) * 2 * np.pi
        return a * np.cos(ph) - b * np.sin(ph), a * np.sin(ph) + b * np.cos(ph)
    return a, b


def score_all(amp_rel, t_sorted, scale=1.0):
    """mean over simulated tracks of P(threshold > amp), thresholds drawn from all stand muons (angle-independent)."""
    return 1.0 - np.searchsorted(t_sorted * scale, amp_rel, side='right').mean() / len(t_sorted)


def seeds_from(g, muons, n, rng, gap=None, lnG_scale=1.0, lnG=None, gap_scale=GAP_SCALE, p2=None):
    """tracks for a design: angles of stand muons, gap and gain map of det2 (or a uniform gap / scaled gain spread)."""
    im = rng.integers(0, len(muons), n)
    ig = rng.integers(0, len(g), n)
    tx = muons.tx.values[im]
    ty = muons.ty.values[im]
    if p2:
        tx, ty = p2_angles(n, rng, p2)
    gp = g.gap.values[ig] * gap_scale if gap is None else np.full(n, float(gap))
    lg = g.lnG.values[ig]
    lg = (lg - np.median(g.lnG.values)) * lnG_scale + np.median(g.lnG.values) if lnG is None else np.full(n, lnG)
    return dict(gap=gp, tx=tx, ty=ty, lnG=lg), np.hypot(tx, ty)


def sigma_t(gap, tans):
    th = np.degrees(np.arctan(tans))
    k = np.zeros_like(th)
    for lo, hi, kk in K_ANG:
        k[(th >= lo) & (th < hi)] = kk
    return float(np.median(k)) * gap / V_D750


# ------------------------------------------------------------------ part A
def part_a(g):
    R = {}
    M = median_found(g.a_near.values)
    xs = [0.026, 0.05, 0.083, 0.11, 0.13, 0.14, 0.15, 0.166, 0.189, 0.21, 0.25, 0.3, 0.35, 0.4]
    R['loss_vs_x'] = [dict(x=x, near=100 * np.mean(g.a_near < x * M), any=100 * np.mean(g.a_any < x * M)) for x in xs]
    rows = []
    for (lo, hi) in [(0, 3.6), (3.6, 4.4), (4.4, 5.5), (5.5, 30)]:
        d = g[(g.gap >= lo) & (g.gap < hi)]
        rows.append(dict(cls=f'{lo}-{hi}', n=len(d), gap_dry=float(d.gap.median()), gap_true=float(d.gap.median() * GAP_SCALE),
                         E=float(d.E_loc.median()), dream=100 * float(np.mean(~d.is_hit_near)),
                         vmm=100 * float(np.mean(d.a_near < X_VMM * M)), vmm_lo=100 * float(np.mean(d.a_near < X_LO * M)),
                         vmm_hi=100 * float(np.mean(d.a_near < X_HI * M)), med=float(np.median(d.a_near[d.a_near >= 28])),
                         lnG=float(d.lnG.median()), err=100 * float(np.sqrt(np.mean(d.a_near < X_VMM * M) * (1 - np.mean(d.a_near < X_VMM * M)) / len(d)))))
    R['gap_classes'] = rows
    q = g.lnG.quantile([1 / 3, 2 / 3]).values
    rows = []
    for lab, sel in [('low', g.lnG < q[0]), ('mid', (g.lnG >= q[0]) & (g.lnG < q[1])), ('high', g.lnG >= q[1])]:
        d = g[sel]
        rows.append(dict(cls=lab, n=len(d), lnG=float(d.lnG.median()), dream=100 * float(np.mean(~d.is_hit_near)),
                         vmm=100 * float(np.mean(d.a_near < X_VMM * M)), med=float(np.median(d.a_near[d.a_near >= 28]))))
    R['gain_classes'] = rows
    ok = g.pad_median.notna()
    R['own_vs_common'] = dict(common=100 * float(np.mean(g[ok].a_near < X_VMM * M)),
                              own=100 * float(np.mean(g[ok].a_near < X_VMM * g[ok].pad_median)))
    rows = []
    for lo, hi in zip(THB[:-1], THB[1:]):
        d = g[(g.theta >= lo) & (g.theta < hi)]
        rows.append(dict(lo=lo, hi=hi, n=len(d), dream=100 * float(np.mean(~d.is_hit_near)),
                         vmm=100 * float(np.mean(d.a_near < X_VMM * M))))
    R['angle'] = rows
    rows = []
    for lo, hi in zip(DB[:-1], DB[1:]):
        d = g[(g.d_sp >= lo) & (g.d_sp < hi) & ~g.near_bp]
        rows.append(dict(lo=lo, hi=hi, n=len(d), dream=100 * float(np.mean(~d.is_hit_near)),
                         vmm=100 * float(np.mean(d.a_near < X_VMM * M)), med=float(np.median(d.a_near) / M)))
    R['pillar_distance'] = rows
    # scans of 24 Nov: x own and fixed threshold (X_VMM x the 430/730 alignment-run median of that day)
    s = pd.read_pickle(os.path.join(EMU, 'tracks_scan.pkl'))
    s = s[s.good & (s.sd >= 2)]
    a = pd.read_pickle(os.path.join(EMU, 'tracks_align.pkl'))
    a = a[a.good & (a.sd >= 2)]
    Ma = median_found(a.a_near.values)
    rows = [dict(ds='align', vm=430, vd=730, n=len(a), med=Ma, dream=100 * float(np.mean(~a.is_hit_near)),
                 own=100 * float(np.mean(a.a_near < X_VMM * Ma)), fixed=100 * float(np.mean(a.a_near < X_VMM * Ma)))]
    for ds, d in s.groupby('dataset'):
        Md = median_found(d.a_near.values)
        p = float(np.mean(d.a_near < X_VMM * Ma))
        rows.append(dict(ds=ds, vm=int(d.v_mesh.iloc[0]), vd=int(d.v_drift.iloc[0]), n=len(d), med=float(Md),
                         dream=100 * float(np.mean(~d.is_hit_near)), own=100 * float(np.mean(d.a_near < X_VMM * Md)),
                         fixed=100 * p, err=100 * float(np.sqrt(max(p * (1 - p), 0.01) / len(d)))))
    R['scans'] = rows
    R['M_long'] = float(M)
    R['M_align'] = float(Ma)
    # mesh above 430 V: the long-run spectrum read at x / g (pure gain scaling, verified 380-430 V, stage 59)
    rows = []
    for dv in [-20, -10, 0, 10, 20]:
        for k in (0.033, 0.041):
            gfac = np.exp(k * dv)
            rows.append(dict(dv=dv, k=k, gain=float(gfac), x=X_VMM / gfac, loss=100 * float(np.mean(g.a_near < X_VMM / gfac * M)),
                             loss_lo=100 * float(np.mean(g.a_near < X_LO / gfac * M)), loss_hi=100 * float(np.mean(g.a_near < X_HI / gfac * M))))
    R['mesh_scaling'] = rows
    return R


# ------------------------------------------------------------------ part B
def validate(p, g, tag):
    V = {}
    R = 2
    seeds = dict(gap=np.repeat(g.gap.values * GAP_SCALE, R), tx=np.repeat(g.tx_p.values, R),
                 ty=np.repeat(g.ty_p.values, R), lnG=np.repeat(g.lnG.values, R))
    th = np.repeat(g.theta.values, R)
    s = run_mc(p, seeds, dict(pitch=DET2_PITCH, diam=DET2_DIAM), seed=5)
    a = s['amp']
    Mm = median_found(a)
    Md = median_found(g.a_near.values)
    dt = cell_table(g.a_near.values, g.d_sp.values, g.theta.values, Md)
    dm = cell_table(a, s['d_meas'], th, Mm)
    chi = 0
    for x in XS_FIT:
        Ld, Lm = dt[f'L{x}'].values, dm[f'L{x}'].values
        var = np.clip(Lm * (1 - Lm), 1e-4, None) * (1 / dt.n.values + 1 / dm.n.values)
        chi += np.sum((Ld - Lm) ** 2 / var)
    V['chi2_cells'] = float(chi)
    V['n_cells'] = int(len(dt) * len(XS_FIT))
    V['cells'] = [dict(db=int(i[0]), tb=int(i[1]), n=int(r.n), med_d=float(r.med), med_m=float(dm.loc[i, 'med']),
                       **{f'Ld{x}': float(r[f'L{x}']) for x in XS_FIT}, **{f'Lm{x}': float(dm.loc[i, f'L{x}']) for x in XS_FIT})
                  for i, r in dt.iterrows()]
    xs = [0.026, 0.06, 0.11, 0.14, 0.25, 0.35]
    V['loss_vs_x'] = [dict(x=x, data=100 * float(np.mean(g.a_near < x * Md)), mc=100 * float(np.mean(a < x * Mm))) for x in xs]
    gp = np.repeat(g.gap.values, R)
    rows = []
    for lo, hi in [(0, 3.6), (3.6, 4.4), (4.4, 5.5), (5.5, 30)]:
        sd_ = (g.gap >= lo) & (g.gap < hi)
        sm_ = (gp >= lo) & (gp < hi)
        rows.append(dict(cls=f'{lo}-{hi}', gap_true=float(g.gap[sd_].median() * GAP_SCALE),
                         **{f'd{x}': 100 * float(np.mean(g.a_near[sd_] < x * Md)) for x in xs},
                         **{f'm{x}': 100 * float(np.mean(a[sm_] < x * Mm)) for x in xs},
                         med_d=float(np.median(g.a_near[sd_]) / Md), med_m=float(np.median(a[sm_]) / Mm), n=int(sd_.sum())))
    V['gap_classes'] = rows
    lg = np.repeat(g.lnG.values, R)
    q = g.lnG.quantile([1 / 3, 2 / 3]).values
    rows = []
    for lab, lo, hi in [('low', -9, q[0]), ('mid', q[0], q[1]), ('high', q[1], 9)]:
        sd_ = (g.lnG >= lo) & (g.lnG < hi)
        sm_ = (lg >= lo) & (lg < hi)
        rows.append(dict(cls=lab, **{f'd{x}': 100 * float(np.mean(g.a_near[sd_] < x * Md)) for x in xs},
                         **{f'm{x}': 100 * float(np.mean(a[sm_] < x * Mm)) for x in xs}))
    V['gain_classes'] = rows
    rows = []
    for lo, hi in zip(THB[:-1], THB[1:]):
        sd_ = (g.theta >= lo) & (g.theta < hi)
        sm_ = (th >= lo) & (th < hi)
        rows.append(dict(lo=lo, hi=hi, **{f'd{x}': 100 * float(np.mean(g.a_near[sd_] < x * Md)) for x in xs},
                         **{f'm{x}': 100 * float(np.mean(a[sm_] < x * Mm)) for x in xs}))
    V['angle'] = rows
    far = g.d_sp > 1.25
    qq = [.01, .02, .05, .1, .2, .5]
    V['far_quantiles'] = dict(q=qq, data=[float(v) for v in np.quantile(g.a_near[far] / Md, qq)],
                              mc=[float(v) for v in np.quantile(a[s['d_meas'] > 1.25] / Mm, qq)])
    V['shared'] = dict(data=float(g.shared.mean()), mc=float(np.mean(s['amp2'] > 0.2 * s['amp'])))
    log(f'[{tag}] cells chi2 {chi:.0f} / {V["n_cells"]}; loss vs x data/mc:',
        ', '.join(f'{r["x"]}: {r["data"]:.2f}/{r["mc"]:.2f}' for r in V['loss_vs_x']))
    for r in V['gap_classes']:
        log(f'   gap {r["cls"]:>9} ({r["gap_true"]:.2f} mm, n {r["n"]}): DREAM {r["d0.026"]:.2f}/{r["m0.026"]:.2f}  x=0.14 {r["d0.14"]:.2f}/{r["m0.14"]:.2f}'
            f'  x=0.25 {r["d0.25"]:.2f}/{r["m0.25"]:.2f}  median {r["med_d"]:.2f}/{r["med_m"]:.2f}')
    for r in V['gain_classes']:
        log(f'   gain {r["cls"]:>4}: DREAM {r["d0.026"]:.2f}/{r["m0.026"]:.2f}  x=0.14 {r["d0.14"]:.2f}/{r["m0.14"]:.2f}')
    for r in V['angle']:
        log(f'   theta {r["lo"]}-{r["hi"]}: DREAM {r["d0.026"]:.2f}/{r["m0.026"]:.2f}  x=0.14 {r["d0.14"]:.2f}/{r["m0.14"]:.2f}')
    log(f'   far quantiles data {np.round(V["far_quantiles"]["data"], 3)} mc {np.round(V["far_quantiles"]["mc"], 3)}; shared {V["shared"]}')
    return V


def validate_det5(p, tag, rules=('const', 'prop')):
    """det5_long1 (CERN bulk 3717-A, 0.5 mm pillars on a 2.0 x 2.0 mm SQUARE grid (V3B_final zone 1 reference), gap 6.4 mm true, gain map rms 0.217, 625 V/cm)."""
    d5 = pd.read_pickle(os.path.join(AUD, 'det5', 'dream_det5_c345_clean.pkl'))
    M5 = median_found(d5.a_near.values)
    xs = [0.11, 0.14, 0.25, 0.35]
    out = dict(data={str(x): 100 * float(np.mean(d5.a_near < x * M5)) for x in xs},
               data_any={str(x): 100 * float(np.mean(d5.a_any < x * M5)) for x in xs}, dream_nohit=1.99)
    R = 3
    rng = np.random.default_rng(3)
    n = len(d5) * R
    seeds = dict(gap=np.full(n, 6.4), tx=np.repeat(d5.tx.values, R), ty=np.repeat(d5.ty.values, R), lnG=rng.normal(size=n) * 0.217)
    for rule in rules:
        for gap in (6.0, 6.4, 6.75):
            seeds['gap'] = np.full(n, gap)
            s = run_mc(p, seeds, dict(pitch=2.0, diam=0.5, lattice='square'), seed=9, rule=rule)
            a = s['amp']
            Mm = median_found(a)
            out[f'{rule}_{gap}'] = {str(x): 100 * float(np.mean(a < x * Mm)) for x in [0.026] + xs}
    for rule in rules:
        r = out[f'{rule}_6.4']
        log(f'[{tag}] det5 ({rule}): data near ' + ', '.join(f'{x}: {out["data"][str(x)]:.2f}' for x in xs) +
            ' | model 6.4 mm ' + ', '.join(f'{x}: {r[str(x)]:.2f}' for x in xs) + f' (DREAM rule {r["0.026"]:.2f} vs 1.99 any)')
    return out


# ------------------------------------------------------------------ part C
class Scorer:
    """design -> predicted silent share (chamber + threshold part) with the stand's own thresholds, for the stand's angle
    mix ('chamber', 'vert' = tan < 0.1) and for the P2 signal-electron angles ('p2': weighted kinematics sample, median 13 deg,
    radial; scored against the thresholds of all stand muons, which do not depend on angle)."""

    def __init__(self, p, g, muons, n=120000, n_p2=100000, seed=21):
        self.p, self.g, self.mu, self.n, self.n_p2 = p, g, muons, n, n_p2
        self.rng_seed = seed
        self.t_sorted = np.sort(muons.t_abs.values)
        sd, tans = seeds_from(g, muons, n, np.random.default_rng(seed))
        s = run_mc(p, sd, dict(pitch=DET2_PITCH, diam=DET2_DIAM), seed=seed, tp=200.0)
        self.M0 = median_found(s['amp'])
        self.ref = self._score(s['amp'], tans)
        # calibration of the det2 model prediction onto the audit's DREAM-spectrum prediction (11.30 %)
        self.offset = STAND_PRED - self.ref['all']
        log(f'   scorer: det2 model, stand thresholds: {100 * self.ref["all"]:.2f} % (audit DREAM prediction {100 * STAND_PRED:.2f}) -> offset {100 * self.offset:+.2f}')

    def _score(self, amp, tans, scale=1.0):
        a = amp / self.M0
        vert = lambda m: m.tan < 0.1
        return dict(all=score(a, tans, self.mu, scale) - DISTANT + BIG_PILLARS,
                    vert=score(a, tans, self.mu, scale, vert) - DISTANT + BIG_PILLARS)

    def design(self, gap=None, pitch=DET2_PITCH, diam=DET2_DIAM, lattice='hex', rule='const', gain=1.0, lnG_scale=1.0,
               scale=1.0, gap_scale=GAP_SCALE, seed=None, ion=1.0, orient='random', stand=True):
        sd0 = self.rng_seed if seed is None else seed
        geom = dict(pitch=pitch, diam=diam, lattice=lattice) if pitch else dict(pitch=None)
        out = {}
        if stand:
            sd, tans = seeds_from(self.g, self.mu, self.n, np.random.default_rng(sd0), gap=gap, lnG_scale=lnG_scale, gap_scale=gap_scale)
            s = run_mc(self.p, sd, geom, seed=sd0, rule=rule, tp=200.0, gain=gain, ion=ion)
            r = self._score(s['amp'], tans, scale)
            out.update(chamber=r['all'] + self.offset, chamber_vert=r['vert'] + self.offset,
                       median=float(np.median(s['amp'][s['amp'] > 0]) / self.M0), sigma_t=sigma_t(np.median(sd['gap']), tans))
        sd, tans = seeds_from(self.g, self.mu, self.n_p2, np.random.default_rng(sd0 + 1), gap=gap, lnG_scale=lnG_scale,
                              gap_scale=gap_scale, p2=orient)
        s = run_mc(self.p, sd, geom, seed=sd0 + 1, rule=rule, tp=200.0, gain=gain, ion=ion)
        out['chamber_p2'] = score_all(s['amp'] / self.M0, self.t_sorted, scale) - DISTANT + BIG_PILLARS + self.offset
        out['sigma_t_p2'] = K_P2 * float(np.median(sd['gap'])) / V_D750
        return out


def stand_total(chamber, fixed_pads=False, window_fix=False):
    t = VMM_TERMS
    pads = t['pads_chamber'] if fixed_pads else t['pads']
    win = 0.002 if window_fix else t['window']
    return chamber + pads + t['dead'] + t['chain'] + win + t['unattributed']


def roadmap(sc, base, NEW):
    """cumulative steps that are actually possible (user, 29 Nov: no higher mesh voltage, VMM thresholds already at the
    noise baseline), at today's mesh voltage and thresholds; plus, on the final design, what the two blocked levers would add."""
    fx = dict(fixed_pads=True, window_fix=True)
    steps = [
        ('det2 today (as measured on the stand)', dict(), dict()),
        ('fix the six bad VMM channels, widen the time window', dict(), fx),
        ('new board: small pillars 0.5 mm on a 4.11 mm hex pitch (V3B zone c9-10), today\'s voltages', dict(**NEW), fx),
        ('drift gap 6 mm (field kept, drift voltage x 1.4)', dict(gap=6.0, **NEW), fx),
    ]
    blocked = [
        ('mesh +10 V (not possible)', dict(gap=6.0, gain=float(np.exp(0.037 * 10)), **NEW), fx),
        ('VMM thresholds 25 % lower (not possible: at the noise baseline)', dict(gap=6.0, scale=0.75, **NEW), fx),
    ]
    out = []
    for lst in (steps, blocked):
        rows = []
        for lab, kw, tk in lst:
            for rule in (('const', 'prop') if 'pitch' in kw else ('const',)):
                r = base if not kw else sc.design(rule=rule, **kw)
                rows.append(dict(step=lab, rule=rule, chamber=r['chamber'], vert=r['chamber_vert'], p2=r['chamber_p2'],
                                 total=stand_total(r['chamber'], **tk), total_p2=stand_total(r['chamber_p2'], **tk),
                                 sigma_t=r['sigma_t'], sigma_t_p2=r['sigma_t_p2'], gap=float(kw.get('gap', 4.35))))
            log(f'   roadmap: {lab}: stand {100 - 100 * rows[-1]["total"]:.1f} %, P2 angles {100 - 100 * rows[-1]["total_p2"]:.1f} %')
        out.append(rows)
    return out


def part_c(p, g, muons, tag, fast=False):
    C = {}
    sc = Scorer(p, g, muons, n=60000 if fast else 150000, n_p2=50000 if fast else 120000)
    C['offset'] = sc.offset
    base = sc.design()
    C['today'] = dict(chamber=base['chamber'], vert=base['chamber_vert'], p2=base['chamber_p2'],
                      total=stand_total(base['chamber']), sigma_t=base['sigma_t'], sigma_t_p2=base['sigma_t_p2'])
    log(f'[{tag}] det2 today: chamber+threshold {100 * C["today"]["chamber"]:.2f} %, stand total {100 * C["today"]["total"]:.2f} % (measured 13.83); '
        f'P2 angles {100 * C["today"]["p2"]:.2f} %')
    row = lambda r, **kw: dict(**kw, chamber=r['chamber'], vert=r['chamber_vert'], p2=r['chamber_p2'], median=r['median'],
                               sigma_t=r['sigma_t'], sigma_t_p2=r['sigma_t_p2'])
    # orientation check of the P2 angles against the lattice
    C['orient'] = {o: sc.design(orient=o, stand=False)['chamber_p2'] for o in ('random', 'row')}
    C['orient_v3b'] = {o: sc.design(orient=o, stand=False, pitch=4.11, diam=0.5)['chamber_p2'] for o in ('random', 'row')}
    log('   P2 angles, radial at random / along a lattice row: det2 ' + ' / '.join(f'{100 * v:.2f}' for v in C['orient'].values()) +
        ', 0.5 hex 4.11 ' + ' / '.join(f'{100 * v:.2f}' for v in C['orient_v3b'].values()))
    gaps = [3.0, 3.5, 4.0, 4.4, 5.0, 5.5, 6.0, 6.5, 7.0, 8.0]
    pillars = [('det2', 'hex', DET2_PITCH, 0.8), ('0.5 hex 4.11', 'hex', 4.11, 0.5), ('0.5 hex 3.47', 'hex', 3.47, 0.5),
               ('CERN 0.5 sq 2.0', 'square', 2.0, 0.5), ('none', 'hex', None, 0.5)]
    rows = []
    for lab, lat, pitch, diam in pillars:
        for gp in gaps:
            rows.append(row(sc.design(gap=gp, pitch=pitch, diam=diam, lattice=lat), pillars=lab, gap=gp))
        log(f'   gap scan, pillars {lab} (P2 angles): ' + ', '.join(f'{x["gap"]}: {100 * x["p2"]:.1f}' for x in rows if x['pillars'] == lab))
    C['gap_scan'] = rows
    diams = [0.5, 0.6, 0.8]
    pats = [('square', 2.0), ('hex', 3.0), ('hex', 3.47), ('hex', 4.11), ('hex', 4.5), ('hex', 4.91), ('hex', 5.93)]
    rows = []
    for gp in (4.4, 6.0):
        for rule in ('const', 'prop'):
            for d in diams:
                for lat, pt in pats:
                    r = sc.design(gap=gp, pitch=pt, diam=d, lattice=lat, rule=rule)
                    cell = (np.sqrt(3) / 2 if lat == 'hex' else 1.0) * pt ** 2
                    rows.append(row(r, gap=gp, rule=rule, diam=d, lattice=lat, pitch=pt,
                                    area=float(np.pi * ((d + GROWTH) / 2) ** 2 / cell), per_cm2=float(100 / cell)))
            log(f'   pillar grid gap {gp} ({rule}, P2 angles): ' + '; '.join(f'{x["diam"]}/{x["lattice"][0]}{x["pitch"]}: {100 * x["p2"]:.1f}'
                                                                           for x in rows if x['gap'] == gp and x['rule'] == rule))
    C['pillar_grid'] = rows
    NEW = dict(pitch=4.11, diam=0.5)
    rows = []
    for lab, kw in [('det2', {}), ('0.5 hex 4.11, 4.4 mm', dict(gap=4.4, **NEW)), ('0.5 hex 4.11, 6 mm', dict(gap=6.0, **NEW))]:
        for dv in [-20, -10, 0, 10, 20, 30]:
            for k in (0.033, 0.041):
                if lab != 'det2' and (k == 0.033 or dv in (-20, 30)):
                    continue
                r = sc.design(gain=float(np.exp(k * dv)), **kw)
                rows.append(dict(design=lab, dv=dv, k=k, chamber=r['chamber'], p2=r['chamber_p2']))
    C['mesh'] = rows
    log('   mesh (P2): ' + ', '.join(f'{x["design"]} {x["dv"]:+d} V ({x["k"]}): {100 * x["p2"]:.1f}' for x in rows))
    sig0 = float(np.std(g.lnG.values))
    rows = []
    for lab, kw in [('det2', {}), ('0.5 hex 4.11, 6 mm', dict(gap=6.0, **NEW))]:
        for sc_ in [0.0, 0.5, 0.7, 1.0, 1.4]:
            r = sc.design(lnG_scale=sc_, **kw)
            rows.append(dict(design=lab, lnG_scale=sc_, sigma=sig0 * sc_, chamber=r['chamber'], p2=r['chamber_p2']))
    C['uniformity'] = rows
    log('   gain spread (P2): ' + ', '.join(f'{x["design"]} {x["sigma"]:.2f}: {100 * x["p2"]:.1f}' for x in rows))
    rows = []
    for s_ in [0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.15]:
        for lab, kw in [('det2', {}), ('0.5 hex 4.11, 6 mm', dict(gap=6.0, **NEW))]:
            r = sc.design(scale=s_, **kw)
            rows.append(dict(scale=s_, design=lab, chamber=r['chamber'], p2=r['chamber_p2']))
    C['threshold'] = rows
    log('   threshold scale (P2): ' + ', '.join(f'{x["design"]} {x["scale"]}: {100 * x["p2"]:.1f}' for x in rows))
    C['roadmap'], C['roadmap_blocked'] = roadmap(sc, base, NEW)
    rows = []
    for lab, kw in [('det2', {}), ('0.5 hex 4.11, 4.4 mm', dict(gap=4.4, **NEW)), ('0.5 hex 4.11, 6 mm', dict(gap=6.0, **NEW))]:
        for ion in (1.0, 1.15):
            r = sc.design(ion=ion, stand=False, **kw)
            rows.append(dict(design=lab, ion=ion, p2=r['chamber_p2']))
    C['ionisation'] = rows
    log('   ionisation +15 % (P2): ' + ', '.join(f'{x["design"]} x{x["ion"]}: {100 * x["p2"]:.1f}' for x in rows))
    return C


# ------------------------------------------------------------------ stand data on the VMM side
def vmm_side():
    m = pd.read_pickle(os.path.join(AUD, 'breakdown', 'mid_muons.pkl'))
    R = json.load(open(os.path.join(AUD, 'breakdown', 'results.json')))
    xs = pd.read_csv(os.path.join(AUD, 'calib', 'x_summary.csv'))
    out = dict(by_cfg=R['by_cfg'], kscan=R['kscan'], budget=R['budget'], x_summary=xs.to_dict('records'))
    return out


def main():
    args = sys.argv[1:]
    fast = '--fast' in args
    pdir = OUT
    if '--params-dir' in args:
        pdir = args[args.index('--params-dir') + 1]
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    g = load_long()
    log('60_vmm_design_study: det2 long run 430/730 (25 Nov), connectors all, tracks >= 2 mm inside the live area:', len(g))
    log('ASSUMPTIONS: VMM threshold x = 0.140 (0.131-0.150) of the median signal (29 Nov audit, measured pedestals); measured 3.0 mm small-pillar '
        'lattice (stage 41), drawn diameter 0.8 mm; drift gap per track from stage 49 x 1.11 (true mm); wet gas '
        '(D_T 0.042 sqrt(cm)); stand scoring = mean over det2 stand muons (gain <= 6, good channels) of P(amp < channel threshold), '
        'minus the DREAM "distant" 0.9 points, plus big pillars 0.5; VMM-side terms of the audit added for stand totals.')
    if '--roadmap-only' in args:
        RES = json.load(open(os.path.join(OUT, 'results.json')))
        gf = fit_sample(g)
        muons = stand_muons()
        for var in ('tail', 'part'):
            p = json.load(open(os.path.join(pdir, f'params_{var}.json')))
            sc = Scorer(p, gf, muons, n=150000, n_p2=120000)
            log(f'[{var}] roadmap (possible steps only)')
            RES[f'design_{var}']['roadmap'], RES[f'design_{var}']['roadmap_blocked'] = roadmap(sc, sc.design(), dict(pitch=4.11, diam=0.5))
        json.dump(RES, open(os.path.join(OUT, 'results.json'), 'w'), indent=1, default=float)
        open(os.path.join(OUT, 'summary_roadmap.txt'), 'w').write('\n'.join(log_lines) + '\n')
        return
    RES = dict(part_a=part_a(g))
    a = RES['part_a']
    log('A. loss at x (near / any):', ', '.join(f'{r["x"]}: {r["near"]:.2f}/{r["any"]:.2f}' for r in a['loss_vs_x']))
    for r in a['gap_classes']:
        log(f'   gap {r["cls"]:>9}: {r["gap_true"]:.2f} mm true, {r["E"]:.0f} V/cm, DREAM {r["dream"]:.2f}, VMM-like {r["vmm"]:.2f} ({r["vmm_lo"]:.2f}-{r["vmm_hi"]:.2f}), median {r["med"]:.0f}')
    for r in a['gain_classes']:
        log(f'   gain {r["cls"]:>4}: lnG {r["lnG"]:+.2f}, DREAM {r["dream"]:.2f}, VMM-like {r["vmm"]:.2f}')
    log(f'   one common threshold vs each pad at its own median: {a["own_vs_common"]["common"]:.2f} vs {a["own_vs_common"]["own"]:.2f}')
    for r in a['scans']:
        log(f'   scan {r["ds"]:>14}: median {r["med"]:7.1f}, DREAM {r["dream"]:5.2f}, x own {r["own"]:5.2f}, fixed threshold {r["fixed"]:5.2f}')
    for r in a['mesh_scaling']:
        log(f'   mesh {r["dv"]:+d} V (k {r["k"]}): gain x{r["gain"]:.2f}, x {r["x"]:.3f}, loss {r["loss"]:.2f} ({r["loss_lo"]:.2f}-{r["loss_hi"]:.2f})')
    RES['vmm_side'] = vmm_side()
    gf = fit_sample(g)
    muons = stand_muons()
    log(f'stand muons used for the thresholds: {len(muons)}; median t_abs {muons.t_abs.median():.3f} (16-84 %: '
        f'{muons.t_abs.quantile(.16):.3f}-{muons.t_abs.quantile(.84):.3f})')
    RES['stand_t'] = dict(n=len(muons), median=float(muons.t_abs.median()), q16=float(muons.t_abs.quantile(.16)),
                          q84=float(muons.t_abs.quantile(.84)))
    for var in ('tail', 'part'):
        pf = os.path.join(pdir, f'params_{var}.json')
        if not os.path.exists(pf):
            log('missing', pf)
            continue
        p = json.load(open(pf))
        log(f'B. model variant {var}: ' + ', '.join(f'{k} {v:.3f}' if isinstance(v, float) else f'{k} {v}' for k, v in p.items()))
        RES[f'model_{var}'] = dict(params=p, validation=validate(p, gf, var), det5=validate_det5(p, var))
        RES[f'design_{var}'] = part_c(p, gf, muons, var, fast=fast)
    json.dump(RES, open(os.path.join(OUT, 'results.json'), 'w'), indent=1, default=float)
    log(f'done in {time.time() - t0:.0f} s')
    open(os.path.join(OUT, 'summary.txt'), 'w').write('\n'.join(log_lines) + '\n')


if __name__ == '__main__':
    main()
