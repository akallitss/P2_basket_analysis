#!/usr/bin/env python3
"""Measured test of "more avalanche gain -> fewer muons lost on the VMM", from existing data (det1).

The avalanche gain of each det1 pad is read from the Fe55 map (9 Sep, ADC per primary electron at 430 V); each pad also has its
VMM stand muons (runs 268-388, REF settings). Pads are sorted by avalanche gain, and by electronic threshold in ADC, and the
silent share (no hit above threshold near the track) is compared. Model column: p2_charge_mc at the stand angles, each
muon compared with the threshold in electrons of its own channel (same as the deck figures).

Figures: gain_map, silent_vs_gain, adc_vs_gain, per_chip; table gain_quartiles.csv.
Run: .venv/bin/python fe55_analysis/deck/make_figs_gain_pads.py OUTDIR
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import fe55_muon_primaries as F  # noqa: E402
import fe55_primaries_efficiency as E  # noqa: E402
import p2_charge_mc as mc  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

OUT = sys.argv[1] if len(sys.argv) > 1 else '.'
os.makedirs(OUT, exist_ok=True)
BLUE, ORANGE, AQUA, INK, MUTED, GRID = '#257de0', '#f47230', '#00b894', '#222222', '#6b6b6b', '#dcdcdc'
plt.rcParams.update({'font.size': 13, 'axes.edgecolor': '#9a9a9a', 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
                     'legend.frameon': False})


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=150)
    plt.close(fig)
    print('  ', name)


# ------------------------------------------------------------------ data: muons with pad gain and channel threshold
M = F.muons(lambda s: None)
fe = pd.read_csv(F.FE_MAP)
fe = fe[fe.valid].copy()
fe['e_adc'] = (fe.pad_peak_adc - F.PED_FE) * F.lin(fe.pad_peak_adc) * np.exp(10 * E.S0) / F.N_E
d, i = cKDTree(fe[['pad_cx', 'pad_cy']].values).query(M[['pcx', 'pcy']].values)
M['e_adc'] = np.where(d < 1, fe.e_adc.values[i], np.nan)
M = M[M.e_adc.notna() & M.cls.isin([3, 6])].copy()
M['lab'] = [f'g{g:.1f} ' + ('REF' if f == 'REF' else f'R{int(R)}') for g, f, R in zip(M.gain, M.fam, M.R)]
x = pd.read_csv(F.AUD + 'calib/x_channels.csv')
x = x[x.chamber == 'P2_OUT'].merge(pd.read_csv(F.AUD + 'pedestal/pedestal_direct.csv').rename(columns={'ped': 'pm'}),
                                   on=['gain', 'vmm', 'ch'])
x['thr3'] = (x.e_mode - x.pm) * 3 / x.gain
M = M.merge(x[['lab', 'vmm', 'ch', 'thr3']].rename(columns={'vmm': 'pv', 'ch': 'pc'}), on=['lab', 'pv', 'pc'], how='left')
M['thr_e'] = M.thr3 / M.e_adc
M = M[M.thr_e > 0]
M['sil'] = M.cls == 3
R = M[M.lab == 'g4.5 REF'].copy()
G0 = R.groupby(['pcx', 'pcy']).e_adc.first().median()
R['g_rel'] = R.e_adc / G0
print(f'REF muons {len(R)}, pads {R.groupby(["pcx", "pcy"]).ngroups}, median gain {G0:.2f} ADC/e')


def quart(D, col, q=4):
    D = D.copy()
    D['b'] = pd.qcut(D[col], q, labels=False)
    g = D.groupby('b').agg(med=(col, 'median'), n=('sil', 'size'), sil=('sil', 'mean'), pads=('pcx', 'nunique'))
    g['err'] = np.sqrt(g.sil * (1 - g.sil) / g.n) * 100
    g['sil'] *= 100
    return g, D


# model per gain quartile
N = 60000
ang = R[['tx', 'ty']].dropna().sample(N, replace=True, random_state=3).values
rng = np.random.default_rng(5)
tr = dict(gap=np.full(N, 4.0), tx=ang[:, 0], ty=ang[:, 1], lnG=np.zeros(N))
amp = mc.simulate(tr, dict(r_off=0.25, s_p=0.7, theta=0.5, s_smear=0.15), dict(pitch=3.0, diam=0.8), rng)['amp']
_, _, med_meas = E.measured()
amp = amp * med_meas / np.median(amp)
gq, Rq = quart(R, 'g_rel')
gq['model'] = [np.mean(amp < D.sample(N, replace=True, random_state=1).thr_e.values) * 100 for _, D in Rq.groupby('b')]
aq, _ = quart(R, 'thr3')
gq.to_csv(os.path.join(OUT, 'gain_quartiles.csv'))
print(gq.round(2).to_string())
print(aq.round(2).to_string())

# ------------------------------------------------------------------ 1 gain map (Fe55)
used = R.groupby(['pcx', 'pcy']).size().reset_index()
fig, ax = plt.subplots(figsize=(7.4, 6.2), layout='constrained')
ax.scatter(fe.pad_cx, fe.pad_cy, color=GRID, marker='s', s=62, lw=0)
ug = used.merge(R.groupby(['pcx', 'pcy']).g_rel.first().reset_index(), on=['pcx', 'pcy'])
sc = ax.scatter(ug.pcx, ug.pcy, c=ug.g_rel, cmap='viridis', vmin=0.6, vmax=1.4, marker='s', s=62, lw=0)
cb = fig.colorbar(sc, ax=ax, shrink=0.85)
cb.set_label('avalanche gain of the pad / chamber median (Fe55)')
ax.set_aspect('equal')
ax.set_xlabel('x [mm]')
ax.set_ylabel('y [mm]')
ax.grid(False)
ax.set_title('det1: avalanche gain from the Fe55 peak of each pad\n(grey: pads without stand muons)', fontsize=12.5,
             loc='left')
save(fig, 'gain_map')

# ------------------------------------------------------------------ 2 silent vs gain quartile (data only; + model for the backup)
for with_model in (False, True):
    fig, ax = plt.subplots(figsize=(7.6, 5.6), layout='constrained')
    ax.errorbar(gq.med, gq.sil, yerr=gq.err, fmt='o', ms=11, color=BLUE, elinewidth=2, capsize=0,
                label='measured (VMM stand)')
    if with_model:
        ax.plot(gq.med, gq.model, 'D', ms=9, mfc='white', mec=INK, mew=1.8, label='model, Fe55 electron scale (no fit)')
        ax.legend(loc='lower left', fontsize=11.5)
    for xv, yv in zip(gq.med, gq.sil):
        ax.text(xv + 0.025, yv + 0.25, f'{yv:.1f} %', fontsize=12)
    ax.set_xlim(0.65, 1.4)
    ax.set_ylim(0, 16)
    ax.set_xlabel('avalanche gain of the pad / chamber median  (Fe55)\n(4 groups of pads, ~2300 muons each)')
    ax.set_ylabel('muons lost by the VMM (silent) [%]')
    save(fig, 'silent_vs_gain_model' if with_model else 'silent_vs_gain')

# ------------------------------------------------------------------ 3 ADC threshold vs avalanche gain, same pads
fig, axs = plt.subplots(1, 2, figsize=(12.5, 5.0), layout='constrained', sharey=True)
for ax, g, col, xl, t in ((axs[0], aq, ORANGE, 'electronic threshold of the channel [ADC]', 'Sorted by electronic threshold'),
                          (axs[1], gq, BLUE, 'avalanche gain of the pad / chamber median', 'Sorted by avalanche gain (Fe55)')):
    ax.bar(range(4), g.sil, yerr=g.err, color=col, width=0.62, edgecolor='white', error_kw=dict(ecolor=INK, lw=1.3))
    lab = [f'{v:.0f}' for v in g.med] if g is aq else [f'{v:.2f}' for v in g.med]
    ax.set_xticks(range(4))
    ax.set_xticklabels(['lowest\n' + lab[0], lab[1], lab[2], 'highest\n' + lab[3]])
    for k, v in enumerate(g.sil):
        ax.text(k, v + 0.7, f'{v:.1f} %', ha='center', fontsize=12)
    ax.set_xlabel(xl)
    ax.set_title(t, loc='left', fontsize=14, fontweight='bold')
    ax.grid(axis='x', visible=False)
axs[0].set_ylabel('muons lost (silent) [%]')
axs[0].set_ylim(0, 16)
save(fig, 'adc_vs_gain')

# ------------------------------------------------------------------ 4 per chip
rows = []
for v, D in R.groupby('pv'):
    med = D.groupby(['pcx', 'pcy']).e_adc.first().median()
    lo, hi = D[D.e_adc < med], D[D.e_adc >= med]
    rows.append((v, lo.sil.mean() * 100, hi.sil.mean() * 100, np.sqrt(lo.sil.mean() * (1 - lo.sil.mean()) / len(lo)) * 100,
                 np.sqrt(hi.sil.mean() * (1 - hi.sil.mean()) / len(hi)) * 100))
pc = pd.DataFrame(rows, columns=['vmm', 'low', 'high', 'elow', 'ehigh'])
diff = pc.low - pc.high
fig, ax = plt.subplots(figsize=(5.6, 4.6), layout='constrained')
y = np.arange(len(pc))[::-1]
for yy, r in zip(y, pc.itertuples()):
    ax.plot([r.high, r.low], [yy, yy], color=GRID, lw=5, zorder=1)
ax.errorbar(pc.low, y, xerr=pc.elow, fmt='o', ms=10, color=MUTED, label='lower-gain half of its pads', zorder=2)
ax.errorbar(pc.high, y, xerr=pc.ehigh, fmt='o', ms=10, color=BLUE, label='higher-gain half of its pads', zorder=3)
ax.set_yticks(y)
ax.set_yticklabels([f'VMM {v}' for v in pc.vmm])
ax.set_xlim(0, 20)
ax.set_xlabel('muons lost (silent) [%]')
ax.legend(loc='upper right', fontsize=10)
ax.grid(axis='y', visible=False)
ax.set_title(f'Inside each chip: {diff.mean():.1f} +- {diff.std(ddof=1) / np.sqrt(len(diff)):.1f} points\nfewer lost on the higher-gain pads', loc='left', fontsize=12.5)
save(fig, 'per_chip')
pc.to_csv(os.path.join(OUT, 'gain_per_chip.csv'), index=False)

# ------------------------------------------------------------------ 5 DREAM control: same pads, DREAM bench, own and VMM-like threshold
# det1_long5 (19-20 Jul, 415/615 V), stage-59 per-track table: every M3 track with the largest pad amplitude within
# 22 mm (aw_near, in-time window) and the DREAM hit flag. Denominator as stage 59: tracks >= 2 mm inside the live area.
# Pads with > 30 % DREAM no-hit (dead / bench channels in July) are excluded.
TRK = ('/local/home/ak271430/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det1/p2_det1_long_run_efficiency_7-19-26/'
       'long_run_det1_415_615/59_vmm_threshold_emulation/tracks_det1_long5.pkl')
X_VMM = float(np.median(R.thr_e) / R[~R.sil].q3.div(R[~R.sil].e_adc).median())   # VMM threshold / median recorded muon
t = pd.read_pickle(TRK)
t = t[t.good & (t.sd >= 2)].dropna(subset=['pad_cx']).copy()
d, i = cKDTree(fe[['pad_cx', 'pad_cy']].values).query(t[['pad_cx', 'pad_cy']].values)
t['g_rel'] = np.where(d < 1, fe.e_adc.values[i] / G0, np.nan)
stand = set(zip(R.pcx.round(1), R.pcy.round(1)))
t = t[t.g_rel.notna().values & np.array([(round(a, 1), round(b, 1)) in stand for a, b in zip(t.pad_cx, t.pad_cy)])]
bad = t.groupby(['pad_cx', 'pad_cy']).is_hit_near.mean()
bad = bad[bad < 0.7].index
t = t[~t.set_index(['pad_cx', 'pad_cy']).index.isin(bad)]
edges = np.r_[0, R.g_rel.quantile([.25, .5, .75]).values, 9]
t['b'] = pd.cut(t.g_rel, edges, labels=False)
med_d = t.loc[t.is_hit_near, 'aw_near'].median()
thr_v = X_VMM * med_d
dc = t.groupby('b').agg(n=('good', 'size'), dream=('is_hit_near', lambda v: 100 * (1 - v.mean())),
                        emu=('aw_near', lambda v: 100 * np.mean(v < thr_v)))
for c in ('dream', 'emu'):
    dc[c + '_e'] = np.sqrt(dc[c] / 100 * (1 - dc[c] / 100) / dc.n) * 100
xs = np.array([0.02, 0.03, 0.05, 0.075, 0.1, 0.13, 0.16, 0.2, 0.25, 0.3])
gap = []
for x_ in xs:
    L = t.groupby('b').aw_near.apply(lambda v: 100 * np.mean(v < x_ * med_d))
    gap.append(L.iloc[0] - L.iloc[-1])
print(f'DREAM control: {len(t)} tracks, {t.groupby(["pad_cx", "pad_cy"]).ngroups} pads ({len(bad)} bench-dead excluded), '
      f'median found {med_d:.0f} ADC, VMM-like threshold x={X_VMM:.3f} -> {thr_v:.0f} ADC')
print(dc.round(2).to_string())
print('low-high vs x:', dict(zip(xs, np.round(gap, 2))))
dc.to_csv(os.path.join(OUT, 'dream_control.csv'))

fig, axs = plt.subplots(1, 2, figsize=(13.5, 5.4), layout='constrained', gridspec_kw=dict(width_ratios=(1.15, 1)))
ax = axs[0]
xg = np.arange(4)
ax.errorbar(xg, gq.sil, yerr=gq.err, fmt='o-', ms=10, lw=2, color=BLUE, label='VMM stand, measured')
ax.errorbar(xg, dc.emu, yerr=dc.emu_e, fmt='s--', ms=9, lw=2, color=ORANGE,
            label=f'DREAM muons, threshold raised to the VMM level ({X_VMM:.2f} x median)')
ax.errorbar(xg, dc.dream, yerr=dc.dream_e, fmt='D-', ms=9, lw=2, color=INK, label='DREAM, as recorded')
ax.set_xticks(xg)
ax.set_xticklabels([f'lowest\n{gq.med.iloc[0]:.2f}', f'{gq.med.iloc[1]:.2f}', f'{gq.med.iloc[2]:.2f}',
                    f'highest\n{gq.med.iloc[3]:.2f}'])
ax.set_xlabel('avalanche gain of the pad / chamber median (Fe55), same pads')
ax.set_ylabel('muons lost [%]')
ax.set_ylim(0, 16)
ax.legend(loc='upper right', fontsize=10.5)
ax.set_title('Same pads, three thresholds', loc='left', fontsize=14, fontweight='bold')
ax = axs[1]
ax.plot(xs, gap, 'o-', color=ORANGE, lw=2, ms=7, label='DREAM muons, threshold raised offline')
ax.plot([X_VMM], [gq.sil.iloc[0] - gq.sil.iloc[3]], 'o', ms=12, color=BLUE, label='VMM stand, measured')
ax.axvline(X_VMM, color=BLUE, ls=':', lw=1.2)
ax.text(X_VMM * 1.03, 0.4, 'VMM\nthreshold', fontsize=11)
ax.set_xlabel('threshold / median muon signal')
ax.set_ylabel('lowest-gain group minus highest-gain group\n[points of muons lost]')
ax.set_xlim(0, 0.32)
ax.set_ylim(0, 8)
ax.legend(loc='upper left', fontsize=10.5)
ax.set_title('The gain effect grows with the threshold', loc='left', fontsize=14, fontweight='bold')
save(fig, 'dream_control')
