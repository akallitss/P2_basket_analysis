#!/usr/bin/env python3
"""Figures for the weekly-meeting deck "VMM cosmic stand: where the missed muons go" (29 Nov 2026).

Simple, one-variable figures built from the det2 VMM-vs-DREAM audit products (AUDIT_det2_vmm_missed_muons_20261129.md):
  - DREAM long run of det2 (25 Nov, 430/730 V): stage-59 per-track table (dream_emu/tracks_long.pkl)
  - stand breakdown (breakdown/results.json, results_det5.json), measured pedestals (29 Nov)
  - measured 3.0 mm pillar lattice (stage 41, lattice_pad.npz), stage-49 per-pad drift gap / gain
  - stage-60 roadmap numbers (STUDY_vmm_efficiency_outlook_20261129.md)

Usage: python deck_vmm_breakdown_figs.py OUTDIR      (P2_basket_analysis/.venv python)
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Circle
from scipy.ndimage import gaussian_filter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'cosmic_bench_analysis'))

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
AN = os.path.expanduser('~/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2')
AUD = os.path.join(AN, 'vmm_stand_audit_20261129')
LR = os.path.join(AN, 'p2_det2_long_run_430_repositioned_11-25-26', 'long_run_det2_430_730')

RED, NAVY, TEAL, GREEN, AMBER, GREY, DARK = '#E50019', '#3E4A83', '#0093A7', '#2E8B3E', '#E8A33D', '#8C8C8C', '#262626'
SLATE, PURPLE = '#5B6770', '#8E44AD'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 13, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.edgecolor': '#555555', 'axes.labelcolor': DARK,
                     'xtick.color': DARK, 'ytick.color': DARK, 'axes.grid': True, 'grid.color': '#E3E3E3',
                     'grid.linewidth': 0.8, 'legend.frameon': False, 'savefig.dpi': 200})

R = json.load(open(os.path.join(AUD, 'breakdown', 'results.json')))
R5 = json.load(open(os.path.join(AUD, 'breakdown', 'results_det5.json')))
B = {d['label'].split(' (')[0].split(':')[0]: 100 * d['value'] for d in R['budget']}
X_VMM, X_LO, X_HI = 0.140, 0.131, 0.150          # threshold / median muon signal, measured pedestals (29 Nov)
MED = 1142.2                                     # det2 chamber median (DREAM ADC), connectors 3-5
DREAM_THR = 28.0                                 # DREAM hit rule in ADC (2.5 % of the median)
VMM_CONN = (3, 4, 5)
NUM = {}


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print('wrote', name)


# ------------------------------------------------------------------ DREAM tracks of det2 (stage-59 denominator)
T = pd.read_pickle(os.path.join(AUD, 'dream_emu', 'tracks_long.pkl'))
T = T[(T.dataset == 'long') & T.good & (T.sd >= 2.0) & (T.t_h <= 7.58)].copy()
T['a'] = T.a_near.fillna(0.0)
C = T[T.connector_N.isin(VMM_CONN)]
nohit = 100 * (~C.is_hit_near.astype(bool)).mean()
z = C.a / MED
NUM['dream_n_c345'] = len(C)
NUM['dream_nohit_c345'] = nohit
NUM['dream_below_vmm_c345'] = 100 * (z < X_VMM).mean()
print(f'DREAM conn 3-5: n {len(C)}, no hit {nohit:.2f} %, below x={X_VMM}: {NUM["dream_below_vmm_c345"]:.2f} %')

# ------------------------------------------------------------------ stand angle mix (weights for the DREAM tracks)
M = pd.read_pickle(os.path.join(AUD, 'breakdown', 'mid_muons.pkl'))
M = M[M.tested.astype(bool) & (M.gain <= 6) & ~M.badch.astype(bool) & ~M.cfg.str.contains('bscan')]
tb = np.array([0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.6, 9])
hs = np.histogram(M.tan, tb)[0] / len(M)
hd = np.histogram(C.tan_theta, tb)[0] / len(C)
wC = (hs / np.where(hd > 0, hd, 1))[np.clip(np.digitize(C.tan_theta, tb) - 1, 0, len(tb) - 2)]
wC = wC / wC.mean()
# the stand's "silent" = no hit anywhere in the chamber: use the largest pad anywhere in the event (a_any)
z = C.a_any.fillna(0.0) / MED
lostC = (~C.is_hit_any.astype(bool)).to_numpy() | (C.a_any.fillna(0.0) < DREAM_THR).to_numpy()
NUM['dream_nohit_c345_standw'] = 100 * np.average(lostC, weights=wC)
NUM['dream_below_vmm_c345_standw'] = 100 * np.average((z < X_VMM).to_numpy(), weights=wC)
print('stand-angle weighted: DREAM no hit %.2f, below VMM %.2f' % (NUM['dream_nohit_c345_standw'],
                                                                    NUM['dream_below_vmm_c345_standw']))

# ------------------------------------------------------------------ 1. the spectrum with the two thresholds
fig, ax = plt.subplots(figsize=(10, 4.6))
bins = np.arange(0, 2.501, 0.04)
zz = z.to_numpy()[~lostC]
ww = wC[~lostC]
h, _ = np.histogram(zz, bins, weights=ww)
h = 100 * h / wC.sum()
cen = 0.5 * (bins[1:] + bins[:-1])
col = np.where(cen < X_VMM, AMBER, '#B9C0D9')
ax.bar(cen, h, width=0.04, color=col, edgecolor='white', linewidth=0.4)
nh = NUM['dream_nohit_c345_standw']
ax.bar([-0.07], [nh], width=0.07, color=SLATE)
ax.axvline(0.025, color=SLATE, lw=2, ls='--')
ax.axvline(X_VMM, color=RED, lw=2.5)
ax.text(-0.07, nh + 0.15, 'no\nsignal', ha='center', va='bottom', fontsize=11, color=SLATE, fontweight='bold')
ax.text(X_VMM + 0.025, 4.6, 'VMM threshold\n14 % of the typical signal', color=RED, fontsize=12, va='top',
        fontweight='bold')
ax.text(0.30, 1.0, 'lost only by the VMM', color='#B9781A', fontsize=12, fontweight='bold', va='center')
ax.annotate('', xy=(0.09, 0.9), xytext=(0.29, 1.0), arrowprops=dict(arrowstyle='->', color='#B9781A', lw=1.5))
ax.set_xlim(-0.13, 2.5); ax.set_ylim(0, 5.4)
ax.set_xlabel('signal of the muon / typical signal of that pad')
ax.set_ylabel('muons [%] per bin')
ax.grid(axis='x', visible=False)
save(fig, 'f01_spectrum.png')

# ------------------------------------------------------------------ 2. loss vs threshold (one curve, stand angle mix)
xs = np.linspace(0.025, 0.30, 111)
zn = z.to_numpy()
loss = [100 * np.average(lostC | (zn < x), weights=wC) for x in xs]
fig, ax = plt.subplots(figsize=(7.6, 4.8))
ax.plot(np.r_[0, xs], np.r_[loss[0], loss], color=NAVY, lw=3)
ax.axvspan(X_LO, X_HI, color=RED, alpha=0.12, lw=0)
for x, lab, c in ((0.025, 'DREAM', SLATE), (X_VMM, 'VMM', RED)):
    y = 100 * np.average(lostC | (zn < x), weights=wC)
    NUM[f'curve_{lab}'] = y
    ax.plot([x], [y], 'o', ms=11, color=c, zorder=5)
    ax.annotate(f'{lab}: {y:.1f} %', (x, y), xytext=(x + 0.012, y - 2.2) if lab == 'DREAM' else (x - 0.10, y + 2.4), color=c,
                fontsize=14, fontweight='bold')
ax.set_xlim(0, 0.30); ax.set_ylim(0, 18)
ax.set_xlabel('threshold [fraction of the typical muon signal]')
ax.set_ylabel('muons below threshold [%]')
save(fig, 'f02_loss_vs_threshold.png')

# ------------------------------------------------------------------ 3. the pillar cell, two thresholds
la = dict(np.load(os.path.join(LR, '41_pillar_lattice', 'lattice_pad.npz')))
A = np.column_stack([la['a1'], la['a2']])          # columns = lattice vectors
Ainv = np.linalg.inv(A)
uv = (Ainv @ (T[['xp', 'yp']].to_numpy() - la['origin']).T).T % 1.0
NB = 24
lost_d = (T.a < DREAM_THR).to_numpy() | ~T.is_hit_near.astype(bool).to_numpy()
lost_v = (T.a < X_VMM * MED).to_numpy()
cnt, ue, ve = np.histogram2d(uv[:, 0], uv[:, 1], bins=NB, range=[[0, 1], [0, 1]])
hd, _, _ = np.histogram2d(uv[lost_d, 0], uv[lost_d, 1], bins=NB, range=[[0, 1], [0, 1]])
hv, _, _ = np.histogram2d(uv[lost_v, 0], uv[lost_v, 1], bins=NB, range=[[0, 1], [0, 1]])
sm = lambda a: gaussian_filter(a, 0.9, mode='wrap')
md, mv = 100 * sm(hd) / sm(cnt), 100 * sm(hv) / sm(cnt)
# render on a real-space window (pad frame, centred on a lattice point)
gx, gy = np.meshgrid(np.linspace(-4.5, 4.5, 361), np.linspace(-3.6, 3.6, 289))
g_uv = (Ainv @ np.vstack([gx.ravel(), gy.ravel()])).T % 1.0
iu = np.minimum((g_uv[:, 0] * NB).astype(int), NB - 1); iv = np.minimum((g_uv[:, 1] * NB).astype(int), NB - 1)
pts = [i * la['a1'] + j * la['a2'] for i in range(-3, 4) for j in range(-3, 4)]
pts = [p for p in pts if abs(p[0]) < 5 and abs(p[1]) < 4]
fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.9), constrained_layout=True)
for ax, m, ttl in ((axs[0], md, 'DREAM threshold (2.5 %)'), (axs[1], mv, 'VMM threshold (14 %)')):
    img = m[iu, iv].reshape(gx.shape)
    im = ax.imshow(img, origin='lower', extent=[-4.5, 4.5, -3.6, 3.6], cmap='magma_r', vmin=0, vmax=40)
    for p in pts:
        ax.add_patch(Circle(p, 0.4, fill=False, ec='white', lw=1.6, ls='--'))
    ax.set_title(ttl, fontsize=15, color=DARK)
    ax.set_xlabel('x [mm]'); ax.set_ylabel('y [mm]'); ax.grid(False)
    ax.set_aspect('equal')
cb = fig.colorbar(im, ax=axs, shrink=0.9)
cb.set_label('muons lost [%]')
save(fig, 'f03_pillar_cell.png')
dsp = T.d_sp.to_numpy()
for lo, hi in ((0, 0.5), (0.5, 1.0), (1.0, 99)):
    s = (dsp >= lo) & (dsp < hi)
    NUM[f'cell_{lo}_{hi}'] = dict(n=int(s.sum()), area=100 * s.mean(), dream=100 * lost_d[s].mean(),
                                  vmm=100 * lost_v[s].mean(), median=float(np.median(T.a.to_numpy()[s])))
print('cell', {k: v for k, v in NUM.items() if k.startswith('cell')})

# ------------------------------------------------------------------ 4. drift gap and gain maps (pad tiles)
import p2_qa_config as qa      # noqa: E402
import p2_mapping as pmap      # noqa: E402
cfg = qa.get_config('det2_long_repos')
ct = pmap.build_channel_table(cfg.run_config_path, cfg.MAP_CSV_PATH, det_type=cfg.DET_TYPE, det_name=cfg.DET_NAME,
                              strategy='reverse', strategy_overrides=cfg.STRATEGY_OVERRIDES)
tiles, verts = pmap.pad_tiles(ct)
tiles = tiles.reset_index(drop=True)
P49 = pd.read_csv(os.path.join(LR, '49_deform_decomposition', 'pads.csv')).set_index('channel_id')


def tile_map(ax, values, cmap, vmin, vmax, only=None, label=None, ring=None, ring2=None):
    v = tiles.channel_id.map(values)
    sel = tiles.connector_N.isin(only).to_numpy() if only is not None else np.ones(len(tiles), bool)
    ok = v.notna().to_numpy() & sel
    bg = PolyCollection(verts[~ok], facecolor='#EEEEEE', edgecolor='white', lw=0.3)
    ax.add_collection(bg)
    pc = PolyCollection(verts[ok], array=v[ok].to_numpy(), cmap=cmap, edgecolor='white', lw=0.3)
    pc.set_clim(vmin, vmax)
    ax.add_collection(pc)
    if ring is not None:
        rr = tiles.channel_id.isin(ring).to_numpy()
        ax.add_collection(PolyCollection(verts[rr], facecolor='none', edgecolor=RED, lw=2.4))
    if ring2 is not None:
        rr = tiles.channel_id.isin(ring2).to_numpy()
        ax.add_collection(PolyCollection(verts[rr], facecolor='none', edgecolor='white', lw=2.0))
    xy = verts[sel].reshape(-1, 2)
    ax.set_xlim(xy[:, 0].min() - 8, xy[:, 0].max() + 8); ax.set_ylim(xy[:, 1].min() - 8, xy[:, 1].max() + 8)
    ax.set_aspect('equal'); ax.grid(False)
    ax.set_xlabel('x [mm]'); ax.set_ylabel('y [mm]')
    return pc


gap = P49['gap'] * 1.11 if 'gap' in P49 else None   # stage-49 dry-gas mm scale x 1.11 (wet gas)
gain = np.exp(P49['lnG'])
fig, axs = plt.subplots(1, 2, figsize=(13, 4.4), constrained_layout=True)
pc = tile_map(axs[0], gap, 'viridis', 3.4, 5.4, only=VMM_CONN)
fig.colorbar(pc, ax=axs[0], shrink=0.85).set_label('drift gap [mm]')
axs[0].set_title('drift gap', fontsize=15)
pc = tile_map(axs[1], gain, 'RdBu_r', 0.5, 1.6, only=VMM_CONN)
fig.colorbar(pc, ax=axs[1], shrink=0.85).set_label('gain / chamber average')
axs[1].set_title('gas gain', fontsize=15)
save(fig, 'f04_gap_gain_maps.png')

# bars: loss at the VMM threshold far from the pillars, by gap class and gain tercile (DREAM tracks, conn 3-5)
F = C[C.d_sp > 1.0]
lf = 100 * (F.a < X_VMM * MED)
g_edges = np.nanpercentile(P49.lnG.dropna(), [100 / 3, 200 / 3])
grp_gap = pd.cut(F.gap * 1.11, [0, 4.0, 4.9, 99], labels=['thin gap\n< 4 mm', 'nominal\n4-4.9', 'thick\n> 4.9 mm'])
grp_gain = pd.cut(F.lnG, [-9, g_edges[0], g_edges[1], 9], labels=['low gain', 'middle', 'high gain'])
a_gap = lf.groupby(grp_gap, observed=False).agg(['mean', 'size'])
a_gain = lf.groupby(grp_gain, observed=False).agg(['mean', 'size'])
print('gap', a_gap, 'gain', a_gain, sep='\n')
NUM['tail_far_all'] = float(lf.mean())
fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.0), sharey=True, constrained_layout=True)
for ax, a, cols in ((axs[0], a_gap, ['#3B528B', '#21918C', '#5EC962']), (axs[1], a_gain, [NAVY, '#9BA3C9', RED])):
    b = ax.bar(range(3), a['mean'], color=cols[::-1] if ax is axs[1] else cols, width=0.62)
    for i, (m, n) in enumerate(zip(a['mean'], a['size'])):
        ax.text(i, m + 0.25, f'{m:.1f} %', ha='center', fontsize=15, fontweight='bold', color=DARK)
    ax.set_xticks(range(3)); ax.set_xticklabels(a.index.astype(str), fontsize=13)
    ax.grid(axis='x', visible=False)
axs[0].set_ylabel('below VMM threshold [%]', fontsize=13); axs[0].set_ylim(0, 9.5)
axs[1].bar_label = None
axs[1].set_xticklabels(['low\ngain', 'middle', 'high\ngain'], fontsize=13)
save(fig, 'f05_tail_bars.png')

# ------------------------------------------------------------------ 5. stand vs prediction, pad maps
PD = pd.DataFrame(R['pads'])
PD = PD[PD.n >= 30]
bad = PD[PD.bad].cid.tolist()
other = PD[(~PD.bad) & (PD.zsc > 3) & (PD.n >= 50)].cid.tolist()
NUM['other_pads'] = PD[(~PD.bad) & (PD.zsc > 3) & (PD.n >= 50)][['pv', 'pc']].values.tolist()
fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
pc = tile_map(axs[0], PD.set_index('cid').sil * 100, 'viridis', 0, 30, only=VMM_CONN, ring=bad, ring2=other)
axs[0].set_title('VMM stand: muons with no hit', fontsize=15)
pc = tile_map(axs[1], PD.set_index('cid').pred * 100, 'viridis', 0, 30, only=VMM_CONN, ring=bad, ring2=other)
axs[1].set_title('DREAM data cut at the VMM thresholds', fontsize=15)
fig.colorbar(pc, ax=axs, shrink=0.85).set_label('muons lost [%]')
save(fig, 'f06_pad_maps.png')
good = PD[~PD.bad]
NUM['pads_corr'] = float(np.corrcoef(good.sil, good.pred)[0, 1])
NUM['pads_n'] = int(len(PD))

# ------------------------------------------------------------------ 6. threshold scan: measured vs predicted
K = pd.DataFrame(R['kscan']).sort_values('K')
dmv = (K.K + 12) * 0.8                    # mV above the REF thresholds
fig, ax = plt.subplots(figsize=(8.2, 4.9))
ax.plot(dmv, 100 * K.pred, '-', color=AMBER, lw=3, label='predicted from the DREAM data')
ax.errorbar(dmv, 100 * K.silent, yerr=100 * K.err, fmt='o', ms=9, color=NAVY, capsize=0, lw=2,
            label='measured on the VMM stand')
ax.set_xlabel('threshold raised above the reference setting [mV]')
ax.set_ylabel('muons with no hit [%]')
ax.set_ylim(0, 45)
ax.legend(loc='upper left', fontsize=13)
save(fig, 'f07_kscan.png')

# ------------------------------------------------------------------ 7. angle
A_ = pd.DataFrame(R['by_tan'])
A_ = A_[A_.n > 1000]
mid = [float(s.strip('(]').split(',')[0]) + 0.025 if float(s.strip('(]').split(',')[1]) - float(s.strip('(]').split(',')[0]) < 0.06
       else 0.5 * sum(map(float, s.strip('(]').split(','))) for s in A_.tan]
ang = np.degrees(np.arctan(mid))
fig, ax = plt.subplots(figsize=(8.2, 4.9))
ax.plot(ang, A_.pred_DREAM0, 'o--', color=SLATE, lw=2, ms=8, label='DREAM, at its own threshold')
ax.plot(ang, A_.pred, 's-', color=AMBER, lw=2.5, ms=8, label='DREAM data cut at the VMM threshold')
ax.errorbar(ang, A_.silent, yerr=A_.err, fmt='o', color=NAVY, ms=9, lw=2, label='VMM stand')
ax.set_xlabel('track angle to the normal [deg]')
ax.set_ylabel('muons with no hit [%]')
ax.set_ylim(0, 17)
ax.legend(loc='lower left', fontsize=12)
save(fig, 'f08_angle.png')

# ------------------------------------------------------------------ 8. det5 control
g = R5['groups']
labs = ['connector 5', 'connectors 3-4']
ks = ['connector 5 (chips 12, 13), all pads', 'connectors 3-4 (chips 8-11), all pads']
fig, ax = plt.subplots(figsize=(7.4, 4.6))
w = 0.36
for i, k in enumerate(ks):
    ax.bar(i - w / 2, 100 * g[k]['pred'], w, color=AMBER, label='predicted from DREAM' if i == 0 else None)
    ax.bar(i + w / 2, 100 * g[k]['silent'], w, color=NAVY, label='measured on the stand' if i == 0 else None)
    ax.text(i - w / 2, 100 * g[k]['pred'] + 0.4, f"{100 * g[k]['pred']:.1f}", ha='center', fontsize=13)
    ax.text(i + w / 2, 100 * g[k]['silent'] + 0.4, f"{100 * g[k]['silent']:.1f}", ha='center', fontsize=13,
            fontweight='bold')
ax.set_xticks([0, 1]); ax.set_xticklabels(labs, fontsize=13)
ax.set_ylabel('muons with no hit [%]'); ax.set_ylim(0, 23)
ax.grid(axis='x', visible=False)
ax.legend(loc='upper left', fontsize=12)
save(fig, 'f09_det5.png')

# ------------------------------------------------------------------ 9. waterfall 100 -> 86.2
steps = [('muons\ncrossing', 100.0, None),
         ('chamber', -B['nothing for DREAM either'], SLATE),
         ('VMM\nthreshold', -B['VMM threshold on the low-amplitude tail'], AMBER),
         ('12 bad\npads', -B['VMM channels far above their neighbours'], PURPLE),
         ('dead time,\nread-out,\nwindow', -(B['dead time'] + B['hit lost in the read-out chain'] + B['HV events']
                                                + B['hit outside the 140-310 ns window']), GREY),
         ('not\nattributed', -B['not attributed'], RED)]
fig, ax = plt.subplots(figsize=(9.4, 4.7))
lvl = 100.0
xs_ = []
for i, (lab, v, c) in enumerate(steps):
    if c is None:
        ax.bar(i, v, color='#C9CEDF', width=0.62)
        ax.text(i, v + 0.3, '100 %', ha='center', fontsize=13, fontweight='bold')
        continue
    ax.bar(i, -v, bottom=lvl + v, color=c, width=0.62)
    ax.text(i, lvl + 0.3, f'−{-v:.1f}', ha='center', fontsize=14, fontweight='bold', color=c)
    ax.plot([i - 0.69, i + 0.31], [lvl, lvl], color='#999999', lw=1, ls=':')
    lvl += v
eff = lvl
ax.bar(len(steps), eff, color=GREEN, width=0.62)
ax.text(len(steps), eff + 0.3, f'{eff:.1f} %', ha='center', fontsize=15, fontweight='bold', color=GREEN)
ax.plot([len(steps) - 1 - 0.31, len(steps) + 0.31], [eff, eff], color='#999999', lw=1, ls=':')
ax.set_xticks(range(len(steps) + 1))
ax.set_xticklabels([s[0] for s in steps] + ['VMM\nstand'], fontsize=13)
ax.set_ylim(80, 101.5)
ax.set_ylabel('muons with a hit [%]')
ax.grid(axis='x', visible=False)
save(fig, 'f10_waterfall.png')
NUM['budget'] = B

# ------------------------------------------------------------------ 10. the leftover against the day-to-day change
fig, ax = plt.subplots(figsize=(6.4, 3.9))
labs = ['det2: not attributed', 'det5 at the same\nposition (conn. 5)', 'det2 on DREAM:\n24 Nov vs 25 Nov']
vals = [B['not attributed'], 100 * (g[ks[0]]['silent'] - g[ks[0]]['pred']), 2.5]
errs = [[B['not attributed'] - 1.1, 2.1 - B['not attributed']], [0.6, 0.6], [0.0, 0.0]]
cols = [RED, NAVY, SLATE]
for i, (v, e, c) in enumerate(zip(vals, errs, cols)):
    ax.barh(i, v, color=c, height=0.55)
    ax.errorbar(v, i, xerr=[[e[0]], [e[1]]], color=DARK, capsize=4, lw=1.5)
    ax.text(v + e[1] + 0.1, i, f'{v:.1f}', va='center', fontsize=14, fontweight='bold', color=c)
ax.set_yticks(range(3)); ax.set_yticklabels(labs, fontsize=12)
ax.invert_yaxis()
ax.set_xlim(0, 4)
ax.set_xlabel('points of efficiency')
ax.grid(axis='y', visible=False)
save(fig, 'f11_leftover.png')

# ------------------------------------------------------------------ 11. roadmap (stage 60)
rm = [('det2 today\n(measured)', 86.2, 86.2, 86.2, NAVY),
      ('+ fix 6 bad channels,\nwider time window', 87.5, 87.5, 87.5, '#7B86B8'),
      ('+ new board: pillars\n0.5 mm on 4.11 mm', 93.2, 92.7, 93.8, TEAL),
      ('+ drift gap\n4.4 → 6 mm', 94.5, 94.3, 94.6, GREEN)]
fig, ax = plt.subplots(figsize=(8.4, 4.3))
for i, (lab, v, lo, hi, c) in enumerate(rm):
    ax.barh(i, v - 80, left=80, color=c, height=0.58)
    if hi > lo:
        ax.errorbar(v, i, xerr=[[v - lo], [hi - v]], color=DARK, capsize=5, lw=1.6)
    ax.text(hi + 0.25, i, f'{v:.1f} %' if hi == lo else f'{lo:.1f}–{hi:.1f} %', va='center', fontsize=14,
            fontweight='bold', color=c)
ax.axvline(95, color=GREY, ls='--', lw=1.5)
ax.text(95.15, -0.62, 'ceiling ~95 %', color=GREY, fontsize=12)
ax.set_yticks(range(len(rm))); ax.set_yticklabels([r[0] for r in rm], fontsize=12)
ax.set_ylim(3.45, -0.9); ax.set_xlim(80, 100)
ax.set_xlabel('VMM stand efficiency [%] (any hit)')
ax.grid(axis='y', visible=False)
save(fig, 'f12_roadmap.png')

# ------------------------------------------------------------------ backup: survival curves stand vs DREAM
S = R['spectrum']['survival']
fig, ax = plt.subplots(figsize=(8.4, 4.8))
zs = np.array(S['z'])
ax.plot(zs, 100 * np.array(S['dream']), color=SLATE, lw=3, label='DREAM bench (det2, 25 Nov)')
ax.plot(zs, 100 * np.array(S['g4.5']), color=NAVY, lw=2.5, label='VMM stand (det2, gain 4.5)')
ax.axvspan(X_LO, X_HI, color=RED, alpha=0.12, lw=0)
ax.text(X_VMM, 52, 'VMM\nthreshold', color=RED, ha='center', fontsize=12)
ax.set_xlim(0, 1.5); ax.set_ylim(40, 101)
ax.set_xlabel('signal / typical signal of the pad')
ax.set_ylabel('muons above this signal [%]')
ax.legend(loc='upper right', fontsize=12)
save(fig, 'b01_survival.png')

json.dump(NUM, open(os.path.join(OUT, 'deck_numbers.json'), 'w'), indent=1, default=float)
print(json.dumps(NUM, indent=1, default=float)[:3000])
