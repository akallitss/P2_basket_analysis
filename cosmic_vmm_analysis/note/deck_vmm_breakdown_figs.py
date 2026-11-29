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

# ------------------------------------------------------------------ 12. history: every stand setting on the DREAM curve
sys.path.insert(0, os.path.join(HERE, '..'))
_argv = sys.argv; sys.argv = ['x']
import det2_audit_breakdown as BRK    # noqa: E402
sys.argv = _argv
mp_ = pd.read_csv(os.path.join(HERE, '..', '..', 'Detector_Mapping', 'P2_BASKET', 'P2_BASKET_mapping.csv'))
lo_ = mp_.connector_number.min()
pxy = mp_[mp_.connector_number.isin([3 + lo_ - 1, 4 + lo_ - 1, 5 + lo_ - 1])][['channel_id', 'pad_cx', 'pad_cy']]
pxy = pxy.reset_index(drop=True)
tl = pd.read_pickle(os.path.join(AUD, 'dream_emu', 'tracks_long.pkl'))
tl = tl[tl.good & (tl.sd >= 2) & tl.connector_N.isin([3, 4, 5])].copy()
DR = BRK.Dream(tl, BRK.gain_map(tl, pxy))
K_VMM, U_REF, U_MED = 0.0274, 4.54, 32.4          # VMM unit per DREAM ADC, REF median threshold and median signal [units]
MM = pd.read_pickle(os.path.join(AUD, 'breakdown', 'mid_muons.pkl'))
Rf = MM[(MM.fam == 'REF') & ~MM.badch.astype(bool) & MM.tested.astype(bool)]
xs_h = np.linspace(0.03, 0.62, 60)
pred_h = [100 * DR.F((Rf.zT + (U_MED * x - U_REF) / (K_VMM * Rf.m_pred)).clip(lower=0).to_numpy(), Rf.tb.to_numpy()).mean()
          for x in xs_h]
NUM['hist_pred_at_ref'] = float(np.interp(0.14, xs_h, pred_h))
BC = pd.DataFrame(R['by_cfg']).set_index('cfg')
zref = Rf.zT.median()
cfg_x = {c: 0.140 * MM[(MM.cfg == c) & ~MM.badch.astype(bool) & MM.tested.astype(bool)].zT.median() / zref for c in BC.index}
KS = pd.DataFrame(R['kscan'])
KS['x'] = (U_REF + (KS.K + 12) * 0.8 * 1.11 / 4.5) / U_MED
fig, ax = plt.subplots(figsize=(9.6, 5.0))
ax.plot(xs_h, pred_h, color=NAVY, lw=3, label='DREAM data of det2 cut at that threshold')
ax.plot([0.025], [B['nothing for DREAM either']], 'o', ms=11, color=SLATE)
ax.annotate('DREAM itself', (0.025, B['nothing for DREAM either']), xytext=(0.035, 1.2), color=SLATE, fontsize=12,
            fontweight='bold')
# global scan: K >= 0 one point each; below the noise onset (K -4 ... -16) pooled, the pads still live only
LIVE_MID = {0: 372, -4: 358, -6: 343, -8: 332, -10: 326, -12: 308, -14: 290, -16: 279}   # wk2/summary.txt result 5
KW = pd.DataFrame([r for r in R['kscan']])
KW['x'] = (U_REF + (KW.K + 12) * 0.8 * 1.11 / 4.5) / U_MED
hi_ = KW[KW.K >= 0]
ax.errorbar(hi_.x, 100 * hi_.silent, yerr=100 * hi_.err, fmt='D', ms=8, color=GREY, lw=1.5,
            label='3–5 Nov: one threshold per chip (global scan)')
k0 = hi_[hi_.K == 0].iloc[0]
lo_ = KW[(KW.K <= -4) & (KW.K >= -16)]
lo_ = lo_.assign(k=lo_.silent * lo_.n)
n_lo = lo_.n.sum(); s_lo = lo_.k.sum() / n_lo; e_lo = np.sqrt(s_lo * (1 - s_lo) / n_lo)
x_lo = (lo_.x * lo_.n).sum() / n_lo
ax.errorbar([x_lo], [100 * s_lo], xerr=[[x_lo - lo_.x.min()], [lo_.x.max() - x_lo]], yerr=[100 * e_lo], fmt='D', ms=11,
            mfc='white', mec=GREY, mew=2, color=GREY, lw=1.5, capsize=3)
m_lo = [384 - 5 - LIVE_MID[int(k)] for k in (lo_.K.max(), lo_.K.min())]
NUM['kscan_pooled'] = dict(silent=100 * s_lo, err=100 * e_lo, n=int(n_lo), x=float(x_lo), masked=m_lo,
                           K=[int(lo_.K.max()), int(lo_.K.min())],
                           k0=100 * float(k0.silent))
ax.annotate(f'global threshold below the noise onset:\n{100 * s_lo:.1f} % on the pads still live,\n'
            f'but {m_lo[0]}–{m_lo[1]} of 384 pads masked',
            (x_lo, 100 * s_lo), xytext=(0.20, 2.0), fontsize=11.5, color=DARK,
            arrowprops=dict(arrowstyle='->', color=GREY))
ax.annotate('noise onset\n(K = 0)', (k0.x, 100 * k0.silent), xytext=(0.245, 9.0), fontsize=11,
            color=GREY, arrowprops=dict(arrowstyle='->', color=GREY))
g36 = [c for c in BC.index if c.startswith('g3') or c.startswith('g6')]
ax.plot([cfg_x[c] for c in g36], [BC.loc[c, 'silent'] for c in g36], 'o', ms=9, color=TEAL,
        label='19–22 Nov: VMM gain 3 / 6, noise 2–50 Hz')
g9 = [c for c in BC.index if c.startswith('g9')]
ax.plot([cfg_x[c] for c in g9], [BC.loc[c, 'silent'] for c in g9], '^', ms=10, color=AMBER, label='19–22 Nov: VMM gain 9')
ax.plot([0.140], [BC.loc['g4.5 trimmed_Km18', 'silent']], '*', ms=20, color=RED, zorder=6,
        label='13 Nov: per-channel thresholds (REF), today')
ax.set_xlim(0, 0.62); ax.set_ylim(0, 45)
ax.set_xlabel('threshold [fraction of the typical muon signal]')
ax.set_ylabel('muons with no hit [%]')
h_, l_ = ax.get_legend_handles_labels()
order = [l_.index(x) for x in sorted(l_, key=lambda t: ('DREAM' not in t, t[:1] != '3', t[:2] != '13', 'gain 9' in t))]
ax.legend([h_[i] for i in order], [l_[i] for i in order], loc='upper left', fontsize=11.5)
save(fig, 'f13_history.png')
NUM['hist_points'] = dict(K0=[float(k0.x), float(100 * k0.silent)], REF=[0.14, float(BC.loc['g4.5 trimmed_Km18', 'silent'])],
                          g36=[[cfg_x[c], float(BC.loc[c, 'silent'])] for c in g36],
                          g9=[[cfg_x[c], float(BC.loc[c, 'silent'])] for c in g9])
print('history', NUM['hist_points'], 'pred at 0.14', NUM['hist_pred_at_ref'])

# ------------------------------------------------------------------ electronics chain, one figure per test
G6 = MM[MM.tested.astype(bool) & (MM.gain <= 6) & ~MM.badch.astype(bool) & ~MM.cfg.str.contains('bscan')]
sil6 = G6.sil.astype(bool)
# e1 dead time: silent vs time since the previous hit on the same channel
edges = [0, 1e4, 1e5, 1e6, 1e7, 1e8, np.inf]
labs = ['< 10 µs', '10–100 µs', '0.1–1 ms', '1–10 ms', '10–100 ms', '> 0.1 s']
cut = pd.cut(G6.dt_chan, edges, labels=labs, right=False)
st = sil6.groupby(cut, observed=False).agg(['mean', 'size'])
fig, ax = plt.subplots(figsize=(8.4, 4.6))
cols = [RED] + [NAVY] * 5
ax.bar(range(6), 100 * st['mean'], color=cols, width=0.62)
for i, (m, n) in enumerate(zip(st['mean'], st['size'])):
    ax.text(i, 100 * m + 1.2, f'{100 * m:.0f} %', ha='center', fontsize=14, fontweight='bold')
ax.set_xticks(range(6))
ax.set_xticklabels([f'{l}\n({100 * n / len(G6):.1f} %)' for l, n in zip(labs, st['size'])], fontsize=12)
ax.set_ylim(0, 75); ax.set_ylabel('muons with no hit [%]')
ax.set_xlabel('time since the previous hit on the same channel\n(share of all muons in brackets)')
ax.grid(axis='x', visible=False)
save(fig, 'e1_deadtime.png')
NUM['e1'] = st.reset_index().astype({'dt_chan': str}).values.tolist()

# e2 read-out chain: single paddle pulses missing when the coincidence is recorded (with a sketch of the logic)
SC = R['scint']
from matplotlib.patches import FancyBboxPatch
fig, axs = plt.subplots(1, 2, figsize=(11.0, 4.4), gridspec_kw=dict(width_ratios=[1.25, 1]), constrained_layout=True)
ax = axs[0]; ax.set_xlim(0, 10); ax.set_ylim(0, 6); ax.axis('off')
def _bx(x, y, w, h, t, fs=12, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.05', fc='white', ec=DARK, lw=1.4))
    ax.text(x + w / 2, y + h / 2, t, ha='center', va='center', fontsize=fs, fontweight='bold' if bold else None)
def _ar(x1, y1, x2, y2):
    ax.annotate('', xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle='->', color=DARK, lw=1.4))
for i, yy in enumerate((4.6, 3.0, 1.4)):
    _bx(0.1, yy, 1.9, 0.8, f'paddle {i + 1}')
    _ar(2.05, yy + 0.4, 6.35, yy + 0.4)
    _ar(2.05, yy + 0.4, 3.15, 3.4)
_bx(3.2, 2.9, 1.8, 1.0, 'AND', bold=True)
_ar(5.05, 3.4, 6.35, 0.75)
_bx(6.4, 0.3, 3.5, 5.4, '')
ax.text(8.15, 5.35, 'VMM 0', ha='center', fontsize=13, fontweight='bold')
for yy, t in ((5.0, 'single 1'), (3.4, 'single 2'), (1.8, 'single 3'), (0.75, 'coincidence')):
    ax.text(8.15, yy, t, ha='center', va='center', fontsize=12)
ax = axs[1]
pl = ['41', '44', '45']
vals = [100 * SC['loss'][p] for p in pl]
ax.bar(range(3), vals, color=NAVY, width=0.55)
for i, v in enumerate(vals):
    ax.text(i, v + 0.015, f'{v:.2f} %', ha='center', fontsize=15, fontweight='bold')
ax.set_xticks(range(3)); ax.set_xticklabels(['single 1', 'single 2', 'single 3'], fontsize=13)
ax.set_ylim(0, 0.4); ax.set_ylabel('missing when the\ncoincidence is recorded [%]')
ax.grid(axis='x', visible=False)
save(fig, 'e2_scint.png')

# e3 time window: when do the found muons fire; silent muons with a hit just outside
WD = R['tests']['window']
F_ = G6[G6.cls_raw.astype(str).str.contains('found') if G6.cls_raw.dtype == object else G6.t_near.notna()]
fig, axs = plt.subplots(1, 2, figsize=(10.0, 4.2), gridspec_kw=dict(width_ratios=[1.3, 1]), constrained_layout=True)
ax = axs[0]
ax.hist(G6.t_near.dropna(), bins=np.arange(100, 351, 5), color='#9BA3C9')
ax.axvspan(100, 140, color=GREY, alpha=0.15, lw=0); ax.axvspan(310, 350, color=GREY, alpha=0.15, lw=0)
ax.axvline(140, color=RED, lw=2); ax.axvline(310, color=RED, lw=2)
ax.text(225, ax.get_ylim()[1] * 0.92, 'time window\n140–310 ns', ha='center', va='top', color=RED, fontsize=13, fontweight='bold')
ax.set_xlabel('time of the hit after the scintillators [ns]'); ax.set_ylabel('found muons')
ax.set_xlim(100, 350); ax.grid(axis='x', visible=False)
ax = axs[1]
xb = np.arange(2)
ax.bar(xb - 0.19, [100 * WD['sil_pre'], 100 * WD['sil_post']], 0.36, color=NAVY, label='silent muons')
ax.bar(xb + 0.19, [100 * WD['fo_pre'], 100 * WD['fo_post']], 0.36, color='#C9CEDF', label='chance level')
for i, (a, b) in enumerate(zip([WD['sil_pre'], WD['sil_post']], [WD['fo_pre'], WD['fo_post']])):
    ax.text(i - 0.19, 100 * a + 0.12, f'{100 * a:.1f}', ha='center', fontsize=13, fontweight='bold')
    ax.text(i + 0.19, 100 * b + 0.12, f'{100 * b:.1f}', ha='center', fontsize=13)
ax.set_xticks(xb); ax.set_xticklabels(['too early\n(< 1 µs before)', 'too late\n(< 1 µs after)'], fontsize=12)
ax.set_ylabel('with a hit near the track [%]'); ax.set_ylim(0, 7)
ax.legend(loc='upper left', fontsize=12); ax.grid(axis='x', visible=False)
save(fig, 'e3_window.png')

# e4 wrong time stamp: hits near the track of silent muons, folded on the 92.16 us read-out frame
SH = R['shift_hist']
f = np.array(SH['fold_silent'], float)            # 368 bins of 0.25 us over one frame
nb = len(f); fb = f.reshape(-1, 4).sum(1)        # 1 us bins
ph = np.arange(len(fb)) + 0.5
fig, ax = plt.subplots(figsize=(8.6, 4.4))
ax.bar(ph, fb, width=1.0, color='#9BA3C9')
ax.bar([ph[0], ph[-1]], [fb[0], fb[-1]], width=1.0, color=RED)
ax.axhline(fb.mean(), color=DARK, ls='--', lw=1.5)
ax.text(88, fb.max() * 1.25, 'dashed: chance level', ha='right', fontsize=12)
ax.set_xlim(0, len(fb)); ax.set_ylim(0, fb.max() * 1.45)
ax.set_xlabel('time of the hit within the read-out frame, relative to the muon [µs]')
ax.set_ylabel('hits near the track\n(silent muons, ±3 ms)')
ax.annotate('a wrong time stamp\nwould pile up here', (1, fb[0]), xytext=(10, fb.max() * 1.25), fontsize=12, color=RED,
            arrowprops=dict(arrowstyle='->', color=RED))
ax.grid(axis='x', visible=False)
save(fig, 'e4_wrongtime.png')

# e5 HV: P2_MID mesh current over the weekend + silent near HV events
import glob as _glob
hv = pd.concat([pd.read_csv(p_, usecols=['timestamp', 'P2_MID_Mesh vmon', 'P2_MID_Mesh imon'])
                for p_ in sorted(_glob.glob(os.path.join(AUD, 'hv', 'ak_hv_run*.csv')))])
hv['t'] = pd.to_datetime(hv.timestamp)
hv = hv.sort_values('t')
HVT = R['tests']['hv']
fig, axs = plt.subplots(1, 2, figsize=(10.0, 4.0), gridspec_kw=dict(width_ratios=[1.6, 1]), constrained_layout=True)
ax = axs[0]
ax.plot(hv.t, hv['P2_MID_Mesh imon'], color=NAVY, lw=0.7)
ax.set_ylabel('det2 mesh current [µA]'); ax.set_xlabel('19–22 November')
ax.set_ylim(-0.05, max(0.5, hv['P2_MID_Mesh imon'].quantile(0.9995) * 1.1))
import matplotlib.dates as mdates
ax.xaxis.set_major_locator(mdates.DayLocator()); ax.xaxis.set_major_formatter(mdates.DateFormatter('%d %b'))
ax = axs[1]
ax.bar([0, 1], [100 * HVT['silent'], 100 * HVT['base']], color=[RED, NAVY], width=0.55)
for i, v in enumerate([HVT['silent'], HVT['base']]):
    ax.text(i, 100 * v + 0.4, f'{100 * v:.1f} %', ha='center', fontsize=15, fontweight='bold')
ax.set_xticks([0, 1]); ax.set_xticklabels(['muons within\n10 s of a spike', 'all other\nmuons'], fontsize=12)
ax.set_ylim(0, 18); ax.set_ylabel('muons with no hit [%]'); ax.grid(axis='x', visible=False)
save(fig, 'e5_hv.png')

# e6 read-out phase: silent vs phase in the frame, P2_MID and P2_IN
PH = R['tests']['phase']
fig, ax = plt.subplots(figsize=(8.6, 4.5))
nb = len(PH['P2_MID']['silent']); xph = (np.arange(nb) + 0.5) * 92.16 / nb
ax.plot(xph, 100 * np.array(PH['P2_MID']['silent']), 'o-', color=NAVY, lw=2.5, ms=8, label='det2 (P2_MID)')
ax.plot(xph, 100 * np.array(PH['P2_IN']['silent']), 's--', color=AMBER, lw=2, ms=7, label='det3 (P2_IN), for comparison')
ax.set_xlabel('time of the muon within the 92 µs read-out frame [µs]')
ax.set_ylabel('muons with no hit [%]'); ax.set_ylim(0, 18); ax.set_xlim(0, 92.16)
ax.legend(loc='lower right', fontsize=12)
save(fig, 'e6_phase.png')


json.dump(NUM, open(os.path.join(OUT, 'deck_numbers.json'), 'w'), indent=1, default=float)
print(json.dumps(NUM, indent=1, default=float)[:3000])
