#!/usr/bin/env python3
"""Figures of the weekly-meeting deck "Primaries, Gain and the VMM Threshold" (det1, Fe55-calibrated).

Each figure shows one observable:
  fe55_vs_muon      measured: Fe55 and muon pulse heights on det1 through the VMM, both in primary electrons
  pad_scatter       measured: muon median vs Fe55 peak, pad by pad (the calibration holds)
  thr_hist          measured: VMM threshold of every det1 channel in electrons
  electron_chain    model: from the primary electrons of a muon to the pulse height on its pad (medians, 16-84 %)
  anatomy           model: signal of each muon vs distance of its track from the nearest pillar
  loss_vs_d         model: share of muons below threshold vs distance from the pillar, VMM and a near-zero threshold
  maps              model: the same as a map of one pillar cell, five cases
  classes_primaries model: lost muons split by where the track is (over / rim / away), vs primaries and gap
  footprint         model: fraction of a track's charge that survives, tracks over a pillar, gap 4 / 6 mm, x1.5
  near_thr          model: the muons just below the VMM threshold, what +10 % moves
  classes_gain      model: lost muons by class vs threshold in electrons (= gain)
  eff_thr           measured stand configurations + model curves vs threshold in electrons
  same_factor       model: x1.5 primaries vs x1.5 gain, spectrum in units of the threshold
  levers            model: efficiency of every lever, one axis

Model: cosmic_bench_analysis/p2_charge_mc.py, det1 board (0.8 mm pillars on a 3.0 mm triangular lattice, dead radius
0.65 mm), 4.0 mm gap, 3.0 clusters/mm, Polya theta 0.5, gain smear 0.15, stand track angles (det1 at P2_OUT), the
measured det1 REF thresholds in electrons (one random channel per track), amplitudes x (measured/model median).

Run: .venv/bin/python fe55_analysis/deck/make_figs_primaries.py OUTDIR
"""
import os
import sys

import numpy as np
import pandas as pd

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
BLUE, ORANGE, AQUA, YELLOW, MAG, INK, MUTED, GRID = ('#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac',
                                                    '#222222', '#6b6b6b', '#dcdcdc')
plt.rcParams.update({'font.size': 13, 'axes.edgecolor': '#9a9a9a', 'axes.labelcolor': INK, 'xtick.color': INK,
                     'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True,
                     'grid.color': GRID, 'grid.linewidth': 0.6, 'legend.frameon': False})
N = 150000
R_DEAD = 0.65          # 0.8 mm pillar / 2 + 0.25 mm margin (det2 measured)
RIM = 1.25


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=150)
    plt.close(fig)
    print('  ', name)


# ------------------------------------------------------------------ measured inputs
pts, thr_ref, med_meas = E.measured()
# A near-zero threshold for illustration (2.5 % of the median muon). DREAM's own threshold in electrons is NOT
# calibrated (no DREAM Fe55 in the muon configuration): the figures call this line "near-zero threshold".
dream_e = F.DREAM_X * med_meas
LOW = 'near-zero threshold (illustration)'
thr_med = float(np.median(thr_ref))
M = F.muons(lambda s: None)
rng0 = np.random.default_rng(11)
ang = M[['tx', 'ty']].dropna().sample(N, replace=True, random_state=3).values
thr_s = rng0.choice(thr_ref, N)


def sim(nc=3.0, gap=4.0, pitch=3.0, diam=0.8, dead=True, seed=5):
    rng = np.random.default_rng(seed)
    tr = dict(gap=np.full(N, gap), tx=ang[:, 0], ty=ang[:, 1], lnG=np.zeros(N))
    roff = 0.25 if dead else -diam / 2 - 5.0       # negative dead radius: same random draws, no electron lost
    o = mc.simulate(tr, dict(r_off=roff, s_p=0.7, theta=0.5, s_smear=0.15), dict(pitch=pitch, diam=diam), rng, nc=nc)
    return o['amp'], o['d_true']


base_raw, d0 = sim()
SCALE = med_meas / np.median(base_raw)
print(f'model scale {SCALE:.3f}, VMM thr {thr_med:.2f} e, DREAM {dream_e:.2f} e, measured median {med_meas:.1f} e')
CASES = {}


def case(key, **kw):
    a, d = sim(**kw)
    a0, _ = sim(dead=False, **kw)
    CASES[key] = dict(a=a * SCALE, a0=a0 * SCALE, d=d, kw=kw)


case('today')
case('x1.1', nc=3.3)
case('x1.5', nc=4.5)
case('x2', nc=6.0)
case('gap5', gap=5.0)
case('gap6', gap=6.0)
case('new', pitch=4.11, diam=0.55)
LAB = {'today': 'today (4 mm, 3.0 clusters/mm)', 'x1.1': 'primaries +10 % (gas)', 'x1.5': 'primaries x1.5',
       'x2': 'primaries x2', 'gap5': 'drift gap 5 mm', 'gap6': 'drift gap 6 mm',
       'new': 'new board (0.5 mm on 4.11 mm)'}
T = CASES['today']


def lost(c, thr=None):
    return c['a'] < (thr_s if thr is None else thr)


# ------------------------------------------------------------------ 1 Fe55 vs muon spectra (measured)
z = np.load(os.path.join(F.CACHE, F.FE_OCT[1]))['h']
pk = np.load  # noqa
fe_e = []
for v in range(10):
    for c in list(range(3, 28)) + list(range(36, 61)):
        h = z[v, c].astype(float)
        h[1015:] = 0
        hs = np.convolve(h, np.ones(16) / 16, 'same')
        if hs[110:].sum() < 500:
            continue
        P = F.iter_median(hs, 110 + np.argmax(hs[110:1000]), 110, 1014)
        if not np.isfinite(P):
            continue
        adc = np.arange(1024)
        e = (adc - F.PED_FE) / (P - F.PED_FE) * F.N_E
        fe_e.append((e, h))
bins = np.logspace(-0.5, 3, 120)
hf = np.zeros(len(bins) - 1)
for e, h in fe_e:
    hf += np.histogram(e, bins, weights=h)[0]
mm = M.copy()
fe = pd.read_csv(F.FE_MAP)
fe = fe[fe.valid]
from scipy.spatial import cKDTree  # noqa: E402
dd, ii = cKDTree(fe[['pad_cx', 'pad_cy']].values).query(mm[['pcx', 'pcy']].values)
mm['e_adc'] = np.where(dd < 1, ((fe.pad_peak_adc - F.PED_FE) * F.lin(fe.pad_peak_adc)).values[ii] *
                       np.exp(10 * E.S0) / F.N_E, np.nan)
mm = mm[mm.e_adc.notna() & mm.cls.isin([3, 6])]
mu_e = (mm.q3 / mm.e_adc)[mm.cls == 6].dropna().values
n_sil = int((mm.cls == 3).sum())
fig, axs = plt.subplots(1, 2, figsize=(15, 5.6), layout='constrained', gridspec_kw=dict(width_ratios=(1.35, 1)))
ax = axs[0]
ax.step(bins[:-1], hf / hf.max(), where='post', color=MAG, lw=2, label='Fe55, 5.9 keV X-rays (one point of charge)')
hm = np.histogram(mu_e, bins)[0]
ax.step(bins[:-1], hm / hm.max(), where='post', color=BLUE, lw=2, label='cosmic muons, largest pad')
ax.axvline(thr_med, color=BLUE, ls=(0, (2, 3)), lw=1.3)
ax.axvline(F.N_E, color=MAG, ls=(0, (2, 3)), lw=1.3)
ax.axvline(med_meas, color=BLUE, ls=(0, (2, 3)), lw=1.3)
for xv, t in ((thr_med, 'VMM\nthreshold'), (med_meas, 'median\nrecorded\nmuon'), (F.N_E, 'Fe55\nphotopeak')):
    ax.text(xv * 1.07, 1.06, t, va='top', fontsize=11.5, color=INK)
ax.text(F.N_E * 0.5, 0.3, 'Ar escape\npeak', ha='center', fontsize=11, color=MUTED)
ax.set_xscale('log')
ax.set_xlim(0.9, 700)
ax.set_ylim(0, 1.08)
ax.set_xlabel('signal [primary electrons]  (Fe55 photopeak = 225 electrons)')
ax.set_ylabel('events per bin (log steps), peak = 1')
ax.legend(loc='upper left', bbox_to_anchor=(0.6, 0.86), fontsize=11)
ax.set_title('Recorded signals', loc='left', fontsize=14, fontweight='bold')
ax = axs[1]
ntot = len(mu_e) + n_sil
xs = np.logspace(0, 2.3, 300)
cum = (n_sil + np.searchsorted(np.sort(mu_e), xs)) / ntot * 100
ax.plot(xs, cum, color=BLUE, lw=2.4)
ax.axvline(thr_med, color=BLUE, ls=(0, (2, 3)), lw=1.3)
ax.axvline(med_meas, color=BLUE, ls=(0, (2, 3)), lw=1.3)
q16 = np.percentile(np.r_[np.zeros(n_sil), mu_e], 16)
ax.axhline(n_sil / ntot * 100, color=INK, lw=1, ls=':')
ax.text(1.05, n_sil / ntot * 100 + 1.5, f'{n_sil / ntot * 100:.0f} % never above the threshold (silent)', fontsize=11.5)
ax.annotate(f'1 muon in 6 gives\nless than {q16:.0f} e', (q16, 16), (1.1, 42), fontsize=11.5,
            arrowprops=dict(arrowstyle='->', color=MUTED))
m_all = np.median(np.r_[np.zeros(n_sil), mu_e])
ax.plot(m_all, 50, 'o', color=BLUE, ms=8)
ax.text(m_all * 1.12, 47, f'half of all muons\nbelow {m_all:.0f} e', fontsize=11.5)
ax.set_xscale('log')
ax.set_xlim(1, 200)
ax.set_ylim(0, 100)
ax.set_xlabel('signal [primary electrons]')
ax.set_ylabel('muons with a smaller signal [%]')
ax.set_title('All muons, silent ones included', loc='left', fontsize=14, fontweight='bold')
save(fig, 'fe55_vs_muon')

# ------------------------------------------------------------------ 2 pad scatter (measured)
pads = pd.read_csv(os.path.join(E.OUT, 'pads_muon_vs_fe55.csv'))
fig, ax = plt.subplots(figsize=(6.4, 5.6), layout='constrained')
ax.scatter(pads.fe, pads.mu, s=16, color=BLUE, alpha=0.75, lw=0)
x = np.linspace(pads.fe.min(), pads.fe.max(), 5)
r = (pads.mu / pads.fe).median()
ax.plot(x, x * r, color=INK, ls='--', lw=1.5)
ax.text(0.03, 0.95, f'muon = {r:.3f} x Fe55\ncorrelation r = 0.65 (random pads: 0.07)', transform=ax.transAxes,
        va='top', fontsize=12)
ax.set_xlabel('Fe55 photopeak of the pad [ADC]')
ax.set_ylabel('typical muon on the pad [ADC]')
save(fig, 'pad_scatter')

# ------------------------------------------------------------------ 3 threshold histogram (measured)
fig, ax = plt.subplots(figsize=(7.2, 5.2), layout='constrained')
ax.hist(thr_ref, bins=np.linspace(0, 10, 41), color=BLUE, alpha=0.85, edgecolor='white', lw=1)
ax.axvline(thr_med, color=INK, lw=1.5)
ax.text(thr_med + 0.15, ax.get_ylim()[1] * 0.93, f'median {thr_med:.1f} e', fontsize=12)
ax.set_xlabel('VMM threshold of the channel [primary electrons]')
ax.set_ylabel('det1 channels')
save(fig, 'thr_hist')

# ------------------------------------------------------------------ 4 anatomy: signal vs distance to the pillar
fig, ax = plt.subplots(figsize=(11, 5.6), layout='constrained')
a, d = T['a'], T['d']
amp_plot = np.clip(a, 0.12, None)
hb = ax.hexbin(d, amp_plot, gridsize=(60, 40), yscale='log', cmap='Blues', mincnt=1, bins='log', extent=(0, 1.75, -1, 2.5))
ax.axhline(thr_med, color=BLUE, lw=1.8, ls='--')
ax.axhline(dream_e, color=ORANGE, lw=1.8, ls='--')
ax.axvspan(0, R_DEAD, color=INK, alpha=0.06, lw=0)
ax.text(0.03, 150, 'track right\nover a pillar', fontsize=11.5, color=INK)
ax.text(1.2, 150, 'track between pillars', fontsize=11.5, color=INK)
ax.text(1.76, thr_med, ' VMM threshold', va='center', fontsize=11.5, color=BLUE)
ax.text(1.76, dream_e, ' near-zero\n threshold\n (illustration)', va='center', fontsize=11, color=ORANGE)
ax.text(1.76, 0.13, ' no charge\n at all', va='center', fontsize=11, color=MUTED)
ax.set_ylim(0.11, 300)
ax.set_xlim(0, 1.75)
ax.set_xlabel('distance of the track from the nearest pillar centre [mm]   (pillar radius 0.4 mm)')
ax.set_ylabel('signal on the pad [primary electrons]')
ax.grid(False)
save(fig, 'anatomy')

# ------------------------------------------------------------------ 5 loss vs distance (VMM, DREAM; primaries; gap)
db = np.linspace(0, 1.75, 36)
dc = 0.5 * (db[1:] + db[:-1])


def prof(c, thr=None):
    l = lost(c, thr)
    k = np.digitize(c['d'], db) - 1
    return np.array([l[k == i].mean() * 100 if (k == i).sum() > 50 else np.nan for i in range(len(dc))])


fig, ax = plt.subplots(1, 2, figsize=(14, 5.4), layout='constrained', sharey=True)
ax[0].plot(dc, prof(T), color=BLUE, lw=2.4, label=f'VMM threshold ({thr_med:.1f} e)')
ax[0].plot(dc, prof(T, dream_e), color=ORANGE, lw=2.4, label=LOW)
ax[0].set_title('Today: where the muons are lost', loc='left', fontsize=14, fontweight='bold')
for k, col, ls in (('today', BLUE, '-'), ('x1.5', BLUE, '-.'), ('x2', BLUE, ':'), ('gap6', AQUA, '-')):
    ax[1].plot(dc, prof(CASES[k]), color=col, lw=2.4, ls=ls, label=LAB[k])
ax[1].set_title('VMM threshold: more primaries, or a thicker gap', loc='left', fontsize=14, fontweight='bold')
for a_ in ax:
    a_.axvspan(0, R_DEAD, color=INK, alpha=0.06, lw=0)
    a_.set_xlabel('distance of the track from the nearest pillar centre [mm]')
    a_.legend(loc='upper right', fontsize=11.5)
    a_.set_xlim(0, 1.75)
ax[0].set_ylabel('muons below threshold [%]')
ax[0].text(0.05, 3, 'over the\npillar', fontsize=11, color=MUTED)
save(fig, 'loss_vs_d')

# ------------------------------------------------------------------ 6 maps of one pillar cell
def cellmap(axx, c, thr, title, pitch=3.0):
    a1, a2 = mc.lattice_vectors(pitch)
    g = np.linspace(-pitch, pitch, 260)
    X, Y = np.meshgrid(g, g)
    dist = mc.nearest_dist(X.ravel(), Y.ravel(), a1, a2).reshape(X.shape)
    l = lost(c, thr)
    k = np.digitize(c['d'], db) - 1
    pr = np.array([l[k == i].mean() if (k == i).sum() > 30 else 0.0 for i in range(len(dc))])
    img = np.interp(dist, dc, pr, right=pr[-1]) * 100
    im = axx.imshow(img, extent=(-pitch, pitch, -pitch, pitch), origin='lower', cmap='Reds', vmin=0, vmax=100)
    axx.set_title(title + f'\nlost {l.mean() * 100:.1f} %', fontsize=12.5)
    axx.set_xticks([])
    axx.set_yticks([])
    axx.grid(False)
    for sp in axx.spines.values():
        sp.set_visible(False)
    return im


fig, ax = plt.subplots(1, 5, figsize=(17, 4.4), layout='constrained')
cellmap(ax[0], T, dream_e, 'near-zero threshold, today')
cellmap(ax[1], T, None, 'VMM threshold, today')
cellmap(ax[2], CASES['x2'], None, 'VMM, primaries x2')
cellmap(ax[3], CASES['gap6'], None, 'VMM, drift gap 6 mm')
im = cellmap(ax[4], CASES['new'], None, 'VMM, new board', pitch=4.11)
cb = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.01)
cb.set_label('muons lost [%]')
fig.text(0.01, 0.01, 'det1 board: 0.8 mm pillars on a 3.0 mm lattice (6 x 6 mm shown); new board: 0.5 mm on 4.11 mm '
         '(8.2 x 8.2 mm). Lost = largest-pad signal below threshold.', fontsize=10, color=MUTED)
save(fig, 'maps')

# ------------------------------------------------------------------ 7 lost muons by class, vs primaries / gap
def classes(c, thr=None):
    l = lost(c, thr)
    d = c['d']
    over = l & (d < R_DEAD)
    rim = l & (d >= R_DEAD) & (d < RIM)
    away = l & (d >= RIM)
    return over.mean() * 100, rim.mean() * 100, away.mean() * 100


keys = ['today', 'x1.1', 'x1.5', 'x2', 'gap5', 'gap6', 'new']
C = np.array([classes(CASES[k]) for k in keys])
fig, ax = plt.subplots(figsize=(12.5, 5.6), layout='constrained')
y = np.arange(len(keys))[::-1]
left = np.zeros(len(keys))
for j, (col, lab) in enumerate(((INK, f'track over a pillar (< {R_DEAD} mm)'), (ORANGE, f'pillar rim ({R_DEAD}-{RIM} mm)'),
                                (BLUE, f'between pillars (> {RIM} mm): few clusters'))):
    ax.barh(y, C[:, j], left=left, color=col, height=0.62, edgecolor='white', lw=2, label=lab)
    left += C[:, j]
for yy, tot in zip(y, left):
    ax.text(tot + 0.12, yy, f'{tot:.1f} %', va='center', fontsize=12)
ax.set_yticks(y)
ax.set_yticklabels([LAB[k] for k in keys], fontsize=12.5)
ax.set_xlabel('muons lost at the VMM threshold [%]')
ax.legend(loc='lower right', fontsize=11.5)
ax.grid(axis='y', visible=False)
save(fig, 'classes_primaries')
pd.DataFrame(C, index=keys, columns=['over', 'rim', 'away']).to_csv(os.path.join(OUT, 'classes_primaries.csv'))

# ------------------------------------------------------------------ 8 footprint: surviving charge of tracks over a pillar
fig, ax = plt.subplots(figsize=(10, 5.4), layout='constrained')
fb = np.linspace(0, 1, 21)
for k, col, ls in (('today', BLUE, '-'), ('x1.5', BLUE, '-.'), ('gap6', AQUA, '-')):
    c = CASES[k]
    sel = (c['d'] < 0.3) & (c['a0'] > 0)
    frac = np.clip(c['a'][sel] / c['a0'][sel], 0, 1)
    ax.hist(frac, bins=fb, histtype='step', lw=2.4, color=col, ls=ls, density=True,
            label=f'{LAB[k]}: {np.mean(frac < 0.05) * 100:.0f} % keep < 5 %')
ax.set_xlabel('share of the track\'s charge that survives the pillar (tracks within 0.3 mm of a pillar centre)')
ax.set_ylabel('tracks [a.u.]')
ax.legend(loc='upper center', fontsize=11.5)
save(fig, 'footprint')

# ------------------------------------------------------------------ 9 near threshold: what +10 % moves
fig, ax = plt.subplots(figsize=(10, 5.4), layout='constrained')
eb = np.logspace(-1, 2.2, 200)
for k, col, ls in (('today', BLUE, '-'), ('x1.1', BLUE, '--'), ('x1.5', BLUE, '-.')):
    v = np.sort(CASES[k]['a'] / thr_s)
    ax.plot(eb, np.searchsorted(v, eb) / len(v) * 100, color=col, ls=ls, lw=2.3, label=LAB[k])
ax.axvline(1, color=INK, lw=1.3)
ax.text(1.04, 14.5, 'VMM threshold', fontsize=11.5)
ax.set_xscale('log')
ax.set_xlim(0.1, 10)
ax.set_ylim(0, 16)
ax.set_xlabel('signal / threshold of its channel')
ax.set_ylabel('muons below [%]')
ax.legend(loc='upper left', fontsize=11.5)
save(fig, 'near_thr')

# ------------------------------------------------------------------ 10 lost by class vs threshold (gain)
gains = np.array([0.67, 0.8, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0, 8.6])
Cg = np.array([classes(T, thr_s / g) for g in gains])
xg = thr_med / gains
fig, ax = plt.subplots(figsize=(11, 5.6), layout='constrained')
ax.stackplot(xg, Cg[:, 0], Cg[:, 1], Cg[:, 2], colors=(INK, ORANGE, BLUE), alpha=0.85,
             labels=('track over a pillar', 'pillar rim', 'between pillars'))
ax.axvline(thr_med, color=INK, lw=1.2, ls='--')
ax.text(thr_med * 0.97, 12.3, 'VMM today', fontsize=11.5, ha='left')
ax.axvline(dream_e, color=ORANGE, lw=1.2, ls='--')
ax.text(dream_e * 1.03, 12.3, 'near zero', fontsize=11.5, ha='right')
for g in (1.5, 2.0):
    ax.axvline(thr_med / g, color=MUTED, lw=0.8, ls=':')
    ax.text(thr_med / g * 0.97, 10.8, f'gain x{g:g}', ha='left', fontsize=10.5, color=MUTED)
ax.set_xscale('log')
ax.set_xlim(6, 0.38)
ax.set_ylim(0, 13)
ax.set_xticks([5, 3, 2, 1, 0.5])
ax.set_xticklabels(['5', '3', '2', '1', '0.5'])
ax.set_xlabel('threshold in primary electrons  (lower = more gain)')
ax.set_ylabel('muons lost [%]')
ax.legend(loc='center right', fontsize=11.5)
save(fig, 'classes_gain')
pd.DataFrame(Cg, index=xg, columns=['over', 'rim', 'away']).to_csv(os.path.join(OUT, 'classes_gain.csv'))

# ------------------------------------------------------------------ 11 efficiency vs threshold, stand data + model
g2 = np.array([0.6, 0.67, 0.8, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0, 8.6])
fig, ax = plt.subplots(figsize=(11, 5.6), layout='constrained')
for k, col, ls in (('today', BLUE, '-'), ('x1.5', BLUE, '-.'), ('x2', BLUE, ':'), ('new', AQUA, '-')):
    c = CASES[k]
    ax.plot(thr_med / g2, [100 - lost(c, thr_s / g).mean() * 100 for g in g2], color=col, ls=ls, lw=2.3,
            label='model, ' + LAB[k])
ax.errorbar(pts.thr_e, pts.eff, yerr=pts.err, fmt='o', ms=8, color=INK, mfc='white', mew=2, elinewidth=1.2,
            label='measured on the VMM stand (7 settings)')
ax.axvline(dream_e, color=ORANGE, lw=1.2, ls='--')
ax.text(dream_e * 1.03, 90, 'near zero', fontsize=11.5, ha='right')
ax.axvline(thr_med, color=INK, lw=1.2, ls='--')
ax.text(thr_med * 0.97, 81, 'VMM today', fontsize=11.5)
ax.set_xscale('log')
ax.set_xlim(6.5, 0.38)
ax.set_xticks([5, 3, 2, 1, 0.5])
ax.set_xticklabels(['5', '3', '2', '1', '0.5'])
ax.set_ylim(80, 100.5)
ax.set_xlabel('threshold in primary electrons  (lower = more gain)')
ax.set_ylabel('efficiency, threshold part [%]')
ax.legend(loc='lower left', bbox_to_anchor=(0.42, 0.02), fontsize=11)
save(fig, 'eff_thr')

# ------------------------------------------------------------------ 12 same factor: x1.5 primaries vs x1.5 gain
fig, ax = plt.subplots(figsize=(10.5, 5.4), layout='constrained')
eb = np.logspace(-1.3, 1.6, 200)
for v, col, ls, lab in ((T['a'] / thr_s, BLUE, '-', 'today'),
                        (T['a'] * 1.5 / thr_s, YELLOW, '-', 'gain x1.5: every signal x1.5'),
                        (CASES['x1.5']['a'] / thr_s, AQUA, '-', 'primaries x1.5: more clusters')):
    s_ = np.sort(v)
    ax.plot(eb, np.searchsorted(s_, eb) / len(s_) * 100, color=col, ls=ls, lw=2.4,
            label=f'{lab}: {np.mean(v < 1) * 100:.1f} % below')
ax.axvline(1, color=INK, lw=1.3)
ax.text(1.04, 1.0, 'VMM threshold', fontsize=11.5)
ax.set_xscale('log')
ax.set_xlim(0.05, 40)
ax.set_ylim(0, 30)
ax.set_xlabel('signal / threshold of its channel')
ax.set_ylabel('muons below [%]')
ax.legend(loc='upper left', fontsize=11.5)
save(fig, 'same_factor')

# ------------------------------------------------------------------ 13 levers on one axis
rows = [('today', T, thr_s), ('primaries +10 % (gas)', CASES['x1.1'], thr_s),
        ('gain x1.5 (not available: mesh at max)', T, thr_s / 1.5), ('primaries x1.5', CASES['x1.5'], thr_s),
        ('drift gap 5 mm', CASES['gap5'], thr_s), ('primaries x2', CASES['x2'], thr_s),
        ('drift gap 6 mm', CASES['gap6'], thr_s), ('new board', CASES['new'], thr_s),
        ('new board + drift gap 6 mm', None, thr_s)]
a_ng, _ = sim(pitch=4.11, diam=0.55, gap=6.0)
a_ng = a_ng * SCALE
effs = []
for lab, c, th in rows:
    a = a_ng if c is None else c['a']
    effs.append((lab, 100 - np.mean(a < th) * 100, 100 - np.mean(a < dream_e) * 100))
fig, ax = plt.subplots(figsize=(12.5, 5.8), layout='constrained')
y = np.arange(len(effs))[::-1]
ax.barh(y + 0.19, [e[1] - 80 for e in effs], left=80, height=0.36, color=BLUE, edgecolor='white', lw=1.5,
        label='VMM threshold')
ax.barh(y - 0.19, [e[2] - 80 for e in effs], left=80, height=0.36, color=ORANGE, edgecolor='white', lw=1.5,
        label=LOW)
for yy, e in zip(y, effs):
    ax.text(e[1] + 0.12, yy + 0.19, f'{e[1]:.1f}', va='center', fontsize=11)
ax.set_yticks(y)
ax.set_yticklabels([e[0] for e in effs], fontsize=12)
ax.set_xlim(85, 101)
ax.set_xlabel('efficiency, threshold part [%]')
ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=11.5)
ax.grid(axis='y', visible=False)
save(fig, 'levers')
pd.DataFrame(effs, columns=['case', 'vmm', 'dream']).to_csv(os.path.join(OUT, 'levers.csv'), index=False)
# ------------------------------------------------------------------ 14 electron chain of one muon (model)
def chain_run(pil, theta, smear, vd):
    rng = np.random.default_rng(5)
    tr = dict(gap=np.full(N, 4.0), tx=ang[:, 0], ty=ang[:, 1], lnG=np.zeros(N))
    return mc.simulate(tr, dict(r_off=0.25 if pil else -10.0, s_p=0.7, theta=theta, s_smear=smear),
                       dict(pitch=3.0, diam=0.8), rng, v_d=vd)['amp']


rng = np.random.default_rng(1)
path = 4.0 * np.sqrt(1 + ang[:, 0] ** 2 + ang[:, 1] ** 2)
ncl = rng.poisson(3.0 * path)
cs = np.searchsorted(mc.CLUSTER_CDF, rng.random(ncl.sum())) + 1
tot = np.bincount(np.repeat(np.arange(N), ncl), cs, minlength=N)
steps = [('primary clusters in 4 mm', ncl),
         ('primary electrons', tot),
         ('... on the largest pad', chain_run(False, 1e7, 0, 1e7)),
         ('... as pulse height (spread in time)', chain_run(False, 1e7, 0, mc.V_D)),
         ('... after the pillars', chain_run(True, 1e7, 0, mc.V_D)),
         ('... with avalanche fluctuations (model)', chain_run(True, 0.5, 0.15, mc.V_D)),
         ('measured on the VMM stand (Fe55 scale)', None)]
fig, ax = plt.subplots(figsize=(12, 5.6), layout='constrained')
rows = []
for k, (lab, v) in enumerate(steps):
    y = len(steps) - 1 - k
    if v is None:
        med, lo, hi = med_meas, np.percentile(mu_e, 16), np.percentile(mu_e, 84)
        col = INK
    else:
        med, lo, hi = np.median(v), np.percentile(v, 16), np.percentile(v, 84)
        col = MUTED if k == 0 else BLUE
    rows.append((lab, med, lo, hi, float(np.mean(v)) if v is not None else np.nan))
    ax.plot([lo, hi], [y, y], color=col, lw=6, alpha=0.35, solid_capstyle='round')
    ax.plot(med, y, 'o', color=col, ms=11, mec='white', mew=2)
    ax.text(hi + 1.2, y, f'{med:.0f}  ({lo:.0f}-{hi:.0f})', va='center', fontsize=12)
ax.axvline(thr_med, color=BLUE, ls='--', lw=1.4)
ax.text(thr_med + 0.4, -0.45, 'VMM threshold (median channel)', fontsize=11, color=INK)
ax.set_yticks(range(len(steps)))
ax.set_yticklabels([s_[0] for s_ in steps][::-1], fontsize=12.5)
ax.set_xlim(0, 60)
ax.set_ylim(-0.6, len(steps) - 0.2)
ax.set_xlabel('electrons per muon: median (dot) and 16-84 % of muons (bar)')
ax.grid(axis='y', visible=False)
save(fig, 'electron_chain')
pd.DataFrame(rows, columns=['step', 'median', 'p16', 'p84', 'mean']).to_csv(os.path.join(OUT, 'electron_chain.csv'),
                                                                         index=False)

with open(os.path.join(OUT, 'numbers.txt'), 'w') as f:
    f.write(f'scale {SCALE:.3f}\nthr_med {thr_med:.3f}\ndream_e {dream_e:.3f}\nmed_meas {med_meas:.2f}\n')
    f.write('classes_primaries (over, rim, away):\n' + '\n'.join(f'  {k}: {C[i].round(2).tolist()}' for i, k in enumerate(keys)) + '\n')
    f.write('classes_gain thr_e -> (over, rim, away):\n' + '\n'.join(f'  {xg[i]:.2f}: {Cg[i].round(2).tolist()}' for i in range(len(xg))) + '\n')
    f.write('electron chain (median, 16, 84, mean):\n' + '\n'.join(f'  {r_[0]}: {r_[1]:.1f} {r_[2]:.1f} {r_[3]:.1f} {r_[4]:.1f}' for r_ in rows) + '\n')
    f.write(f'muons below 16 %: {q16:.1f} e; silent {n_sil / ntot * 100:.1f} %\n')
    f.write('levers:\n' + '\n'.join(f'  {e[0]}: VMM {e[1]:.1f} DREAM {e[2]:.1f}' for e in effs) + '\n')
    for k, c in CASES.items():
        sel = (c['d'] < 0.3) & (c['a0'] > 0)
        f.write(f'footprint {k}: share of over-pillar tracks keeping < 5 %: {np.mean(c["a"][sel] / c["a0"][sel] < 0.05) * 100:.1f}; '
                f'median charge {np.median(c["a"]):.1f} e\n')
print(open(os.path.join(OUT, 'numbers.txt')).read())
