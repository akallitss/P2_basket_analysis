#!/usr/bin/env python3
"""Fourth figure set of the 16 Dec VMM deck: the links between the calibration steps.

Usage: python deck_vmm_calib_summary_figs4.py OUTDIR      (inputs: see figs2 / figs3; VMM 8 unless stated)
  dac.png        measured voltage against sdt and against the trim (sdtcal.json, trimcurve_ch5_40.json, 13 Nov)
  level_k.png    November scan of VMM 8 (runs 187-225): channels masked (> 50 hits/s) at each sdt, stop at 213, and the
                 same level in mV (wk2/configs_wk2.json, map of 13 Nov)
  spread_k.png   histogram of the 64 distances threshold - baseline: before / after equalise / after refine (maps)
  oneknob_k.png  the same measured distances with the chip threshold lowered by 10 mV and by 6 mV (computed shifts)
  line.png       ln(rate) against d^2 for VMM 8 ch 14 (14 Dec scan): a straight line, its slope gives sigma
  scan8.png      the curves of all channels of VMM 8 (14 Dec, HV 200 V)
  wall_k.png     all-hits pulse-height spectrum of VMM 8 ch 40 at two thresholds; curve read back from the audit figure
                 calib/fig_spectra.png (the full spectra are on EOS only), good to ~1 ADC
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from PIL import Image  # noqa: E402

OUT = sys.argv[1].rstrip('/') + '/'
AN = os.path.expanduser('~/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/')
CAL = AN + 'vmm_calibration_20261113_maps/'
RED, NAVY, TEAL, GREY, LGREY, AMBER, DARK = '#E50019', '#3E4A83', '#0093A7', '#6B6B6B', '#C8C8C8', '#C9801A', '#262626'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 15, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.edgecolor': '#555555', 'axes.grid': True,
                     'axes.axisbelow': True, 'grid.color': '#E3E3E3', 'savefig.dpi': 200, 'savefig.facecolor': 'white'})
NUM = {}


def save(fig, name):
    fig.savefig(OUT + name)
    plt.close(fig)
    print('wrote', name)


def jl(p):
    return json.load(open(CAL + p))


B, E1, E2 = (jl(f'old_box/{f}.json') for f in ('map_Km18_i5_unmasked', 'map_eq12_unmasked', 'map_eq12r_unmasked'))
EQ = jl('old_box/eq_Km18_h12.json')


def dist(m):
    return np.array([m['threshold']['8'][str(i)] - m['baseline']['8'][str(i)] for i in range(64)], float)


# ------------------------------------------------------------------ sdt and trim -> voltage
sc, tc = jl('old_box/sdtcal.json'), jl('old_box/trimcurve_ch5_40.json')
ps, pt = sc['points']['8'], tc['curve']['8']['5']
fs, ft = sc['fit']['8'], tc['fit']['8']
fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.6))
fig.subplots_adjust(left=0.07, right=0.985, top=0.9, bottom=0.16, wspace=0.24)
x = np.array(sorted(int(k) for k in ps))
a.plot(x, fs['mV_at_sdt0'] + fs['mV_per_sdt'] * x, color=LGREY, lw=3)
a.plot(x, [ps[str(k)] for k in x], 'o', color=RED, ms=10)
a.set_xlabel('sdt (the number we write)')
a.axvspan(200, 270, color=AMBER, alpha=0.25, lw=0)
a.text(285, 120, 'our chips\nwork here', color=AMBER, fontsize=14, fontweight='bold')
a.set_ylabel('threshold voltage [mV]')
a.set_title('Chip threshold: moves all 64 channels', fontsize=14, loc='left')
a.text(105, 375, f'+1 count = +{fs["mV_per_sdt"]:.2f} mV', color=RED, fontsize=16, fontweight='bold')
x = np.arange(32)
b.plot(x, [pt[str(k)] for k in x], 'o', color=TEAL, ms=8)
b.set_xlabel('trim (the number we write, 0 to 31)')
b.set_ylabel('threshold voltage of ch 5 [mV]')
b.set_title('Trim: moves one channel (here ch 5)', fontsize=14, loc='left')
b.text(11, 182, f'+1 step = {ft["mV_per_trim"]:.2f} mV'.replace('-', '−'), color=TEAL, fontsize=16, fontweight='bold')
save(fig, 'dac.png')
NUM.update(v0=fs['mV_at_sdt0'], per_sdt=fs['mV_per_sdt'], per_trim=ft['mV_per_trim'])

# ------------------------------------------------------------------ the level: November scan of VMM 8, then sdt -> mV
runs = json.load(open(AN + 'det2/vmm_stand_audit_20261129/wk2/configs_wk2.json'))['runs']
lev = {}
for r, v in runs.items():                       # the long (measuring) run of every point: its final masks
    if 187 <= int(r) <= 225 and v['files'] >= 170:
        lev[v['vmm']['8']['sdt']] = len(v['vmm']['8']['masked'])
NUM['level_scan'] = lev
b8 = float(np.median([B['baseline']['8'][str(i)] for i in range(64)]))
v8 = fs['mV_at_sdt0'] + fs['mV_per_sdt'] * 213
NUM.update(base8=b8, v213=v8, med8=float(np.median(dist(B))))
xs = np.array([x for x in sorted(lev) if x <= 230])
for k in (1, 2):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.4, 5.2), gridspec_kw=dict(width_ratios=[1.5, 1]))
    fig.subplots_adjust(left=0.065, right=0.985, top=0.91, bottom=0.14, wspace=0.2)
    a.bar(xs, [lev[x] for x in xs], 1.5, color=[RED if x == 213 else NAVY for x in xs])
    for x in xs:
        a.text(x, lev[x] + 0.5, str(lev[x]), ha='center', fontsize=15, fontweight='bold', color=RED if x == 213 else NAVY)
    a.bar([211], [20], 1.5, color='white', edgecolor=GREY, hatch='///', lw=1.2)
    a.text(211, 21.2, 'more\nthan 20', ha='center', color=GREY, fontsize=12)
    a.axhline(20, color=GREY, ls='--', lw=1.5)
    a.text(230.5, 20.5, 'our limit: 20 of 64', ha='left', color=GREY, fontsize=14)
    a.text(214.5, 22.6, 'stop: sdt 213', ha='right', color=RED, fontsize=16, fontweight='bold')
    a.set_xlim(231, 209.6)
    a.set_ylim(0, 27)
    a.set_xticks(xs)
    a.set_xlabel('sdt of the chip   (threshold goes down →)')
    a.set_ylabel('noisy channels (above 50 hits/s)')
    a.grid(axis='x', visible=False)
    a.set_title('1. Lower the chip until it is too noisy', fontsize=15, loc='left', fontweight='bold')
    if k == 1:
        b.axis('off')
    else:
        b.set_xlim(0, 10)
        b.set_ylim(160, 196)
        b.set_xticks([])
        b.grid(False)
        b.hlines(v8, 0.4, 5.6, color=RED, lw=5)
        b.hlines(b8, 0.4, 5.6, color=NAVY, lw=5)
        b.text(0.4, v8 + 1.2, f'threshold, sdt 213: {v8:.0f} mV', color=RED, fontsize=14, fontweight='bold')
        b.text(0.4, b8 - 2.8, f'baseline (median channel): {b8 + 0.01:.0f} mV', color=NAVY, fontsize=14, fontweight='bold')
        b.annotate('', xy=(3, v8 - 0.5), xytext=(3, b8 + 0.5), arrowprops=dict(arrowstyle='<->', color=DARK, lw=2.5))
        b.text(3.5, (v8 + b8) / 2, '20 mV', color=DARK, fontsize=26, fontweight='bold', va='center')
        b.set_ylabel('voltage read on the monitor [mV]')
        b.set_title('2. How many mV is that?', fontsize=15, loc='left', fontweight='bold')
    save(fig, f'level_{k}.png')

# ------------------------------------------------------------------ what "spread" means; why a second pass
D = [dist(B), dist(E1), dist(E2)]
TT = ['Before: no trims', 'After the first trims', 'After the correction']
CO = [GREY, TEAL, NAVY]
NUM['spread'] = [float(d.std()) for d in D]
NUM['mean'] = [float(d.mean()) for d in D]
lift = EQ['info']['8']['sdt_change'] * EQ['info']['8']['mv_per_sdt']
tr = np.array([EQ['trims']['8'][str(i)] for i in range(64)], float)
real = (D[0] + lift - D[1]) / tr
NUM.update(step_mean=float(real.mean()), step_rms=float(real.std()), step_min=float(real.min()), step_max=float(real.max()),
           ch3=[float(D[0][3]), float(tr[3]), float(D[1][3]), float(real[3]), E2['trims']['8']['3'], float(D[2][3])])
for k in (1, 2, 3):
    fig, ax = plt.subplots(3, 1, figsize=(9.6, 5.6), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.09, right=0.98, top=0.98, bottom=0.13, hspace=0.18)
    for i in range(3):
        ax[i].set_ylim(0, 36)
        ax[i].set_yticks([0, 15, 30])
        ax[i].set_xlim(5, 33)
        if i >= k:
            ax[i].axis('off')
            continue
        d = D[i]
        ax[i].hist(d, bins=np.arange(4.5, 34), color=CO[i], rwidth=0.88)
        m, s = d.mean(), d.std()
        ax[i].annotate('', xy=(m - s, 31), xytext=(m + s, 31), arrowprops=dict(arrowstyle='<->', color=RED, lw=2.2, shrinkA=0, shrinkB=0))
        ax[i].text(m + s + 0.5, 30.5, f'spread {s:.1f} mV', color=RED, va='center', fontsize=15, fontweight='bold')
        ax[i].text(5.2, 29, TT[i], color=CO[i], va='center', fontsize=15, fontweight='bold')
    ax[1].set_ylabel('number of channels')
    if k == 3:
        ax[2].set_xlabel('threshold \u2212 baseline, both read on the monitor [mV]')
    else:
        fig.text(0.54, 0.02, 'threshold \u2212 baseline, both read on the monitor [mV]', ha='center')
        ax[k - 1].tick_params(labelbottom=True)
    save(fig, f'spread_{k}.png')

# ------------------------------------------------------------------ one knob moves 64 channels: before / after equalise
ZONE = 12.0       # drawn noise zone: ~ the distance where a 3-4 mV channel reaches hundreds to thousands of hits/s
for k, SH in ((1, 0.0), (2, 6.0), (3, 10.0)):
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.9), sharey=True)
    fig.subplots_adjust(left=0.065, right=0.985, top=0.9, bottom=0.14, wspace=0.07)
    for ax, d, t in ((axs[0], D[0], 'Not equalised'), (axs[1], D[2], 'Equalised')):
        y = d - SH
        ax.axhspan(0, ZONE, color=AMBER, alpha=0.22, lw=0)
        ax.axhline(0, color=NAVY, lw=2.5)
        inn = y < ZONE
        ax.plot(np.arange(64)[~inn], y[~inn], '_', color=GREY, ms=9, mew=3)
        ax.plot(np.arange(64)[inn], y[inn], '_', color=RED, ms=9, mew=3)
        ax.set_title(t + (f': {inn.sum()} of 64 channels in the noise' if k > 1 else ''), fontsize=15, loc='left',
                     color=DARK, fontweight='bold')
        ax.set_xlabel('channel of VMM 8')
        ax.set_xlim(-1, 64)
        ax.set_ylim(-3, 33)
        NUM.setdefault('oneknob', []).append([k, t, int(inn.sum())])
    axs[0].text(31, 4.5, 'noise zone', color=AMBER, fontsize=15, fontweight='bold', ha='center')
    axs[0].set_ylabel('threshold above own baseline [mV]')
    if k > 1:
        for ax in axs:
            ax.text(62, 30, f'chip threshold lowered by {SH:.0f} mV', color=RED, ha='right', fontsize=14, fontweight='bold')
    save(fig, f'oneknob_{k}.png')

# ------------------------------------------------------------------ sigma from a straight line
F8 = jl('new_box/fit_hv200.json')['chips']['8']['channels']
c = F8['14']
p = np.array([q for q in c['points'] if q[1] > 0], float)
s0, f0 = c['fixed']['sigma_mV'], c['fixed']['f0_Hz']
fig, ax = plt.subplots(figsize=(9.6, 5.2))
fig.subplots_adjust(left=0.11, right=0.97, top=0.93, bottom=0.15)
ax.semilogy(p[:, 0] ** 2, p[:, 1], 'o', color=NAVY, ms=10, zorder=5)
xx = np.linspace(0, 380, 50)
ax.plot(xx, f0 * np.exp(-xx / 2 / s0 ** 2), color=RED, lw=2.6)
d1, d2 = 8.0, 16.0
r1, r2 = f0 * np.exp(-d1 ** 2 / 2 / s0 ** 2), f0 * np.exp(-d2 ** 2 / 2 / s0 ** 2)
NUM.update(two=[d1, r1, d2, r2, float(np.sqrt((d2 ** 2 - d1 ** 2) / 2 / np.log(r1 / r2)))])
for d, r in ((d1, r1), (d2, r2)):
    ax.plot(d ** 2, r, 'o', ms=20, mfc='none', mec=AMBER, mew=3, zorder=6)
    ax.text(d ** 2 + 13, r * 1.6, f'd = {d:.0f} mV\n{r:,.0f} hits/s'.replace(',', ' '), color=AMBER, fontsize=15, fontweight='bold')
ax.set_xlim(0, 380)
ax.set_ylim(0.1, 3e5)
ax.set_xlabel('(threshold above baseline)²  [mV²]')
ax.set_ylabel('noise hits per second')
ax.set_title('VMM 8 channel 14, the same points, against d²', fontsize=13, color=GREY, loc='left')
save(fig, 'line.png')

# ------------------------------------------------------------------ all the curves of VMM 8
fig, ax = plt.subplots(figsize=(10, 5.4))
fig.subplots_adjust(left=0.1, right=0.97, top=0.93, bottom=0.14)
n = 0
for i in range(64):
    q = np.array([v for v in F8[str(i)]['points'] if v[1] > 0], float)
    if len(q) < 2:
        continue
    n += 1
    h = i == 14
    ax.semilogy(q[:, 0], q[:, 1], '-', color=AMBER if h else NAVY, lw=4 if h else 1, alpha=1 if h else 0.5, zorder=5 if h else 2)
ax.text(19.5, 2.2e4, 'thick: channel 14, the example', color=AMBER, fontsize=14, fontweight='bold', ha='center')
ax.set_xlim(4, 26)
ax.set_ylim(1, 1e5)
ax.set_xlabel('threshold above the channel\'s own baseline [mV]')
ax.set_ylabel('noise hits per second')
ax.set_title('VMM 8, 64 channels, 14 Dec, HV 200 V', fontsize=13, color=GREY, loc='left')
save(fig, 'scan8.png')

# ------------------------------------------------------------------ the wall in the pulse-height spectrum
im = np.array(Image.open(AN + 'det2/vmm_stand_audit_20261129/calib/fig_spectra.png').convert('RGB')).astype(int)


def trace(x0, x1, ax0, adc0, ax1, adc1, orange):
    out = []
    for px in range(x0, x1):
        col = im[82:357, px]
        R, G, Bl = col[:, 0], col[:, 1], col[:, 2]
        m = (R - Bl > 90) & (R - G > 60) if orange else (G - R > 90) & (G > 120)
        if m.any():
            yy = 82 + np.where(m)[0]
            out.append((adc0 + (px - ax0) * (adc1 - adc0) / (ax1 - ax0), 10 ** (6 - (yy.mean() - 87) / 41.0)))
    return np.array(out)


S1 = trace(545, 956, 615, 50, 718, 100, True)
S2 = trace(985, 1404, 1043, 50, 1128, 100, False)
NUM['wall_pts'] = [len(S1), len(S2)]
for k in (1, 2):
    fig, ax = plt.subplots(figsize=(10, 5.2))
    fig.subplots_adjust(left=0.1, right=0.97, top=0.93, bottom=0.15)
    for S, col, e, t, on in ((S1, RED, 70, 21, True), (S2, NAVY, 91, 35, k == 2)):
        if not on:
            continue
        q = S[(S[:, 1] > 0.7) | (S[:, 0] > e)]
        ax.fill_between(q[:, 0], 0.5, q[:, 1], color=col, alpha=0.25, lw=0, step='mid')
        ax.step(q[:, 0], q[:, 1], color=col, lw=2, where='mid')
    ax.set_yscale('log')
    ax.set_ylim(0.7, 1e8)
    ax.set_xlim(30, 200)
    ax.text(70, 2.5e6, 'set 21 mV:\nwall at 70 ADC', color=RED, fontsize=15, fontweight='bold', ha='center')
    if k == 2:
        ax.text(94, 4e4, 'set 35 mV:\nwall at 91 ADC', color=NAVY, fontsize=15, fontweight='bold')
    ax.text(46, 8, 'nothing\nrecorded', color=GREY, fontsize=14, ha='center')
    ax.text(160, 700, 'real pulses', color=GREY, fontsize=14, ha='center')
    ax.set_xlabel('pulse height written by the chip [ADC]')
    ax.set_ylabel('number of hits')
    ax.set_title('One channel (VMM 8 ch 40), all its recorded hits', fontsize=13, color=GREY, loc='left')
    save(fig, f'wall_{k}.png')

json.dump(NUM, open(OUT + 'link_numbers.json', 'w'), indent=1, default=float)
print(json.dumps(NUM, default=float))
