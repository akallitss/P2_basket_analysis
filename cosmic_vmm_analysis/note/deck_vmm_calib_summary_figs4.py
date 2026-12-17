#!/usr/bin/env python3
"""Fourth figure set of the 16 Dec VMM deck: the links between the calibration steps.

Usage: python deck_vmm_calib_summary_figs4.py OUTDIR      (inputs: see figs2 / figs3; VMM 8 unless stated)
  dac.png        measured voltage against sdt and against the trim (sdtcal.json, trimcurve_ch5_40.json, 13 Nov)
  level_k.png    November scan of VMM 8 (runs 187-225): channels masked (> 50 hits/s) at each sdt, stop at 213, and the
                 same level in mV (wk2/configs_wk2.json, map of 13 Nov)
  spread_k.png   histogram of the 64 distances threshold - baseline: before / after equalise / after refine (maps)
  oneknob_k.png  the same measured distances with the chip threshold lowered by 6 mV (computed shift)
  line.png       ln(rate) against d^2 for VMM 8 ch 14 (14 Dec scan): a straight line, its slope gives sigma
  scan8.png      the curves of all channels of VMM 8 (14 Dec, HV 200 V)
  wall_k.png     all-hits pulse-height spectrum of VMM 8 ch 40 at two thresholds; curve read back from the audit figure
                 calib/fig_spectra.png (the full spectra are on EOS only), good to ~1 ADC
"""
import json
import re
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
# No noise zone here: the distance where a channel gets noisy is its own (VMM 8: 50 hits/s at 5 to 21 mV), see step 3.
SH = 6.0
for k in (1, 2):
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.9), sharey=True)
    fig.subplots_adjust(left=0.065, right=0.985, top=0.9, bottom=0.14, wspace=0.07)
    for ax, d, t in ((axs[0], D[0], 'Not equalised'), (axs[1], D[2], 'Equalised')):
        ax.axhline(0, color=NAVY, lw=2.5)
        ax.plot(np.arange(64), d, '_', color=GREY if k == 1 else LGREY, ms=9, mew=3)
        y = d - SH * (k - 1)
        if k == 2:
            ax.plot(np.arange(64), y, '_', color=RED, ms=9, mew=3)
        ax.set_title(f'{t}: {y.min():.0f} to {y.max():.0f} mV', fontsize=15, loc='left', color=DARK, fontweight='bold')
        ax.text(62, 0.7, 'own baseline', color=NAVY, ha='right', fontsize=12)
        ax.set_xlabel('channel of VMM 8')
        ax.set_xlim(-1, 64)
        ax.set_ylim(-3, 36)
        ax.text(0, 33, 'grey: now', color=GREY, fontsize=14, fontweight='bold', va='center')
        if k == 2:
            ax.text(62, 33, f'red: chip threshold {SH:.0f} mV lower', color=RED, ha='right', fontsize=14, fontweight='bold', va='center')
        NUM.setdefault('oneknob', []).append([k, t, float(y.min()), float(y.max())])
    axs[0].set_ylabel('threshold above own baseline [mV]')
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
    ax.semilogy(q[:, 0], q[:, 1], 'o-', color=AMBER if h else NAVY, lw=2.5 if h else 0.6, ms=8 if h else 3.5, alpha=1 if h else 0.5,
                mew=0, zorder=5 if h else 2)
ax.text(19.5, 2.2e4, 'channel 14, the example', color=AMBER, fontsize=14, fontweight='bold', ha='center')
ax.set_xlim(4, 26)
ax.set_ylim(1, 1e5)
ax.set_xlabel('threshold above the channel\'s own baseline [mV]')
ax.set_ylabel('noise hits per second')
ax.set_title('Measured: VMM 8, 64 channels, 14 Dec, HV 200 V. One dot = 15 s of counting', fontsize=13, color=GREY, loc='left')
save(fig, 'scan8.png')

# ------------------------------------------------------------------ step 4 on the same chip: who is above 50 hits/s at its place, and one raise
PV3 = 'new_box/newtrim/p2b-config-cern-ext_gain4.5_peaktime200_opt_cosmic_trimmed_Km18_v3'
REP8 = jl(PV3 + '.report.json')['chips']['8']
M14 = jl('new_box/hv200/map_start.json')
STEP = EQ['info']['8']['mv_per_trim']
T3 = {}
for ln in open(CAL + PV3 + '.txt'):
    mm = re.match(r'Sys 0 Bec 0 Hyb 4 Vmm 0 Reg channel\[(\d+)\]\s+Field sd\s+\d+\s+# trim (\d+)', ln)
    if mm:
        T3[mm.group(1).lstrip('0') or '0'] = int(mm.group(2))
assert len(T3) == 64


def place(ch):
    """Distance of a channel after equalise, before the raise (as ref_retrim.py computes it)."""
    k = REP8['raised'].get(ch, 0)
    return F8[ch]['d_at_map_mV'] - (T3[ch] + k - M14['trims']['8'][ch]) * STEP, k


def meas(ch):
    q = np.array([v[:2] for v in F8[ch]['points'] if v[1] > 0], float)
    return q


def rate_meas(ch, d):
    q = meas(ch)
    return float(np.exp(np.interp(d, q[:, 0], np.log(q[:, 1])))) if d <= q[-1, 0] else 0.0


for k in (1, 2):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.4, 5.2), sharey=True)
    fig.subplots_adjust(left=0.07, right=0.985, top=0.91, bottom=0.14, wspace=0.07)
    for c in F8:
        q = meas(c)
        if len(q) < 2:
            continue
        loud = c in REP8['raised']
        d0, _ = place(c)
        col = RED if loud else NAVY
        a.semilogy(q[:, 0], q[:, 1], '-', color=col, lw=2 if loud else 0.8, alpha=1 if loud else 0.35, zorder=4 if loud else 2)
        a.plot([d0], [max(rate_meas(c, d0), 0.13)], 'o', color=col, ms=10 if loud else 5, zorder=6 if loud else 3)
        if loud:
            a.text(d0 + 0.5, rate_meas(c, d0) * 1.25, f'ch {c}', color=RED, fontsize=14, fontweight='bold')
    a.set_xlim(4, 26)
    a.set_title(f'1. All 64 at ~20 mV: {len(REP8["raised"])} are above the limit', fontsize=15, loc='left', color=DARK, fontweight='bold')
    a.set_ylabel('noise hits per second')
    if k == 1:
        b.axis('off')
    else:
        c = '26'
        d0, n = place(c)
        d1 = d0 + n * STEP
        r0, r1 = rate_meas(c, d0), rate_meas(c, d1)
        q = meas(c)
        b.semilogy(q[:, 0], q[:, 1], 'o-', color=NAVY, lw=1.2, ms=7, alpha=0.75)
        b.plot([d0], [r0], 'o', color=RED, ms=14, zorder=6)
        b.plot([d1], [r1], 'o', color=TEAL, ms=14, zorder=6)
        b.annotate('', xy=(d1, r0), xytext=(d0, r0), arrowprops=dict(arrowstyle='->', color=TEAL, lw=3, shrinkA=9, shrinkB=0))
        b.plot([d1, d1], [r0, r1], color=TEAL, ls=':', lw=2)
        b.text(d1 + 0.25, r0, f'{n} trim steps back\n= +{n * STEP:.1f} mV', color=TEAL, fontsize=14, fontweight='bold', va='center')
        b.text(d0 - 0.35, r0 * 0.75, f'{d0:.1f} mV: {r0:.0f} hits/s', color=RED, fontsize=14, fontweight='bold', ha='right', va='center')
        b.text(d1 + 0.35, r1 * 0.8, f'{d1:.0f} mV: {r1:.0f} hits/s', color=TEAL, fontsize=14, fontweight='bold', va='center')
        b.set_xlim(14, 28)
        b.set_title('2. Raise only ch 26, along its own curve', fontsize=15, loc='left', color=DARK, fontweight='bold')
        NUM['raise26'] = [d0, r0, n, d1, r1, T3[c] + n, T3[c]]
    for ax in (a, b):
        ax.axhline(50, color=RED, ls='--', lw=1.6)
        ax.set_ylim(0.1, 1e5)
        ax.set_xlabel("threshold above the channel's own baseline [mV]")
    a.text(4.3, 22, 'limit: 50 hits/s', color=RED, fontsize=13)
    save(fig, f'loud8_{k}.png')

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
# zero signal of this channel: test-pulser pedestal of 29 Nov, gain 4.5
_p = [ln.rstrip('\n').split(',') for ln in open(AN + 'det2/vmm_stand_audit_20261129/pedestal/pedestal_direct.csv')]
_i = {n: _p[0].index(n) for n in ('gain', 'vmm', 'ch', 'ped')}
P40 = [float(r[_i['ped']]) for r in _p[1:] if (float(r[_i['gain']]), int(float(r[_i['vmm']])), int(float(r[_i['ch']]))) == (4.5, 8, 40)]
assert len(P40) == 1
Z40, W40 = P40[0], 70.3                        # wall: e_mode of calib/x_channels.csv (70.308)
NUM['wall40'] = [W40, Z40, W40 - Z40]
for k in (1, 2):
    fig, ax = plt.subplots(figsize=(10, 5.2))
    fig.subplots_adjust(left=0.1, right=0.97, top=0.93, bottom=0.15)
    q = S1[(S1[:, 1] > 0.7) | (S1[:, 0] > 70)]
    ax.fill_between(q[:, 0], 0.5, q[:, 1], color=NAVY, alpha=0.25, lw=0, step='mid')
    ax.step(q[:, 0], q[:, 1], color=NAVY, lw=2, where='mid')
    ax.set_yscale('log')
    ax.set_ylim(0.7, 1e8)
    ax.set_xlim(30, 200)
    ax.plot([W40, W40], [0.7, 2e6], color=RED, lw=3)
    ax.text(W40 + 2, 4e6, f'the wall = our threshold: {W40:.0f} ADC', color=RED, fontsize=15, fontweight='bold', ha='left', va='center')
    ax.text(150, 700, 'real pulses', color=GREY, fontsize=14, ha='center')
    if k == 2:
        ax.plot([Z40, Z40], [0.7, 2e6], color=DARK, lw=3, ls='--')
        ax.text(Z40 - 1, 4e6, f'zero signal:\n{Z40:.0f} ADC', color=DARK, fontsize=15, fontweight='bold', ha='center', va='center')
        ax.annotate('', xy=(W40, 6e2), xytext=(Z40, 6e2), arrowprops=dict(arrowstyle='<->', color=AMBER, lw=3, shrinkA=0, shrinkB=0), zorder=6)
        ax.text((Z40 + W40) / 2 - 1, 1.5e3, f'{W40 - Z40:.0f} ADC', color=AMBER, fontsize=16, fontweight='bold', ha='center', va='bottom')
    ax.set_xlabel('pulse height written by the chip [ADC]')
    ax.set_ylabel('number of hits')
    ax.set_title('Measured: one channel (VMM 8 ch 40), all its recorded hits', fontsize=13, color=GREY, loc='left')
    save(fig, f'wall_{k}.png')

# ------------------------------------------------------------------ how the zero of channel 40 is found: test pulser + neighbour read-out
PDR = AN + 'det2/vmm_stand_audit_20261129/pedestal/'
_r = [ln.strip().split(',') for ln in open(PDR + 'direct.csv')]
_h = {n: i for i, n in enumerate(_r[0])}
d40 = next(r for r in _r[1:] if r[0] == '8' and r[1] == '40' and r[_h['set']] == 'hv0_g45')
m80, m160, p40 = (float(d40[_h[n]]) for n in ('m80', 'm160', 'ped'))
c8 = json.load(open(PDR + 'raw/hv0_g45/p2b-config-cern-ext_gain4.5_peaktime200_opt_cosmic_ped1129_g45_a80_p0.ped.json'))['chips']['8']['channels']
v39, v40, n40 = c8['39']['over']['mean'], c8['40']['nb']['mean'], c8['40']['nb']['n']
NUM['puls40'] = dict(m80=m80, m160=m160, ped=p40, v39=v39, v40=v40, n=n40)
for k in (1, 2):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.4, 5.0), gridspec_kw=dict(width_ratios=[1, 1.05]))
    fig.subplots_adjust(left=0.065, right=0.985, top=0.91, bottom=0.14, wspace=0.2)
    a.bar([0], [v39], 0.55, color=AMBER)
    a.bar([1], [v40], 0.55, color=NAVY)
    a.text(0, v39 + 3, f'{v39:.0f} ADC', color=AMBER, fontsize=16, fontweight='bold', ha='center')
    a.text(1, v40 + 3, f'{v40:.0f} ADC', color=NAVY, fontsize=16, fontweight='bold', ha='center')
    a.annotate('read out too,\nalthough it has\nno pulse', xy=(1, v40 + 18), xytext=(1, 112), color=NAVY, fontsize=14, ha='center', va='center',
               arrowprops=dict(arrowstyle='->', color=NAVY, lw=2))
    a.set_xticks([0, 1])
    a.set_xticklabels(['ch 39\ngets the test pulse', 'ch 40\nits neighbour'])
    a.set_xlim(-0.6, 1.6)
    a.set_ylim(0, 175)
    a.grid(axis='x', visible=False)
    a.set_ylabel('average pulse height read [ADC]')
    a.set_title('1. Pulse one channel, read its neighbour', fontsize=15, loc='left', color=DARK, fontweight='bold')
    if k == 1:
        b.axis('off')
    else:
        b.plot([0, 170], [p40, p40 + 170 * (m160 - m80) / 80], color=LGREY, lw=3, zorder=1)
        b.plot([80, 160], [m80, m160], 'o', color=NAVY, ms=13, zorder=5)
        b.text(84, m80 - 0.25, f'{m80:.1f}', color=NAVY, fontsize=15, fontweight='bold', va='top')
        b.text(156, m160 + 0.25, f'{m160:.1f}', color=NAVY, fontsize=15, fontweight='bold', ha='right', va='bottom')
        b.plot([0], [p40], 's', color=RED, ms=14, zorder=6, clip_on=False)
        b.text(7, p40 - 0.35, f'no pulse at all: {p40:.0f} ADC = zero signal', color=RED, fontsize=15, fontweight='bold', va='top')
        b.set_xlim(0, 175)
        b.set_ylim(46, 57)
        b.set_xlabel('size of the test pulse (pulser setting)')
        b.set_ylabel('ch 40 reads [ADC]')
        b.set_title('2. Two pulse sizes, go back to zero', fontsize=15, loc='left', color=DARK, fontweight='bold')
    save(fig, f'puls40_{k}.png')

json.dump(NUM, open(OUT + 'link_numbers.json', 'w'), indent=1, default=float)
print(json.dumps(NUM, default=float))
