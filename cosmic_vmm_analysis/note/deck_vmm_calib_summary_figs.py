#!/usr/bin/env python3
"""Figures for the weekly deck "The VMM Cosmic Stand: Calibration and Efficiency Limits" (16 Dec 2026).

Usage: python deck_vmm_calib_summary_figs.py OUTDIR

Cartoons (labelled as such) are drawn as click-through frames <stem>_<k>.png. Data figures use:
- the 16 Nov fast noise-rate scan, HV off: DAQ_Control_VMM_Beam/vmm_monitor_tool/fastscan/results_20261116/fit_full2.json
  (per channel: monitor baseline, rate vs distance of the threshold above the baseline);
- the 29 Nov test-pulser pedestals: Analysis/det2/vmm_stand_audit_20261129/pedestal/pedestal_direct.csv;
- numbers quoted from the handoffs (rate tuning 16 Nov, gain scan 18-20 Nov, drift-400 test 1 Dec, v3 gate 14 Dec),
  written next to each figure below.
Reused figures from earlier decks are copied by the deck script, not redrawn here.
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

OUT = sys.argv[1].rstrip('/') + '/'
os.makedirs(OUT, exist_ok=True)

HOME = os.path.expanduser('~/Documents/PostDocSaclay')
FIT = HOME + '/DAQ_Control_VMM_Beam/vmm_monitor_tool/fastscan/results_20261116/fit_full2.json'
PED = HOME + '/data/Cosmic_Bench/Analysis/det2/vmm_stand_audit_20261129/pedestal/pedestal_direct.csv'

RED = '#E50019'
NAVY = '#3E4A83'
TEAL = '#0093A7'
GREY = '#6B6B6B'
LGREY = '#C8C8C8'
GREEN = '#2E8B3E'
AMBER = '#E8A33D'
DARK = '#262626'

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 15, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.edgecolor': '#555555', 'axes.labelcolor': DARK,
                     'xtick.color': DARK, 'ytick.color': DARK, 'axes.grid': True, 'grid.color': '#E3E3E3',
                     'savefig.dpi': 200, 'savefig.bbox': 'tight', 'savefig.facecolor': 'white'})


def save(fig, name):
    fig.savefig(OUT + name)
    plt.close(fig)
    print('wrote', name)


def cartoon_tag(ax, x=0.99, y=0.01):
    ax.text(x, y, 'cartoon', transform=ax.transAxes, ha='right', va='bottom', color=GREY, fontsize=11,
            style='italic')


# =========================================================================== 1. one channel: baseline, noise, threshold
rng = np.random.default_rng(7)
t = np.linspace(0, 4.0, 2000)                       # us
BASE, SIG = 165.0, 3.0                              # mV, typical monitor baseline and noise sigma (16 Nov scan)
THR = BASE + 12.5                                   # median distance above baseline at 50 Hz of noise (16 Nov target)
noise = rng.normal(0, 1, t.size)
k = np.exp(-np.linspace(-3, 3, 41) ** 2 / 2)       # smooth the white noise to the shaper bandwidth
noise = np.convolve(noise, k / np.sqrt((k ** 2).sum()), mode='same') * SIG


def pulse(t0, amp, tp=0.2):
    x = np.clip((t - t0) / tp, 0, None)
    return amp * (x ** 3) * np.exp(3 * (1 - x))     # CR-RC^3-like, peak = amp at t0 + tp


def channel_frame(k):
    fig, ax = plt.subplots(figsize=(10, 4.6))
    y = BASE + noise.copy()
    if k >= 3:
        y += pulse(1.0, 60.0)
    if k >= 4:
        y += pulse(2.8, 9.0)
    ax.plot(t, y, color=NAVY, lw=1.6)
    ax.axhline(BASE, color=GREY, lw=1.2, ls='--')
    ax.text(3.98, BASE - 13, 'baseline (dashed)', ha='right', color=GREY, fontsize=14)
    if k >= 2:
        ax.axhline(THR, color=RED, lw=2.2)
        ax.text(3.98, THR + 1.5, 'threshold', color=RED, fontsize=15, fontweight='bold', ha='right')
        ax.annotate('', xy=(0.55, THR), xytext=(0.55, BASE), arrowprops=dict(arrowstyle='<->', color=DARK, lw=1.3))
        ax.text(0.62, THR + 9, '~12 mV above the baseline\n= 4 x the noise', fontsize=13, color=DARK, va='center')
    if k >= 3:
        ax.text(1.25, BASE + 61, 'muon: HIT', color=GREEN, fontsize=16, fontweight='bold')
    if k >= 4:
        ax.text(3.05, BASE + 22, 'small muon:\nLOST (silent)', color=RED, fontsize=15, fontweight='bold', va='bottom')
    ax.set_xlim(0, 4.0)
    ax.set_ylim(145, 235)
    ax.set_xlabel('time [us]')
    ax.set_ylabel('channel output [mV]')
    cartoon_tag(ax)
    save(fig, f'chan_{k}.png')


for k in range(1, 5):
    channel_frame(k)

# =========================================================================== 2. trims: 16 channels of one chip, real
fit = json.load(open(FIT))
chip = fit['chips']['3']
chans = []
for c in range(16, 32):
    d = chip['channels'][str(c)]
    sig = d.get('fixed', {}).get('sigma_mV')
    if sig is None or d.get('quality') != 'ok':
        continue
    chans.append((c, d['baseline_mV'], sig))
chans = chans[:14]
xb = np.arange(len(chans))
bl = np.array([b for _, b, _ in chans], float)
sg = np.array([s for _, _, s in chans], float)
glob = np.median(bl) + 12.5


def trim_frame(k):
    fig, ax = plt.subplots(figsize=(10, 4.8))
    for i, (c, b, s) in enumerate(chans):
        ax.add_patch(plt.Rectangle((i - 0.3, b - 2 * s), 0.6, 4 * s, color=LGREY, lw=0))
        ax.plot([i - 0.3, i + 0.3], [b, b], color=NAVY, lw=2.5)
    if k == 1:
        ax.axhline(glob, color=RED, lw=2.2)
        ax.text(-0.5, glob + 13, 'one threshold for the whole chip (no trims)', color=RED, ha='left', fontsize=14)
        dist = glob - bl
        lo, hi = np.argmin(dist), np.argmax(dist)
        ax.text(lo, glob + 2.0, 'noisy', color=AMBER, fontsize=14, fontweight='bold', ha='center')
        ax.text(hi, glob + 2.0, 'deaf', color=NAVY, fontsize=14, fontweight='bold', ha='center')
        ax.text(lo, glob + 6.5, 'too close', color=AMBER, fontsize=11, ha='center')
        ax.text(hi, glob + 6.5, 'too far', color=NAVY, fontsize=11, ha='center')
    else:
        ax.axhline(glob, color=RED, lw=1.0, ls=':', alpha=0.6)
        for i, b in enumerate(bl):
            ax.plot([i - 0.38, i + 0.38], [b + 12.5, b + 12.5], color=RED, lw=3)
        ax.text(-0.5, glob + 13, 'with trims: each channel at the same distance above its own baseline',
                color=RED, ha='left', fontsize=14)
    ax.set_xticks(xb)
    ax.set_xticklabels([str(c) for c, _, _ in chans], fontsize=12)
    ax.set_xlabel('channel of VMM 3 (16 Nov map)')
    ax.set_ylabel('level [mV]')
    ax.set_xlim(-0.7, len(chans) - 0.3)
    ax.set_ylim(bl.min() - 12, bl.max() + 28)
    ax.text(0.01, 0.02, 'dark line = measured baseline,  grey = noise +-2 sigma', transform=ax.transAxes, color=GREY,
            fontsize=11)
    save(fig, f'trim_{k}.png')


trim_frame(1)
trim_frame(2)

# =========================================================================== 3. noise rate vs threshold, one real channel


def crossing(pts, R):
    x, r = pts[:, 0], pts[:, 1]
    o = np.argsort(x)
    x, r = x[o], r[o]
    for i in range(len(x) - 1):
        if r[i] >= R > r[i + 1]:
            f = (np.log(r[i]) - np.log(R)) / (np.log(r[i]) - np.log(r[i + 1]))
            return x[i] + f * (x[i + 1] - x[i])
    return None


ch_sel = None
for cc in ('3', '2', '4', '5'):
    for c in range(64):
        d = fit['chips'][cc]['channels'].get(str(c))
        if not d or d.get('quality') != 'ok':
            continue
        pp = np.array(d['points'])
        pp = pp[pp[:, 1] > 0]
        xc = crossing(pp, 50.0)
        if xc and 11.5 < xc < 13.5 and (pp[:, 1] > 3000).sum() >= 2 and (pp[:, 1] < 20).sum() >= 2:
            ch_sel = (int(cc), c, pp)
            break
    if ch_sel:
        break
chip_sel, c_sel, pts = ch_sel
x50 = crossing(pts, 50.0)


def noise_frame(k):
    fig, ax = plt.subplots(figsize=(8.6, 5.0))
    ax.semilogy(pts[:, 0], pts[:, 1], 'o', color=NAVY, ms=8)
    ax.set_xlabel('threshold above the baseline [mV]')
    ax.set_ylabel('noise hits per second')
    ax.set_ylim(0.1, 1e5)
    ax.set_xlim(max(0, pts[:, 0].min() - 1), pts[:, 0].max() + 1)
    if k >= 2 and x50 is not None:
        ax.axhline(50, color=RED, lw=1.5, ls='--')
        ax.text(ax.get_xlim()[1] - 0.2, 70, 'chosen: 50 noise hits/s', color=RED, ha='right', fontsize=14)
        ax.axvline(x50, color=RED, lw=2)
        ax.text(x50 + 0.25, 1.5e4, f'threshold\n{x50:.1f} mV', color=RED, fontsize=14, fontweight='bold')
        x_lo = x50 - 3.0
        r_lo = np.exp(np.interp(x_lo, np.sort(pts[:, 0]), np.log(pts[np.argsort(pts[:, 0]), 1])))
        ax.annotate(f'3 mV lower:\n~{r_lo / 50:.0f}x more noise', xy=(x_lo, r_lo), xytext=(x_lo - 4.5, r_lo * 0.01),
                    fontsize=13, color=AMBER, fontweight='bold', arrowprops=dict(arrowstyle='->', color=AMBER))
    ax.set_title(f'VMM {chip_sel}, channel {c_sel}: measured noise rate (16 Nov, HV off)', fontsize=13, color=GREY)
    save(fig, f'noise_{k}.png')


noise_frame(1)
noise_frame(2)

# =========================================================================== 4. rate tuning (numbers: HANDOFF_FAST_RATESCAN.md sec. 10)
fig, ax = plt.subplots(figsize=(8.4, 4.8))
lab = ['typical channel\n(median)', '1 channel in 10\n(90th pct.)', '1 channel in 100\n(99th pct.)']
a = [38, 255, 1365]
b = [30, 70, 102]
xx = np.arange(3)
ax.bar(xx - 0.2, a, 0.38, color=LGREY, label='placed from the baseline map')
ax.bar(xx + 0.2, b, 0.38, color=NAVY, label='after tuning on the measured rate')
for i in range(3):
    ax.text(xx[i] - 0.2, a[i] * 1.12, f'{a[i]}', ha='center', fontsize=13, color=GREY)
    ax.text(xx[i] + 0.2, b[i] * 1.12, f'{b[i]}', ha='center', fontsize=13, color=NAVY, fontweight='bold')
ax.axhline(50, color=RED, ls='--', lw=1.3)
ax.text(-0.55, 56, 'target 50', color=RED, fontsize=12, ha='left')
ax.set_yscale('log')
ax.set_ylim(10, 5000)
ax.set_xticks(xx)
ax.set_xticklabels(lab, fontsize=13)
ax.set_ylabel('noise hits per second')
ax.legend(loc='upper left', fontsize=12, frameon=False)
save(fig, 'ratetune.png')

# =========================================================================== 5. pedestal per chip (29 Nov, gain 4.5, HV off)
import csv  # noqa: E402
rows = [r for r in csv.DictReader(open(PED)) if r['gain'] == '4.5']
chips = sorted({int(r['vmm']) for r in rows})
med, p16, p84 = [], [], []
for c in chips:
    v = np.array([float(r['ped']) for r in rows if int(r['vmm']) == c])
    med.append(np.median(v)); p16.append(np.percentile(v, 16)); p84.append(np.percentile(v, 84))
med, p16, p84 = map(np.array, (med, p16, p84))
fig, ax = plt.subplots(figsize=(10, 4.4))
ax.bar(chips, med, 0.65, color=TEAL)
ax.errorbar(chips, med, yerr=[med - p16, p84 - med], fmt='none', ecolor=DARK, capsize=3, lw=1.2)
ax.set_xticks(chips)
ax.set_xlabel('VMM chip')
ax.set_ylabel('pedestal [ADC]')
ax.set_ylim(0, 80)
ax.set_title('bar = chip median, line = 68 % of its channels (29 Nov, gain 4.5, HV off)', fontsize=12, color=GREY)
save(fig, 'pedestal.png')

# =========================================================================== 6. S/N cartoon: electronics gain vs avalanche gain
xs = np.linspace(0, 4.0, 1200)
kk = 2.2
from math import gamma as G  # noqa: E402


def gpdf(x, k, scale):
    x = np.clip(x, 1e-9, None)
    return x ** (k - 1) * np.exp(-x / scale) / (G(k) * scale ** k)


scale = 1.0 / (kk - 0.33)           # median ~1 for a gamma(k)
NSIG = 0.035                       # noise sigma in units of the typical muon (threshold 0.14 = 4 sigma)


W_LOW, S_LOW = 0.15, 0.25        # low-amplitude share (pillar-shadowed tracks), cartoon


def muon_pdf(x):
    m = (1 - W_LOW) * gpdf(x, kk, 1 / 1.87) + W_LOW * gpdf(x, 1.0, S_LOW)
    c = np.cumsum(m) * (x[1] - x[0])
    return m, x[np.searchsorted(c, 0.5)]


XX = np.linspace(1e-6, 12, 24000)
MU0, MED0 = muon_pdf(XX)


def sn_frame(k):
    fig, ax = plt.subplots(figsize=(10, 4.8))
    fac = {1: 1.0, 2: 2.0, 3: 2.0}[k]
    nfac = {1: 1.0, 2: 2.0, 3: 1.0}[k]
    thr = 0.14 * nfac
    mu = np.interp(xs / fac, XX / MED0, MU0 * MED0) / fac
    nz = np.exp(-xs ** 2 / (2 * (NSIG * nfac) ** 2))
    nz = nz / nz.max() * mu.max() * 1.15
    ax.fill_between(xs, nz, color=LGREY, lw=0)
    ax.plot(xs, mu, color=NAVY, lw=2.5)
    lost = xs < thr
    ax.fill_between(xs[lost], mu[lost], color=RED, alpha=0.55, lw=0)
    ax.axvline(thr, color=RED, lw=2)
    frac = np.trapezoid(mu[lost], xs[lost]) / np.trapezoid(mu, xs) * 100
    ax.text(thr + 0.04, mu.max() * 1.05, 'threshold', color=RED, fontsize=14, fontweight='bold')
    ax.text(0.06, mu.max() * 0.55, 'noise', color=GREY, fontsize=14, ha='left')
    ax.text(1.7 if fac < 2 else 3.0, mu.max() * 0.6, 'muon signals', color=NAVY, fontsize=15)
    ttl = {1: 'today', 2: 'x2 ELECTRONICS gain: muons AND noise stretch', 3: 'x2 signal from the CHAMBER: noise stays'}[k]
    ax.set_title(ttl, fontsize=16, color=DARK, loc='left')
    ax.text(0.98, 0.9, f'lost: {frac:.0f} %', transform=ax.transAxes, ha='right', fontsize=18, color=RED,
            fontweight='bold')
    ax.set_xlim(0, 4.0)
    ax.set_ylim(0, mu.max() * 1.35)
    ax.set_yticks([])
    ax.set_xlabel('pulse height [today\'s typical muon = 1]')
    cartoon_tag(ax)
    save(fig, f'sn_{k}.png')


for k in (1, 2, 3):
    sn_frame(k)

# =========================================================================== 7. gain scan (numbers: project_vmm_cosmic_muon_funnel, 20 Nov)
fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
gl = ['3', '4.5', '6', '9']
thr_lo = [3.2, 3.2, 3.2, 6.7]
thr_hi = [4.4, 4.4, 4.4, 8.0]
sil_lo = [12.4, 12.4, 12.4, 22.0]
sil_hi = [14.5, 14.5, 14.5, 25.0]
xg = np.arange(4)
for ax, lo, hi, yl, col in ((axs[0], thr_lo, thr_hi, 'threshold in charge [fC]', TEAL),
                            (axs[1], sil_lo, sil_hi, 'P2_MID muons silent [%]', RED)):
    for i in range(4):
        ax.bar(xg[i], hi[i] - lo[i], 0.55, bottom=lo[i], color=col, alpha=0.85 if i < 3 else 0.5)
    ax.set_xticks(xg)
    ax.set_xticklabels(gl)
    ax.set_xlabel('VMM gain setting [mV/fC]')
    ax.set_ylabel(yl)
    ax.set_ylim(0, max(hi) * 1.25)
axs[0].text(1, 5.3, 'same charge threshold\nat 3 / 4.5 / 6', ha='center', fontsize=14, color=DARK)
axs[1].text(1, 17, 'same loss', ha='center', fontsize=14, color=DARK)
fig.text(0.5, -0.02, 'bars = range over the chips / runs; each gain calibrated to the same noise rate (17-18 Nov)',
         ha='center', color=GREY, fontsize=11)
fig.tight_layout()
save(fig, 'gainscan.png')

# =========================================================================== 8. drift 830 V vs 730 V (numbers: drift-400 test, 1 Dec)
fig, ax = plt.subplots(figsize=(7.4, 4.4))
names = ['P2_IN\n(det3)', 'P2_MID\n(det5)', 'P2_OUT\n(det1)']
dv = [-0.1, 2.3, 0.1]
de = [0.4, 0.5, 0.4]
cols = [GREY, RED, GREY]
ax.bar(range(3), dv, 0.5, color=cols, yerr=de, capsize=5)
ax.axhline(0, color=DARK, lw=1)
ax.axhspan(-1.8, -0.9, color=GREEN, alpha=0.15)
ax.text(2.45, -1.35, 'expected from\nthe DREAM bench', color=GREEN, ha='right', va='center', fontsize=11)
for i in range(3):
    ax.text(i, dv[i] + (0.6 if dv[i] >= 0 else -0.8), f'{dv[i]:+.1f}', ha='center', fontsize=15, fontweight='bold',
            color=cols[i])
ax.set_xticks(range(3))
ax.set_xticklabels(names)
ax.set_ylabel('change of silent muons [points]\ndrift 830 V minus 730 V')
ax.set_ylim(-2.2, 3.4)
save(fig, 'drift830.png')

# =========================================================================== 9. v3 noise gate (14 Dec, 60 s at operating HV)
fig, ax = plt.subplots(figsize=(6.2, 4.0))
ax.bar([0, 1], [651, 9.8], 0.55, color=[LGREY, NAVY])
ax.set_yscale('log')
ax.set_ylim(1, 3000)
ax.set_xticks([0, 1])
ax.set_xticklabels(['v1 (16 Nov,\nold layout)', 'v3 (14 Dec,\nthis layout)'])
ax.set_ylabel('noise, all chips [kHz]')
ax.text(0, 651 * 1.25, '651', ha='center', fontsize=14, color=GREY)
ax.text(1, 9.8 * 1.25, '9.8', ha='center', fontsize=14, color=NAVY, fontweight='bold')
save(fig, 'v3gate.png')

print('done')
