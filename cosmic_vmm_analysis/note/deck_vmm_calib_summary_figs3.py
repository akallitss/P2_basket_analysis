#!/usr/bin/env python3
"""Teaching figures of the 16 Dec VMM deck (third set): the two rulers (mV / ADC), how sigma is measured, what fires a
channel, equalise worked out on three real channels, the noise of all 64 channels of one chip.

Usage: python deck_vmm_calib_summary_figs3.py OUTDIR
Everything is VMM 8 (det2, P2_MID) unless stated. Inputs: see deck_vmm_calib_summary_figs2.py.
Cartoon parts (drawn noise and pulse) are labelled 'cartoon' in the figures; all points and levels are measured.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

OUT = sys.argv[1].rstrip('/') + '/'
AN = os.path.expanduser('~/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/')
CAL = AN + 'vmm_calibration_20261113_maps/'
AUD = AN + 'det2/vmm_stand_audit_20261129/'
RED, NAVY, TEAL, GREY, LGREY, AMBER, DARK = '#E50019', '#3E4A83', '#0093A7', '#6B6B6B', '#C8C8C8', '#C9801A', '#262626'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 15, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.edgecolor': '#555555', 'axes.grid': True,
                     'axes.axisbelow': True, 'grid.color': '#E3E3E3', 'savefig.dpi': 200,
                     'savefig.facecolor': 'white'})
NUM = {}


def save(fig, name):          # fixed canvas (no tight box): the frames of one slide must overlay exactly
    fig.savefig(OUT + name)
    plt.close(fig)
    print('wrote', name)


def jl(p):
    return json.load(open(p))


# =========================================================================== 1. two rulers: monitor mV and pulse-height ADC
X = pd.read_csv(AUD + 'calib/x_channels.csv')
P = pd.read_csv(AUD + 'pedestal/pedestal_direct.csv')
g = X[X.chamber == 'P2_MID'].groupby(['gain', 'lab']).agg(T=('T_set_mV', 'median'), e=('e_mode', 'median')).reset_index()
sl, ic = np.polyfit(g['T'], g.e, 1)
ref = g[g.lab == 'g4.5 REF'].iloc[0]
ped = P[(P.gain == 4.5) & P.vmm.between(8, 13)].ped.median()
NUM.update(slope=sl, intercept=ic, ped_mid=ped)
fig, ax = plt.subplots(figsize=(10, 5.4))
fig.subplots_adjust(left=0.125, right=0.97, top=0.95, bottom=0.14)
xx = np.linspace(0, 85, 10)
ax.plot(xx, ic + sl * xx, color=LGREY, lw=3, zorder=1)
for gg, c in ((3.0, TEAL), (4.5, NAVY), (6.0, AMBER), (9.0, GREY)):
    q = g[(g.gain == gg) & (g.lab != 'g4.5 REF')]
    ax.plot(q['T'], q.e, 'o', color=c, ms=9, label=f'gain {gg:g} mV/fC')
ax.plot(ref['T'], ref.e, '*', color=RED, ms=20, label='our setting', zorder=5)
ax.plot(0, ped, 's', color=DARK, ms=11, zorder=5, clip_on=False)
ax.annotate(f'zero signal, from the test pulser: {ped:.0f} ADC\n(a separate measurement, not in the line)', xy=(1, ped),
            xytext=(22, 46), fontsize=13, color=DARK, va='center', arrowprops=dict(arrowstyle='->', color=DARK))
ax.text(50, 88, f'+1 mV set = +{sl:.1f} ADC seen', color=GREY, fontsize=15, fontweight='bold')
ax.set_xlim(0, 85)
ax.set_ylim(30, 145)
ax.set_xlabel('what we SET: threshold above the baseline [mV, monitor]')
ax.set_ylabel('what we SEE: position of\nthe wall [ADC]', fontsize=14)
ax.legend(fontsize=13, frameon=False, loc='upper left')
save(fig, 'rulers.png')

# =========================================================================== 2. sigma of one channel: VMM 8 ch 14
F8 = jl(CAL + 'new_box/fit_hv200.json')['chips']['8']['channels']
CH = 14
c = F8[str(CH)]
pts = np.array([q for q in c['points'] if q[1] > 0], float)
s0, f0 = c['fixed']['sigma_mV'], c['fixed']['f0_Hz']
dref = c['d_at_map_mV']
d50 = s0 * np.sqrt(2 * np.log(f0 / 50))
NUM.update(sig_ch=CH, sig=s0, f0=f0, d50=d50, dref=dref, r_ref=f0 * np.exp(-dref ** 2 / 2 / s0 ** 2))
rng = np.random.default_rng(4)
tt = np.arange(900)
nz = np.convolve(rng.normal(size=2000), np.exp(-0.5 * (np.arange(-12, 13) / 4.) ** 2), 'same')[500:1400]
nz = nz / nz.std() * s0


def rate(d, s):
    return f0 * np.exp(-d ** 2 / 2 / s ** 2)


def sig_frame(k):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.4, 5.3), gridspec_kw=dict(width_ratios=[1, 1.35]))
    fig.subplots_adjust(left=0.065, right=0.985, top=0.9, bottom=0.14, wspace=0.24)
    a.plot(tt, nz, color=NAVY, lw=1.1)
    a.axhline(0, color=GREY, lw=1.2)
    for d, lab, col in ((6, 'low threshold: many hits', AMBER), (9, 'higher: few hits', RED)):
        a.axhline(d, color=col, lw=2)
        a.text(890, 14.3 if d == 9 else 12.3, lab, color=col, ha='right', fontsize=13, fontweight='bold')
        up = np.where((nz[1:] >= d) & (nz[:-1] < d))[0]
        a.plot(up, [d] * len(up), 'o', color=col, ms=8)
    a.set_ylim(-13, 16)
    a.set_xticks([])
    a.set_xlabel('time')
    a.set_ylabel('channel output - baseline [mV]')
    a.set_title('Cartoon: noise crossing a threshold', fontsize=13, color=GREY, loc='left')
    b.semilogy(pts[:, 0], pts[:, 1], 'o', color=NAVY, ms=9, zorder=5)
    b.set_xlim(5, 21)
    b.set_ylim(0.1, 1e5)
    b.set_xlabel('threshold above the baseline [mV]')
    b.set_ylabel('noise hits per second')
    b.set_title(f'Measured: VMM 8 channel {CH} (14 Dec, HV 200 V)', fontsize=13, color=GREY, loc='left')
    if k >= 2:
        x = np.linspace(5, 21, 200)
        for s, col, lab, xy in ((2.5, LGREY, 'same formula,\n2.5 mV: too fast', (5.4, 1.2)),
                                (5.5, LGREY, 'same formula,\n5.5 mV: too slow', (15.4, 1.1e4))):
            b.plot(x, rate(x, s), '--', color=GREY, lw=1.8)
            b.text(*xy, lab, color=GREY, fontsize=13)
        b.plot(x, rate(x, s0), color=RED, lw=2.6)
        b.text(16.1, 33, f'{s0:.1f} mV: fits', color=RED, fontsize=15, fontweight='bold')
    save(fig, f'sigma_{k}.png')


sig_frame(1)
sig_frame(2)


def low_frame(k):
    fig, ax = plt.subplots(figsize=(10, 5.5))
    fig.subplots_adjust(left=0.1, right=0.97, top=0.84, bottom=0.14)
    ax.semilogy(pts[:, 0], pts[:, 1], 'o', color=NAVY, ms=9, zorder=5)
    x = np.linspace(5, 24, 200)
    ax.plot(x, rate(x, s0), color=NAVY, lw=1.5, alpha=0.6)
    ax.set_xlim(5, 24)
    ax.set_ylim(0.1, 1e5)
    ax.set_xlabel('threshold above the baseline [mV]')
    ax.set_ylabel('noise hits per second')
    t2 = ax.secondary_xaxis('top', functions=(lambda v: v / s0, lambda v: v * s0))
    t2.set_xlabel(f'the same distance counted in sigmas (1 sigma = {s0:.1f} mV)', color=GREY, labelpad=8)
    if k >= 2:
        ax.axhline(50, color=RED, lw=1.6, ls='--')
        ax.text(5.2, 21, 'limit: 50 noise hits/s', color=RED, fontsize=14)
        ax.axvline(dref, color=RED, lw=2.4)
        ax.text(dref - 0.25, 2.0e4, f'our threshold: {dref} mV\n= {dref / s0:.1f} x sigma', color=RED, ha='right', fontsize=15,
                fontweight='bold')
        NUM['one_sigma_factor'] = rate(d50 - s0, s0) / 50
        ax.annotate('', xy=(d50, 50), xytext=(dref, 50), arrowprops=dict(arrowstyle='<->', color=AMBER, lw=3, shrinkA=0, shrinkB=0), zorder=6)
        ax.text((d50 + dref) / 2 + 0.15, 75, f'{dref - d50:.0f} mV margin', color=AMBER, ha='center', va='bottom', fontsize=14, fontweight='bold')
    save(fig, f'low_{k}.png')


low_frame(1)
low_frame(2)

# =========================================================================== 3. what fires a channel (VMM 8 ch 3, 13 Nov)
B = jl(CAL + 'old_box/map_Km18_i5_unmasked.json')
E1 = jl(CAL + 'old_box/map_eq12_unmasked.json')
E2 = jl(CAL + 'old_box/map_eq12r_unmasked.json')
EQ = jl(CAL + 'old_box/eq_Km18_h12.json')
b3, t3 = B['baseline']['8']['3'], B['threshold']['8']['3']
NUM.update(fire_base=b3, fire_thr=t3)
fig, ax = plt.subplots(figsize=(12.4, 3.5))
fig.subplots_adjust(left=0.07, right=0.985, top=0.97, bottom=0.08)
u = np.clip((tt - 330) / 60., 0, None)
big = 60 * (u ** 2) * np.exp(2 * (1 - u)) * 1.0
u2 = np.clip((tt - 640) / 60., 0, None)
small = 13 * (u2 ** 2) * np.exp(2 * (1 - u2))
y = b3 + nz * 0.75 + big + small
ax.plot(tt, y, color=NAVY, lw=1.6)
ax.axhline(b3, color=GREY, lw=1.4)
ax.axhline(t3, color=RED, lw=2.4)
ax.text(5, t3 + 2, f'threshold voltage {t3} mV (read with the monitor)', color=RED, fontsize=14, fontweight='bold')
ax.text(5, b3 - 13, f'baseline {b3} mV (read with the monitor)', color=GREY, fontsize=14, fontweight='bold')
ax.text(425, 222, 'output goes above the threshold:\nthe channel fires, one hit', color=DARK, fontsize=14, va='center')
ax.text(700, 199, 'stays below: no hit', color=DARK, fontsize=14, va='center', ha='center')
ax.set_xticks([])
ax.set_ylim(148, 238)
ax.set_xlim(0, 900)
ax.set_ylabel('voltage [mV]')
ax.text(895, 151, 'cartoon pulses; the two levels are VMM 8 ch 3, 13 Nov', ha='right', fontsize=11, color=GREY)
save(fig, 'fires.png')

# =========================================================================== 4. equalise on three real channels of VMM 8
info = EQ['info']['8']
lift, stp = info['sdt_change'] * info['mv_per_sdt'], info['mv_per_trim']
CC = [41, 3, 2]
ttl = {1: 'Measured: one chip threshold, three distances',
       2: f'Raise the chip threshold: +{info["sdt_change"]} sdt counts x {info["mv_per_sdt"]:.2f} mV = +{lift:.1f} mV for everybody',
       3: f'Lift: {info["sdt_change"]} sdt counts x {info["mv_per_sdt"]:.2f} = {lift:.1f} mV.  Then trim down: {stp:.2f} mV per trim step'}
NUM.update(eq_lift=lift, eq_step=stp, eq_three=[])


def three(k):
    """Three levels per channel, side by side: 1 start (measured), 2 chip lifted (computed), 3 trimmed (computed)."""
    fig, ax = plt.subplots(figsize=(10, 5.5))
    fig.subplots_adjust(left=0.1, right=0.97, top=0.91, bottom=0.15)
    ax.axhline(0, color=NAVY, lw=3)
    ax.text(-0.46, -3.4, 'own baseline of each channel = 0', color=NAVY, fontsize=12)
    W, X = 0.12, (-0.27, 0.0, 0.27)

    def level(i, j, v, col):
        ax.hlines(v, i + X[j] - W, i + X[j] + W, color=col, lw=5, zorder=5)
        ax.text(i + X[j], v + (1.4 if j == 1 else -1.6), f'{v:.0f} mV', ha='center', va='bottom' if j == 1 else 'top',
                color=col, fontsize=14, fontweight='bold')

    if k == 3:
        ax.axhspan(19, 20.6, color=RED, alpha=0.12, lw=0)
    for i, ch in enumerate(CC):
        s = str(ch)
        d = B['threshold']['8'][s] - B['baseline']['8'][s]
        tr = EQ['trims']['8'][s]
        d2 = d + lift
        d3 = d2 - tr * stp
        if k == 1:
            NUM['eq_three'].append([ch, d, tr, round(d2, 1), round(d3, 1),
                                    E1['threshold']['8'][s] - E1['baseline']['8'][s],
                                    E2['threshold']['8'][s] - E2['baseline']['8'][s], E2['trims']['8'][s]])
        level(i, 0, d, GREY)
        if k >= 2:
            level(i, 1, d2, AMBER)
            ax.annotate('', xy=(i + X[1] - 0.07, d2 - 0.6), xytext=(i + X[0], d + 0.6),
                        arrowprops=dict(arrowstyle='->', color=AMBER, lw=2.2))
            ax.text(i + X[0] - 0.02, (d + d2) / 2 + 2, f'+{lift:.0f}', color=AMBER, ha='right', fontsize=14, fontweight='bold')
        if k == 3:
            level(i, 2, d3, RED)
            ax.annotate('', xy=(i + X[2], d3 + 0.6), xytext=(i + X[1] + 0.07, d2 - 0.6),
                        arrowprops=dict(arrowstyle='->', color=TEAL, lw=2.2))
            ax.text(i + X[2] - 0.06, (d2 + d3) / 2 + 2, f'trim {tr}\n\u2212{tr * stp:.0f} mV', color=TEAL, ha='left',
                    va='center', fontsize=13, fontweight='bold')
    for j, (x, txt, col) in enumerate(((-0.46, '1. start (measured)', GREY), (0.5, f'2. chip lifted +{lift:.0f} mV', AMBER),
                                       (1.6, '3. trimmed to ~20 mV', RED))):
        if j < k:
            ax.text(x, 64.5, txt, color=col, fontsize=15, fontweight='bold', va='center')
    ax.set_xticks(range(3))
    ax.set_xticklabels([f'ch {CC[0]}\n(lowest of the chip)', f'ch {CC[1]}\n(typical)', f'ch {CC[2]}\n(highest of the chip)'])
    ax.set_xlim(-0.5, 2.6)
    ax.set_ylim(-5, 69)
    ax.grid(axis='x', visible=False)
    ax.set_ylabel('threshold above own baseline [mV]')
    ax.set_title(ttl[k], fontsize=15, loc='left', color=DARK)
    save(fig, f'three_{k}.png')


for k in (1, 2, 3):
    three(k)


def why(k):
    """Why the whole chip is lifted first: a trim only goes down, so the lowest channel needs the chip threshold."""
    d = [B['threshold']['8'][str(c)] - B['baseline']['8'][str(c)] for c in CC]
    up = 20 - d[0]
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 5.0), sharey=True)
    fig.subplots_adjust(left=0.065, right=0.985, top=0.91, bottom=0.14, wspace=0.07)
    for n, ax in enumerate(axs):
        if n >= k:
            ax.axis('off')
            continue
        ax.axhline(0, color=NAVY, lw=3)
        ax.axhline(20, color=RED, lw=2.5, ls='--')
        ax.text(2.55, 18.6, '20 mV: where we want them', color=RED, fontsize=12, ha='right', va='top')
        for i, v0 in enumerate(d):
            v = v0 + n * up
            col = AMBER if n else GREY
            ax.hlines(v, i - 0.22, i + 0.22, color=col, lw=6, zorder=5)
            ax.text(i - 0.26, v + (1.8 if v == 20 else 0), f'{v}', color=col, fontsize=15, fontweight='bold', ha='right', va='center')
            need = 20 - v
            if need:
                c = RED if need > 0 else TEAL
                ax.annotate('', xy=(i, 20), xytext=(i, v), arrowprops=dict(arrowstyle='->', color=c, lw=3), zorder=6)
            if n == 0:
                lab, c, yy = ((f'+{up} mV: up\na trim cannot', RED, 4.6), ('0: fine', GREY, 23.5), (f'\u2212{v0 - 20} mV: down\na trim can', TEAL, 33.5))[i]
            else:
                lab, c, yy = (('0: fine', GREY, 23.5), (f'\u2212{v - 20} mV\na trim can', TEAL, v + 4.5), (f'\u2212{v - 20} mV\na trim can', TEAL, v + 4.5))[i]
            ax.text(i, yy, lab, color=c, fontsize=14, fontweight='bold', ha='center', va='center', linespacing=1.0)
        ax.set_xticks(range(3))
        ax.set_xticklabels([f'ch {c}' for c in CC])
        ax.set_xlim(-0.6, 2.6)
        ax.set_ylim(-3, 50)
        ax.grid(axis='x', visible=False)
        ax.set_title(('1. Directly to 20 mV? Not possible for ch 41', f'2. Lift all by {up} mV: now everybody can')[n], fontsize=15,
                     loc='left', color=DARK, fontweight='bold')
    axs[0].set_ylabel('threshold above own baseline [mV]')
    save(fig, f'why_{k}.png')


why(1)
why(2)

# =========================================================================== 5. the noise of all 64 channels of VMM 8
fig, ax = plt.subplots(figsize=(11, 5.4))
fig.subplots_adjust(left=0.08, right=0.985, top=0.9, bottom=0.13)
n_odd, ratios, sgs = 0, [], []
for i in range(64):
    c = F8[str(i)]
    if c.get('quality') != 'ok' or not c.get('fixed'):
        ax.text(i, 0.6, 'x', color=GREY, ha='center', fontsize=11)
        continue
    s, d = c['fixed']['sigma_mV'], c['d_at_map_mV']
    sgs.append(s)
    ratios.append(d / s)
    hl = i == CH
    ax.bar(i, s, 0.8, color=AMBER if hl else NAVY)
    ax.plot(i, d, '_', color=RED, ms=9, mew=2.8)
NUM.update(all64_sig_med=float(np.median(sgs)), all64_ratio=[float(v) for v in np.percentile(ratios, [10, 50, 90])],
           all64_sig=[float(v) for v in np.percentile(sgs, [10, 90])], all64_n=len(sgs))
ax.text(0, 24.2, 'red: threshold in REF (equal for all)', color=RED, fontsize=14, fontweight='bold')
ax.text(0, 8.0, 'blue: 1 sigma of the noise (different for all)', color=NAVY, fontsize=14, fontweight='bold')
ax.annotate(f'ch {CH}: the example\nof the sigma slides', xy=(CH, s0 + 0.2), xytext=(CH + 12, 12.5), color=AMBER, fontsize=13,
            fontweight='bold', arrowprops=dict(arrowstyle='->', color=AMBER))
ax.set_xlim(-1, 64)
ax.set_ylim(0, 26)
ax.set_xlabel('channel')
ax.set_ylabel('mV above own baseline')
ax.set_title('VMM 8, all channels, 14 Dec, HV 200 V', fontsize=13, color=GREY, loc='left')
save(fig, 'noise64.png')

json.dump(NUM, open(OUT + 'teach_numbers.json', 'w'), indent=1, default=float)
print(json.dumps(NUM, default=float))
