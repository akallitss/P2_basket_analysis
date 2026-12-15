#!/usr/bin/env python3
"""Data figures for the REF-calibration section of the 16 Dec VMM deck (second set, all from measurements).

Usage: python deck_vmm_calib_summary_figs2.py OUTDIR

Inputs (copied read-only from the DAQ boxes on 14 Dec into Analysis/vmm_calibration_20261113_maps/):
  old_box/  (dedippce185 ~/trim_work/out, 13 Nov, HV off, old layout: det2 on VMM 8-13)
     map_Km18_i5_unmasked.json  monitor map of the wk2 K=-18 file, no trims        = BEFORE
     eq_Km18_h12.json           equalise table (headroom 12)
     map_eq12_unmasked.json     map after equalise
     map_eq12r_unmasked.json    map after refine
     map_trimmed_v1.json        map of the delivered v1 (refine + sl 1 + tuner raises)
  new_box/  (dedippcy245 ~/trim_work/out/v3test_20261214b, 14 Dec, HV 200 V, today's layout:
             IN det3 VMM 2-7, MID det2 VMM 8-13, OUT det1 VMM 14-19)
     hv200/map_start.json, fit_hv200.json   noise-rate scan around v1 and its per-channel fits
     newtrim/..._v3.report.json             ref_retrim.py result (refined, raised channels, masks)
DREAM waveforms: stage-43 table of det2_long_repos (25 Nov, 430/730 V) via cosmic_bench_analysis/p2_deform.load.
VMM threshold on the muon scale: x = 0.140 (det2 audit, measured pedestals), numbers recomputed below from
Analysis/det2/vmm_stand_audit_20261129/calib/x_channels.csv + pedestal/pedestal_direct.csv.
"""
import json
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

OUT = sys.argv[1].rstrip('/') + '/'
os.makedirs(OUT, exist_ok=True)
HOME = os.path.expanduser('~/Documents/PostDocSaclay')
CAL = HOME + '/data/Cosmic_Bench/Analysis/vmm_calibration_20261113_maps/'
AUD = HOME + '/data/Cosmic_Bench/Analysis/det2/vmm_stand_audit_20261129/'
sys.path.insert(0, HOME + '/P2_basket_analysis/cosmic_bench_analysis')

RED, NAVY, TEAL, GREY, LGREY, GREEN, AMBER, DARK = ('#E50019', '#3E4A83', '#0093A7', '#6B6B6B', '#C8C8C8',
                                                    '#2E8B3E', '#E8A33D', '#262626')
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 15, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.edgecolor': '#555555', 'axes.grid': True,
                     'grid.color': '#E3E3E3', 'savefig.dpi': 200, 'savefig.bbox': 'tight',
                     'savefig.facecolor': 'white'})
NUM = {}


def save(fig, name):
    fig.savefig(OUT + name)
    plt.close(fig)
    print('wrote', name)


def jl(p):
    return json.load(open(p))


# =========================================================================== A. the threshold on the muon scale (numbers)
X = pd.read_csv(AUD + 'calib/x_channels.csv')
P = pd.read_csv(AUD + 'pedestal/pedestal_direct.csv')
P = P[P.gain == 4.5].set_index(['vmm', 'ch']).ped
x = X[(X.lab == 'g4.5 REF') & (X.chamber == 'P2_MID')].copy()
x['ped'] = [P.get((v, c), np.nan) for v, c in zip(x.vmm, x.ch)]
NUM['edge_adc'] = float(x.e_mode.median())
NUM['ped_adc'] = float(x.ped.median())
NUM['thr_adc'] = float((x.e_mode - x.ped).median())
NUM['muon_adc'] = float((x.m_median - x.ped).median())
NUM['set_mV'] = float(x.T_set_mV.median())
NUM['x'] = 0.140
NUM['n_ch'] = int(len(x))

# =========================================================================== B. real DREAM pulses of det2 with the VMM threshold
import p2_deform as PD  # noqa: E402
R, WF, cfg = PD.load('det2_long_repos')
sel = R.good & R.near_track & (R.d_trk < 8) & R.connector_N.isin([3, 4, 5]) & ~R.saturated
S = R[sel]
med = S[S.amp >= 28].groupby('channel_id').amp.median()
cnt = S[S.amp >= 28].groupby('channel_id').size()
gmed = float(med[cnt >= 30].median())
pad = (med[cnt >= 30] - gmed).abs().idxmin()          # a pad of typical gain with many muons
pmed = float(med[pad])
on = S[S.channel_id == pad]
NUM.update(dream_pad=int(pad), dream_pad_median=pmed, dream_chamber_median=gmed,
           dream_noise=float(R.rms[R.channel_id == pad].median()), dream_n=int(cnt[pad]))
vthr = NUM['x'] * pmed


def pick(lo, hi):
    c = on[(on.amp > lo) & (on.amp < hi) & (on.imax > 5) & (on.imax < 14)]
    i = (c.amp - (lo + hi) / 2).abs().idxmin()
    return WF[i].astype(float), float(R.amp[i])


w_typ, a_typ = pick(0.95 * pmed, 1.05 * pmed)
w_small, a_small = pick(0.07 * pmed, 0.11 * pmed)
NUM['dream_small_amp'] = a_small
NUM['dream_typ_amp'] = a_typ
NUM['dream_vmm_thr'] = vthr
loss = float((on.amp < vthr).mean()) * 100
NUM['dream_pad_below_vmm_pct'] = loss
t = np.arange(32) * 60.0


def dream_frame(k):
    fig, ax = plt.subplots(figsize=(10, 4.8))
    nz = NUM['dream_noise']
    ax.axhspan(-2 * nz, 2 * nz, color=LGREY, alpha=0.6, lw=0)
    ax.text(1880, -34, 'noise band (+-2 rms)', color=GREY, fontsize=12, ha='right')
    ax.plot(t, w_typ, 'o-', color=NAVY, lw=2, ms=4)
    ax.text(t[np.argmax(w_typ)] + 70, a_typ * 0.97, f'typical muon\n{a_typ:.0f} ADC', color=NAVY, fontsize=14,
            fontweight='bold', va='top')
    ax.axhline(28, color=GREY, lw=1.6, ls='--')
    ax.text(1880, 36, 'DREAM threshold 28 ADC', color=GREY, fontsize=12, ha='right')
    if k >= 2:
        ax.axhline(vthr, color=RED, lw=2.4)
        ax.text(1880, vthr + 8, f'VMM threshold = 0.14 x typical muon = {vthr:.0f} ADC', color=RED, fontsize=14,
                fontweight='bold', ha='right')
    if k >= 3:
        ax.plot(t, w_small, 'o-', color=AMBER, lw=2, ms=4)
        ax.annotate(f'small muon, {a_small:.0f} ADC:\nDREAM sees it, the VMM would not',
                    xy=(t[np.argmax(w_small)], a_small), xytext=(t[np.argmax(w_small)] + 380, vthr + 260),
                    color=AMBER, fontsize=13, fontweight='bold', arrowprops=dict(arrowstyle='->', color=AMBER))
    ax.set_xlim(0, 1900)
    ax.set_ylim(-45, a_typ * 1.12)
    ax.set_xlabel('time [ns]  (DREAM samples every 60 ns)')
    ax.set_ylabel('pad signal [DREAM ADC]')
    ax.set_title(f'det2, DREAM bench 25 Nov (430/730 V), pad {pad}: real pulses', fontsize=12, color=GREY, loc='left')
    save(fig, f'dream_{k}.png')


for k in (1, 2, 3):
    dream_frame(k)

# =========================================================================== C. equalise, one full chip (13 Nov, HV off)
B = jl(CAL + 'old_box/map_Km18_i5_unmasked.json')
E1 = jl(CAL + 'old_box/map_eq12_unmasked.json')
E2 = jl(CAL + 'old_box/map_eq12r_unmasked.json')
V1 = jl(CAL + 'old_box/map_trimmed_v1.json')
EQ = jl(CAL + 'old_box/eq_Km18_h12.json')
CH = '8'


def arr(m, key, c=CH):
    d = m[key][c]
    return np.array([d[str(i)] for i in range(64)], float)


def trims(m, c=CH):
    d = m.get('trims', {}).get(c, {})
    return np.array([d.get(str(i), 0) for i in range(64)], float)


steps = [('before: one chip threshold, no trims', B), ('after equalise', E1), ('after refine (2nd pass)', E2)]
ok = (arr(B, 'baseline') > 120) & (arr(B, 'baseline') < 220)
NUM['eq_chip'] = int(CH)
NUM['eq_info'] = EQ['info'][CH]


def eq_frame(k):
    title, m = steps[k - 1]
    b, th, tr = arr(m, 'baseline'), arr(m, 'threshold'), trims(m)
    d = th - b
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(11, 5.6), sharex=True, gridspec_kw=dict(height_ratios=[2.2, 1]))
    xs = np.arange(64)
    ax.plot(xs[ok], b[ok], 'o', color=NAVY, ms=5, label='baseline')
    ax.plot(xs[ok], th[ok], '_', color=RED, ms=11, mew=2.5, label='threshold')
    ax.vlines(xs[ok], b[ok], th[ok], color=LGREY, lw=1.2)
    ax.set_ylabel('monitor [mV]')
    ax.set_ylim(150, 215)
    ax.legend(loc='upper left', ncol=2, fontsize=12, frameon=False)
    ax.set_title(f'VMM {CH}, all 64 channels: {title}', fontsize=14, loc='left')
    ax.text(0.99, 0.93, f'threshold - baseline: median {np.median(d[ok]):.0f} mV, spread {np.std(d[ok]):.1f} mV rms'
            f'\nrange {d[ok].min():.0f}-{d[ok].max():.0f} mV;   chip sdt {m["sdt"][CH]}', transform=ax.transAxes,
            ha='right', va='top', fontsize=12, color=DARK)
    ax2.bar(xs, tr, color=TEAL if k > 1 else LGREY, width=0.8)
    ax2.set_ylim(0, 31)
    ax2.set_yticks([0, 10, 20, 31])
    ax2.set_ylabel('trim')
    ax2.set_xlabel('channel')
    if k == 1:
        ax2.text(32, 15, 'no trims yet', ha='center', fontsize=13, color=GREY)
    save(fig, f'eq_{k}.png')


for k in (1, 2, 3):
    eq_frame(k)

# all chips: spread of threshold - baseline inside each chip, before / after equalise / after refine / v1
chips = [str(c) for c in range(2, 20)]
rows = []
for lab, m in (('before', B), ('equalise', E1), ('refine', E2), ('v1 (+ raised loud channels)', V1)):
    for c in chips:
        b, th = arr(m, 'baseline', c), arr(m, 'threshold', c)
        o = (b > 120) & (b < 220)
        d = (th - b)[o]
        med_ = np.median(d)
        d = d[np.abs(d - med_) < 15]
        rows.append((lab, int(c), float(np.std(d)), float(np.median(d))))
T = pd.DataFrame(rows, columns=['step', 'chip', 'rms', 'med'])
NUM['spread_before_med'] = float(T[T.step == 'before'].rms.median())
NUM['spread_refine_med'] = float(T[T.step == 'refine'].rms.median())
NUM['dist_v1_range'] = [float(T[T.step == 'refine'].med.min()), float(T[T.step == 'refine'].med.max())]
fig, ax = plt.subplots(figsize=(11, 4.4))
w = 0.27
for i, (lab, col) in enumerate((('before', LGREY), ('equalise', TEAL), ('refine', NAVY))):
    tt = T[T.step == lab]
    ax.bar(tt.chip + (i - 1) * w, tt.rms, w, color=col, label={'before': 'before (no trims)', 'equalise':
                                                               'after the first trims', 'refine': 'after the correction'}[lab])
ax.set_xticks(range(2, 20))
ax.set_xlabel('VMM chip')
ax.set_ylabel('spread of threshold - baseline\ninside the chip [mV rms]')
ax.legend(fontsize=12, frameon=False, ncol=3, loc='upper left')
ax.set_ylim(0, 5.5)
save(fig, 'eq_allchips.png')

# =========================================================================== D. the noise-rate scan (14 Dec, HV 200 V, around v1)
F = jl(CAL + 'new_box/fit_hv200.json')
M0 = jl(CAL + 'new_box/hv200/map_start.json')
REP = jl(CAL + 'new_box/newtrim/p2b-config-cern-ext_gain4.5_peaktime200_opt_cosmic_trimmed_Km18_v3.report.json')
SC = '14'                                    # a chip with several loud channels (P2_OUT, det1, today)
fc = F['chips'][SC]
k_sdt = fc['mV_per_sdt']
raised = {int(c): s for c, s in REP['chips'][SC]['raised'].items()}
NUM['scan_chip'] = int(SC)
NUM['scan_k'] = k_sdt
NUM['scan_points'] = len(F['offsets'])
NUM['scan_offsets'] = [F['offsets'][0], F['offsets'][-1]]
NUM['scan_raised_n'] = len(raised)


def curve(ch):
    pp = np.array(ch['points'], float)
    return pp[pp[:, 1] > 0]


def scan_frame(k):
    fig, ax = plt.subplots(figsize=(10, 5.0))
    for c, ch in fc['channels'].items():
        if ch.get('quality') != 'ok':
            continue
        pp = curve(ch)
        if len(pp) < 2:
            continue
        loud = int(c) in raised
        col = RED if (k >= 2 and loud) else (NAVY if k >= 2 else '#8A93B8')
        ax.semilogy(pp[:, 0], pp[:, 1], '-', color=col, lw=1.4 if (k >= 2 and loud) else 0.9,
                    alpha=0.95 if (k >= 2 and loud) else 0.55)
        if k >= 2:
            dref = ch['d_at_map_mV']
            ax.plot([dref], [max(0.12, np.interp(dref, pp[:, 0], pp[:, 1]))], 'o', color=col, ms=4)
    ax.set_xlabel('threshold above the channel\'s own baseline [mV]')
    ax.set_ylabel('noise hits per second')
    ax.set_ylim(0.1, 1e5)
    ax.set_xlim(5, 30)
    ax.set_title(f'VMM {SC}: the 64 channels, 14 Dec, HV 200 V ({len(F["offsets"])} points of {k_sdt:.2f} mV)',
                 fontsize=12, color=GREY, loc='left')
    if k >= 2:
        ax.axhline(50, color=RED, ls='--', lw=1.4)
        ax.text(29.7, 62, 'limit: 50 noise hits/s', color=RED, ha='right', fontsize=13)
        ax.text(29.7, 2e4, f'dot = where the channel sits in REF\nred = above 50 Hz there: raised ({len(raised)})',
                ha='right', va='top', fontsize=12, color=DARK)
    save(fig, f'scan_{k}.png')


scan_frame(1)
scan_frame(2)

# sigma of every channel, per chip (centre fixed at the monitor baseline)
sig = {c: [ch['fixed']['sigma_mV'] for ch in F['chips'][c]['channels'].values()
           if ch.get('quality') == 'ok' and 'fixed' in ch] for c in chips if c in F['chips']}
fig, ax = plt.subplots(figsize=(11, 4.3))
ax.boxplot([sig[c] for c in chips], positions=range(2, 20), widths=0.6, showfliers=False,
           medianprops=dict(color=RED, lw=2), boxprops=dict(color=NAVY), whiskerprops=dict(color=NAVY),
           capprops=dict(color=NAVY))
ax.set_xlabel('VMM chip')
ax.set_ylabel('noise sigma [mV]')
ax.set_ylim(0, 6)
ax.set_title('box = middle half of the channels, line = median, whiskers = 1.5 IQR (14 Dec, HV 200 V)', fontsize=11,
             color=GREY, loc='left')
for x0, x1, lab in ((2, 7, 'P2_IN (det3)'), (8, 13, 'P2_MID (det2)'), (14, 19, 'P2_OUT (det1)')):
    ax.text((x0 + x1) / 2, 5.5, lab, ha='center', fontsize=12, color=GREY)
save(fig, 'sigma_chips.png')
NUM['sigma_chip_medians'] = {c: round(float(np.median(v)), 2) for c, v in sig.items()}

# raise step: total noise per chip at 200 V, v1 thresholds vs v3 (ref_retrim.out table)
txt = open(CAL + 'new_box/newtrim/ref_retrim.out').read()
rr = []
for ln in txt.splitlines():
    mm = re.match(r'\s+(\d+)\s+(\d+)\s+.*?(\d+)\s+->\s+(\d+)\s*$', ln)
    if mm:
        rr.append((int(mm.group(1)), int(mm.group(3)), int(mm.group(4))))
rr = pd.DataFrame(rr, columns=['chip', 'old', 'new'])
nraise = {int(c): len(REP['chips'][c]['raised']) for c in REP['chips']}
fig, (ax, ax2) = plt.subplots(2, 1, figsize=(11, 5.4), sharex=True, gridspec_kw=dict(height_ratios=[2, 1]))
ax.bar(rr.chip - 0.2, np.maximum(rr.old, 0.5), 0.4, color=LGREY, label='v1 thresholds (made 13 Nov, HV off)')
ax.bar(rr.chip + 0.2, np.maximum(rr.new, 0.5), 0.4, color=NAVY, label='after raising the loud channels (v3)')
ax.set_yscale('log')
ax.set_ylim(0.5, 3e6)
ax.set_ylabel('chip noise [hits/s]')
ax.legend(fontsize=11, frameon=False, loc='upper left', ncol=2)
ax2.bar(list(nraise), list(nraise.values()), 0.6, color=RED)
ax2.set_ylabel('channels\nraised')
ax2.set_xticks(range(2, 20))
ax2.set_xlabel('VMM chip (14 Dec layout: 2-7 det3, 8-13 det2, 14-19 det1)')
save(fig, 'raise_chips.png')
NUM['raised_total'] = int(sum(nraise.values()))
NUM['masks_hvm'] = REP['masks_hvm']

json.dump(NUM, open(OUT + 'calib_numbers.json', 'w'), indent=1, default=float)
print(json.dumps(NUM, indent=1, default=float))
