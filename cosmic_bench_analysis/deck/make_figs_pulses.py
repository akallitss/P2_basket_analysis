#!/usr/bin/env python3
"""Real pulse shapes for the five-chamber deck: drift-gap and gain (amplification-gap) effects.

Pulses: stage-43 tables (p2_deform.load), leading hit pad of each event, near a track (d_trk < 4 mm), not
saturated, 200-3000 ADC. Pads are classed with 49_deform_decomposition/pads.csv (sliding 18 mm):
  gap figure:  gap / chamber median, with |ln G| < 0.2 (same gain);
  gain figure: lowest / highest 20 % of ln G of the chamber's pulses, with |gap / median - 1| < 0.03 (same drift gap).
Time axis = ns after the trigger (sample x 60 + ftst x 10). Mean shapes = each pulse divided by its amplitude,
interpolated on a 10 ns grid and averaged. Out: pulses_gap.png, pulses_gain.png, pulses_signatures.png, pulses_avg_gap.png, pulses_avg_gain.png, pulses_numbers.txt
Usage: python make_figs_pulses.py FIGDIR
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import p2_qa_config as qa  # noqa: E402
import p2_deform as pdf  # noqa: E402

OUT = sys.argv[1].rstrip('/') if len(sys.argv) > 1 else '.'
KEYS = {'det1': 'det1_long5', 'det2': 'det2_long_repos', 'det4': 'det4_long3', 'det5': 'det5_long1'}
plt.rcParams.update({'font.size': 14, 'font.family': 'DejaVu Sans', 'axes.spines.top': False,
                     'axes.spines.right': False})
GRID = '#e6e6e6'
TG = np.arange(0, 1921, 2.0)
RNG = np.random.default_rng(8)
NUM = []
CL = {}   # (chamber, class label) -> (mean normalised pulse, class table)


def leading(k):
    R, WF, cfg = pdf.load(k, with_features=True)
    m = (R.good & R.is_hit & R.near_track & (R.d_trk < 4) & ~R.saturated & R.amp.between(200, 3000)).to_numpy()
    R = R[m].copy(); R['row'] = np.flatnonzero(m)
    R = R.sort_values('amp', ascending=False).drop_duplicates('eventId')
    P = pd.read_csv(cfg.out_dir('49_deform_decomposition') + '/pads.csv')[['channel_id', 'gap', 'lnG']]
    P['grel'] = P.gap / P.gap.median()
    return R.merge(P, on='channel_id', how='inner'), WF


def shape(WF, rows, ftst):
    rows = np.asarray(rows)[:5000]; ftst = np.asarray(ftst)[:5000]
    acc = np.zeros_like(TG)
    for r, f in zip(rows, ftst):
        w = WF[r].astype(float)
        t = np.arange(len(w)) * 60.0 + f * 10.0
        acc += np.interp(TG, t, w / w.max())
    return acc / len(rows)


def width(y):
    i = int(np.argmax(y))
    lo = np.interp(0.5, y[:i + 1], TG[:i + 1]); hi = np.interp(0.5, y[i:][::-1], TG[i:][::-1])
    return hi - lo, TG[i]


def panel_pair(axr, axm, R, WF, classes, title):
    """classes: list of (label, mask, colour). Left: 4 real pulses per class near the class median amplitude."""
    for lab, msk, col in classes:
        g = R[msk]
        if len(g) < 50:
            continue
        med = g.amp.median()
        near = g.iloc[np.argsort(np.abs(g.amp.to_numpy() - med))[:60]]
        for j, (_, r) in enumerate(near.sample(4, random_state=3).iterrows()):
            w = WF[int(r.row)]
            axr.plot(np.arange(len(w)) * 60 + r.ftst * 10, w, '-', color=col, lw=1.3, alpha=0.85,
                     label=f'{lab}' if j == 0 else None)
        y = shape(WF, g.row.to_numpy(), g.ftst.to_numpy())
        CL[(title.split(',')[0], lab.split(' ')[0] + ('_gap' if title.endswith('same gain') else ''))] = (y, g)
        fw, tp = width(y)
        axm.plot(TG, y, '-', color=col, lw=2.4, label=f'peak {tp:.0f} ns, FWHM {fw:.0f} ns')
        NUM.append(f'{title} | {lab}: {len(g)} pulses, median amp {med:.0f} ADC, mean-shape peak {tp:.0f} ns, '
                   f'median fwhm {g.fwhm.median():.0f} ns, '
                   f'FWHM {fw:.0f} ns, median rise {g.rise.median():.0f} ns, median t_l20 {g.t_l20.median():.0f} ns')
    axr.set(xlim=(0, 1500), xlabel='time after trigger [ns]', ylabel='ADC', title=f'{title}: single pulses')
    axm.set(xlim=(0, 1500), ylim=(-0.12, 1.08), xlabel='time after trigger [ns]', ylabel='pulse / its amplitude',
            title=f'{title}: mean shape')
    for a in (axr, axm):
        a.grid(color=GRID); a.legend(frameon=False, fontsize=11, loc='upper right')


D = {d: leading(k) for d, k in KEYS.items()}

# ---------------------------------------------------------------- drift gap at the same gain
fig, ax = plt.subplots(3, 2, figsize=(15.5, 14.0))
for i, (d, cuts) in enumerate((('det2', ((0, 0.9, 'thin (centre)', '#257de0'), (0.96, 1.04, 'nominal', '#5c5c5c'),
                                         (1.35, 9, 'thick (ridge)', '#e50019'))),
                               ('det4', ((0, 0.92, 'thinner (zone)', '#257de0'), (0.98, 1.02, 'median', '#5c5c5c'),
                                         (1.07, 9, 'thicker', '#e50019'))),
                               ('det5', ((0, 0.95, 'thinner (corner)', '#257de0'), (0.98, 1.02, 'median', '#5c5c5c'),
                                         (1.05, 9, 'thicker', '#e50019'))))):
    R, WF = D[d]
    same_g = R.lnG.abs() < 0.2
    cl = [(f'{lab} gap x{R.grel[same_g & R.grel.between(lo, hi)].median():.2f}',
           same_g & R.grel.between(lo, hi), col) for lo, hi, lab, col in cuts]
    panel_pair(ax[i, 0], ax[i, 1], R, WF, cl, f'{d}, same gain')
fig.tight_layout(); fig.savefig(f'{OUT}/pulses_gap.png', dpi=150); plt.close(fig)

# ---------------------------------------------------------------- gain at the same drift gap
fig, ax = plt.subplots(2, 4, figsize=(25.5, 9.6))
for i, d in enumerate(('det1', 'det2', 'det4', 'det5')):
    R, WF = D[d]
    same_d = (R.grel - 1).abs() < 0.03
    q1, q2 = R.lnG[same_d].quantile([0.2, 0.8])
    lo, hi = same_d & (R.lnG <= q1), same_d & (R.lnG >= q2)
    cl = [(f'low gain (ln G {R.lnG[lo].median():+.2f})', lo, '#257de0'),
          (f'high gain (ln G {R.lnG[hi].median():+.2f})', hi, '#e50019')]
    panel_pair(ax[0, i], ax[1, i], R, WF, cl, f'{d}, same drift gap')
fig.tight_layout(); fig.savefig(f'{OUT}/pulses_gain.png', dpi=150); plt.close(fig)

# ---------------------------------------------------------------- signatures: difference of mean shapes, measured changes
PAIRS = [('det2: thicker drift gap\n(ridge x1.59 vs nominal)', ('det2', 'thick_gap'), ('det2', 'nominal_gap'), '#e50019'),
         ('det4: thicker drift gap\n(thick vs thin zone)', ('det4', 'thicker_gap'), ('det4', 'thinner_gap'), '#e8a33d'),
         ('det5: thicker drift gap\n(x1.06 vs corner x0.94)', ('det5', 'thicker_gap'), ('det5', 'thinner_gap'), '#f47230'),
         ('det1: higher gain\n(same drift gap)', ('det1', 'high'), ('det1', 'low'), '#257de0'),
         ('det2: higher gain\n(same drift gap)', ('det2', 'high'), ('det2', 'low'), '#3e4a83'),
         ('det4: higher gain\n(same drift gap)', ('det4', 'high'), ('det4', 'low'), '#b5762a'),
         ('det5: higher gain\n(same drift gap)', ('det5', 'high'), ('det5', 'low'), '#2e8b3e')]


def boot_diff(a, b, f, nb=300):
    a = a.to_numpy(float); b = b.to_numpy(float)
    v = [f(RNG.choice(a, len(a))) - f(RNG.choice(b, len(b))) for _ in range(nb)]
    return f(a) - f(b), np.std(v)


fig = plt.figure(figsize=(19.5, 9.6))
gs = fig.add_gridspec(2, 4, height_ratios=[1.15, 1])
axd = fig.add_subplot(gs[0, :2]); axe = fig.add_subplot(gs[0, 2:])
axb = [fig.add_subplot(gs[1, j]) for j in range(4)]
for name, kh, kl, col in PAIRS:
    yh, gh = CL[kh]; yl, gl = CL[kl]
    ax_ = axd if 'thicker' in name else axe
    ax_.plot(TG, 100 * (yh - yl), color=col, lw=2.4, label=name.replace('\n', ' '))
ref = CL[('det2', 'nominal_gap')][0]
for ax_, ttl, yl in ((axd, 'Thicker DRIFT gap: shape difference (thick - thin)', 24),
                     (axe, 'Higher GAIN at the same drift gap: shape difference (high - low)', 8)):
    ax2 = ax_.twinx(); ax2.fill_between(TG, 0, ref, color='#d9d9d9', alpha=0.5, lw=0); ax2.set_ylim(-1.1, 1.1)
    ax2.set_yticks([]); ax2.spines['right'].set_visible(False); ax_.set_zorder(ax2.get_zorder() + 1); ax_.patch.set_visible(False)
    ax_.axhline(0, color='#5c5c5c', lw=1)
    ax_.set(xlim=(100, 1100), ylim=(-yl, yl), xlabel='time after trigger [ns]', ylabel='difference [% of peak]', title=ttl)
    ax_.grid(color=GRID); ax_.legend(frameon=False, fontsize=11, loc='upper right')
    ax_.text(105, -0.94 * yl, 'grey: det2 mean pulse (for orientation)', fontsize=10, color='#6b6b6b')
QS = [('amp', 'amplitude ratio', lambda v: np.median(v)), ('t_l20', 'arrival (20 % of peak) [ns]', np.median),
      ('rise', 'rise (30 % to peak) [ns]', np.median), ('fwhm', 'width (FWHM) [ns]', np.median)]
for j, (q, lab, f) in enumerate(QS):
    for i, (name, kh, kl, col) in enumerate(PAIRS):
        gh, gl = CL[kh][1], CL[kl][1]
        if q == 'amp':
            m = np.median(gh.amp) / np.median(gl.amp)
            e = m * np.hypot(1.25 * gh.amp.std() / np.sqrt(len(gh)) / np.median(gh.amp),
                             1.25 * gl.amp.std() / np.sqrt(len(gl)) / np.median(gl.amp))
        else:
            m, e = boot_diff(gh[q], gl[q], f)
        axb[j].bar(i, m - (1 if q == 'amp' else 0), 0.7, bottom=1 if q == 'amp' else 0, color=col)
        axb[j].errorbar(i, m, e, color='#222222', capsize=4, lw=1.4)
        NUM.append(f'{name.replace(chr(10), " ")} | {q}: {m:+.2f} +- {e:.2f}')
    axb[j].axhline(1 if q == 'amp' else 0, color='#5c5c5c', lw=1)
    axb[j].set(xticks=range(len(PAIRS)), xticklabels=[n.split(':')[0] + '\n' + ('gap' if 'gap\n' in n else 'gain') for n, *_ in PAIRS], title=lab)
    axb[j].grid(color=GRID, axis='y'); axb[j].set_axisbelow(True)
fig.tight_layout(); fig.savefig(f'{OUT}/pulses_signatures.png', dpi=150); plt.close(fig)


# ---------------------------------------------------------------- pedagogical: two average pulses per comparison
LIGHT = {'gap': '#9bbfe9', 'gain': '#9bbfe9'}
DARK = '#1a56a6'


def avg_pair(axt, axb, klo, khi, llo, lhi, title):
    out = {}
    for k, lab, col in ((klo, llo, '#9bbfe9'), (khi, lhi, DARK)):
        y, g = CL[k]
        med = g.amp.median()
        axt.plot(TG, y * med, color=col, lw=2.4, label=f'{lab} ({len(g)} pulses)')
        i = int(np.argmax(y)); fw, _ = width(y)
        axb.plot(TG, y / y[i], color=col, lw=2.4)
        axb.axvline(TG[i], color=col, ls=':', lw=1.3)
        out[k] = (med, TG[i], fw)
    (m0, p0, w0), (m1, p1, w1) = out[klo], out[khi]
    axb.text(0.97, 0.96, f'bigger: x{m1 / m0:.2f}\npeak {"later" if p1 >= p0 else "earlier"}: {p1 - p0:+.0f} ns\n'
             f'width (FWHM): {w1 - w0:+.0f} ns', transform=axb.transAxes, ha='right', va='top', fontsize=12,
             bbox=dict(boxstyle='round', fc='white', ec='#bbbbbb'))
    axt.set(xlim=(0, 1500), ylabel='average pulse [ADC]', title=title)
    axb.set(xlim=(150, 900), ylim=(0, 1.05), xlabel='time after the trigger [ns]', ylabel='same pulses, scaled to 1')
    for a in (axt, axb):
        a.grid(color=GRID)
    axt.set_ylim(top=1.42 * max(out[klo][0], out[khi][0]))
    axt.legend(frameon=False, fontsize=11, loc='upper right')
    NUM.append(f'AVG {title}: x{m1 / m0:.2f}, peak {p1 - p0:+.0f} ns, FWHM {w1 - w0:+.0f} ns')


def lab_gap(d, k):
    return f'{k.split("_")[0]} drift gap (x{CL[(d, k)][1].grel.median():.2f} of median)'


fig, ax = plt.subplots(2, 3, figsize=(19.0, 9.0))
avg_pair(ax[0, 0], ax[1, 0], ('det2', 'thin_gap'), ('det2', 'thick_gap'), lab_gap('det2', 'thin_gap'),
         lab_gap('det2', 'thick_gap'), 'det2: pads grouped by drift gap (same gain)')
avg_pair(ax[0, 2], ax[1, 2], ('det5', 'thinner_gap'), ('det5', 'thicker_gap'), lab_gap('det5', 'thinner_gap'),
         lab_gap('det5', 'thicker_gap'), 'det5: pads grouped by drift gap (same gain)')
avg_pair(ax[0, 1], ax[1, 1], ('det4', 'thinner_gap'), ('det4', 'thicker_gap'), lab_gap('det4', 'thinner_gap'),
         lab_gap('det4', 'thicker_gap'), 'det4: pads grouped by drift gap (same gain)')
fig.tight_layout(); fig.savefig(f'{OUT}/pulses_avg_gap.png', dpi=150); plt.close(fig)

fig, ax = plt.subplots(2, 4, figsize=(25.0, 9.0))
for i, d in enumerate(('det1', 'det2', 'det4', 'det5')):
    avg_pair(ax[0, i], ax[1, i], (d, 'low'), (d, 'high'), 'lowest-gain pads (20 %)', 'highest-gain pads (20 %)',
             f'{d}: pads grouped by gain (same drift gap)')
fig.tight_layout(); fig.savefig(f'{OUT}/pulses_avg_gain.png', dpi=150); plt.close(fig)

with open(f'{OUT}/pulses_numbers.txt', 'w') as fh:
    fh.write('\n'.join(NUM) + '\n')
print('\n'.join(NUM))
