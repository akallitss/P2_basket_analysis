#!/usr/bin/env python3
"""fe55_primaries_efficiency.py -- what more primaries, or more gain, would do to the efficiency at the VMM threshold.

Follows fe55_muon_primaries.py (same inputs and calibration: det1, Fe55 = 225 primary electrons, pad by pad).

Two scans of the charge model (p2_charge_mc, det1 geometry, stand track angles), both anchored on det1 measurements:
  primaries   number of primary clusters per mm x 0.5 ... 3 (the gas, or any source of more ionisation), at the
              measured det1 VMM thresholds in electrons and at the DREAM threshold (fixed in electrons, 0.42 e);
              plotted against the median largest-pad signal in electrons, so the electron-scale uncertainty
              (measured 17 e vs model 18.8 e) moves "today" along the curve, not the curve
  gain        the measured per-channel thresholds scaled by 1 / gain factor (more gas gain = lower threshold in
              electrons); measured points = the stand configurations (gains 3 / 4.5 / 6, thresholds R2 / R10 / R50 /
              REF), silent share against the median threshold in electrons of the same configuration
Also: drift gap 5 / 6 mm (more primaries AND a wider charge footprint over the pillars) and the new board
(0.5 mm pillars on 4.11 mm) as separate curves/markers.

"Efficiency" here = 1 - share of muons whose largest pad stays below threshold (the threshold part only; the stand adds
~1-2 points of other losses, the bench a ~2 % zero-signal floor).

Run: .venv/bin/python fe55_analysis/fe55_primaries_efficiency.py
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fe55_muon_primaries as F  # noqa: E402

OUT = F.ANA + '/det1/fe55_vmm_primaries_20261207'
S0 = F.SLOPES[1]
NC0 = 3.0
N = 60000


def measured():
    M = F.muons(lambda s: None)
    fe = pd.read_csv(F.FE_MAP)
    fe = fe[fe.valid].copy()
    fe['e_adc'] = (fe.pad_peak_adc - F.PED_FE) * F.lin(fe.pad_peak_adc) * np.exp(10 * S0) / F.N_E
    d, i = cKDTree(fe[['pad_cx', 'pad_cy']].values).query(M[['pcx', 'pcy']].values)
    M['e_adc'] = np.where(d < 1.0, fe.e_adc.values[i], np.nan)
    M = M[M.e_adc.notna() & M.cls.isin([3, 6])].copy()          # silent or found (far / late excluded)
    M['n_e'] = M.q3 / M.e_adc
    x = pd.read_csv(F.AUD + 'calib/x_channels.csv')
    x = x[x.chamber == 'P2_OUT'].merge(pd.read_csv(F.AUD + 'pedestal/pedestal_direct.csv').rename(columns={'ped': 'pm'}),
                                       on=['gain', 'vmm', 'ch'], how='left')
    x['thr3'] = (x.e_mode - x.pm) * 3 / x.gain
    ch2 = M.groupby(['pv', 'pc']).e_adc.first().reset_index().rename(columns={'pv': 'vmm', 'pc': 'ch'})
    x = x.merge(ch2, on=['vmm', 'ch'])
    x['thr_e'] = x.thr3 / x.e_adc
    M['lab'] = [f'g{g:.1f} ' + ('REF' if fam == 'REF' else f'R{int(R)}') for g, fam, R in zip(M.gain, M.fam, M.R)]
    pts = []
    for lab, d in M.groupby('lab'):
        th = x[(x.lab == lab) & (x.thr_e > 0)].thr_e
        if len(th) < 50 or len(d) < 1000:
            continue
        k = (d.cls == 3).sum()
        n = len(d)
        p = k / n
        pts.append(dict(lab=lab, thr_e=th.median(), thr_lo=th.quantile(.25), thr_hi=th.quantile(.75), eff=100 * (1 - p),
                        err=100 * np.sqrt(p * (1 - p) / n), n=n))
    found = M[M.cls == 6].n_e
    ok = x.thr_e > 0             # one det1 channel has a negative edge - pedestal (bad calibration entry)
    return pd.DataFrame(pts), x[(x.lab == 'g4.5 REF') & ok].thr_e.values, found.median()


def main():
    import p2_charge_mc as mc
    pts, thr_ref, med_meas = measured()
    rng = np.random.default_rng(7)
    M = F.muons(lambda s: None)
    ang = M[['tx', 'ty']].dropna().sample(N, replace=True, random_state=2).values
    thr_s = rng.choice(thr_ref, N)                     # det1 REF thresholds, one channel per track
    dream_e = F.DREAM_X * med_meas

    def amp(nc=NC0, gap=4.0, pitch=3.0, diam=0.8):
        tr = dict(gap=np.full(N, gap), tx=ang[:, 0], ty=ang[:, 1], lnG=np.zeros(N))
        geo = {'pitch': pitch, 'diam': diam} if pitch else {}
        return mc.simulate(tr, dict(r_off=0.25, s_p=0.7, theta=0.5, s_smear=0.15), geo, rng, nc=nc)['amp']

    lines = ['fe55_primaries_efficiency -- det1, threshold part of the efficiency vs primaries and vs gain',
             f'anchors: measured median recorded muon {med_meas:.1f} e (largest pad); det1 REF thresholds median '
             f'{np.median(thr_ref):.2f} e; DREAM threshold {dream_e:.2f} e; model p2_charge_mc, det1 pillars 0.8 mm / 3.0 mm, '
             f'4 mm gap unless stated, stand angles', '']
    boards = {'det1 board (0.8 mm on 3.0 mm)': dict(pitch=3.0, diam=0.8),
              'new board (0.5 mm on 4.11 mm)': dict(pitch=4.11, diam=0.55)}
    mults = np.array([0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0])
    gains = np.array([0.5, 0.67, 0.8, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0])
    prim, gscan = [], []
    scale = None    # measured / model electron scale, fixed on the det1 board at x1 (puts the model on today's data)
    for bname, geo in boards.items():
        for m in mults:
            a = amp(nc=NC0 * m, **geo)
            med = np.median(a)
            prim.append(dict(board=bname, mult=m, median_e=med, eff_vmm=100 * np.mean(a >= thr_s),
                             eff_dream=100 * np.mean(a >= dream_e)))
            if scale is None and m == 1.0:
                scale = med_meas / med
            if m in (1.0, 1.5, 2.0):
                for g in gains:
                    gscan.append(dict(board=bname, mult=m, gain=g, thr_e=np.median(thr_ref) / g,
                                      eff=100 * np.mean(a * scale >= thr_s / g)))
    gaps = []
    for gp in (4.0, 5.0, 6.0):
        a = amp(gap=gp)
        gaps.append(dict(gap=gp, median_e=np.median(a), eff_vmm=100 * np.mean(a >= thr_s),
                         eff_dream=100 * np.mean(a >= dream_e)))
    prim, gscan, gaps = pd.DataFrame(prim), pd.DataFrame(gscan), pd.DataFrame(gaps)
    # place "today": model curve at the measured median (interpolate), and the model's own baseline
    b0 = prim[prim.board.str.startswith('det1')]
    today_meas = np.interp(med_meas, b0.median_e, b0.eff_vmm)
    lines.append('Efficiency (threshold part) vs primaries, det1 board, VMM REF thresholds | DREAM:')
    for r in b0.itertuples():
        lines.append(f'  clusters x{r.mult:<4g} median {r.median_e:5.1f} e   VMM {r.eff_vmm:5.1f} %   DREAM {r.eff_dream:5.1f} %')
    lines.append('  new board:')
    for r in prim[prim.board.str.startswith('new')].itertuples():
        lines.append(f'  clusters x{r.mult:<4g} median {r.median_e:5.1f} e   VMM {r.eff_vmm:5.1f} %   DREAM {r.eff_dream:5.1f} %')
    lines.append('  drift gap (det1 board, clusters x1):')
    for r in gaps.itertuples():
        lines.append(f'  gap {r.gap:.0f} mm   median {r.median_e:5.1f} e   VMM {r.eff_vmm:5.1f} %   DREAM {r.eff_dream:5.1f} %')
    lines.append(f'  today read at the MEASURED median ({med_meas:.1f} e): VMM {today_meas:.1f} % (model median '
                 f'{b0[b0.mult == 1].median_e.iloc[0]:.1f} e gives {b0[b0.mult == 1].eff_vmm.iloc[0]:.1f} %)')
    lines.append('')
    lines.append(f'Efficiency vs gas gain (threshold in electrons = REF / gain factor); model amplitudes x {scale:.2f} '
                 '(measured / model median) so that x1 sits on today\'s data:')
    for (m, bd), d in gscan.groupby(['mult', 'board']):
        lines.append(f'  {bd[:9]} clusters x{m:g}: ' + '  '.join(f'g x{r.gain:g} {r.eff:.1f}' for r in d.itertuples()))
    lines.append('')
    lines.append('Measured on the stand (det1 @ P2_OUT, Fe55-matched pads, silent / (silent + found)):')
    for r in pts.sort_values('thr_e').itertuples():
        lines.append(f'  {r.lab:9s} threshold {r.thr_e:4.2f} e (IQR {r.thr_lo:.2f}-{r.thr_hi:.2f})   efficiency {r.eff:5.1f} +- {r.err:.1f} %  (n {r.n})')
    open(os.path.join(OUT, 'summary_efficiency.txt'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    prim.to_csv(os.path.join(OUT, 'eff_vs_primaries.csv'), index=False)
    gscan.to_csv(os.path.join(OUT, 'eff_vs_gain.csv'), index=False)
    pts.to_csv(os.path.join(OUT, 'stand_points.csv'), index=False)
    figure(prim, gscan, gaps, pts, med_meas, today_meas, np.median(thr_ref), dream_e, scale)


def figure(prim, gscan, gaps, pts, med_meas, today_meas, thr_med, dream_e, scale):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    BLUE, ORANGE, AQUA, INK, MUTED, GRID = '#257de0', '#f47230', '#00b894', '#222222', '#6b6b6b', '#dcdcdc'
    plt.rcParams.update({'font.size': 11.5, 'axes.edgecolor': '#9a9a9a', 'axes.labelcolor': INK, 'xtick.color': INK,
                         'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(1, 2, figsize=(16, 6.6), layout='constrained')
    # ---- A: primaries
    a = ax[0]
    for bd, ls in (('det1 board (0.8 mm on 3.0 mm)', '-'), ('new board (0.5 mm on 4.11 mm)', '--')):
        d = prim[prim.board == bd]
        a.plot(d.median_e, d.eff_vmm, color=BLUE, lw=2.2, ls=ls, label=f'VMM threshold, {bd}')
        a.plot(d.median_e, d.eff_dream, color=ORANGE, lw=2.2, ls=ls, label=f'DREAM threshold, {bd}')
    a.axvspan(11, 18.8, color=BLUE, alpha=0.08, lw=0)
    a.plot([med_meas], [today_meas], 'o', ms=10, color=BLUE, mec='white', mew=2, zorder=5)
    a.annotate(f'det1 today\n{med_meas:.0f} e, {today_meas:.1f} %', (med_meas, today_meas), xytext=(med_meas + 2, today_meas - 5.5),
               fontsize=10.5, color=INK, arrowprops=dict(arrowstyle='-', color=MUTED, lw=0.8))
    for r in gaps[gaps.gap > 4].itertuples():
        a.plot([r.median_e], [r.eff_vmm], 'D', ms=8, color=AQUA, mec='white', mew=1.5, zorder=5)
        dy = -0.95 if r.gap == 5 else 0.4
        a.text(r.median_e, r.eff_vmm + dy, f'drift gap {r.gap:.0f} mm', fontsize=10, color=INK, ha='center')
    d0 = prim[prim.board.str.startswith('det1')]
    for m, lab in ((1.1, '+10 % (gas)'), (1.5, '+50 %'), (2.0, 'x2')):
        xm = np.interp(m, d0.mult, d0.median_e)
        ym = np.interp(m, d0.mult, d0.eff_vmm)
        a.plot([xm], [ym], '|', ms=14, mew=2, color=INK)
        a.text(xm * 1.03, ym - 1.3, lab, fontsize=9.5, ha='left', color=INK)
    a.set_xscale('log')
    a.set_xticks([8, 10, 15, 20, 30, 40, 60, 80])
    a.set_xticklabels(['8', '10', '15', '20', '30', '40', '60', '80'])
    a.set_xlim(8, 85)
    a.set_ylim(80, 100.5)
    a.set_xlabel('primary electrons per muon on its pad (median, after pillar losses)')
    a.set_ylabel('efficiency, threshold part [%]')
    a.set_title('A. More primaries, same gain and thresholds', loc='left', fontsize=12.5, fontweight='bold')
    a.grid(color=GRID, lw=0.6)
    a.legend(frameon=False, loc='lower right', fontsize=9.5)
    a.text(0.01, 0.985, 'shaded: range of the measured muon signal (Fe55 calibration)', transform=a.transAxes,
           fontsize=9, color=MUTED, va='top')
    # ---- B: gain / threshold in electrons
    b = ax[1]
    for (m, ls) in ((1.0, '-'), (1.5, '-.'), (2.0, ':')):
        d = gscan[(gscan.mult == m) & gscan.board.str.startswith('det1')].sort_values('thr_e')
        b.plot(d.thr_e, d.eff, color=BLUE, lw=2.2, ls=ls, label=f'model, primaries x{m:g}' + (' (today)' if m == 1 else ''))
    d = gscan[(gscan.mult == 1.0) & gscan.board.str.startswith('new')].sort_values('thr_e')
    b.plot(d.thr_e, d.eff, color=BLUE, lw=1.6, ls='--', alpha=0.7, label='model, new board, primaries x1')
    b.errorbar(pts.thr_e, pts.eff, xerr=[pts.thr_e - pts.thr_lo, pts.thr_hi - pts.thr_e], yerr=pts.err, fmt='o', ms=7,
               color=INK, mfc='white', mew=1.8, elinewidth=1, capsize=0, label='measured, det1 on the VMM stand\n(gains 3 / 4.5 / 6, four threshold sets)')
    b.axvline(thr_med, color=BLUE, lw=1, ls=(0, (2, 3)))
    b.text(thr_med * 0.97, 99.2, 'VMM today (REF)', fontsize=9.5, color=INK, ha='left', va='top')
    b.axvline(dream_e, color=ORANGE, lw=1, ls=(0, (2, 3)))
    b.text(dream_e * 0.96, 83.5, 'DREAM\nthreshold', fontsize=9.5, color=INK, ha='left', va='top')
    for g in (1.5, 2.0):
        b.annotate('', xy=(thr_med / g, 80.9 + 0.9 * (g == 2)), xytext=(thr_med, 80.9 + 0.9 * (g == 2)),
                   arrowprops=dict(arrowstyle='->', color=MUTED, lw=1))
        b.text(thr_med / g * 0.97, 80.9 + 0.9 * (g == 2), f'gain x{g:g}', fontsize=9, ha='left', va='center', color=MUTED)
    b.set_xscale('log')
    b.set_xticks([0.3, 0.5, 1, 2, 3, 5, 8])
    b.set_xticklabels(['0.3', '0.5', '1', '2', '3', '5', '8'])
    b.set_xlim(0.28, 9)
    b.set_ylim(80, 100.5)
    b.invert_xaxis()
    b.set_xlabel('threshold in primary electrons (= set threshold / gas gain)  ->  more gain')
    b.set_ylabel('efficiency, threshold part [%]')
    b.set_title('B. More gain = lower threshold in electrons', loc='left', fontsize=12.5, fontweight='bold')
    b.grid(color=GRID, lw=0.6)
    b.legend(frameon=False, loc='center right', fontsize=9.5, bbox_to_anchor=(1.0, 0.38))
    b.text(0.01, 0.015, f'model amplitudes x {scale:.2f} (measured / model median)', transform=b.transAxes, fontsize=9,
           color=MUTED)
    fig.suptitle('det1, Fe55-calibrated (5.9 keV = 225 primary electrons): a muon leaves ~17 e on its pad, the VMM needs '
                 f'~{thr_med:.1f} e, DREAM ~{dream_e:.1f} e', fontsize=12.5, color=INK, x=0.01, ha='left')
    fig.savefig(os.path.join(OUT, 'fe55_primaries_efficiency.png'), dpi=130)


if __name__ == '__main__':
    main()
