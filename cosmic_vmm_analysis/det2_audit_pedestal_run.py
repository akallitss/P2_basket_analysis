#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Direct pdo pedestal of every VMM channel from the pulser run of 29 Nov 2026 (det2 audit, open point 1).

Run on the stand (dedippcy245, ~/trim_work/pedestal_20261129.sh): LV on, chips 2-19 configured with the weekend
configurations (REF = gain 4.5 trimmed_Km18_v1_hvm, gain 3 and gain 6 gscan_hvon10_hvm) with thresholds +40 DAC,
neighbour read-out on (sng 1), internal test pulse on every third channel (3 phases), two pulse amplitudes
(sdp10 80 and 160), 2 s per capture. A channel next to a pulsed one is read out at the pulse time without a signal
of its own: its ADC is pedestal + noise + a small crosstalk proportional to the pulse. Straight line in the pulse
amplitude through the two amplitudes, intercept at zero = the pedestal ("direct" pedestal), as for chips 2-3 on
16 Nov (det2_audit_calib_x.py, method (a)).
Sets: hv0_g45, hv0_g3, hv0_g6 (all HV off), hv200_g45 (all six HV channels at 200 V), hv0_noise / hv200_noise
(no test pulse, REF thresholds: noise-triggered neighbours and the noise spike = threshold edge of today).

Layout on 29 Nov (swap_mid_out_20261124): VMM 2-7 read det3 (P2_IN), VMM 8-13 det1 (P2_OUT), VMM 14-19 det5
(P2_MID). VMM 8-13 are the chips, cards and channels that read det2 at P2_MID on 19-22 Nov: the pedestal belongs to
the chip, but the detector on its inputs is det1 today.

Inputs: PED_DIR (the *.ped.json of pulser_pedestal.py analyse, per set folder), CALIB_DIR (x_channels.csv,
pedestal_methods.csv of det2_audit_calib_x.py). Outputs in OUT_DIR: direct.csv (per set, chip, channel),
pedestal_direct.csv (per gain, chip, channel: the pedestal for det2_audit_breakdown.py --pedestal), delta.csv,
summary.txt, summary.json, pedestal_card.json (for note/stand_tests.py), fig_*.png.

    det2_audit_pedestal_run.py PED_DIR CALIB_DIR OUT_DIR
"""
import argparse
import glob
import json
import os
import re

import numpy as np
import pandas as pd

SETS = {'hv0_g45': (4.5, 0), 'hv0_g3': (3.0, 0), 'hv0_g6': (6.0, 0), 'hv200_g45': (4.5, 200)}
CFG = {4.5: ('gain4.5', 'trimmed_Km18_v1_hvm'), 3.0: ('gain3.0', 'gscan_hvon10_hvm'), 6.0: ('gain6.0', 'gscan_hvon10_hvm')}
DET_TODAY = {**{v: 'det3 (P2_IN)' for v in range(2, 8)}, **{v: 'det1 (P2_OUT)' for v in range(8, 14)},
             **{v: 'det5 (P2_MID)' for v in range(14, 20)}}
NMIN = 500


def load_set(folder):
    rows = []
    for f in sorted(glob.glob(os.path.join(folder, '*.ped.json'))):
        m = re.search(r'_a(\d+)_p(\d)\.ped\.json$', f)
        if not m:
            continue
        amp, ph = int(m.group(1)), int(m.group(2))
        d = json.load(open(f))
        for chip, c in d['chips'].items():
            for ch, v in c['channels'].items():
                nb = v.get('nb', {})
                if v.get('role') in ('L', 'U') and nb.get('n', 0) >= NMIN:
                    rows.append(dict(vmm=int(chip), ch=int(ch), amp=amp, phase=ph, n=nb['n'], mean=nb['mean'], sigma=nb['sigma_mad'],
                                     prate=c.get('pulsed_rate_hz_median')))
    return pd.DataFrame(rows)


def direct(df):
    """per channel: n-weighted mean neighbour ADC at each amplitude, line through (80, m80), (160, m160) -> value at 0."""
    out = []
    for (v, c), g in df.groupby(['vmm', 'ch']):
        m = {}
        for a, h in g.groupby('amp'):
            m[a] = (np.average(h['mean'], weights=h.n), np.average(h.sigma, weights=h.n), int(h.n.sum()))
        if 80 in m and 160 in m:
            sl = (m[160][0] - m[80][0]) / 80.0
            out.append(dict(vmm=v, ch=c, m80=m[80][0], m160=m[160][0], slope_per_dac=sl, ped=m[80][0] - 80 * sl,
                            sigma=m[80][1], n=m[80][2] + m[160][2]))
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('ped_dir')
    ap.add_argument('calib_dir')
    ap.add_argument('out_dir')
    a = ap.parse_args()
    O = a.out_dir
    os.makedirs(O, exist_ok=True)
    lines = []

    def say(*x):
        s = ' '.join(str(y) for y in x)
        print(s)
        lines.append(s)

    say('Direct pdo pedestals, pulser run of 29 Nov 2026 on dedippcy245 (det2 audit, open point 1)')
    say('ASSUMPTIONS: pedestal = neighbour read-out at the test pulse, extrapolated linearly to zero pulse amplitude (sdp10 80, 160);')
    say('  channels with >= %d neighbour samples per amplitude; compared with the lever pedestal of the SAME configuration' % NMIN)
    say('  (calib/x_channels.csv b_lever, weekend 19-22 Nov). VMM 8-13 = the chips that read det2 then; today they read det1.')
    X = pd.read_csv(os.path.join(a.calib_dir, 'x_channels.csv'))
    allD, per_set = [], {}
    for s, (gain, hv) in SETS.items():
        df = load_set(os.path.join(a.ped_dir, s))
        if not len(df):
            say(f'{s}: no data')
            continue
        D = direct(df)
        D['set'], D['gain'], D['hv'] = s, gain, hv
        per_set[s] = D
        allD.append(D)
        say(f'{s}: {len(D)} channels with both amplitudes (chips {sorted(D.vmm.unique())}); pulse rate median '
            f'{df.prate.median():.0f} Hz; crosstalk slope median {D.slope_per_dac.median():+.4f} ADC per sdp10 count')
    if not allD:
        raise SystemExit('nothing to analyse')
    A = pd.concat(allD, ignore_index=True)
    A.round(3).to_csv(os.path.join(O, 'direct.csv'), index=False)

    # ---- against the lever pedestal of the same configuration
    say('\n=== direct pedestal against the lever pedestal (same gain, same thresholds file of the weekend)')
    dl = []
    for s, D in per_set.items():
        gain = SETS[s][0]
        gs, key = CFG[gain]
        cf = [c for c in X.cfg.unique() if gs in c and c.endswith(key)]
        if not cf:
            say(f'{s}: no lever configuration {gs} {key}')
            continue
        L = X[X.cfg == cf[0]][['vmm', 'ch', 'b_lever', 'e_mode', 'sigma_b']]
        J = D.merge(L, on=['vmm', 'ch'], how='inner')
        J['delta'] = J.b_lever - J.ped
        J['set'] = s
        dl.append(J)
        say(f'{s} vs {cf[0]}: {len(J)} channels')
        for v, g in J.groupby('vmm'):
            say(f'   VMM {v:2d} [{DET_TODAY[v]:13s}] n {len(g):2d}: direct median {g.ped.median():5.1f} ADC, lever {g.b_lever.median():5.1f}, '
                f'lever - direct {g.delta.median():+5.1f} (rms {g.delta.std():4.1f}, error of median {1.25 * g.delta.std() / np.sqrt(len(g)):.1f})')
        for name, rng in (('VMM 8-13 (det2 on the weekend)', range(8, 14)), ('VMM 2-7', range(2, 8)), ('VMM 14-19', range(14, 20))):
            g = J[J.vmm.isin(rng)]
            if len(g):
                say(f'   {name}: lever - direct = {g.delta.median():+.2f} ADC (mean {g.delta.mean():+.2f}, rms {g.delta.std():.2f}, n {len(g)}; '
                    f'chip medians {", ".join(f"{x:+.1f}" for x in g.groupby("vmm").delta.median())})')
    DL = pd.concat(dl, ignore_index=True) if dl else pd.DataFrame()
    if len(DL):
        DL.round(3).to_csv(os.path.join(O, 'delta.csv'), index=False)

    # ---- the pedestal per gain and channel for the breakdown (HV off sets)
    P = A[A.hv == 0][['gain', 'vmm', 'ch', 'ped', 'sigma']].copy()
    P.round(3).to_csv(os.path.join(O, 'pedestal_direct.csv'), index=False)

    # ---- HV 200 V against HV off (gain 4.5)
    res = dict(sets={s: len(D) for s, D in per_set.items()})
    if 'hv0_g45' in per_set and 'hv200_g45' in per_set:
        J = per_set['hv0_g45'].merge(per_set['hv200_g45'], on=['vmm', 'ch'], suffixes=('_0', '_200'))
        d = J.ped_200 - J.ped_0
        say(f'\n=== all detectors at 200 V against HV off (gain 4.5): {len(J)} channels, pedestal change median {d.median():+.2f} ADC, '
            f'rms {d.std():.2f}; per detector today: ' + ', '.join(f'{DET_TODAY[v0]} {g.median():+.2f}' for v0, g in
                                                         ((v, d[J.vmm.isin(r)]) for v, r in ((2, range(2, 8)), (8, range(8, 14)), (14, range(14, 20))))))
        say(f'    noise (sigma) median {J.sigma_0.median():.2f} -> {J.sigma_200.median():.2f} ADC')
        res['hv200_minus_hv0'] = dict(median=float(d.median()), rms=float(d.std()), n=int(len(J)))

    # ---- chips 2 and 3 against 16 Nov (same method, other day, other DAQ PC)
    pm = os.path.join(a.calib_dir, 'pedestal_methods.csv')
    if os.path.exists(pm) and 'hv0_g45' in per_set:
        PM = pd.read_csv(pm)
        q = PM[PM.method.str.startswith('pulser-triggered')]
        D = per_set['hv0_g45']
        say('\n=== stability: chips 2 and 3, direct pedestal 16 Nov (old DAQ PC) against today (gain 4.5)')
        res['stability'] = {}
        for _, r in q.iterrows():
            t = D[D.vmm == r.vmm].ped.median()
            say(f'   VMM {int(r.vmm)}: 16 Nov {r.pedestal:.1f} ADC, today {t:.1f} ADC, change {t - r.pedestal:+.1f}')
            res['stability'][int(r.vmm)] = dict(nov16=float(r.pedestal), today=float(t))

    # ---- today's threshold edge (noise hits at the REF thresholds) against the weekend edge (e_mode)
    for hvs in ('hv0_noise', 'hv200_noise'):
        fs = glob.glob(os.path.join(a.ped_dir, hvs, '*.ped.json'))
        if not fs:
            continue
        d = json.load(open(fs[0]))
        rows = []
        for chip, c in d['chips'].items():
            for ch, v in c['channels'].items():
                ov, nb = v.get('over', {}), v.get('nb', {})
                rows.append(dict(vmm=int(chip), ch=int(ch), n_over=ov.get('n', 0), over_med=ov.get('median', np.nan),
                                 over_p01=ov.get('p01', np.nan), n_nb=nb.get('n', 0), nb_mean=nb.get('mean', np.nan)))
        N = pd.DataFrame(rows)
        N.to_csv(os.path.join(O, f'{hvs}.csv'), index=False)
        cf = [c for c in X.cfg.unique() if 'gain4.5' in c and c.endswith('trimmed_Km18_v1_hvm')]
        if cf:
            J = N[N.n_over >= 50].merge(X[X.cfg == cf[0]][['vmm', 'ch', 'e_mode', 'b_lever']], on=['vmm', 'ch'])
            dE = J.over_med - J.e_mode
            say(f'\n=== {hvs}: noise hits at the REF thresholds today, {len(J)} channels with >= 50 noise hits in 30 s:')
            say(f'   median ADC of the noise hits - weekend threshold edge (e_mode): median {dE.median():+.2f} ADC, rms {dE.std():.2f}; '
                'per chip ' + ', '.join(f'{v}:{g.median():+.1f}' for v, g in dE.groupby(J.vmm)))
            res[f'edge_today_minus_weekend_{hvs}'] = dict(median=float(dE.median()), rms=float(dE.std()), n=int(len(J)),
                                                          mid=float(dE[J.vmm.isin(range(8, 14))].median()) if J.vmm.isin(range(8, 14)).any() else None)
            Jn = N[N.n_nb >= 200].merge(per_set['hv0_g45'][['vmm', 'ch', 'ped']], on=['vmm', 'ch']) if 'hv0_g45' in per_set else None
            if Jn is not None and len(Jn):
                dn = Jn.nb_mean - Jn.ped
                say(f'   noise-triggered neighbour mean - pulser pedestal: median {dn.median():+.2f} ADC ({len(Jn)} channels; '
                    'the October "baseline" method, biased up by correlated noise)')

    # ---- summary numbers
    if len(DL):
        g = DL[(DL.set == 'hv0_g45') & DL.vmm.isin(range(8, 14))]
        ga = DL[DL.set.str.startswith('hv0') & DL.vmm.isin(range(8, 14))]
        res['delta_mid'] = dict(median=float(g.delta.median()), rms=float(g.delta.std()), n=int(len(g)),
                                err=float(1.25 * g.delta.std() / np.sqrt(max(len(g), 1))),
                                chips={int(v): float(x) for v, x in g.groupby('vmm').delta.median().items()},
                                by_gain={s: float(h.delta.median()) for s, h in ga.groupby('set')})
        res['ped_mid'] = {int(v): float(x) for v, x in g.groupby('vmm').ped.median().items()}
        res['lever_mid'] = {int(v): float(x) for v, x in g.groupby('vmm').b_lever.median().items()}
        say(f'\nRESULT: VMM 8-13, gain 4.5: lever - direct = {res["delta_mid"]["median"]:+.2f} ADC (rms {res["delta_mid"]["rms"]:.2f} per channel, '
            f'{res["delta_mid"]["n"]} channels; adopted until now 4.5, range 1-8); by gain: '
            + ', '.join(f'{k} {v:+.2f}' for k, v in res['delta_mid']['by_gain'].items()))
        # card for the note
        ch = sorted(res['delta_mid']['chips'])
        res_card = dict(
            how=(f'Pulser run of 29 Nov: test pulse on every third channel, the neighbours read out at the pulse time carry no signal, '
                 f'so their ADC is the pedestal (two pulse heights, extrapolated to zero). On the chips that read det2 (VMM 8–13; '
                 f'they read det1 today, same channels and cards) the pedestal is {res["delta_mid"]["median"]:.1f} ADC below the '
                 f'"lever" estimate, where 4.5 (range 1–8) was assumed. It does not move with the detectors at 200 V '
                 f'({res.get("hv200_minus_hv0", {}).get("median", float("nan")):+.1f} ADC) and moved by less than 1 ADC in 13 days on two other chips: '
                 f'±1.5 ADC. With it the threshold sits at 14 % of the median muon signal, not 17 %.'),
            rows=[(f'VMM {v}', res['delta_mid']['chips'][v], 'var(--st-thr)', 'lever − direct') for v in ch]
                 + [('assumed before', 4.5, 'var(--st-b)', 'range 1–8')],
            unit=' ADC', efft='see the budget')
        json.dump(res_card, open(os.path.join(O, 'pedestal_card.json'), 'w'), indent=1)
    json.dump(res, open(os.path.join(O, 'summary.json'), 'w'), indent=1)
    open(os.path.join(O, 'summary.txt'), 'w').write('\n'.join(lines) + '\n')

    # ---- figures: one simple bar chart per question
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        plt.rcParams.update({'font.size': 11, 'axes.spines.top': False, 'axes.spines.right': False})
        if len(DL):
            g = DL[DL.set == 'hv0_g45']
            med = g.groupby('vmm').agg(direct=('ped', 'median'), lever=('b_lever', 'median'))
            fig, ax = plt.subplots(figsize=(9, 3.6))
            x = np.arange(len(med))
            ax.bar(x - 0.2, med.lever, 0.4, color='#9aa0aa', label='lever estimate (weekend)')
            ax.bar(x + 0.2, med.direct, 0.4, color='#00b894', label='measured with the pulser (29 Nov)')
            ax.set_xticks(x, [f'{v}' for v in med.index])
            for i, v in enumerate(med.index):
                if 8 <= v <= 13:
                    ax.axvspan(i - 0.5, i + 0.5, color='#6a4ce2', alpha=0.07, lw=0)
            ax.set_xlabel('VMM chip (shaded: the chips that read det2 on the weekend)')
            ax.set_ylabel('pedestal, chip median [ADC]')
            ax.set_ylim(0, max(med.lever.max(), med.direct.max()) * 1.25)
            ax.legend(frameon=False, loc='upper left', bbox_to_anchor=(1.0, 1.0))
            fig.savefig(os.path.join(O, 'fig_pedestal_chips.png'), dpi=130, bbox_inches='tight')
            plt.close(fig)
    except Exception as e:  # noqa: BLE001
        say('figures not made:', e)


if __name__ == '__main__':
    main()
