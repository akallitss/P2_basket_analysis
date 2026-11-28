#!/usr/bin/env python3
"""53_deform_thin_centre.py -- how thin is the centre of det2? All drift-time ratios thin / nominal in one table.

RESULT ON det2 (28 Nov 2026): the class-based estimators give a thin / nominal drift-time ratio between 0.87 and
0.98 (mean 0.93, sd 0.03 over 16 estimators); mean-pulse fits sit at the deep end (0.88-0.90), the time spreads at
the shallow end (0.95-0.98), the pad pairs in between (0.87-0.96). Because the thin centre has a higher local field,
where the measured drift velocity is lower, the GAP ratio is smaller than the time ratio: converted self-consistently
the thin centre is 3.53 +- 0.19 mm on the dry scale (3.20-3.81 over the estimators), 0.4 +- 0.2 mm thinner than the
nominal zone (3.94 mm), 3.9 mm on the best-estimate scale (x 1.11). The stage-49 class median (3.38 mm) is at the deep
end of that range. The cluster-statistics model predicts that the spread per unit drift time grows by ~8 % in a
3.3 mm gap (fewer clusters), which would bring the spreads to the deep end; but the same model predicts an 11 %
smaller ratio in the 6.3 mm ridge, where the spread already reads a LARGER ridge than the other methods, so the
correction is not supported by the data and is not applied.

Why a separate stage: on 27 Nov the zone was quoted as 3.3 mm / ratio 0.85 (stage-49 class mean); on 28 Nov the
scan waveforms (stage 51) gave 115 ns against 118 ns for the nominal zone. This stage lists every estimate on the
same pads (gap classes of stage 49: thin < 3.6 mm, nominal 3.6-4.4 mm, dry scale) so the range is explicit.

Inputs (all existing products): 47_deform_pulse_maps/pads.csv, 49_deform_decomposition/pads.csv (long run),
48_deform_microtpc_dt0.85*/drift_time_by_zone.csv (pad pairs, wet diffusion, default and 228 ns shaper responses),
51_deform_scan_waveforms/points.csv and summary.txt (scan day). Model: p2_deform_model.simulate (HEED clusters,
fixed drift velocity so that only the number of clusters changes with the gap).

Out (<run>/53_deform_thin_centre/): estimators.csv, k_vs_gap_model.csv, summary.txt
Usage: python3 53_deform_thin_centre.py [run_key] [scan_key] [--no-model]
"""
import os
import re
import sys

import numpy as np
import pandas as pd

import p2_qa_config as qa

EDGES = [0, 3.6, 4.4, 5.5, 99]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    key = args[0] if args else 'det2_long_repos'
    scan_key = args[1] if len(args) > 1 else 'det2_initial2'
    cfg = qa.get_config(key); cfs = qa.get_config(scan_key)
    out = cfg.out_dir('53_deform_thin_centre')
    P = pd.read_csv(cfg.out_dir('49_deform_decomposition') + '/pads.csv')
    P['gc'] = pd.cut(P.gap, EDGES, labels=False)
    med = P.groupby('gc').median(numeric_only=True)
    rows = []

    def add(method, data, thin, nom, ridge=np.nan, note=''):
        rows.append(dict(method=method, data=data, thin=thin, nominal=nom, ridge=ridge, ratio_thin=thin / nom,
                         ratio_ridge=ridge / nom, note=note))

    # long run, per-pad estimators (class medians)
    add('mean-pulse fit, pad (47 T_fit)', '25 Nov', med.T_fit[0], med.T_fit[1], med.T_fit[3])
    add('mean-pulse fit, sliding 18 mm (47 sl_T_fit)', '25 Nov', med.sl_T_fit[0], med.sl_T_fit[1], med.sl_T_fit[3])
    add('pulse-to-pulse spread, pad (47 T_s)', '25 Nov', med.T_s[0], med.T_s[1], med.T_s[3], 'assumes s68 / T the same in all zones')
    add('pulse-to-pulse spread, sliding (47 sl_T_s)', '25 Nov', med.sl_T_s[0], med.sl_T_s[1], med.sl_T_s[3])
    add('raw single-pad spread s68 (20 % edge)', '25 Nov', med.s_l20[0], med.s_l20[1], med.s_l20[3])
    add('stage-49 final map (T_d)', '25 Nov', med.T_d[0], med.T_d[1], med.T_d[3], 'fine structure from the fit, level from the spread')
    # pad pairs (micro-TPC), wet diffusion
    for sub, lab in (('48_deform_microtpc_dt0.85', 'default SER'), ('48_deform_microtpc_dt0.85_ser40_228_0.3', '228 ns shaper, I 40 ns'),
                     ('48_deform_microtpc_dt0.85_ser100_228_0.3', '228 ns shaper, I 100 ns')):
        f = os.path.join(cfg.out_dir(sub), 'drift_time_by_zone.csv')
        if not os.path.isfile(f):
            continue
        Z = pd.read_csv(f)
        for est in ('t_pk', 't_l20', 't_cen'):
            g = lambda z: float(Z[(Z.zone == z) & (Z.est == est)].T_d.iloc[0])
            add(f'pad pairs {est} ({lab})', '25 Nov', g('gap < 3.6 mm'), g('gap 3.6-4.4 mm'), g('gap > 5.5 mm'))
    # scan day
    d51 = os.path.abspath(os.path.join(cfs.OUT_BASE, '..', '51_deform_scan_waveforms'))   # where stage 51 writes
    s51 = open(os.path.join(d51, 'summary.txt')).read()
    ts = {z: float(re.search(rf'time-spread scaling, zone {z}: .*?T_ref = (\d+) ns', s51).group(1)) for z in ('thin', 'nominal', 'ridge')}
    add('spread scaling over the drift scan (51)', '24 Nov', ts['thin'], ts['nominal'], ts['ridge'], 'absolute per zone; normalised to the single 300 V point')
    PT = pd.read_csv(os.path.join(d51, 'points.csv'))
    q = PT[PT.kind.isin(['drift', 'alignment'])]
    s = q.groupby(['dV', 'zone']).apply(lambda g: np.average(g.s68_l20, weights=g.n_single), include_groups=False).unstack()
    hi = s[(s.index >= 175)]
    add('scan-day single-pad spread, mean over dV 175-525 V', '24 Nov', (hi.thin / hi.nominal).mean(), 1.0,
        (hi.ridge / hi.nominal).mean(), 'ratio of spreads at the same dV (thin zone at a 1.2x higher field)')
    add('scan-day pad spread, ratio scaled to 118 ns', '24 Nov', 118 * (hi.thin / hi.nominal).mean(), 118.0, 118 * (hi.ridge / hi.nominal).mean())
    E = pd.DataFrame(rows)
    E.to_csv(f'{out}/estimators.csv', index=False)

    L = [f'{key} / {scan_key}: thin-centre depth. Pads: stage-49 gap classes of {key} (thin < 3.6 mm: {int((P.gc == 0).sum())} pads, '
         f'nominal 3.6-4.4 mm: {int((P.gc == 1).sum())}, ridge > 5.5 mm: {int((P.gc == 3).sum())}; dry-gas scale), class medians; '
         'pad pairs with the wet-gas diffusion (48 --dt-scale=0.85).',
         '   method                                              data     thin   nominal  ridge   thin/nom  ridge/nom']
    for r in E.itertuples():
        L.append(f'   {r.method:50s}  {r.data:7s}  {r.thin:6.1f}  {r.nominal:6.1f}  {r.ridge:6.1f}   {r.ratio_thin:5.3f}    {r.ratio_ridge:5.3f}')
    core = E[~E.method.str.startswith('scan-day pad spread, ratio') & ~E.method.str.startswith('stage-49')]
    rt = core.ratio_thin
    L.append(f'thin / nominal over {len(core)} estimators: median {rt.median():.3f}, mean {rt.mean():.3f}, sd {rt.std():.3f}, '
             f'range {rt.min():.3f}-{rt.max():.3f}; ridge / nominal median {core.ratio_ridge.median():.3f} (sd {core.ratio_ridge.std():.3f})')
    by = core.assign(kind=np.select([core.method.str.contains('fit'), core.method.str.contains('pair'), core.method.str.contains('spread')],
                                    ['mean-pulse fit', 'pad pairs', 'spread'], 'other')).groupby('kind').ratio_thin.agg(['mean', 'min', 'max', 'count'])
    for k_, r in by.iterrows():
        L.append(f'   {k_:15s} thin / nominal {r["mean"]:.3f} ({r["min"]:.3f}-{r["max"]:.3f}, {int(r["count"])} estimators)')
    # drift-time ratio -> gap: gap = T x v_d(dV / gap), solved self-consistently with the velocity measured in the
    # chamber (stage 49); a thinner gap has a higher field, where v_d is lower, so the gap ratio < the time ratio
    vt = pd.read_csv(cfg.out_dir('49_deform_decomposition') + '/drift_velocity_measured.csv')
    vd = lambda E_: float(np.interp(E_, vt.E_Vcm, vt.vd_measured_mm_ns))
    T_nom = float(med.T_d[1]); dV = 300.0

    def gap_of(T_):
        g_ = 4.0
        for _ in range(60):
            g_ = 0.5 * g_ + 0.5 * T_ * vd(dV / (g_ / 10.0))
        return g_
    g_nom = gap_of(T_nom)
    gt = np.array([gap_of(r_ * T_nom) for r_ in rt])
    gr = gap_of(core.ratio_ridge.median() * T_nom)
    E['gap_thin_dry'] = [gap_of(r_ * T_nom) for r_ in E.ratio_thin]; E.to_csv(f'{out}/estimators.csv', index=False)
    L.append(f'drift time -> gap with the measured v_d at the local field (self-consistent, dV = 300 V, stage-49 time scale, nominal '
             f'T {T_nom:.1f} ns -> {g_nom:.2f} mm dry): thin centre {gt.mean():.2f} +- {gt.std():.2f} mm dry (range {gt.min():.2f}-{gt.max():.2f}), '
             f'i.e. {g_nom - gt.mean():.2f} +- {gt.std():.2f} mm thinner than the nominal zone; {1.11 * gt.mean():.2f} mm on the best-estimate '
             f'scale (x 1.11); gap ratio {gt.mean() / g_nom:.3f} for a time ratio {rt.mean():.3f} (local field {dV / (gt.mean() / 10):.0f} '
             f'against {dV / (g_nom / 10):.0f} V/cm). Ridge (median ratio): {gr:.2f} mm dry. Stage-49 class medians: thin '
             f'{float(med.gap[0]):.2f}, nominal {float(med.gap[1]):.2f} mm.')

    # cluster statistics: does s68 / T depend on the gap? (model, fixed drift velocity)
    if '--no-model' not in sys.argv:
        import p2_deform_model as M
        rng = np.random.default_rng(7); heed = M.Heed(); km = []
        for d in (3.3, 3.6, 4.0, 4.8, 6.3):
            WF, ph, _, info = M.simulate(30000, d_mm=d, dV=300.0, heed=heed, rng=rng, v_mm_ns=0.0339, noise=6.0)
            o, _ = M.observables(WF, ph)
            km.append(dict(gap=d, T_d=info['T_d'], s68_l20=o['s68_t_l20'], k=o['s68_t_l20'] / info['T_d'], amp_med=o['amp_med'], eff=o['eff']))
        K = pd.DataFrame(km); K['k_rel'] = K.k / float(K.k[K.gap == 4.0].iloc[0]); K.to_csv(f'{out}/k_vs_gap_model.csv', index=False)
        L.append('cluster statistics (model, HEED clusters, fixed v_d = 33.9 um/ns so only the number of clusters changes; 20 % edge, '
                 'amplitude 300-3500 ADC): s68 / T relative to 4.0 mm: ' + ', '.join(f'{r.gap:.1f} mm {r.k_rel:.3f}' for r in K.itertuples()))
        kt = float(K.k_rel[K.gap == 3.3].iloc[0]); kr = float(K.k_rel[K.gap == 6.3].iloc[0])
        sp = core[core.method.str.contains('spread')]
        L.append(f'   applied to the spread estimators: thin / nominal {sp.ratio_thin.mean():.3f} -> {sp.ratio_thin.mean() / kt:.3f} '
                 f'(would agree with the fits), ridge / nominal {sp.ratio_ridge.mean():.3f} -> {sp.ratio_ridge.mean() / kr:.3f} '
                 f'(would disagree with the fits {core[core.method.str.contains("fit")].ratio_ridge.mean():.3f} and the pad pairs '
                 f'{core[core.method.str.contains("pair")].ratio_ridge.mean():.3f}). The model k(gap) is not borne out at the ridge and is '
                 'NOT applied; the data k is the same in the four classes to 0.003-0.005 when the stage-49 map is used (stage 52, by '
                 'construction at large scale) and in the three zones when the stage-51 absolute drift times are used (0.158 / 0.160 / 0.160).')
    L.append('assumptions: stage-49 gap classes of the 25 Nov long run (430/730 V) on the dry-gas scale, applied unchanged to the 24 Nov scan '
             'day (pattern r = 0.97 between days, chamber moved in between); trimmed alignment and 2 mm guard as in stage 49; class '
             'selection on the same run biases the class means by at most ~0.08 mm (per-pad statistical +-0.1 mm against a 0.25 mm '
             'spread of true gaps in the zone). What would settle it: 2 h at dV 100-125 V on det2 (spread 2x larger, pad-pair lever '
             'arm 2x longer), or a mechanical measurement of the centre (window and back face) against the nominal zone.')
    open(f'{out}/summary.txt', 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
