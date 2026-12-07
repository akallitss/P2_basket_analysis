#!/usr/bin/env python3
"""fe55_muon_primaries.py -- det1 on the VMM: muon signal and VMM threshold in primary electrons, calibrated with Fe55.

Question (7 Dec 2026): does the number of primary electrons explain the DREAM/VMM efficiency difference, and would
more primaries help?  Fe55 5.9 keV = a point charge of N_E = 225 primary electrons (W 26 eV, Ar/iC4H10 95/5).  Its
photopeak on the same pads, chips' gain setting and cable type converts the VMM pdo of a muon and the VMM threshold
into "primary-electron equivalents" (electrons x local gain, as seen by a point-like pulse = the unit of
cosmic_bench_analysis/p2_charge_mc.py).

Inputs (all existing, nothing re-read from pcapng)
  Fe55 per pad   LAB_Measurements/.../central_position/analysis/gainmap_150423_gainmap.csv  (det1, 9 Sep 2026,
                 750/420 V, VMM gain 3 mV/fC, connectors 2-8, cabling of setups/fe55_det1_2026.yaml)
  Fe55 linearity cable_length/cache/*fe55_samtec_2.0m_m410d750_*  (7 Oct, 1 and 3 mV/fC: pedestal ~40 ADC from the
                 escape line, gain ratio 3:1).  The 5-hybrid cabling of 7 Oct is not recorded (per-channel peaks do not
                 correlate with the 9 Sep map, r 0.1), so 7 Oct is used only as a chamber-median cross-check.
  Muons          vmm_stand_audit_20261129/ntuple (runs 268-388, det1 = P2_OUT, VMM 14-19, 430/730 V, Samtec),
                 tested muons, largest in-time hit within the probe radius; measured pedestals (pedestal_direct.csv),
                 pdo compression of audit section 2; thresholds x_channels.csv (edge e_mode - measured pedestal).
Corrections      Fe55 420 V -> muon 430 V with exp(10 s), s = 0.024 / 0.031 / 0.040 per V (det1 July DREAM scan /
                 middle / det2 Fe55-Nov muon slopes).  NOT corrected: det1 gain change 9 Sep -> 19-24 Nov, VMM chip and
                 cable differences between the Fe55 bench and the stand (each ~10 %).
Model            p2_charge_mc.simulate, det1 pillars 0.8 mm on the measured 3.0 mm lattice, r_off 0.25, 4.0 mm gap,
                 n_c 3.0 / mm, Polya theta 0.5, gain smear 0.15, stand track angles, the REF threshold of a random det1
                 channel per track (in electrons); DREAM threshold = 0.025 x median muon.

Run: .venv/bin/python fe55_analysis/fe55_muon_primaries.py [--out DIR]
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, 'cosmic_vmm_analysis'))
sys.path.insert(0, os.path.join(REPO, 'cosmic_bench_analysis'))
import det2_audit_lib as L  # noqa: E402
import p2_charge_mc as mc  # noqa: E402

ANA = '/local/home/ak271430/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis'
AUD = ANA + '/det2/vmm_stand_audit_20261129/'
LAB = '/media/ak271430/LaCie/Extras/Physics/Post-Doc-Saclay/data/LAB_Measurements/'
FE_MAP = LAB + 'source_tests/Fe55_data/position_scan/central_position/analysis/gainmap_150423_gainmap.csv'
CACHE = os.path.join(REPO, 'cable_length', 'cache')
FE_OCT = {1: 'enp4s0f1_enp4s0f1_fe55_samtec_2.0m_m410d750_sng_1mVfC_20261007-162811.npz',
          3: 'enp4s0f1_enp4s0f1_fe55_samtec_2.0m_m410d750_sng_3mVfC_20261007-155347.npz'}
N_E = 225.0
PED_FE = 40.0
SLOPES = (0.024, 0.031, 0.040)
CX = np.array([0, 300, 500, 700, 900, 1023.])
CY = np.array([1, 0.98, 0.94, 0.90, 0.84, 0.80])      # pdo response / linear (audit section 2)
DREAM_X = 0.025


def lin(adc):
    return 1.0 / np.interp(adc, CX, CY)


def iter_median(h, x0, lo, hi, w=0.25, ped=45.0, it=6):
    x = np.arange(len(h), dtype=float)
    for _ in range(it):
        a, b = x0 - w * (x0 - ped), x0 + w * (x0 - ped)
        m = (x >= max(a, lo)) & (x <= min(b, hi))
        c = h[m]
        if c.sum() < 50:
            return np.nan
        cs = np.cumsum(c)
        x0 = x[m][np.searchsorted(cs, cs[-1] / 2)]
    return x0


def oct_linearity(log):
    """7 Oct det1 Fe55, Samtec 2.0 m: per-channel main peak at 1 and 3 mV/fC, escape peak at 3 mV/fC."""
    P = {}
    for g, f in FE_OCT.items():
        h = np.load(os.path.join(CACHE, f))['h']
        out = np.full((10, 64, 2), np.nan)
        for v in range(10):
            for c in list(range(3, 28)) + list(range(36, 61)):
                hh = h[v, c].astype(float)
                hh[1015:] = 0
                hs = np.convolve(hh, np.ones(16) / 16, 'same')        # VMM DNL: every 16th code
                lo = 110 if g == 1 else 170
                if hs[lo:].sum() < 500:
                    continue
                x0 = lo + np.argmax(hs[lo:1000]) if g == 1 else 400 + np.argmax(hs[400:1000])
                out[v, c, 0] = iter_median(hs, x0, lo, 1014)
                if g == 3 and np.isfinite(out[v, c, 0]):
                    out[v, c, 1] = iter_median(hs, 45 + 0.5 * (out[v, c, 0] - 45), 150, 1014, w=0.15)
        P[g] = out
    P1, P3, E3 = P[1][..., 0], P[3][..., 0], P[3][..., 1]
    log('7 Oct det1 Fe55 (410/750 V, Samtec 2.0 m, VMM 4-13, mid-connector channels), medians over channels:')
    log(f'  main peak 1 mV/fC {np.nanmedian(P1):.0f} ADC, 3 mV/fC {np.nanmedian(P3):.0f}, escape 3 mV/fC {np.nanmedian(E3):.0f}')
    for p in (35, 40, 45):
        log(f'  pedestal {p}: escape/main (3 mV/fC) {np.nanmedian((E3 - p) / (P3 - p)):.3f} (expected 0.498, pdo '
            f'compression raises it), gain ratio 3/1 {np.nanmedian((P3 - p) / (P1 - p)):.3f}')
    fe_oct = 3 * (np.nanmedian(P1) - PED_FE)
    log(f'  -> linear Fe55 photopeak at 3 mV/fC, 410 V: 3 x (P1 - {PED_FE:.0f}) = {fe_oct:.0f} ADC above pedestal')
    return fe_oct


def muons(log):
    M, H, _ = L.load(AUD + 'ntuple', AUD + 'calib/chunks.json')
    M = M[(M.probe == 1) & M.tested & M.fam.isin(['REF', 'gscan']) & (M.gain < 9)].copy()
    M = L.add_hit_summary(M, H)
    ped = pd.read_csv(AUD + 'pedestal/pedestal_direct.csv')
    pk = {(g, v, c): p for g, v, c, p in ped[['gain', 'vmm', 'ch', 'ped']].itertuples(index=False)}
    M['ped'] = [pk.get((g, int(v), int(c)), np.nan) if np.isfinite(v) else np.nan
                for g, v, c in zip(M.gain, M.v_near, M.c_near)]
    M['q3'] = (M.a_near - M.ped) * lin(M.a_near.fillna(0)) * 3.0 / M.gain     # linear, gain-3 equivalent
    f = M[M.cls == 6]
    log(f'det1 @ P2_OUT on the stand (runs {M.run.min()}-{M.run.max()}, 430/730 V, gains 3 / 4.5 / 6): '
        f'{len(M)} tested, {len(f)} found, {np.mean(M.cls == 3) * 100:.1f} % silent')
    for g, d in f.groupby('gain'):
        log(f'  gain {g:g}: median (a - ped) / gain = {np.nanmedian(d.a_near - d.ped) / g:.1f} ADC per mV/fC')
    log(f'  median recorded muon, gain-3 equivalent, linearised: {f.q3.median():.1f} ADC above pedestal')
    return M


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=ANA + '/det1/fe55_vmm_primaries_20261207')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    lines = []

    def log(s=''):
        print(s)
        lines.append(s)

    log('fe55_muon_primaries -- det1, VMM: muon signal and threshold in primary electrons (Fe55 = 225 e)')
    log('assumptions: Fe55 = 225 primary e; VMM pdo compression of audit section 2; Fe55 pedestal 40 ADC (escape line);')
    log('  muon pedestals measured 29 Nov; mesh 420 -> 430 V by exp(10 s); det1 gain drift Sep -> Nov, chip and cable')
    log('  differences NOT corrected (~10 % each); pillar lattice 3.0 mm (measured on det2, same bulk); gap 4.0 mm')
    log()
    fe_oct = oct_linearity(log)
    log()
    M = muons(log)
    log()

    fe = pd.read_csv(FE_MAP)
    fe = fe[fe.valid].copy()
    fe['lin420'] = (fe.pad_peak_adc - PED_FE) * lin(fe.pad_peak_adc)
    tree = cKDTree(fe[['pad_cx', 'pad_cy']].values)
    d, i = tree.query(M[['pcx', 'pcy']].values)
    M['fe420'] = np.where(d < 1.0, fe.lin420.values[i], np.nan)
    f = M[(M.cls == 6) & M.fe420.notna()]
    pads = f.groupby(['pcx', 'pcy']).agg(mu=('q3', 'median'), n=('q3', 'size'), fe=('fe420', 'first')).reset_index()
    pads = pads[pads.n >= 30]
    r = np.corrcoef(np.log(pads.mu), np.log(pads.fe))[0, 1]
    rng = np.random.default_rng(0)
    null = np.std([np.corrcoef(np.log(pads.mu), np.log(rng.permutation(pads.fe.values)))[0, 1] for _ in range(200)])
    ratio = (pads.mu / pads.fe).median()
    log(f'Pad by pad (9 Sep Fe55 map, 420 V; {len(pads)} pads with >= 30 found muons and a valid Fe55 peak):')
    log(f'  r(ln muon median, ln Fe55 peak) = {r:.3f} (shuffled pads: sd {null:.3f}) -> same pad frame, same gain map')
    log(f'  muon median / Fe55 peak = {ratio:.4f} (IQR {(pads.mu / pads.fe).quantile(.25):.4f}-'
        f'{(pads.mu / pads.fe).quantile(.75):.4f}), muon at 430 V, Fe55 at 420 V')
    log('  at equal mesh voltage and in electrons (x 225):')
    for s in SLOPES:
        rr = ratio / np.exp(10 * s)
        ro = f.q3.median() / fe_oct / np.exp(20 * s)
        log(f'    s = {s:.3f}/V: 9 Sep per pad {rr:.3f} = {rr * N_E:.1f} e;   7 Oct chamber medians {ro:.3f} = {ro * N_E:.1f} e')
    log('  DREAM, det2 July (stage 57/46 products): muon lead median ~530 ADC at 420 V vs Fe55 1178 (cluster) / ~730 (lead)')
    log('  -> 0.45-0.73: 5-8x the VMM value and the physics expectation. Do not use the July DREAM Fe55 for an absolute')
    log('     primary count (self-trigger cfg P2SelfTrigger.cfg, FEU 3, register 1 0x0904 vs CosmicTb 0x081F, rise 183 vs')
    log('     159 ns); its maps and ratios (stages 46, 57) are unaffected.')
    log()

    # electrons per pad and thresholds in electrons (central slope)
    s0 = SLOPES[1]
    M['e_adc'] = M.fe420 * np.exp(10 * s0) / N_E
    M['n_e'] = M.q3 / M.e_adc
    t = M[M.e_adc.notna() & M.cls.isin([3, 6])].copy()
    meas = np.where(t.cls == 6, t.n_e, 0.0)
    meas = meas[np.isfinite(meas)]
    x = pd.read_csv(AUD + 'calib/x_channels.csv')
    x = x[x.chamber == 'P2_OUT'].merge(pd.read_csv(AUD + 'pedestal/pedestal_direct.csv').rename(columns={'ped': 'pm'}),
                                       on=['gain', 'vmm', 'ch'], how='left')
    x['thr3'] = (x.e_mode - x.pm) * 3 / x.gain
    ch2 = t.groupby(['pv', 'pc']).e_adc.first().reset_index().rename(columns={'pv': 'vmm', 'pc': 'ch'})
    x = x.merge(ch2, on=['vmm', 'ch'])
    x['thr_e'] = x.thr3 / x.e_adc
    x = x[x.thr_e > 0]            # one channel has a negative edge - pedestal (bad calibration entry)
    thr = x[x.lab == 'g4.5 REF'].thr_e.values
    fq = f.q3 / (f.fe420 * np.exp(10 * s0) / N_E)
    log(f'In primary-electron equivalents (s = {s0}; x {np.exp(-10 * (SLOPES[2] - s0)):.2f}-'
        f'{np.exp(10 * (s0 - SLOPES[0])):.2f} for the slope range):')
    log(f'  recorded muon, largest pad: median {fq.median():.1f} e (16-84 %: {fq.quantile(.16):.1f}-{fq.quantile(.84):.1f}); '
        f'all tested with silent = 0: median {np.median(meas):.1f} e')
    for lab, dd in x.groupby('lab'):
        if dd.thr_e.notna().sum():
            log(f'  VMM threshold {lab:10s}: median {dd.thr_e.median():.2f} e over {dd.thr_e.notna().sum()} channels '
                f'(16-84 %: {dd.thr_e.quantile(.16):.2f}-{dd.thr_e.quantile(.84):.2f})')
    log(f'  DREAM threshold (2.5 % of the median muon): ~{DREAM_X * fq.median():.2f} e')
    log(f'  Fe55 photopeak: {N_E:.0f} e = {N_E / np.median(thr):.0f} x the VMM threshold -> always above it')
    log()

    # model
    N = 60000
    ang = t[['tx', 'ty']].dropna().sample(N, replace=True, random_state=1).values
    thr_s = rng.choice(thr, N)

    def run(nc=3.0, gap=4.0, pitch=3.0, diam=0.8):
        tr = dict(gap=np.full(N, gap), tx=ang[:, 0], ty=ang[:, 1], lnG=np.zeros(N))
        geo = {'pitch': pitch, 'diam': diam} if pitch else {}
        return mc.simulate(tr, dict(r_off=0.25, s_p=0.7, theta=0.5, s_smear=0.15), geo, rng, nc=nc)['amp']

    base = run()
    qs = [.05, .10, .16, .5, .84]
    log('Measured vs model, in electrons, all tested muons (silent = 0):')
    log(f'  measured quantiles {qs}: {np.round(np.quantile(meas, qs), 1)}; silent {np.mean(meas == 0) * 100:.1f} %')
    log(f'  model    quantiles {qs}: {np.round(np.quantile(base, qs), 1)}; below the VMM threshold '
        f'{np.mean(base < thr_s) * 100:.1f} % (the stand adds ~1-2 points of its own: chain, pads, timing)')
    log(f'  measured / model median = {np.median(meas[meas > 0]) / np.median(base):.2f} (found only) -> scan with '
        f'electron scale 1.0 and 0.8')
    log()
    cases = [('baseline: 3.0 clusters/mm, 4 mm gap', {}, 1.0),
             ('primaries x1.10 (e.g. 10 % iso)', {'nc': 3.3}, 1.0),
             ('primaries x1.25', {'nc': 3.75}, 1.0),
             ('primaries x1.5', {'nc': 4.5}, 1.0),
             ('primaries x2', {'nc': 6.0}, 1.0),
             ('drift gap 5 mm', {'gap': 5.0}, 1.0),
             ('drift gap 6 mm', {'gap': 6.0}, 1.0),
             ('gain x1.25 (threshold x0.8)', {}, 0.8),
             ('gain x1.5 (threshold x0.67)', {}, 0.667),
             ('new board: 0.5 mm pillars on 4.11 mm', {'pitch': 4.11, 'diam': 0.55}, 1.0),
             ('no small pillars (bound)', {'pitch': None}, 1.0)]
    res = []
    log('Loss below threshold (%) at the measured det1 REF thresholds in electrons [electron scale 1.0 | 0.8]:')
    log(f'  {"case":40s} {"median e":>9s} {"VMM":>12s} {"DREAM":>12s} {"VMM-DREAM":>12s}')
    for lab, kw, tf in cases:
        amp = run(**kw)
        row = dict(case=lab, median_e=np.median(amp))
        for gs in (1.0, 0.8):
            a2 = amp * gs
            row[f'vmm_{gs}'] = np.mean(a2 < thr_s * tf) * 100
            row[f'dream_{gs}'] = np.mean(a2 < DREAM_X * np.median(base) * gs * tf) * 100
        res.append(row)
        log(f'  {lab:40s} {row["median_e"]:9.1f} {row["vmm_1.0"]:5.1f} | {row["vmm_0.8"]:4.1f} '
            f'{row["dream_1.0"]:5.1f} | {row["dream_0.8"]:4.1f} {row["vmm_1.0"] - row["dream_1.0"]:5.1f} | '
            f'{row["vmm_0.8"] - row["dream_0.8"]:4.1f}')
    res = pd.DataFrame(res)
    res.to_csv(os.path.join(a.out, 'primaries_scan.csv'), index=False)
    pads.to_csv(os.path.join(a.out, 'pads_muon_vs_fe55.csv'), index=False)
    x.to_csv(os.path.join(a.out, 'thresholds_electrons.csv'), index=False)
    open(os.path.join(a.out, 'summary.txt'), 'w').write('\n'.join(lines) + '\n')
    figure(a.out, meas, base, thr, fq.median(), res, pads)
    print('->', a.out)


def figure(out, meas, base, thr, med, res, pads):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    C1, C2, INK, GRID = '#257de0', '#f47230', '#333333', '#d9d9d9'
    plt.rcParams.update({'font.size': 11, 'axes.edgecolor': '#999999', 'axes.labelcolor': INK,
                         'xtick.color': INK, 'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.6), gridspec_kw=dict(width_ratios=[1, 1.15, 1.0]), layout='constrained')
    # (a) pad by pad
    a0 = ax[0]
    a0.scatter(pads.fe, pads.mu, s=12, color=C1, alpha=0.7, lw=0)
    xx = np.linspace(pads.fe.min(), pads.fe.max(), 10)
    a0.plot(xx, xx * (pads.mu / pads.fe).median(), color=INK, lw=1.5, ls='--',
            label=f'median ratio {(pads.mu / pads.fe).median():.3f}')
    a0.set_xlabel('Fe55 photopeak per pad [VMM ADC, 3 mV/fC, 420 V]')
    a0.set_ylabel('median muon per pad [VMM ADC, 3 mV/fC, 430 V]')
    a0.set_title('det1: same pads, same chip gain setting', loc='left', fontsize=11)
    a0.grid(color=GRID, lw=0.6)
    a0.legend(frameon=False, loc='upper left')
    # (b) spectra in electrons, cumulative
    a1 = ax[1]
    bins = np.logspace(-1, 3, 200)
    for arr, c, lab in ((meas, C1, 'measured, stand (silent = 0)'), (base, C2, 'charge model')):
        v = np.sort(arr)
        a1.plot(bins, np.searchsorted(v, bins) / len(v) * 100, color=c, lw=2, label=lab)
    for xv, lab in ((DREAM_X * med, 'DREAM thr.'), (np.median(thr), 'VMM thr. (REF, median ch.)'),
                    (med, 'median muon'), (N_E, 'Fe55 photopeak')):
        a1.axvline(xv, color='#777777', lw=1, ls=':')
        a1.text(xv * 1.08, 96, lab, rotation=90, va='top', fontsize=9, color=INK)
    a1.set_xscale('log')
    a1.set_xlim(0.1, 1000)
    a1.set_ylim(0, 100)
    a1.set_xlabel('largest-pad signal [primary-electron equivalents]')
    a1.set_ylabel('muons below [%]')
    a1.set_title('Muon signal against the two thresholds', loc='left', fontsize=11)
    a1.grid(color=GRID, lw=0.6)
    a1.legend(frameon=False, loc='center left', bbox_to_anchor=(0.0, 0.42))
    # (c) levers
    a2 = ax[2]
    r = res.iloc[::-1]
    y = np.arange(len(r))
    a2.barh(y + 0.2, r['vmm_1.0'], height=0.38, color=C1, label='VMM threshold', edgecolor='white', lw=2)
    a2.barh(y - 0.2, r['dream_1.0'], height=0.38, color=C2, label='DREAM threshold', edgecolor='white', lw=2)
    a2.set_yticks(y)
    a2.set_yticklabels(r.case, fontsize=9.5)
    a2.set_xlabel('muons below threshold, model [%]')
    a2.set_title('Model loss at det1 thresholds (in electrons)', loc='left', fontsize=11)
    a2.grid(axis='x', color=GRID, lw=0.6)
    a2.legend(frameon=False, loc='lower right')
    fig.savefig(os.path.join(out, 'fe55_muon_primaries.png'), dpi=130)


if __name__ == '__main__':
    main()
