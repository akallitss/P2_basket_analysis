#!/usr/bin/env python3
"""62_lowfield_lattice_search.py -- model-free pillar-lattice search on the LOW-drift-field points of a
chamber's scan series, where any pillar shadow is deepest (det2: r_eff 0.70 mm below 200 V/cm, stage 42).

WHY. On det4 the stage-41 search on the 430/730 long run finds no lattice (0.54 % vertical no-hit, best peak
3.6 sigma under a 4.6 sigma noise ceiling), and det4 keeps 97 % efficiency at ~50 V/cm where det2 loses 25 %.
A negative result at the operating point only says the shadow is shallow there. This stage repeats the search
where a det2-like shadow would be largest, with det2's own low-field points as the positive control.

WHAT IT DOES
  1. aligns the series on its alignment run (stage 42 align_series: trimmed fit, slope-fitted plane z) and
     projects every scan point's M3 tracks into the PAD frame (pillars are fixed to the board, so points of
     different sub-runs pool directly);
  2. pools the drift-scan points with field <= --max-field (measured gap, cfg.DRIFT_GAP_MM) and, separately,
     the mesh-scan points with mesh <= --max-mesh; interior tracks, 2 mm guards, big pillars +- 10 mm out;
  3. on vertical (< 8 deg) tracks: the full periodicity scan of stage 41 (1.5-6 mm, all directions), the
     noise ceiling sqrt(2 ln N_trials), and a search for a 60-deg triplet at a common wavelength;
  4. targeted test: |F|/sigma at the three first-order reciprocal vectors (k1, k2, k1+k2; k1-k2 is the
     second order, 1.5 mm) of det2's measured lattice (3.00 mm, stage 41 lattice_pad.npz). Same mask family
     (Saclay V1) -> same pitch and orientation; the film origin may differ, so only the modulus counts.
  5. pitch scan: the same three vectors scaled to pitch 2.5-4.5 mm and rotated +-2 deg around det2's
     orientation; S = sum |F|^2/sigma^2 is Gamma(3,1) under no lattice; the 1 % global threshold over the
     scanned trials is computed and drawn. Covers a 4.00 mm (Gerber) lattice and a slightly rotated film.

Usage: python3 62_lowfield_lattice_search.py <series alignment key> [--max-field 200] [--max-mesh 370]
       e.g. det4_initial3 (det4 12-8-26 series), det2_initial2 (control)
Out:   <series run>/62_lowfield_lattice_<key>/{summary.txt, peaks.csv, periodicity.png, pitch_scan.png, pitch_scan.csv}
"""
import argparse
import glob
import importlib
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_qa_config as qa       # noqa: E402
import p2_study_cache as sc     # noqa: E402
import p2_mapping as pmap       # noqa: E402

s41 = importlib.import_module('41_pillar_lattice')
s42 = importlib.import_module('42_pillar_shadow_vs_field')
REF_LATTICE_KEY = 'det2_long_repos'


def triplets(pk, z_min, dlam=0.08, dang=4.0):
    """Peaks above z_min that form a 60-deg set (three directions 60 deg apart at one wavelength)."""
    p = pk[pk.z > z_min].reset_index(drop=True)
    out = []
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            for k in range(j + 1, len(p)):
                q = p.loc[[i, j, k]]
                if q.lam.max() - q.lam.min() > dlam:
                    continue
                a = np.sort(q.ang.to_numpy() % 180)
                d = np.diff(np.r_[a, a[0] + 180])
                if np.all(np.abs(d - 60) < dang):
                    out.append(q)
    return out


def local_peaks(scan, n=15):
    """Strongest local maxima of the (lam, ang) map (one per +-0.1 mm / +-5 deg box)."""
    s = scan.sort_values('z', ascending=False)
    kept = []
    for r in s.itertuples():
        if all(abs(r.lam - q.lam) > 0.1 or min(abs(r.ang - q.ang), 180 - abs(r.ang - q.ang)) > 5 for q in kept):
            kept.append(r)
        if len(kept) >= n:
            break
    return pd.DataFrame(kept)[['lam', 'ang', 'z']]


def pitch_scan(F, sig, kref, p_ref, pitches=np.arange(2.5, 4.501, 0.01), rots=np.arange(-2, 2.01, 0.25)):
    """S(pitch, rot) = sum over the three first-order vectors of |F|^2 / sigma^2 (Gamma(3, 1) under no lattice)."""
    from scipy.stats import gamma
    S = np.zeros((len(rots), len(pitches)))
    for i, r in enumerate(np.radians(rots)):
        R = np.array([[np.cos(r), -np.sin(r)], [np.sin(r), np.cos(r)]])
        for j, p in enumerate(pitches):
            S[i, j] = sum(abs(F(*(R @ k) * p_ref / p)) ** 2 for _, k in kref) / sig ** 2
    n_eff = len(rots) * len(pitches)
    thr = gamma(3).isf(0.01 / n_eff)
    return pitches, rots, S, thr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('key')
    ap.add_argument('--max-field', type=float, default=200.0, help='drift points with E <= this [V/cm]')
    ap.add_argument('--max-mesh', type=float, default=370.0, help='mesh points with V_mesh <= this [V]')
    ap.add_argument('--max-theta', type=float, default=8.0)
    a = ap.parse_args()

    cfg = qa.get_config(a.key)
    out = os.path.abspath(os.path.join(cfg.OUT_BASE, '..', f'62_lowfield_lattice_{a.key}'))
    os.makedirs(out, exist_ok=True)
    ct = sc.channel_table(cfg)
    ct.attrs['dead_guard'] = 2.0; ct.attrs['edge_guard'] = 2.0
    T, z, nfit = s42.align_series(cfg, ct)
    pil = pmap.load_pillars(cfg.MASK_GBR_PATH)
    bigp = pil[pil.big][['x', 'y']].to_numpy() if len(pil) else np.empty((0, 2))
    dummy = np.zeros((1, 2))
    L_ = [f'{a.key} ({cfg.DET_TAG}): alignment z = {z:.1f} mm, scale {T.s:.4f}, rmse {T.rmse:.2f} mm (n {nfit}); '
          f'drift gap {cfg.DRIFT_GAP_MM:g} mm ({cfg.DRIFT_GAP_SOURCE}); mask {os.path.basename(cfg.MASK_GBR_PATH or "")}']

    pools = {'drift': [], 'mesh': []}
    for d in sorted(glob.glob(os.path.join(cfg.run_dir, '*_scan_*'))):
        nm = os.path.basename(d)
        try:
            mesh, drift = (int(v) for v in nm.split('_')[-2:])
        except ValueError:
            continue
        if not glob.glob(os.path.join(d, 'combined_hits_root', '*.root')):
            continue
        kind = 'drift' if nm.startswith('drift') else 'mesh'
        field = (drift - mesh) / cfg.DRIFT_GAP_CM
        if (kind == 'drift' and field > a.max_field) or (kind == 'mesh' and mesh > a.max_mesh):
            continue
        s = s42.point(cfg, ct, d, T, z, dummy, bigp)
        v = s['th'] < a.max_theta
        L_.append(f'  {kind:5s} {mesh}/{drift} (E {field:5.0f} V/cm): vertical interior {v.sum():5d}, '
                  f'no-hit {100 * s["nohit"][v].mean():5.1f} %')
        print(L_[-1], flush=True)
        pools[kind].append(s)

    la = dict(np.load(os.path.join(qa.get_config(REF_LATTICE_KEY).out_dir('41_pillar_lattice'), 'lattice_pad.npz')))
    K = 2 * np.pi * np.linalg.inv(np.c_[la['a1'], la['a2']])
    kref = [('k1', K[0]), ('k2', K[1]), ('k1+k2', K[0] + K[1])]
    p_ref = float(la['pitch'])

    rows = []
    scans = {}
    fig, axs = plt.subplots(1, 2, figsize=(15, 5))
    for ax, (kind, sets) in zip(axs, pools.items()):
        if not sets:
            ax.set_visible(False)
            continue
        P = np.vstack([s['xp'][s['th'] < a.max_theta] for s in sets])
        nh = np.concatenate([s['nohit'][s['th'] < a.max_theta] for s in sets])
        cut = f'E <= {a.max_field:g} V/cm' if kind == 'drift' else f'mesh <= {a.max_mesh:g} V'
        L_.append(f'{kind} pool ({cut}, {len(sets)} points): {len(P)} vertical tracks, {nh.sum()} no-hit '
                  f'({100 * nh.mean():.1f} %)')
        scan = s41.periodicity_scan(P, nh)
        ceil = np.sqrt(2 * np.log(len(scan)))
        pk = local_peaks(scan)
        L_.append(f'  full search: {len(scan)} trials, noise ceiling sqrt(2 ln N) = {ceil:.1f} sigma; strongest peaks:')
        for r in pk.head(8).itertuples():
            L_.append(f'     {r.lam:5.2f} mm  {r.ang:6.1f} deg  {r.z:4.1f} sigma')
        tr = triplets(pk, ceil)
        L_.append('  60-deg triplet above the ceiling: ' + ('; '.join(
            ', '.join(f'{q.lam:.2f} mm/{q.ang:.0f} deg/{q.z:.1f}' for q in t.itertuples()) for t in tr) if tr else 'NONE'))
        F, sig = s41.fourier(P - la['origin'], nh)
        zz = []
        for nm_, k in kref:
            f = F(*k)
            zz.append(abs(f) / sig)
            L_.append(f'  targeted ({REF_LATTICE_KEY} 3.00 mm lattice) {nm_}: |F|/sigma {abs(f) / sig:4.1f}, '
                      f'phase {np.degrees(np.angle(f)):+.0f} deg vs det2 origin')
            rows.append(dict(key=a.key, pool=kind, n=len(P), nohit=int(nh.sum()), vec=nm_, z=abs(f) / sig,
                             phase_deg=np.degrees(np.angle(f))))
        L_.append(f'  -> det2-type lattice ' + ('SEEN' if min(zz) > 3 else 'not seen') +
                  f' (all three > 3 sigma needed; min {min(zz):.1f})')
        pit, rots, S, thr = pitch_scan(F, sig, kref, p_ref)
        i, j = np.unravel_index(np.argmax(S), S.shape)
        j3 = np.argmin(abs(pit - p_ref)); i0 = np.argmin(abs(rots))
        L_.append(f'  pitch scan 2.5-4.5 mm, rot +-2 deg: max S = {S[i, j]:.1f} at {pit[j]:.2f} mm, {rots[i]:+.2f} deg; '
                  f'1 % global threshold {thr:.1f}; S at det2 pitch/orientation {S[i0, j3]:.1f}; '
                  f'S at 4.00 mm (max over rot) {S[:, np.argmin(abs(pit - 4.0))].max():.1f}')
        rows.append(dict(key=a.key, pool=kind, n=len(P), nohit=int(nh.sum()), vec='pitch_scan_max', lam=pit[j],
                         ang=rots[i], z=S[i, j], thr=thr))
        scans[kind] = (pit, S.max(0), thr)
        for r in pk.itertuples():
            rows.append(dict(key=a.key, pool=kind, n=len(P), nohit=int(nh.sum()), vec='peak', lam=r.lam, ang=r.ang, z=r.z))
        piv = scan.pivot(index='ang', columns='lam', values='z')
        im = ax.imshow(piv.to_numpy(), aspect='auto', origin='lower', cmap='viridis',
                       extent=[piv.columns.min(), piv.columns.max(), piv.index.min(), piv.index.max()])
        plt.colorbar(im, ax=ax, label='|F| / sigma')
        ax.axvline(3.0, color='w', ls=':', lw=1)
        ax.set(xlabel='wavelength [mm]', ylabel='direction [deg]',
               title=f'{a.key}: {kind} pool ({cut}), {len(P)} vertical tracks, {100 * nh.mean():.0f} % no-hit')
    fig.tight_layout(); fig.savefig(f'{out}/periodicity.png', dpi=120); plt.close(fig)
    pd.DataFrame([dict(key=a.key, pool=k, pitch=p_, S_max_over_rot=v_, thr_1pc_global=t_)
                  for k, (pit_, sm_, t_) in scans.items() for p_, v_ in zip(pit_, sm_)]).to_csv(f'{out}/pitch_scan.csv', index=False)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for (kind, (pit, smax, thr)), col in zip(scans.items(), ['#ec4647', '#257de0']):
        ax.plot(pit, smax, color=col, label=f'{kind} pool (max over rotation)')
        ax.axhline(thr, color=col, ls=':', lw=1)
    ax.axvline(p_ref, color='#9c9c9c', ls='--', lw=1, label=f'{REF_LATTICE_KEY} pitch {p_ref:.2f} mm')
    ax.axvline(4.0, color='#9c9c9c', ls=':', lw=1, label='Gerber pitch 4.00 mm')
    ax.set(xlabel='triangular-lattice pitch [mm]', ylabel='S = sum |F|^2 / sigma^2 (3 first-order vectors)',
           title=f'{a.key}: lattice power vs pitch (dotted: 1 % global threshold)')
    ax.grid(color='#e6e6e6'); ax.legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(f'{out}/pitch_scan.png', dpi=130); plt.close(fig)
    pd.DataFrame(rows).to_csv(f'{out}/peaks.csv', index=False)
    with open(f'{out}/summary.txt', 'w') as f:
        f.write('\n'.join(L_) + '\n')
    print('\n'.join(L_)); print('->', out)


if __name__ == '__main__':
    main()
