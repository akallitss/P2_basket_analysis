#!/usr/bin/env python3
"""63_pillar_fold_sensitivity.py -- why is there no pillar shadow on det4? Three model-free tests on the lost muons.

1. FOLD. Every vertical track position (pad frame) is reduced modulo a triangular lattice of pitch p in det2's
   orientation (det2 stage-41 lattice, Saclay V1 film), i.e. all lattice cells are stacked onto one. If muons are lost
   at pillars, the lost-muon fraction shows a spot in the folded cell; the origin of the film does not matter (an
   offset only moves the spot). Pitches 3.0 mm (det1/det2 data) and 4.0 mm (Gerber).
2. INJECTION. A fake shadow is added to the chamber's OWN tracks: a hard dead disc of radius r on a lattice of pitch p
   (random origin), the true position smeared from the measured one by the pointing sigma. Tracks that had a hit and
   whose smeared position falls in a disc are turned into lost muons. The stage-62 pitch scan (S, 1 % global threshold)
   is run on the result, 8 random origins per r. -> the smallest dead radius the data would have shown.
3. TIME SLICES (optional, --slices N): the same pitch scan in N consecutive slices of a LONG run (event order = time),
   to see whether a shadow present early disappears as the chamber charges up (det4 July run: 75 -> 92 %).

Usage:
  python3 63_pillar_fold_sensitivity.py fold   <series key> [<series key> ...]      (det2_initial2 det4_initial3)
  python3 63_pillar_fold_sensitivity.py inject <series key> <run sub-dir name|pool> (pool: lowfield | nominal-long)
  python3 63_pillar_fold_sensitivity.py slices <long-run key> --slices 5
  python3 63_pillar_fold_sensitivity.py fitlattice <long-run key> [...]   (det4_long3 det4_long2)
4. FITLATTICE: on a long run, the det2 lattice basis is rotated (-3..+3 deg) and scaled (2.95-3.05 mm) to maximise S;
   the origin comes from the phases of the first two vectors; the lattice is written in the PAD frame to
   <run>/63_lattice_fit/lattice_pad.npz (input of stage 42 via its third argument) with S(pitch) at the best rotation.
   det4 (14 Dec): Dec S 37.9 and Jul S 47.2 at 3.005 mm, rotation +0.25 / +0.35 deg vs det2, origins 0.8 mm apart.
Out: <Analysis>/<det>/63_pillar_fold_sensitivity/{fold_*.png, fold_*.csv, inject_*.csv, slices_*.csv, summary_*.txt}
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
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_qa_config as qa       # noqa: E402
import p2_align as pa           # noqa: E402
import p2_io as p2io            # noqa: E402
import p2_sparks as ps          # noqa: E402
import p2_study_cache as sc     # noqa: E402
import p2_study_common as cm    # noqa: E402
import p2_mapping as pmap       # noqa: E402

s41 = importlib.import_module('41_pillar_lattice')
s42 = importlib.import_module('42_pillar_shadow_vs_field')
s62 = importlib.import_module('62_lowfield_lattice_search')
RNG = np.random.default_rng(20261214)
TH_MAX = 8.0
REF = 'det2_long_repos'


def ref_lattice():
    la = dict(np.load(os.path.join(qa.get_config(REF).out_dir('41_pillar_lattice'), 'lattice_pad.npz')))
    K = 2 * np.pi * np.linalg.inv(np.c_[la['a1'], la['a2']])
    return la, [('k1', K[0]), ('k2', K[1]), ('k1+k2', K[0] + K[1])], float(la['pitch'])


def point_ev(cfg, ct, d, T, z, bigp):
    """stage 42 point() that also keeps the event order (eventId) and the hit flag."""
    hits_dir = os.path.join(d, 'combined_hits_root'); m3_dir = os.path.join(d, 'm3_tracking_root')
    drop = p2io.drop_pads_for(cfg, ct, hits_dir=hits_dir)
    ep = pa.load_m3_endpoints(m3_dir, qa.M3_CHI2_CUT, qa.M3_MIN_NCLUS)
    _, hit_ev = pa.load_p2_centroids(hits_dir, ct, min_amp=cfg.MIN_AMP, drop_pads=drop)
    hv = os.path.join(d, 'hv_monitor.csv')
    if os.path.isfile(hv):
        sv = ps.SparkVeto.from_csv(hv, cfg)
        bad = sv.vetoed_ids_from_hits(hits_dir, ct.attrs['feus'], min_amp=cfg.MIN_AMP)
        ep = ep[~ep.eventId.isin(bad)]
    x, y = pa.project_to_z(ep, z); xy = np.column_stack([x, y])
    padc = ct[ct['mapped']].drop_duplicates('channel_id')
    pxy = np.column_stack(T.apply(padc.pad_cx.to_numpy(), padc.pad_cy.to_numpy()))
    nn, _ = cKDTree(pxy).query(xy)
    act = pa.mask_dead_cells(nn, xy, ct, T) <= cfg.ACTIVE_R
    _, _, th = cm.ray_dirs(ep)
    nohit = ~ep.eventId.isin(hit_ev).to_numpy()
    xp = s42.inverse(T, xy)
    db = cKDTree(bigp).query(xp)[0] if len(bigp) else np.full(len(xp), np.inf)
    k = act & (db > 10) & (th < TH_MAX)
    return pd.DataFrame(dict(ev=ep.eventId.to_numpy()[k], x=xp[k, 0], y=xp[k, 1], nohit=nohit[k]))


def series(key):
    cfg = qa.get_config(key)
    ct = sc.channel_table(cfg); ct.attrs['dead_guard'] = 2.0; ct.attrs['edge_guard'] = 2.0
    T, z, _ = s42.align_series(cfg, ct)
    pil = pmap.load_pillars(cfg.MASK_GBR_PATH)
    bigp = pil[pil.big][['x', 'y']].to_numpy() if len(pil) else np.empty((0, 2))
    return cfg, ct, T, z, bigp


def pools(key, which):
    cfg, ct, T, z, bigp = series(key)
    out = []
    for d in sorted(glob.glob(os.path.join(cfg.run_dir, '*'))):
        nm = os.path.basename(d)
        if not glob.glob(os.path.join(d, 'combined_hits_root', '*.root')):
            continue
        try:
            mesh, drift = (int(v) for v in nm.split('_')[-2:])
        except ValueError:
            continue
        E = (drift - mesh) / cfg.DRIFT_GAP_CM
        ok = {'lowfield': nm.startswith('drift') and E <= 200,
              'lowgain': nm.startswith('mesh') and mesh <= 370,
              'nominal-long': nm.startswith('long_run')}[which]
        if ok:
            print(f'  {key} {nm}', flush=True)
            out.append(point_ev(cfg, ct, d, T, z, bigp))
    return cfg, pd.concat(out, ignore_index=True)


def fold(df, la, pitch, nb=10, centre=False):
    """Fractional lattice coordinates of a pitch-scaled lattice -> 2D no-hit map of one cell (rhombus).
    centre=True puts the lattice point (pillar) in the middle of the cell."""
    s = pitch / float(la['pitch'])
    B = np.c_[la['a1'], la['a2']] * s
    f = (np.linalg.solve(B, (df[['x', 'y']].to_numpy() - la['origin']).T).T + (0.5 if centre else 0.0)) % 1.0
    n, xe, ye = np.histogram2d(f[:, 0], f[:, 1], bins=nb, range=[[0, 1], [0, 1]])
    k, _, _ = np.histogram2d(f[:, 0], f[:, 1], bins=nb, range=[[0, 1], [0, 1]], weights=df.nohit.astype(float))
    return n, k


def S_scan(P, nh, kref, p_ref):
    F, sig = s41.fourier(P, nh)
    return s62.pitch_scan(F, sig, kref, p_ref)


def lattice_pts(la, pitch, lo, hi, origin):
    s = pitch / float(la['pitch'])
    a1, a2 = la['a1'] * s, la['a2'] * s
    n = int(np.ceil((hi - lo).max() / pitch)) + 4
    ii = np.arange(-n, n + 1)
    I, J = np.meshgrid(ii, ii)
    L = origin + I.ravel()[:, None] * a1 + J.ravel()[:, None] * a2
    return L[(L > lo - 5).all(1) & (L < hi + 5).all(1)]


OWN = {'det2': lambda: ref_lattice()[0],
       'det4': lambda: dict(np.load(os.path.join(qa.get_config('det4_long3').out_dir('63_lattice_fit'), 'lattice_pad.npz')))}


def cmd_fold(keys, which, out, own=False):
    la0, _, _ = ref_lattice()
    rows = []
    arrays = {}
    fig, axs = plt.subplots(len(keys), 2, figsize=(10, 4.6 * len(keys)), squeeze=False)
    for i, key in enumerate(keys):
        cfg, df = pools(key, which)
        p0 = df.nohit.mean()
        la = OWN[cfg.DET_TAG]() if own else la0
        for j, pitch in enumerate([float(la['pitch']), 4.0] if own else [3.0, 4.0]):
            n, k = fold(df, la, pitch, centre=own)
            arrays[f'{cfg.DET_TAG}_{pitch:.2f}_n'] = n; arrays[f'{cfg.DET_TAG}_{pitch:.2f}_k'] = k
            r = np.divide(k, n, out=np.full(n.shape, np.nan), where=n > 0)
            z = (k - p0 * n) / np.sqrt(np.maximum(n * p0 * (1 - p0), 1e-9))
            ax = axs[i, j]
            im = ax.imshow(100 * r.T, origin='lower', extent=[0, 1, 0, 1], cmap='magma_r',
                           vmin=0, vmax=max(3 * 100 * p0, 5))
            plt.colorbar(im, ax=ax, label='lost muons [%]')
            ax.set(title=f'{cfg.DET_TAG} {which}: fold on {pitch:.2f} mm\n{len(df)} vertical tracks, {100 * p0:.1f} % lost; '
                         f'flat: chi2/ndf {np.nansum(z ** 2):.0f}/{int((n > 0).sum())}', xlabel='lattice coordinate 1', ylabel='lattice coordinate 2')
            from scipy.stats import chi2 as _c2
            ch, nd = float(np.nansum(z ** 2)), int((n > 0).sum())
            rows.append(dict(key=key, det=cfg.DET_TAG, pool=which, pitch=pitch, n=len(df), p0=p0, zmax=z.max(),
                             r_max=np.nanmax(r), chi2=ch, ndf=nd, p_flat=float(_c2.sf(ch, nd))))
    tag = '_own' if own else ''
    fig.tight_layout(); fig.savefig(f'{out}/fold_{which}{tag}.png', dpi=120); plt.close(fig)
    np.savez(f'{out}/fold_{which}{tag}.npz', **arrays)
    R = pd.DataFrame(rows); R.to_csv(f'{out}/fold_{which}{tag}.csv', index=False)
    print(R.to_string())


def cmd_inject(key, which, out, sigma, n_orig=8):
    la, kref, p_ref = ref_lattice()
    cfg, df = pools(key, which)
    P = df[['x', 'y']].to_numpy(); nh0 = df.nohit.to_numpy()
    lo, hi = P.min(0), P.max(0)
    rows = []
    for pitch in (3.0, 4.0):
        cell = pitch ** 2 * np.sqrt(3) / 2
        for r in (0.0, 0.05, 0.08, 0.10, 0.12, 0.15, 0.20, 0.30):
            for it in range(n_orig if r > 0 else 2):
                o = la['origin'] + RNG.uniform(0, pitch, 2)
                L = lattice_pts(la, pitch, lo, hi, o)
                truth = P + sigma * RNG.normal(0, 1, P.shape)
                d = cKDTree(L).query(truth)[0]
                nh = nh0 | (d < r)
                pit, rots, S, thr = S_scan(P, nh, kref, p_ref)
                j = np.argmin(abs(pit - pitch))
                rows.append(dict(key=key, pool=which, pitch=pitch, r=r, area_pct=100 * np.pi * r * r / cell, it=it,
                                 added_pct=100 * (nh.mean() - nh0.mean()), S_at=S[:, j].max(), S_max=S.max(),
                                 pitch_at_max=pit[np.unravel_index(S.argmax(), S.shape)[1]], thr=thr,
                                 seen=bool(S.max() > thr and abs(pit[np.unravel_index(S.argmax(), S.shape)[1]] - pitch) < 0.05)))
                print(rows[-1], flush=True)
    R = pd.DataFrame(rows); R.to_csv(f'{out}/inject_{cfg.DET_TAG}_{which}.csv', index=False)
    g = R.groupby(['pitch', 'r']).agg(area=('area_pct', 'first'), added=('added_pct', 'mean'),
                                      S=('S_at', 'median'), seen=('seen', 'mean')).reset_index()
    txt = [f'{key} {which}: {len(P)} vertical tracks, {100 * nh0.mean():.2f} % lost; pointing sigma {sigma} mm; '
           f'{n_orig} random lattice origins per r; seen = S above the 1 % global threshold at the injected pitch',
           g.to_string(index=False)]
    with open(f'{out}/summary_inject_{cfg.DET_TAG}_{which}.txt', 'w') as f:
        f.write('\n'.join(txt) + '\n')
    print('\n'.join(txt))


def cmd_slices(key, nsl, out):
    la, kref, p_ref = ref_lattice()
    cfg = qa.get_config(key)
    ct = sc.channel_table(cfg); ct.attrs['dead_guard'] = 2.0; ct.attrs['edge_guard'] = 2.0
    T, z, _ = s42.align_series(cfg, ct)
    pil = pmap.load_pillars(cfg.MASK_GBR_PATH)
    bigp = pil[pil.big][['x', 'y']].to_numpy() if len(pil) else np.empty((0, 2))
    df = point_ev(cfg, ct, cfg.sub_run_dir, T, z, bigp).sort_values('ev').reset_index(drop=True)
    rows = []
    for i, idx in enumerate(np.array_split(np.arange(len(df)), nsl)):
        part = df.iloc[idx]
        P = part[['x', 'y']].to_numpy(); nh = part.nohit.to_numpy()
        pit, rots, S, thr = S_scan(P, nh, kref, p_ref)
        j3, j4 = np.argmin(abs(pit - 3.0)), np.argmin(abs(pit - 4.0))
        a, b = np.unravel_index(S.argmax(), S.shape)
        rows.append(dict(key=key, slice=i, n=len(P), lost_pct=100 * nh.mean(), S_max=S.max(), pitch_at_max=pit[b],
                         S_3mm=S[:, j3].max(), S_4mm=S[:, j4].max(), thr=thr))
        print(rows[-1], flush=True)
    R = pd.DataFrame(rows); R.to_csv(f'{out}/slices_{key}.csv', index=False)
    with open(f'{out}/summary_slices_{key}.txt', 'w') as f:
        f.write(f'{key}: {nsl} consecutive slices (event order), vertical interior tracks\n' + R.to_string(index=False) + '\n')
    print(R.to_string(index=False))


def cmd_fitlattice(key, out):
    la, kref, p_ref = ref_lattice()
    cfg = qa.get_config(key)
    ct = sc.channel_table(cfg); ct.attrs['dead_guard'] = 2.0; ct.attrs['edge_guard'] = 2.0
    T, z, _ = s42.align_series(cfg, ct)
    pil = pmap.load_pillars(cfg.MASK_GBR_PATH)
    bigp = pil[pil.big][['x', 'y']].to_numpy() if len(pil) else np.empty((0, 2))
    df = point_ev(cfg, ct, cfg.sub_run_dir, T, z, bigp)
    P = df[['x', 'y']].to_numpy(); nh = df.nohit.to_numpy()
    F, sig = s41.fourier(P, nh)

    def vecs(rot, pitch):
        r = np.radians(rot); R = np.array([[np.cos(r), -np.sin(r)], [np.sin(r), np.cos(r)]])
        return [R @ k * p_ref / pitch for _, k in kref]
    best = (-1, 0, 0)
    for rot in np.arange(-3, 3.001, 0.05):
        for pitch in np.arange(2.95, 3.0501, 0.005):
            S = sum(abs(F(*k)) ** 2 for k in vecs(rot, pitch)) / sig ** 2
            if S > best[0]:
                best = (S, rot, pitch)
    S, rot, pitch = best
    ks = vecs(rot, pitch); f = [F(*k) for k in ks]
    K = np.vstack(ks[:2]); x0 = np.linalg.solve(K, np.array([np.angle(f[0]), np.angle(f[1])]))
    A = 2 * np.pi * np.linalg.inv(K)
    closure = np.degrees(np.angle(f[2] * np.conj(f[0]) * np.conj(f[1])))
    d = cfg.out_dir('63_lattice_fit'); os.makedirs(d, exist_ok=True)
    np.savez(f'{d}/lattice_pad.npz', origin=x0, a1=A[:, 0], a2=A[:, 1], pitch=np.float64(pitch), run_key=key)
    curve = pd.DataFrame([dict(key=key, pitch=p, S=sum(abs(F(*k)) ** 2 for k in vecs(rot, p)) / sig ** 2)
                          for p in np.arange(2.5, 4.501, 0.01)])
    curve.to_csv(f'{d}/pitch_curve_best_rotation.csv', index=False)
    from scipy.stats import gamma
    txt = (f'{key}: {len(P)} vertical tracks, {nh.sum()} lost; best S {S:.1f} at pitch {pitch:.3f} mm, rotation {rot:+.2f} deg '
           f'vs {REF}; per-vector |F|/sigma {[round(abs(v) / sig, 1) for v in f]}, phase closure {closure:+.0f} deg; '
           f'origin (pad frame) {x0.round(2)}; p(S) single trial {gamma(3).sf(S):.1e}, x ~2500 (rot, pitch) trials')
    with open(f'{d}/summary.txt', 'w') as fh:
        fh.write(txt + '\n')
    print(txt, '->', d)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['fold', 'inject', 'slices', 'fitlattice'])
    ap.add_argument('keys', nargs='+')
    ap.add_argument('--pool', default='lowfield', choices=['lowfield', 'lowgain', 'nominal-long'])
    ap.add_argument('--sigma', type=float, default=0.7, help='pointing sigma for the injection [mm]')
    ap.add_argument('--slices', type=int, default=5)
    ap.add_argument('--own-lattice', action='store_true', help='fold: each chamber on its own fitted lattice, pillar centred')
    a = ap.parse_args()
    det = qa.get_config(a.keys[0]).DET_TAG
    out = os.path.join(qa.ANALYSIS_ROOT, det if a.cmd != 'fold' else 'det4', '63_pillar_fold_sensitivity')
    os.makedirs(out, exist_ok=True)
    if a.cmd == 'fold':
        cmd_fold(a.keys, a.pool, out, own=a.own_lattice)
    elif a.cmd == 'inject':
        cmd_inject(a.keys[0], a.pool, out, a.sigma)
    elif a.cmd == 'slices':
        cmd_slices(a.keys[0], a.slices, out)
    else:
        for k in a.keys:
            cmd_fitlattice(k, out)
    print('->', out)


if __name__ == '__main__':
    main()
