#!/usr/bin/env python3
"""Figures of the weekly deck "P2 pre-production chambers: measurements and analysis pipeline" (Dec 2026).

Sources: scan efficiencies of det1/det3/det5 = STD-v1 re-run of 7 Dec (RERUN_STD_V1_20261207.md, eff_reco,
no accidental subtraction); det2 = stage 11/16 tables of 26 Nov; det4 = stage 11/16 tables of the
12-8-26 series (9 Dec), surfaces from det4_long3 (24 h, 10 Dec); maps = 49_deform_decomposition/pads.csv of
det1_long5, det2_long_repos, det5_long1 (8 Dec, DEFORM_det1_det5_20261208.md).
Usage: python make_figs_overview.py FIGDIR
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

OUT = sys.argv[1].rstrip('/') if len(sys.argv) > 1 else '.'
os.makedirs(OUT, exist_ok=True)
A = qa.ANALYSIS_ROOT
COL = {'det1': '#257de0', 'det2': '#e50019', 'det3': '#8a8a8a', 'det4': '#e8a33d', 'det5': '#2e8b3e'}
plt.rcParams.update({'font.size': 15, 'font.family': 'DejaVu Sans', 'axes.spines.top': False,
                     'axes.spines.right': False})
GRID = '#e6e6e6'

# ------------------------------------------------------------------ scans
MESH = {
    'det1': ([355, 360, 365, 370, 375, 380, 385, 390, 395, 400, 405, 410, 415, 420, 425, 430],
             [76.7, 83.5, 86.1, 90.0, 90.6, 92.8, 94.1, 94.6, 95.5, 96.2, 96.4, 97.0, 96.7, 97.1, 97.3, 97.7]),
    'det5': ([350, 360, 370, 380, 390, 400, 410, 420], [54.6, 70.0, 80.6, 90.0, 92.5, 94.6, 95.8, 96.5]),
}
DRIFT = {   # (mesh, drift voltages, eff, gap mm for the field axis)
    'det1': (415, [465, 515, 565, 615, 665, 715, 765, 815, 865, 915, 965],
             [89.8, 94.4, 95.3, 96.5, 97.1, 96.3, 96.8, 97.4, 97.2, 96.5, 96.9], 4.2),   # gap: stage 50 (0.8 % water)
    'det3': (420, [470, 520, 570, 620, 670, 720, 770, 820, 870, 900],
             [80.9, 91.5, 93.9, 95.5, 93.7, 94.2, 92.3, 94.2, 95.6, 94.9], 4.0),   # gap not measured: 4 mm design
    'det5': (420, [520, 570, 620, 670, 720, 770, 820], [88.2, 95.0, 95.1, 95.3, 96.1, 96.2, 95.6], 6.4),   # gap: stage 58 (6.0-6.75)
}
d2 = f'{A}/det2/p2_det2_alignment_mesh_drift_scan_long_run_430_11-24-26'
m2 = pd.read_csv(f'{d2}/mesh_scan/11_hv_scan_efficiency/efficiency_vs_hv_without_connectors_1_10_spark_vetoed.csv')
MESH['det2'] = (m2.hv.tolist(), (100 * m2.eff_reco).tolist())
r2 = pd.read_csv(f'{d2}/drift_scan/16_drift_scan_efficiency/efficiency_vs_drift_without_connectors_1_10_spark_vetoed.csv')
r2 = r2[r2.drift > r2.mesh]
DRIFT['det2'] = (430, r2.drift.tolist(), (100 * r2.eff_reco).tolist(), 4.4)   # nominal zone, stage 50
# det4 12-8-26 series (P1, det2's place and cabling minus c2/c7), STD-v1, same stage-11/16 tables as det2.
d4 = f'{A}/det4/p2_det4_alignment_mesh_drift_scan_long_run_430_12-8-26'
m4 = pd.read_csv(f'{d4}/mesh_scan/11_hv_scan_efficiency/efficiency_vs_hv_without_connectors_1_2_7_10_spark_vetoed.csv')
MESH['det4'] = (m4.hv.tolist(), (100 * m4.eff_reco).tolist())
r4 = pd.read_csv(f'{d4}/drift_scan/16_drift_scan_efficiency/efficiency_vs_drift_without_connectors_1_2_7_10_spark_vetoed.csv')
ZERO4 = 100 * r4.loc[r4.drift == r4.mesh, 'eff_reco'].iloc[0]   # the zero-field point (drift = mesh)
r4 = r4[r4.drift > r4.mesh]
DRIFT['det4'] = (430, r4.drift.tolist(), (100 * r4.eff_reco).tolist(), 5.6)   # stage 50 (5.0-6.5)

fig, ax = plt.subplots(1, 2, figsize=(15, 5.6))
for d in ('det1', 'det2', 'det4', 'det5'):
    x, y = MESH[d]
    ax[0].errorbar(x, y, 0.5, fmt='o-', color=COL[d], ms=6, lw=1.6, label=d)
ax[0].set(xlabel='mesh voltage [V]', ylabel='efficiency [%]', ylim=(50, 100),
          title='Mesh scans (drift field fixed)')
for d in ('det1', 'det2', 'det3', 'det4', 'det5'):
    m, x, y, g = DRIFT[d]
    E = (np.array(x) - m) / (g / 10)
    ax[1].errorbar(E, y, 0.5, fmt='o-', color=COL[d], ms=6, lw=1.6,
                   label=f'{d} (mesh {m} V, gap {g:g} mm' + (', design)' if d == 'det3' else ')'))
ax[1].set(xlabel='drift field = (V_drift - V_mesh) / measured gap [V/cm]', ylabel='efficiency [%]', ylim=(78, 100),
          title='Drift scans (mesh fixed)')
ax[1].annotate(f'det4 at zero drift field: {ZERO4:.0f} %', xy=(0.33, 0.52), xycoords='axes fraction',
               color=COL['det4'], fontsize=12)
for a in ax:
    a.grid(color=GRID); a.legend(frameon=False, fontsize=12, loc='lower right')
fig.tight_layout(); fig.savefig(f'{OUT}/scans.png', dpi=160); plt.close(fig)

# ------------------------------------------------------------------ maps
KEYS = {'det1': 'det1_long5', 'det2': 'det2_long_repos', 'det4': 'det4_long3', 'det5': 'det5_long1'}
NUM = []
for d, k in KEYS.items():
    P = pd.read_csv(qa.get_config(k).out_dir('49_deform_decomposition') + '/pads.csv')
    P = P[P.gap.notna()]
    rel = P.gap / P.gap.median()
    fig, ax = plt.subplots(1, 3, figsize=(16.5, 4.9))
    for a, v, cm, lo, hi, ttl in (
            (ax[0], rel, 'viridis', 0.80, 1.25, 'drift gap / chamber median'),
            (ax[1], P.lnG, 'coolwarm', -0.6, 0.6, 'intrinsic gain  ln(G / median)'),
            (ax[2], P.S, 'PuOr_r', -30, 30, 'ion-tail term S [ns]')):
        sc = a.scatter(P.pad_cx, P.pad_cy, c=v, cmap=cm, vmin=lo, vmax=hi, s=22, marker='s', lw=0)
        a.set_aspect('equal'); a.set_title(ttl, fontsize=15)
        a.set_xticks([]); a.set_yticks([])
        for s in a.spines.values():
            s.set_visible(False)
        fig.colorbar(sc, ax=a, fraction=0.04, pad=0.02)
    fig.tight_layout(); fig.savefig(f'{OUT}/maps_{d}.png', dpi=160); plt.close(fig)
    NUM.append(f'{d}: pads {len(P)}, gap median {P.gap.median():.2f} mm, rel 5-95 % {rel.quantile(.05):.3f}-'
               f'{rel.quantile(.95):.3f}, lnG robust sd {1.4826 * np.nanmedian(np.abs(P.lnG - P.lnG.median())):.3f}, '
               f'r(S, lnG) {P[["S", "lnG"]].corr().iloc[0, 1]:+.2f}')

with open(f'{OUT}/numbers.txt', 'w') as fh:
    fh.write('\n'.join(NUM) + '\n')
print('\n'.join(NUM))

# ------------------------------------------------------------------ efficiency and timing surfaces (stages 06, 19)
import glob  # noqa: E402
SURF = []
SURF_KEYS = dict(KEYS)
for d, k in SURF_KEYS.items():
    b = qa.get_config(k).OUT_BASE
    fe = [f for f in glob.glob(f'{b}/06_efficiency/efficiency_map_sliding_*_spark_vetoed.npz')
          if not (d == 'det1' and '_1_10_' in f)][0]
    print(d, os.path.basename(fe))
    ft = [f for f in glob.glob(f'{b}/19_timing_surface/timing_surface_*_spark_vetoed.csv')][0]
    import p2_study_cache as sc
    from scipy.spatial import cKDTree
    fr = fe.replace('efficiency_map_sliding_', 'ray_hit_miss_list_').replace('.npz', '.csv')
    Rr = pd.read_csv(fr, usecols=['in_active', 'pad_idx', 'within'])
    Rr = Rr[Rr.in_active]
    ct = sc.channel_table(qa.get_config(k)); padc = ct[ct['mapped']].drop_duplicates('channel_id')
    den = np.bincount(Rr.pad_idx, minlength=len(padc)).astype(float)
    num = np.bincount(Rr.pad_idx[Rr.within], minlength=len(padc)).astype(float)
    xy = padc[['pad_cx', 'pad_cy']].to_numpy()
    nb = cKDTree(xy).query_ball_point(xy, 18.0)
    Ns = np.array([num[i].sum() for i in nb]); Ds = np.array([den[i].sum() for i in nb])
    live = den > 0
    eff = np.where(live & (Ds >= 100), 100 * Ns / np.maximum(Ds, 1), np.nan)
    T = pd.read_csv(ft); T = T[T.n >= 30]
    t0 = T.median_ns.median()
    fig, ax = plt.subplots(1, 3, figsize=(16.5, 4.9))
    sc0 = ax[0].scatter(xy[:, 0], xy[:, 1], c=eff, cmap='RdYlGn', vmin=88, vmax=100, s=22, marker='s', lw=0)
    ax[0].scatter(xy[~live, 0], xy[~live, 1], c='#bdbdbd', s=22, marker='s', lw=0)
    ax[0].set_title('efficiency [%] (sliding 18 mm)', fontsize=15)
    fig.colorbar(sc0, ax=ax[0], fraction=0.04, pad=0.02)
    for a, v, cm, lo, hi, ttl in ((ax[1], T.median_ns - t0, 'RdBu_r', -15, 15, 'median peak time - chamber [ns]'),
                                  (ax[2], T.sigma_ns, 'viridis', 15, 40, 'time spread per pad (sigma) [ns]')):
        sc = a.scatter(T.pad_cx, T.pad_cy, c=v, cmap=cm, vmin=lo, vmax=hi, s=22, marker='s', lw=0)
        a.set_title(ttl, fontsize=15); fig.colorbar(sc, ax=a, fraction=0.04, pad=0.02)
    for a in ax:
        a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
        for s in a.spines.values():
            s.set_visible(False)
    fig.tight_layout(); fig.savefig(f'{OUT}/surf_{d}.png', dpi=160); plt.close(fig)
    ev = eff[np.isfinite(eff)]
    SURF.append(f'{d}: eff per pad (sliding 18 mm, {os.path.basename(fr)}): 5-95 % {np.percentile(ev, 5):.1f}-{np.percentile(ev, 95):.1f} %, '
                f'{int(den.sum())} tracks in the live area, {int((~live).sum())} pads outside it (grey); timing {os.path.basename(ft)}: {len(T)} pads, median {t0:.1f} ns, '
                f'rms of pad medians {T.median_ns.std():.1f} ns, sigma median {T.sigma_ns.median():.1f} ns')
with open(f'{OUT}/numbers.txt', 'a') as fh:
    fh.write('\n'.join(SURF) + '\n')
print('\n'.join(SURF))

# ------------------------------------------------------------------ gas: pad-pair drift time vs drift field (stage 50)
sys.path.insert(0, os.path.join(HERE, '..', '..', 'gas_studies', 'water_scan'))
import analyze_water as aw  # noqa: E402
gas = aw.load_gases()
tabs = sorted([(f, gas[kk]) for kk, f in aw.FAMILIES['h2o'] if kk in gas], key=lambda t: t[0])
# (scan key, zone, best fit at kappa 0.76 from the stage-50 summary: water %, gap mm)
G50 = {'det1': ('det1_initial1', 'all', 0.80, 4.2), 'det2': ('det2_initial2', 'nominal', 0.60, 4.4),
       'det4': ('det4_initial3', 'all', 0.35, 5.6),
       'det5': ('det5_initial1', 'all', 1.5, 6.75)}   # det5: stage 58 joint fit (stage 50 alone: 5 points, 6-9 mm)
fig, ax = plt.subplots(figsize=(8.6, 5.6))
for d, (sk, zn, fw, gp) in G50.items():
    c = qa.get_config(sk)
    D = pd.read_csv(os.path.abspath(os.path.join(c.OUT_BASE, '..', '50_deform_scan_microtpc', 'D_vs_dV.csv')))
    D = D[(D.zone == zn) & D.D.notna() & (D.dV > 20)]
    ax.errorbar(D.dV, 2 * D.D / 0.76, 2 * np.hypot(D.e, 2.0) / 0.76, fmt='o', color=COL[d], ms=7,
                label=f'{d}: {fw:g} % water, {gp:g} mm')
    gm = aw.GasModel.mix(tabs, fw)
    xx = np.linspace(40, max(560, D.dV.max() + 20), 200)
    ax.plot(xx, (gp / 10) / gm.v(xx / (gp / 10)), '-', color=COL[d], lw=1.5)
gm0 = aw.GasModel.mix(tabs, 0.0)
ax.plot(xx, 0.4 / gm0.v(xx / 0.4), ':', color='#5c5c5c', lw=1.5, label='dry gas, 4 mm')
ax.set(yscale='log', xlabel='drift voltage minus mesh voltage [V]', ylabel='drift time from pad pairs [ns]',
       title='Drift time vs drift voltage, Magboltz + water fits')
ax.grid(color=GRID, which='both'); ax.legend(frameon=False, fontsize=12)
fig.tight_layout(); fig.savefig(f'{OUT}/gas_fits.png', dpi=160); plt.close(fig)

# ------------------------------------------------------------------ amplification gap: ion tail vs gain (stages 49, 54)
fig, ax = plt.subplots(figsize=(8.0, 5.6))
ax.axhspan(-43, -33, color='#d9d9d9', label='prediction if the whole gain map\nwere amplification gap (stage 54)')
for i, (d, m, e) in enumerate((('det1', -42, 7), ('det2', -16, 5), ('det4', -13, 5), ('det5', -3, 8))):
    ax.errorbar(i, m, e, fmt='o', color=COL[d], ms=11, lw=2.2, capsize=6)
ax.axhline(0, color='#5c5c5c', lw=1)
ax.set(xticks=[0, 1, 2, 3], xticklabels=['det1', 'det2', 'det4', 'det5'], xlim=(-0.6, 3.6), ylim=(-60, 15),
       ylabel='ion-tail term S per e-fold of gain [ns]', title='Does the pulse get shorter where the gain is high?')
ax.grid(color=GRID, axis='y'); ax.legend(frameon=False, fontsize=12, loc='lower right')
fig.tight_layout(); fig.savefig(f'{OUT}/ampgap_test.png', dpi=160); plt.close(fig)

# ------------------------------------------------------------------ det4 vs det2 at low drift field (stage 16 tables, measured gaps)
fig, ax = plt.subplots(1, 2, figsize=(15, 5.4))
for d, t, g in (('det2', pd.read_csv(f'{d2}/drift_scan/16_drift_scan_efficiency/efficiency_vs_drift_without_connectors_1_10_spark_vetoed.csv'), 4.4),
                ('det4', pd.read_csv(f'{d4}/drift_scan/16_drift_scan_efficiency/efficiency_vs_drift_without_connectors_1_2_7_10_spark_vetoed.csv'), 5.6)):
    t = t.copy(); t['dV'] = t.drift - t.mesh; t = t[t.dV > 0]
    E = t.dV / (g / 10)
    ref = t[(t.dV >= 300) & (t.dV <= 500)].amp_median.median()
    ax[0].plot(E, t.amp_median / ref, 'o-', color=COL[d], ms=6, lw=1.6,
               label=f'{d} (gap {g:g} mm): plateau {ref:.0f} ADC')
    ax[1].plot(E, 100 * t.eff_reco, 'o-', color=COL[d], ms=6, lw=1.6, label=f'{d} (gap {g:g} mm)')
    NUM.append(f'lowfield {d}: ' + ', '.join(f'{e:.0f} V/cm {a:.2f} {100 * f:.1f}%' for e, a, f in
                                            zip(E[:4], (t.amp_median / ref)[:4], t.eff_reco[:4])))
ax[0].set(xlim=(0, 1250), ylim=(0, 1.3), xlabel='drift field [V/cm] (measured gap)',
          ylabel='median amplitude / its plateau', title='Charge kept at low field (same mesh 430 V)')
ax[1].set(xlim=(0, 1250), ylim=(60, 100), xlabel='drift field [V/cm] (measured gap)', ylabel='efficiency [%]',
          title='Efficiency')
for a in ax:
    a.grid(color=GRID); a.legend(frameon=False, fontsize=12, loc='lower right')
fig.tight_layout(); fig.savefig(f'{OUT}/lowfield_det2_det4.png', dpi=160); plt.close(fig)
with open(f'{OUT}/numbers.txt', 'a') as fh:
    fh.write('\n'.join(n for n in NUM if n.startswith('lowfield')) + '\n')
print('\n'.join(n for n in NUM if n.startswith('lowfield')))

# ------------------------------------------------------------------ det4 pillars at low field (stage 62, 14 Dec): lattice power vs pitch
L62 = {'det2': f'{A}/det2/p2_det2_alignment_mesh_drift_scan_long_run_430_11-24-26/62_lowfield_lattice_det2_initial2',
       'det4': f'{A}/det4/p2_det4_alignment_mesh_drift_scan_long_run_430_12-8-26/62_lowfield_lattice_det4_initial3'}
fig, ax = plt.subplots(1, 2, figsize=(15, 5.2), sharey=True)
for a, pool, ttl in ((ax[0], 'drift', 'Drift field < 200 V/cm (mesh 430 V)'), (ax[1], 'mesh', 'Low gain: mesh 340-370 V')):
    thr = None
    for d in ('det2', 'det4'):
        p = pd.read_csv(f'{L62[d]}/pitch_scan.csv')
        p = p[p.pool == pool]
        a.plot(p.pitch, p.S_max_over_rot, color=COL[d], lw=2, label=f'{d}')
        thr = p.thr_1pc_global.iloc[0]
    a.axhline(thr, color='#555555', ls=':', lw=1.3, label='1 % false-alarm level (whole scan)')
    a.axvline(3.0, color='#9c9c9c', ls='--', lw=1); a.axvline(4.0, color='#9c9c9c', ls='--', lw=1)
    a.text(3.02, 135, 'det2 lattice\n3.0 mm', fontsize=11, color='#555555', va='top')
    a.text(4.02, 135, 'Gerber\n4.0 mm', fontsize=11, color='#555555', va='top')
    a.set(xlabel='pitch of a triangular pillar lattice [mm]', title=ttl, ylim=(0, 140), xlim=(2.5, 4.5))
    a.grid(color=GRID); a.legend(frameon=False, fontsize=12, loc='center right')
ax[0].set_ylabel('lattice power in the lost muons')
fig.tight_layout(); fig.savefig(f'{OUT}/lowfield_lattice.png', dpi=160); plt.close(fig)

# ------------------------------------------------------------------ det2 pillar shadow vs drift field, 4 mm vs measured 4.4 mm (stage 42)
S42 = f'{A}/det2/p2_det2_long_run_430_repositioned_11-25-26/42_pillar_shadow_vs_field_det2_initial2'
fig, ax = plt.subplots(figsize=(9, 5.2))
for path, lab, col, mk in ((S42 + '_gap4mm_20261127', 'fields on 4 mm (27 Nov)', '#9c9c9c', 's'),
                           (S42, 'fields on the measured 4.4 mm (14 Dec)', COL['det2'], 'o')):
    r = pd.read_csv(f'{path}/shadow_vs_field.csv')
    r = r[(r.th_lo == 0) & (r.kind == 'drift')]
    ax.errorbar(r.x, r.r_eff, [r.r_eff - r.r_lo, r.r_hi - r.r_eff], fmt=mk + '-', color=col, ms=7, lw=1.6, label=lab)
ax.axhline(0.4, color='#555555', ls=':', lw=1.2, label='drawn pillar radius 0.40 mm')
ax.set(xlabel='drift field [V/cm] (bin centres, 200 V/cm bins)', ylabel='effective dead radius [mm]', ylim=(0, 0.8),
       title='det2 small-pillar shadow, vertical tracks (24 Nov scans)')
ax.grid(color=GRID); ax.legend(frameon=False, fontsize=12)
fig.tight_layout(); fig.savefig(f'{OUT}/shadow_vs_field_det2.png', dpi=160); plt.close(fig)
print('lowfield_lattice.png, shadow_vs_field_det2.png')
