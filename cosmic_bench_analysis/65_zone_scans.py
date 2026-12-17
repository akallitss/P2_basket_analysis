#!/usr/bin/env python3
"""65_zone_scans.py -- efficiency per mask zone vs mesh and drift voltage for a V3B_final chamber (det6).

Closest hit within 20 mm of the M3 track, track >= 2 mm inside a live read pad tile, spark windows removed for all triggers
(p2_sparks, 17 Dec 2026), noisy pads kept, no accidental subtraction. Pad->M3 transform fitted once on the long run (trim 15 mm).
Dead pads and plane z from the long-run key. Third panel: efficiency in 2 min steps through one drift point, with the mesh
current. Output: <long run>/65_zone_scans/{zones.csv,timeline.csv,zone_scans.png}

Usage: python3 65_zone_scans.py [det6_long1] [--timeline drift_scan_det6_410_510]
"""
import argparse, contextlib, copy, glob, io, os, re
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import uproot
from scipy.spatial import cKDTree
import p2_qa_config as qa, p2_align as pa, p2_sparks as ps, std_census as sc

ap = argparse.ArgumentParser(); ap.add_argument('key', nargs='?', default='det6_long1')
ap.add_argument('--timeline', default='drift_scan_det6_410_510'); a = ap.parse_args()
cfg = qa.get_config(a.key); out = cfg.out_dir('65_zone_scans'); run = os.path.dirname(cfg.sub_run_dir)
pads = pd.read_csv(qa.MAP_CSV_PATH).drop_duplicates('channel_id').set_index('channel_id')
tree = cKDTree(pads[['pad_cx', 'pad_cy']].values); z = cfg.det_plane_z()
dead = set(map(tuple, cfg.DEAD_CHANNELS))
zone = {n: (qa.mask_zone(n) or {}) for n in range(1, 11)}


def load(sub):
    c = copy.copy(cfg); c.SUB_RUN = sub
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        w, _, h, ep, _ = sc.load_inputs(c)
    h['cid'] = sc.declared_cid(h)
    return c, w, h[h.cid.isin(pads.index)], ep


c, wiring, h, ep = load(cfg.SUB_RUN)
l = h.loc[h.groupby('eventId').amplitude.idxmax()]
m = ep.merge(pd.DataFrame(dict(eventId=l.eventId.values, xp=pads.loc[l.cid, 'pad_cx'].values, yp=pads.loc[l.cid, 'pad_cy'].values)), on='eventId')
x, y = pa.project_to_z(m, z); T = pa.fit_transform(x, y, m.xp.values, m.yp.values, trim_mm=15)
live = set()
for (feu, dc), (n, half) in wiring.items():
    w = np.arange(64)
    live |= {int(q) for q, ch in zip(sc.cid_of(n, half, w, 'reverse'), (dc - 1) * 64 + w) if (feu, int(ch)) not in dead}


def tracks(h, ep):
    X, Y = sc.m3_to_pad(T, *pa.project_to_z(ep, z)); p = sc.core_pad(X, Y, pads, tree, 2.)
    t = pd.DataFrame(dict(eventId=ep.eventId.values, pad=p, X=X, Y=Y)); t = t[t.pad.isin(live)].copy()
    j = h[['eventId', 'cid', 'amplitude']].merge(t, on='eventId')
    d = np.hypot(pads.loc[j.cid, 'pad_cx'].values - j.X, pads.loc[j.cid, 'pad_cy'].values - j.Y)
    t['found'] = t.eventId.isin(set(j.eventId[d < 20])); t['conn'] = t.pad // 128 + 1
    t['zone'] = [zone[n].get('zone', zone[n].get('id', (n + 1) // 2)) for n in t.conn]
    t = t.merge(j[j.cid == j.pad].groupby('eventId').amplitude.max().rename('amp'), on='eventId', how='left')
    return t


rows = []
for d in sorted(os.listdir(run)):
    if not glob.glob(f'{run}/{d}/combined_hits_root/*.root'): continue
    v = re.search(r'_(\d+)_(\d+)$', d); t = tracks(*(load(d)[2:])) if d != cfg.SUB_RUN else tracks(h, ep)
    for k, g in [('all', t)] + list(t.groupby('zone')):
        e = g.found.mean(); rows.append(dict(sub_run=d, mesh=int(v[1]), drift=int(v[2]), zone=k, n=len(g), eff=e, err=np.sqrt(max(e * (1 - e), 1 / len(g)) / len(g)), amp_med=g.amp.median()))
R = pd.DataFrame(rows); R.to_csv(f'{out}/zones.csv', index=False)
# timeline (no spark veto)
c = copy.copy(cfg); c.SUB_RUN = a.timeline; keep = ps.SparkVeto.from_cfg
ps.SparkVeto.from_cfg = classmethod(lambda cls, cfg: type('N', (), dict(vetoed_ids_from_hits=lambda s, *q, **k: set()))())
_, _, hh, ee = load(a.timeline); ps.SparkVeto.from_cfg = keep
t = tracks(hh, ee); et = pa.load_event_times(c.m3_tracking_dir); t = t.merge(et, on='eventId'); t['b'] = (t.t_sec // 120).astype(int)
hv = ps.load_hv(c.hv_monitor_csv, cfg.SPARK_CHANNEL); hb = hv.groupby((hv.t // 120).astype(int)).imon.mean()
tl = t.groupby('b').found.agg(['size', 'mean']).rename(columns={'size': 'n', 'mean': 'eff'}); tl['imon'] = hb; tl.to_csv(f'{out}/timeline.csv')

col = {1: '#4269d0', 2: '#efb118', 4: '#ff725c', 5: '#3ca951', 'all': 'k'}
def name(k):
    if k == 'all': return 'all read pads'
    n = [n for n in zone if (n + 1) // 2 == k]; q = zone[n[0]]
    return f"zone {k} (c{n[0]}-{n[1]}): {q.get('lattice','?')} {q.get('pitch_mm', float('nan')):.2f} mm" + (', mesh detached' if k in (3, 4) else '')
fig, ax = plt.subplots(1, 3, figsize=(19, 5.8))
for A, sel, xx, lab in ((ax[0], R.sub_run.str.startswith('mesh') | R.sub_run.str.startswith('drift_scan') & (R.drift == 710), 'mesh', 'mesh voltage [V]  (drift = mesh + 300 V)'), (ax[1], R.sub_run.str.startswith('drift'), 'drift', 'drift voltage [V]  (mesh 410 V)')):
    for k, g in R[sel].groupby('zone', sort=False):
        g = g.sort_values(xx); A.errorbar(g[xx], g.eff, g.err, fmt='o-', ms=4, lw=1.3, color=col.get(k), label=name(k))
    A.set(xlabel=lab, ylabel='efficiency', ylim=(0, 1.02)); A.grid(alpha=.3)
ax[0].legend(fontsize=9, loc='lower right')
A = ax[2]; tt = tl.index * 2 + 1; A.errorbar(tt, tl.eff, np.sqrt(tl.eff * (1 - tl.eff) / tl.n), fmt='o-', color='k'); A.set(xlabel='minutes in the sub-run', ylabel='efficiency (all read pads)', ylim=(0, 1.02), title=a.timeline + ': fixed voltages'); A.grid(alpha=.3)
B = A.twinx(); B.plot(tt, tl.imon, 's--', color='#ff725c', ms=4); B.set_ylabel('mean mesh current [uA]', color='#ff725c'); B.set_ylim(0, 1)
plt.tight_layout(); plt.savefig(f'{out}/zone_scans.png', dpi=110)
print(R[R.sub_run.isin([cfg.SUB_RUN, 'alignment_det6_410_710'])].round(3).to_string()); print(R.pivot_table(index=['mesh', 'drift'], columns='zone', values='eff').round(2).to_string())
print('corr eff-imon', tl.eff.corr(tl.imon)); print(out)
