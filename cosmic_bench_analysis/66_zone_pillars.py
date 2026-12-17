#!/usr/bin/env python3
"""66_zone_pillars.py -- can the pillar zones of a V3B_final chamber (det6) be seen in the tracks, and what do they cost?

 1 dead area per zone from the Gerbers, sampled inside the pad tiles: V3B_final, Saclay V1 as drawn (0.8 mm on 4.0 mm), Saclay as
   MEASURED on det2/det4 (0.8 mm drawn on a 3.0 mm hex lattice, CLAUDE.md sec. 1), CERN (0.5 mm on 2.0 mm square).
   Small pillars, big pillars and zone walls (1.0 mm, V3B_final) separately. Geometric numbers, not efficiency losses.
 2 sliding efficiency and amplitude map (pad frame) with the zone borders.
 3 pillar search: excess of no-hit tracks near the V3B_final pillar positions, film shift (common to all zones) scanned over
   +-3 mm; significance from shuffling hit/miss inside each connector half (same scan, so look-elsewhere is included).
 4 control: same connectors on chambers with one pattern everywhere.
Tracks: >= 2 mm inside a live read pad, closest hit < 20 mm, spark windows removed, long run + every point at mesh 410 V and
drift >= 585 V (sample 'nominal'), mesh 340-370 V (sample 'low gain'). Output <long run>/66_zone_pillars/.
"""
import contextlib, copy, glob, io, json, os, re, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import p2_qa_config as qa, p2_align as pa, p2_mapping as pmap, std_census as sc

KEY = sys.argv[1] if len(sys.argv) > 1 else 'det6_long1'
rng = np.random.default_rng(17); cfg = qa.get_config(KEY); out = cfg.out_dir('66_zone_pillars'); run = os.path.dirname(cfg.sub_run_dir)
pads = pd.read_csv(qa.MAP_CSV_PATH).drop_duplicates('channel_id').set_index('channel_id')
tree = cKDTree(pads[['pad_cx', 'pad_cy']].values)
zid = lambda cid: ((np.asarray(cid) // 128) // 2) + 1
Z = {z['zone']: z for z in json.load(open(qa.MASK_ZONES_V3B_FINAL))['zones']}
log = open(f'{out}/summary.txt', 'w')
def say(*a): print(*a, flush=True); print(*a, file=log, flush=True)


def load(c, sub):
    c = copy.copy(c); c.SUB_RUN = sub
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        w, _, h, ep, _ = sc.load_inputs(c)
    h['cid'] = sc.declared_cid(h)
    for (n, half), st in (c.STRATEGY_OVERRIDES or {}).items():
        k = (h.wN == n) & (h.wH == half); h.loc[k, 'cid'] = sc.cid_of(n, half, h.loc[k, 'within'].to_numpy(), st)
    return w, h[h.cid.isin(pads.index)], ep


def fit(c, h, ep):
    l = h.loc[h.groupby('eventId').amplitude.idxmax()]; z = c.det_plane_z()
    m = ep.merge(pd.DataFrame(dict(eventId=l.eventId.values, xp=pads.loc[l.cid, 'pad_cx'].values, yp=pads.loc[l.cid, 'pad_cy'].values)), on='eventId')
    x, y = pa.project_to_z(m, z); return pa.fit_transform(x, y, m.xp.values, m.yp.values, trim_mm=15)


def live_pads(c, w):
    dead = set(map(tuple, c.DEAD_CHANNELS)); L = set(); a = np.arange(64)
    for (feu, dc), (n, half) in w.items():
        if n in c.DEAD_CONNECTORS: continue
        st = (c.STRATEGY_OVERRIDES or {}).get((n, half), 'reverse')
        L |= {int(q) for q, ch in zip(sc.cid_of(n, half, a, st), (dc - 1) * 64 + a) if (feu, int(ch)) not in dead}
    return L


def tracks(c, T, live, h, ep, margin=2.):
    z = c.det_plane_z(); X, Y = sc.m3_to_pad(T, *pa.project_to_z(ep, z)); p = sc.core_pad(X, Y, pads, tree, margin)
    f = (ep.Z_Up - ep.Z_Down).to_numpy(); ang = np.degrees(np.arctan(np.hypot(ep.X_Up - ep.X_Down, ep.Y_Up - ep.Y_Down).to_numpy() / np.abs(f)))
    t = pd.DataFrame(dict(eventId=ep.eventId.values, pad=p, X=X, Y=Y, ang=ang)); t = t[t.pad.isin(live)].copy()
    j = h[['eventId', 'cid', 'amplitude']].merge(t, on='eventId')
    d = np.hypot(pads.loc[j.cid, 'pad_cx'].values - j.X, pads.loc[j.cid, 'pad_cy'].values - j.Y)
    t['found'] = t.eventId.isin(set(j.eventId[d < 20])); t['any'] = t.eventId.isin(set(h.eventId))
    t = t.merge(j[j.cid == j.pad].groupby('eventId').amplitude.max().rename('amp'), on='eventId', how='left')
    t['zone'] = zid(t.pad); t['conn'] = t.pad // 128 + 1; t['half'] = t.pad // 64
    return t


# ---------------------------------------------------------------- 1 dead area
def walls(gbr):
    """Straight strokes >= 5 mm long inside the fan (zone walls), as (x1,y1,x2,y2,width)."""
    ap, w, cur, S = {}, 0, None, []
    for L in open(gbr, errors='replace'):
        m = re.search(r'%ADD(\d+)C,([\d.]+)', L)
        if m: ap[int(m[1])] = float(m[2]); continue
        m = re.match(r'^D(\d+)\*', L)
        if m: w = ap.get(int(m[1]), 0); continue
        m = re.match(r'^(?:G0[123])?X(-?\d+)Y(-?\d+)(I-?\d+J-?\d+)?D0([12])\*', L)
        if not m: continue
        p = (int(m[1]) * 1e-6, int(m[2]) * 1e-6)
        if m[4] == '1' and not m[3] and cur is not None and w > 0: S.append((*cur, *p, w))
        cur = p
    return np.array(S).reshape(-1, 5)


n_mc = 1_500_000; lo, hi = pads[['pad_cx', 'pad_cy']].min() - 10, pads[['pad_cx', 'pad_cy']].max() + 10
P = rng.uniform(lo, hi, (n_mc, 2)); pc = sc.core_pad(P[:, 0], P[:, 1], pads, tree, 0.); P, pc = P[pc >= 0], pc[pc >= 0]; pz = zid(pc)
V1, CE, V3 = (pmap.load_pillars(q) for q in (qa.MASK_GBR_PATH, qa.MASK_GBR_CERN, qa.MASK_GBR_V3B_FINAL))
a_ = np.arange(-260, 260); I, J = np.meshgrid(a_, a_); H = np.column_stack([(3.0 * (I + .5 * J)).ravel(), (3.0 * np.sqrt(3) / 2 * J).ravel()]) + [330, 250]
rows = []
def cover(name, small, grow, big=None, W=None):
    d, i = cKDTree(small[:, :2]).query(P); s = d < small[i, 2] + grow / 2
    b = np.zeros(len(P), bool) if big is None else cKDTree(big[:, :2]).query(P)[0] < big[0, 2]
    v = np.zeros(len(P), bool)
    if W is not None:
        for x1, y1, x2, y2, w in W:
            u = np.array([x2 - x1, y2 - y1]); L2 = u @ u; tt = np.clip(((P - [x1, y1]) @ u) / L2, 0, 1); v |= np.hypot(*(P - [x1, y1] - tt[:, None] * u).T) < w / 2
    for z in (1, 2, 3, 4, 5, 'all'):
        k = np.ones(len(P), bool) if z == 'all' else pz == z
        rows.append(dict(mask=name, zone=z, small=100 * s[k].mean(), big=100 * (b & ~s)[k].mean(), wall=100 * (v & ~s & ~b)[k].mean(), total=100 * (s | b | v)[k].mean()))
arr = lambda q, big: q[q.big == big][['x', 'y', 'r']].to_numpy(float)
W3 = walls(qa.MASK_GBR_V3B_FINAL); Ln = np.hypot(W3[:, 2] - W3[:, 0], W3[:, 3] - W3[:, 1]); V1w = walls(qa.MASK_GBR_PATH)
# each zone wall = a 1.0 mm wide outline stroked with a 0.5 mm pen: two parallel ~481 mm lines that V1 does not have. Keep the
# middle line, physical width = distance + pen.
key = lambda q: {tuple(x) for x in np.round(np.vstack([q[:, :4], q[:, [2, 3, 0, 1]]]), 1)}
W3 = W3[(Ln > 400) & np.array([tuple(x) not in key(V1w) for x in np.round(W3[:, :4], 1)])]
W3 = np.array([x if x[0] < x[2] else [x[2], x[3], x[0], x[1], x[4]] for x in W3]); W3 = W3[np.argsort(np.arctan2(W3[:, 3] - W3[:, 1], W3[:, 2] - W3[:, 0]))]
say('zone-wall lines:', len(W3)); W_ = []
for a1, a2 in zip(W3[::2], W3[1::2]):
    u = (a1[2:4] - a1[:2]) / np.hypot(*(a1[2:4] - a1[:2])); e = a2[:2] - a1[:2]; sep = abs(u[0] * e[1] - u[1] * e[0]); W_.append([*((a1[:4] + a2[:4]) / 2), sep + a1[4]]); say('  wall', np.round(W_[-1], 2))
W3 = np.array(W_)
for g, lab in ((0., 'drawn'), (.05, '+0.05 mm growth')):
    cover(f'V3B_final (det6), {lab}', arr(V3, False), g, arr(V3, True), W3); cover(f'CERN (det5), {lab}', arr(CE, False), g, arr(CE, True))
    cover(f'Saclay V1 as drawn, {lab}', arr(V1, False), g, arr(V1, True)); cover(f'Saclay as measured (3.0 mm), {lab}', np.column_stack([H, np.full(len(H), .4)]), g, arr(V1, True))
D = pd.DataFrame(rows); D.to_csv(f'{out}/dead_area.csv', index=False)
say('\nDEAD AREA [% of pad area]: small pillars only'); say(D.pivot_table(index='mask', columns='zone', values='small', sort=False).round(2).to_string())
say('\ntotal (small + 5 big pillars + zone walls)'); say(D.pivot_table(index='mask', columns='zone', values='total', sort=False).round(2).to_string())

# ---------------------------------------------------------------- tracks
w, h, ep = load(cfg, cfg.SUB_RUN); T = fit(cfg, h, ep); live = live_pads(cfg, w); S = {'nominal': [tracks(cfg, T, live, h, ep)], 'low gain': []}
for d in sorted(os.listdir(run)):
    m = re.search(r'_(\d+)_(\d+)$', d)
    if not m or d == cfg.SUB_RUN or not glob.glob(f'{run}/{d}/combined_hits_root/*.root'): continue
    s = 'nominal' if int(m[1]) == 410 and int(m[2]) >= 585 else 'low gain' if int(m[1]) <= 370 else None
    if s: t = tracks(cfg, T, live, *load(cfg, d)[1:]); t['eventId'] += 10_000_000 * (len(S[s]) + 1); S[s].append(t)
L0 = S['nominal'][0]; S = {k: pd.concat(v, ignore_index=True) for k, v in S.items()}
for k, t in S.items():
    g = t.groupby('zone').agg(n=('found', 'size'), eff=('found', 'mean'), amp=('amp', 'median')); g['err'] = np.sqrt(g.eff * (1 - g.eff) / g.n); say(f'\nsample {k}: N={len(t)}'); say(g.round(3).to_string())
N = S['nominal']
r = np.hypot(N.X, N.Y); say('\nefficiency by zone and radius [mm]'); say(N.groupby(['zone', pd.cut(r, [0, 250, 350, 450, 530, 620])], observed=True).found.agg(['size', 'mean']).round(3).unstack(1)['mean'].to_string())
say('by connector half'); g = N.groupby('half').agg(n=('found', 'size'), eff=('found', 'mean'), amp=('amp', 'median')); g.index = [f"c{q // 2 + 1}{'top' if q % 2 else 'bot'}" for q in g.index]; say(g.round(3).T.to_string())

# ---------------------------------------------------------------- 3 pillar search
small = arr(V3, False); Tr = cKDTree(small[:, :2]); sh = np.arange(-3, 3.01, .25); G = np.array([(a, b) for a in sh for b in sh]); R = .6
def search(t, zones, nperm=300):
    t = t[t.zone.isin(zones)]; XY = t[['X', 'Y']].to_numpy(); miss = (~t.found).to_numpy(); hv = t.half.to_numpy()
    near = np.stack([Tr.query(XY - s, distance_upper_bound=R)[0] < R for s in G]).astype(np.float32)      # shifts x tracks
    p = t.groupby('half').found.transform(lambda f: 1 - f.mean()).to_numpy()
    Ex = near @ p; Sg = np.sqrt(near @ (p * (1 - p))); sc_ = lambda m: (near @ m.astype(np.float32) - Ex) / Sg
    s0 = sc_(miss); order = [np.flatnonzero(hv == q) for q in np.unique(hv)]; mx = []
    for _ in range(nperm):
        m = miss.copy()
        for o in order: m[o] = m[rng.permutation(o)]
        mx.append(sc_(m).max())
    b = s0.argmax(); nr = near[b] > 0; i0 = np.flatnonzero((G == 0).all(1))[0]; n0 = near[i0] > 0
    return dict(N=len(t), best_shift=tuple(G[b]), S=s0[b], S_null_med=np.median(mx), p=(1 + np.sum(np.array(mx) >= s0[b])) / (nperm + 1), miss_near=miss[nr].mean(), miss_far=miss[~nr].mean(), miss_near_drawn=miss[n0].mean(), miss_far_drawn=miss[~n0].mean(), S_drawn=s0[i0]), s0
say(f'\nPILLAR SEARCH: no-hit excess within {R} mm of the V3B_final pillars, shift +-3 mm; p includes the scan')
Q = []
for nm, t in (('nominal', N), ('nominal, angle < 8 deg', N[N.ang < 8]), ('low gain', S['low gain']), ('low gain, < 8 deg', S['low gain'][S['low gain'].ang < 8])):
    for zz in ((1,), (2,), (4,), (5,), (2, 4, 5)):
        q, _ = search(t, zz); Q.append(dict(sample=nm, zones=zz, **q))
Q = pd.DataFrame(Q); Q.to_csv(f'{out}/pillar_search.csv', index=False); say(Q.round(3).to_string())

# ---------------------------------------------------------------- 3b loss around the pillars at the DRAWN positions (no shift fitted)
say('\nMISS FRACTION vs distance to the nearest drawn pillar (film shift 0)')
N['d'] = Tr.query(N[['X', 'Y']].to_numpy())[0]; B = [0, .3, .6, .9, 1.2, 1.6, 4]
Pf = N.groupby(['zone', pd.cut(N.d, B)], observed=True).found.agg(n='size', miss=lambda f: 1 - f.mean()); say(Pf.unstack(1).round(3).to_string())
# local signal size from the even events, loss from the odd ones and vice versa (no selection on the tested tracks)
N['loc'] = np.nan
for e in (0, 1):
    a = N[(N.eventId % 2 == 1 - e) & N.amp.notna()]; q = (N.eventId % 2 == e).to_numpy(); nb = cKDTree(a[['X', 'Y']].to_numpy()).query_ball_point(N.loc[q, ['X', 'Y']].to_numpy(), 15.); am = a.amp.to_numpy()
    N.loc[q, 'loc'] = [np.median(am[i]) if len(i) >= 8 else np.nan for i in nb]
cell = {1: 4.0, **{z: np.sqrt(3) / 2 * Z[z]['pitch_mm'] ** 2 for z in (2, 4, 5)}}; F = 1.2
def ploss(t): far = t.d > F; pf = 1 - t.found[far].mean(); pm = 1 - t.found.mean(); return pm - pf, pf
W = []
for nm, t in (('all', N), ('local signal 250-600 ADC', N[N['loc'].between(250, 600)])):
    for z in (1, 2, 4, 5):
        g = t[t.zone == z]
        if len(g) < 100: continue
        r_ = dict(sample=nm, zone=z, n=len(g), eff=100 * g.found.mean(), eff_err=100 * np.sqrt(g.found.mean() * (1 - g.found.mean()) / len(g)), local_signal=g['loc'].median())
        if z != 1:
            l, pf = ploss(g); bs = [ploss(g.iloc[rng.integers(0, len(g), len(g))])[0] for _ in range(400)]
            r_.update(pillar_loss=100 * l, pl_err=100 * np.std(bs), miss_far=100 * pf, r_eff=np.sqrt(max(l, 0) / (1 - pf) * cell[z] / np.pi))
        W.append(r_)
W = pd.DataFrame(W); W.to_csv(f'{out}/pillar_loss.csv', index=False); say(f'\nLoss attached to the pillars = mean miss - miss at > {F} mm from a pillar [points]; r_eff = disc that gives it'); say(W.round(2).to_string())

# ---------------------------------------------------------------- 4 controls
say('\nCONTROL: efficiency by connector pair (zone) on chambers with ONE pattern everywhere')
C = []
for k in ('det5_long1', 'det5_initial1', 'det4_long3', 'det1_long5', 'det2_long_repos'):
    try:
        c = qa.get_config(k); w, h, ep = load(c, c.SUB_RUN); t = tracks(c, fit(c, h, ep), live_pads(c, w), h, ep)
        for z, g in t.groupby('zone'): C.append(dict(key=k, zone=z, n=len(g), eff=g.found.mean(), amp=g.amp.median()))
    except Exception as e: say(k, 'ERR', repr(e)[:200])
C = pd.DataFrame(C); C.to_csv(f'{out}/control.csv', index=False)
say(C.pivot_table(index='key', columns='zone', values='eff').round(3).to_string()); say('median amplitude'); say(C.pivot_table(index='key', columns='zone', values='amp').round(0).to_string())

# ---------------------------------------------------------------- 2 maps
gx, gy = np.meshgrid(np.arange(60, 605, 5.), np.arange(0, 520, 5.)); gp = np.column_stack([gx.ravel(), gy.ravel()]); gc = sc.core_pad(gp[:, 0], gp[:, 1], pads, tree, -1.)
ok = np.isin(gc, list(live)); kt = cKDTree(N[['X', 'Y']].to_numpy()); nb = kt.query_ball_point(gp, 15.); f = N.found.to_numpy(float); am = N.amp.to_numpy()
E_ = np.array([f[i].mean() if o and len(i) >= 25 else np.nan for i, o in zip(nb, ok)]).reshape(gx.shape); A_ = np.array([np.nanmedian(am[i]) if o and len(i) >= 25 and np.isfinite(am[i]).sum() > 8 else np.nan for i, o in zip(nb, ok)]).reshape(gx.shape)
fig, ax = plt.subplots(1, 4, figsize=(27, 6.6))
for q, M, vm, vM, l in ((ax[0], 100 * E_, 50, 100, 'efficiency [%]'), (ax[1], A_, 100, 600, 'median pad amplitude [ADC]')):
    im = q.pcolormesh(gx, gy, M, vmin=vm, vmax=vM, cmap='viridis', shading='nearest'); plt.colorbar(im, ax=q, label=l); q.set_aspect('equal'); q.set(xlabel='pad x [mm]', ylabel='pad y [mm]')
    for s in W3: q.plot(s[[0, 2]], s[[1, 3]], color='r', lw=1.2)
    for z in Z:
        m = zid(pads.index) == z; e = N[N.zone == z].found.mean(); q.text(pads.pad_cx[m].mean() * 1.12 - 20, pads.pad_cy[m].mean() * 1.12, f'Z{z}' + (f'\n{100 * e:.0f} %' if z != 3 else '\nnot read'), color='r', weight='bold', ha='center')
ax[0].set_title('det6, sliding window r = 15 mm (410 V mesh, drift >= 585 V)'); ax[1].set_title('signal size, same tracks (red = resist walls)')
zf = os.path.join(cfg.sub_run_dir.replace(qa.DATA_ROOT, ''), ''); R65 = pd.read_csv(os.path.join(cfg.OUT_BASE, '65_zone_scans', 'zones.csv')); R65 = R65[R65.sub_run.str.contains('mesh_scan|long|align|_410_710')]
col = {'1': '#4269d0', '2': '#efb118', '4': '#ff725c', '5': '#3ca951'}
for z in col:
    g = R65[R65.zone.astype(str) == z].sort_values('amp_med'); ax[2].errorbar(g.amp_med, 100 * g.eff, 100 * g.err, fmt='o', color=col[z], label=f"zone {z}: {Z[int(z)]['lattice']} {Z[int(z)]['pitch_mm']:.2f} mm")
ax[2].set(xlabel='median pad amplitude in the zone [ADC]', ylabel='efficiency [%]', title='same signal size, different zone (mesh scan + 410 V)', ylim=(30, 100)); ax[2].grid(alpha=.3); ax[2].legend()
for z in (2, 4, 5):
    g = N[N.zone == z]; b = pd.cut(g.d, [0, .3, .6, .9, 1.2, 1.6, 2.0, 2.9]); q = g.groupby(b, observed=True).agg(d=('d', 'mean'), m=('found', lambda f: 1 - f.mean()), n=('d', 'size')); ax[3].errorbar(q.d, 100 * q.m, 100 * np.sqrt(q.m * (1 - q.m) / q.n), fmt='o-', color=col[str(z)], label=f'zone {z}')
ax[3].axvspan(0, .25, color='k', alpha=.12, label='drawn pillar'); ax[3].set(xlabel='distance to the nearest drawn pillar [mm]', ylabel='muons missed [%]', title='the pillars, seen in the misses', ylim=(0, None)); ax[3].grid(alpha=.3); ax[3].legend()
plt.tight_layout(); plt.savefig(f'{out}/zone_map.png', dpi=100); say(out)
