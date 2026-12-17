#!/usr/bin/env python3
"""68_mesh_detachment_video.py -- mesh detachment seen by eye (integration video) against the muon losses of det6, and the per-pad
loss against the pillar area.
Video filmed BEFORE the drift was mounted (user, 17 Dec 2026).
Marks: polygons in the pad frame drawn on the rectified video frames (video_det6/register_video.py: homography on the 4 walls and the
5 big pillars) BEFORE looking at the muon maps. 'dimples' = rows of mesh dimples around a lifted patch, 'ring' = faint reflection ring.
1 efficiency and signal inside the marks against the rest of the SAME zone; p-value = same polygon moved / turned at random in the zone.
2 per pad: misses = a + k*(pillar area) + c*(low-signal), area from the drawn film (small pillars + walls) under the tracks.
Output <long run>/68_mesh_detachment_video/.
"""
import os
from matplotlib.path import Path
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '67_pillar_strength.py')).read()
exec(src.split("_, t6 = chamber")[0].replace("'67_pillar_strength'))", "'68'))").replace("__file__", "__file__").replace("\"'67_pillar_strength'\"", "\"'68_mesh_detachment_video'\""))
MARKS = [('z4 outer', 4, 'dimples', [(378, 395), (390, 409), (410, 412), (425, 402), (437, 382), (447, 360), (430, 335), (412, 338), (395, 360), (382, 380)]),
         ('z4 crease', 4, 'dimples', [(350, 372), (375, 395), (385, 372), (408, 345), (395, 335), (375, 352), (360, 358)]),
         ('z4 at wall 3', 4, 'dimples', [(425, 309), (445, 322), (462, 335), (455, 342), (435, 330), (420, 316)]),
         ('z4 inner', 4, 'dimples', [(205, 200), (215, 182), (230, 178), (258, 190), (285, 212), (270, 218), (235, 215), (215, 212)]),
         ('z5 ring outer', 5, 'ring', [(325, 395), (326, 412), (340, 432), (360, 437), (367, 422), (350, 405), (335, 392)]),
         ('z5 ring inner', 5, 'ring', [(160, 240), (182, 242), (186, 225), (172, 219), (161, 228)]),
         ('z5 ring mid', 5, 'ring', [(187, 270), (200, 288), (211, 284), (204, 262), (190, 258)]),
         ('z2 ring outer', 2, 'ring', [(479, 188), (483, 165), (498, 156), (517, 158), (525, 175), (523, 192), (500, 196)]),
         ('z2 ring pillar', 2, 'ring', [(462, 140), (475, 147), (488, 135), (490, 118), (470, 114), (458, 122)])]
_, t6 = chamber('det6_long1', True); V3 = pmap.load_pillars(qa.MASK_GBR_V3B_FINAL); s6 = arr(V3, False); tr6 = cKDTree(s6[:, :2]); big = cKDTree(arr(V3, True)[:, :2])
t6 = t6[big.query(t6[['X', 'Y']].to_numpy())[0] > 6].reset_index(drop=True); XY = t6[['X', 'Y']].to_numpy(); say('tracks', len(t6))
tree = cKDTree(XY); am = t6.amp.to_numpy(); t6['loc'] = [np.nanmedian(am[[j for j in q if j != i]]) if len(q) > 4 else np.nan for i, q in enumerate(tree.query_ball_point(XY, 12.))]
CONN = t6.pad.to_numpy() // 128 + 1
def inside(P, pts=None): return Path(P).contains_points(XY if pts is None else pts)
def stat(i, z):
    o = z & ~i; return t6.found[i].mean() - t6.found[o].mean(), np.nanmedian(am[i]) / np.nanmedian(am[o])
def null(polys, z, n0, n=400):
    P = np.vstack(polys); c = P.mean(0); Z_ = XY[z]; r = []
    for _ in range(40000):
        a = rng.uniform(0, 2 * np.pi); R_ = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]]); s = Z_[rng.integers(len(Z_))]
        i = z & np.any([inside((np.asarray(p) - c) @ R_.T + s) for p in polys], 0)
        if i.sum() < .7 * n0: continue
        r.append(stat(i, z))
        if len(r) >= n: break
    return np.array(r)
say('\n1. marks of the video against the rest of the same zone'); allz = {z: np.zeros(len(t6), bool) for z in (2, 4, 5)}; rows = []
for nm, z, kind, P in MARKS:
    zz = (t6.zone == z).to_numpy(); i = inside(P) & zz; allz[z] |= i
    if i.sum() < 15: say(f'  {nm:16s} {kind:8s} {i.sum():4d} tracks: not read out / too few'); continue
    d, ra = stat(i, zz); N_ = null([P], zz, i.sum()); p1 = (1 + (N_[:, 0] <= d).sum()) / (1 + len(N_)); p2 = (1 + (N_[:, 1] <= ra).sum()) / (1 + len(N_))
    rows.append(dict(mark=nm, zone=z, kind=kind, n=i.sum(), eff=100 * t6.found[i].mean(), eff_rest=100 * t6.found[zz & ~i].mean(), err=100 * np.sqrt(t6.found[i].mean() * (1 - t6.found[i].mean()) / i.sum()), signal_ratio=ra, p_eff=p1, p_signal=p2, n_null=len(N_)))
M = pd.DataFrame(rows); say(M.round(3).to_string()); M.to_csv(os.path.join(out, 'marks.csv'), index=False)
for z in allz:
    zz = (t6.zone == z).to_numpy(); i = allz[z]
    if i.sum() > 15: say(f'  zone {z} all marks: {i.sum()} tracks, eff {100 * t6.found[i].mean():.1f} / rest {100 * t6.found[zz & ~i].mean():.1f}, signal ratio {stat(i, zz)[1]:.2f}')
# 2 per pad
W4 = np.array([[111.25, 26.18, 579.71, 136.42], [104.07, 47.29, 542.18, 246.41], [92.98, 66.49, 484.44, 346.41], [78.28, 83.27, 407.94, 433.9]])
from scipy.stats import norm
sg = .5; cw = np.zeros(len(t6))
for w in W4:
    u = w[2:] - w[:2]; L_ = np.hypot(*u); u = u / L_; d = np.abs((XY - w[:2]) @ np.array([-u[1], u[0]])); cw += norm.cdf((.75 - d) / sg) - norm.cdf((-.75 - d) / sg)
t6['C'] = cover(XY, tr6, .25, None, spot(.25, sg)); t6['W'] = cw; t6['A'] = np.minimum(t6.C + t6.W, 1); t6['m'] = (~t6.found).astype(float); t6['mark'] = np.any(list(allz.values()), 0)
p = t6.groupby('pad').agg(n=('m', 'size'), miss=('m', 'mean'), area=('A', 'mean'), small=('C', 'mean'), amp=('amp', 'median'), loc=('loc', 'median'), zone=('zone', 'median'), mark=('mark', 'mean'), x=('X', 'mean'), y=('Y', 'mean')).reset_index(); p = p[p.n >= 8]
p.to_csv(os.path.join(out, 'pads.csv'), index=False); say(f'\n2. per pad: {len(p)} pads with >= 8 tracks, area range 5-95 %: {100 * p.area.quantile(.05):.1f}-{100 * p.area.quantile(.95):.1f} %')
p['g'] = pd.qcut(p['loc'].rank(method='first'), 4, labels=False)
def wls(q, cols):
    q = q.dropna(subset=['loc', 'miss']); A_ = np.column_stack([np.ones(len(q))] + [q[c] for c in cols]); w = q.n.to_numpy(float); f = lambda j: np.linalg.lstsq(A_[j] * np.sqrt(w[j])[:, None], q.miss.to_numpy()[j] * np.sqrt(w[j]), rcond=None)[0]
    b = f(np.arange(len(q))); e = np.std([f(rng.integers(0, len(q), len(q))) for _ in range(500)], 0); return b, e
p['low'] = np.log(p['loc'].median() / p['loc'])
p['low2'] = p.low ** 2
G = p[p['loc'] >= p['loc'].median()]
for nm, q, cols in (('all pads, area only', p, ['area']), ('pads with good signal, area only', G, ['area']), ('all pads, area + signal', p, ['area', 'low', 'low2']), ('all pads, area + signal + marks', p, ['area', 'low', 'low2', 'mark']), ('zones 2,4,5, area + signal', p[p.zone != 1], ['area', 'low', 'low2'])):
    b, e = wls(q, cols); say(f'  {nm:34s} ({len(q)} pads): misses = {100 * b[0]:.1f}+-{100 * e[0]:.1f} % ' + ' '.join(f'{c}:{v:+.2f}+-{s:.2f}' for c, v, s in zip(cols, b[1:], e[1:])))
say('  misses by signal quarter (low to high): ' + ', '.join(f"{100 * np.average(g.miss, weights=g.n):.1f} %" for _, g in p.groupby('g')))
v = p.dropna(subset=['loc']); say(f"  variance of pad misses explained: area {np.corrcoef(v.area, v.miss)[0, 1] ** 2:.3f}, local signal {np.corrcoef(v.low, v.miss)[0, 1] ** 2:.3f}")
NW = p[p.area - p.small < .005]; NG = NW[NW['loc'] >= p['loc'].median()]
for nm, q, cols in (('no-wall pads, small pillars + signal', NW, ['small', 'low', 'low2']), ('no-wall pads, good signal, small pillars', NG, ['small'])):
    b, e = wls(q, cols); say(f'  {nm:42s} ({len(q)} pads): misses = {100 * b[0]:.1f}+-{100 * e[0]:.1f} % ' + ' '.join(f'{c}:{v:+.2f}+-{s:.2f}' for c, v, s in zip(cols, b[1:], e[1:])))
say('  good-signal no-wall pads by zone:'); say(NG.groupby('zone').apply(lambda g: pd.Series(dict(pads=len(g), area=100 * np.average(g.small, weights=g.n), miss=100 * np.average(g.miss, weights=g.n), err=100 * np.sqrt(np.average(g.miss, weights=g.n) / g.n.sum()))), include_groups=False).round(2).to_string())
say('  share of all missed muons: in the marks (tracks share, misses share), low-signal places < 0.5 of the zone-4/5/2 median')
low_ = (t6['loc'] < .5 * t6['loc'].median()).to_numpy(); mk = t6.mark.to_numpy()
for z in (1, 2, 4, 5):
    q = (t6.zone == z).to_numpy(); ms = t6.m.to_numpy()
    say(f"  zone {z}: marks {100 * mk[q].mean():.1f} % of tracks, {100 * ms[q & mk].sum() / ms[q].sum():.1f} % of misses; low signal {100 * low_[q].mean():.1f} % of tracks, {100 * ms[q & low_].sum() / ms[q].sum():.1f} % of misses; eff outside both {100 * (1 - ms[q & ~mk & ~low_].mean()):.1f}")
    if z != 1: say('     k outside marks and low-signal places: %.2f +- %.2f' % tuple(strength(t6[q & ~mk & ~low_], tr6, .25, .5, 300)[a] for a in ('k', 'err')))
# figure
fig, ax = plt.subplots(1, 3, figsize=(21, 6.6), constrained_layout=True)
col = {1: '#4269d0', 2: '#efb118', 4: '#ff725c', 5: '#3ca951'}
for a, v, l, lim, cm in ((ax[0], 100 * (1 - p.miss), 'efficiency per pad [%]', (50, 100), 'viridis'), (ax[1], p['loc'], 'median signal around the pad [ADC]', (100, 600), 'viridis')):
    q = a.scatter(p.x, p.y, c=v, cmap=cm, vmin=lim[0], vmax=lim[1], s=70, marker='s'); fig.colorbar(q, ax=a, label=l, shrink=.8); a.set(aspect='equal', xlabel='x pad frame [mm]', ylabel='y pad frame [mm]', title=l + ', marks from the video')
    for w in W4: a.plot(w[[0, 2]], w[[1, 3]], color='0.4', lw=1)
    for nm, z, k, P in MARKS: P = np.array(P + P[:1]); a.plot(*P.T, color='red' if k == 'dimples' else 'magenta', lw=2, ls='-' if k == 'dimples' else '--')
for z in col: q = p[p.zone == z]; ax[2].scatter(100 * q.area, 100 * q.miss, s=6, color=col[z], alpha=.35)
bins = np.array([0, 1.2, 1.7, 2.3, 3.5, 5.2, 8, 25])
for nm, q, mk, c in (('pads with good signal', G, 'o', 'k'), ('pads with low signal', p[p['loc'] < p['loc'].median()], 's', '0.5')):
    h = q.groupby(pd.cut(100 * q.area, bins)).apply(lambda g: pd.Series(dict(a=100 * np.average(g.area, weights=g.n), m=100 * np.average(g.miss, weights=g.n), e=100 * g.miss.std() / np.sqrt(len(g)), k=len(g))) if len(g) > 4 else None, include_groups=False).dropna(); say(nm); say(h.round(2).to_string())
    if 'a' in h: ax[2].errorbar(h.a, h.m, h.e, fmt=mk, color=c, ms=8, capsize=3, label=nm)
ax[2].plot([0, 12], [0, 12], 'k:', label='misses = pillar area'); ax[2].set(xlim=(0, 12), ylim=(0, 50), xlabel='pad area covered by pillars and walls [%]', ylabel='missed muons [%]', title='loss per pad against pillar area'); ax[2].legend(); ax[2].grid(alpha=.3)
fig.savefig(os.path.join(out, 'detachment_video.png'), dpi=110); say(out)
