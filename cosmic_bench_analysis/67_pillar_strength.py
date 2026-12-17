#!/usr/bin/env python3
"""67_pillar_strength.py -- one number for the pillar effect that gain patches and mesh detachment cannot fake.

k = pillar strength. For every track C = fraction of a muon spot (Gaussian, SIG) that falls on drawn small pillars. Inside one pad
    P(miss) = b_pad + k * (1 - b_pad) * C
so k is the WITHIN-PAD regression slope of the misses on C: b_pad (gain, patches, detachment, dead time) is free in every pad and
drops out. k = 0: no pillar effect; k = 1: the pillars cost exactly their drawn area. Loss in a zone = k * <C> * 100 points.
Equivalent dead radius r_eff = r_drawn * sqrt(k).
Only local contrast is used (coverage smoother than HP removed). Checks: error from a bootstrap over pads; null = the film turned
(must give 0); closure with injected k = 0, 1, 2 (67b); sigma of the spot scanned: the absolute k moves 0.9-1.4 for 0.4-0.6 mm, so
compare zones / chambers at the SAME sigma. Chambers: det6 (V3B_final, drawn positions), det2 (3.0 mm lattice of stage 41,
0.8 mm drawn), det5 (CERN mask, film shift scanned because not known).
Output: <det6 long run>/67_pillar_strength/.
"""
import importlib.util, os, sys, re, glob
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '66_zone_pillars.py')).read()
exec(src.split("# ---------------------------------------------------------------- 1 dead area")[0].replace("'66_zone_pillars'", "'67_pillar_strength'"))
arr = lambda q, big: q[q.big == big][['x', 'y', 'r']].to_numpy(float)
_g = np.linspace(0, 6, 601)


def spot(r, sig):
    """Coverage of a Gaussian spot (sig) by a disc of radius r at distance d (tabulated)."""
    q = np.linspace(-r, r, 41); u, v = np.meshgrid(q, q); k = np.hypot(u, v) <= r; u, v = u[k], v[k]; da = (q[1] - q[0]) ** 2 * (np.pi * r * r) / (k.sum() * (q[1] - q[0]) ** 2)
    return np.array([np.sum(np.exp(-((d - u) ** 2 + v ** 2) / (2 * sig ** 2))) * da / (2 * np.pi * sig ** 2) for d in _g])


def cover(XY, tr, r, sig, tab):
    d = tr.query(XY, k=34, distance_upper_bound=5.9)[0]; return np.where(np.isfinite(d), np.interp(np.where(np.isfinite(d), d, 6), _g, tab), 0).sum(1)


HP = 1.5      # [mm] anything in the coverage smoother than this (film voids, pad edges, pitch beating with the pads) is removed


def terms(XY, m, pad, b, tr, r, tab, tab2):
    """Per-pad numerator / denominator. Instrument = local contrast only: C(sig) - C(sqrt(sig^2 + HP^2)), pad mean removed."""
    C = cover(XY, tr, r, None, tab); H = C - cover(XY, tr, r, None, tab2); n = np.bincount(pad, minlength=1280); ok = n[pad] >= 4
    h = np.where(ok, H - (np.bincount(pad, H, minlength=1280) / np.maximum(n, 1))[pad], 0)
    return np.bincount(pad, h * m, minlength=1280), np.bincount(pad, h * C * (1 - b[pad]), minlength=1280), C


def rotated(pts, q=None):
    """The same film turned by 7-53 deg (mod 60/90 symmetric patterns: no overlap with the real one) and shifted: a true null."""
    a = np.radians(rng.uniform(7, 23) + rng.choice([0, 30])); c0 = np.array([330., 250.]); R_ = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    return cKDTree((pts - c0) @ R_.T + c0 + rng.uniform(-2, 2, 2))


def strength(t, tr, r, sig, nboot=500, nnull=50, pts=None):
    XY = t[['X', 'Y']].to_numpy(); m = (~t.found).to_numpy(float); pad = t.pad.to_numpy(); tab, tab2 = spot(r, sig), spot(r, np.hypot(sig, HP))
    n = np.bincount(pad, minlength=1280); b = (np.bincount(pad, m, minlength=1280) + .5) / (n + 1)
    nu, de, C = terms(XY, m, pad, b, tr, r, tab, tab2); k = nu.sum() / de.sum(); ids = np.flatnonzero(n >= 4)
    bs = [nu[i].sum() / de[i].sum() for i in (rng.choice(ids, len(ids)) for _ in range(nboot))]; nl = []
    if pts is not None:
        for _ in range(nnull):      # lattice turned: numerator from the wrong film, denominator of the real one (same scale as k)
            q, w_, _c = terms(XY, m, pad, b, rotated(pts), r, tab, tab2); nl.append(q.sum() / w_.sum() if w_.sum() > .2 * de.sum() else np.nan)
    e = np.std(bs); return dict(n=len(t), k=k, err=e, signif=k / e, null_mean=np.nanmean(nl) if nl else np.nan, null_rms=np.nanstd(nl) if nl else np.nan, meanC=100 * C.mean(), loss=100 * k * C.mean(), loss_err=100 * e * C.mean(), miss=100 * m.mean(), r_eff=r * np.sqrt(max(k, 0)))


def chamber(key, extra=False):
    c = qa.get_config(key); w, h, ep = load(c, c.SUB_RUN); T = fit(c, h, ep); L = live_pads(c, w); o = [tracks(c, T, L, h, ep, 1.)]
    if extra:
        for d in sorted(os.listdir(os.path.dirname(c.sub_run_dir))):
            m = re.search(r'_(\d+)_(\d+)$', d)
            if m and d != c.SUB_RUN and int(m[1]) == 410 and int(m[2]) >= 585 and glob.glob(f'{os.path.dirname(c.sub_run_dir)}/{d}/combined_hits_root/*.root'): o.append(tracks(c, T, L, *load(c, d)[1:], 1.))
    for i, q in enumerate(o): q['src'] = i
    return c, pd.concat(o, ignore_index=True)


_, t6 = chamber('det6_long1', True); V3 = pmap.load_pillars(qa.MASK_GBR_V3B_FINAL); s6 = arr(V3, False); tr6 = cKDTree(s6[:, :2])
big = cKDTree(arr(V3, True)[:, :2]); far = lambda t: t[big.query(t[['X', 'Y']].to_numpy())[0] > 6]; t6 = far(t6)
say('det6 tracks', len(t6)); say('\nspot size scan, det6 zones 2+4+5 (best = largest k/err)')
best = None
for sig in (.3, .4, .5, .6, .7, .85, 1.0):
    q = strength(t6[t6.zone != 1], tr6, .25, sig, 200); say(f"  sigma {sig:.2f}: k = {q['k']:.2f} +- {q['err']:.2f}  ({q['k'] / q['err']:.1f} sigma)"); best = max(best or (0, 0), (q['k'] / q['err'], sig))
SIG = .5; say('used for all: sigma', SIG, 'mm (best', best[1], ')')
rows = []
def add(name, t, tr, r, sig=SIG, null=True): q = strength(t, tr, r, sig, pts=np.asarray(tr.data) if null else None); rows.append(dict(what=name, **q))
for z, lab in ((1, 'det6 zone 1, square 2.00'), (2, 'det6 zone 2, hex 3.47'), (4, 'det6 zone 4, hex 4.91 (detached)'), (5, 'det6 zone 5, hex 4.11')): add(lab, t6[t6.zone == z], tr6, .25)
add('det6 zones 2+4+5', t6[t6.zone != 1], tr6, .25); add('det6 all', t6, tr6, .25)
a6 = t6[t6.zone != 1]; md = a6.groupby('pad').amp.transform('median'); add('det6 z2+4+5, pads with low signal', a6[md < md.median()], tr6, .25); add('det6 z2+4+5, pads with high signal', a6[md >= md.median()], tr6, .25)
for lo_, hi_ in ((0, 8), (8, 15), (15, 90)): add(f'det6 z2+4+5, angle {lo_}-{hi_}', a6[a6.ang.between(lo_, hi_)], tr6, .25)
# det2, measured lattice
f2 = sorted(glob.glob(qa.ANALYSIS_ROOT + '/det2/**/41_pillar_lattice/lattice_pad.npz', recursive=True))
if f2:
    g = np.load([f for f in f2 if 'repositioned' in f][0] if any('repositioned' in f for f in f2) else f2[0]); kk = {k: g[k] for k in g}; o, a1, a2 = (kk[[k for k in kk if k in n][0]] for n in (('origin', 'o', 'r0', 'o_pad'), ('a1', 'a1_pad'), ('a2', 'a2_pad')))
    i = np.arange(-400, 401); I, J = np.meshgrid(i, i); H = o + I.ravel()[:, None] * a1 + J.ravel()[:, None] * a2; H = H[(H[:, 0] > 0) & (H[:, 0] < 650) & (H[:, 1] > -50) & (H[:, 1] < 600)]
    _, t2 = chamber('det2_long_repos'); t2 = far(t2); tr2 = cKDTree(H); add('det2, Saclay film, hex 3.0 (all)', t2, tr2, .4)
    for z in (2, 5): add(f'det2, same connectors as zone {z}', t2[t2.zone == z], tr2, .4)
# det5, CERN: film shift unknown
_, t5 = chamber('det5_long1'); t5 = far(t5); CE = arr(pmap.load_pillars(qa.MASK_GBR_CERN), False)[:, :2]
def scan5(pts): return max((strength(t5, cKDTree(pts + [sx, sy]), .25, SIG, 2)['k'], sx, sy) for sx in np.arange(-1, 1, 1 / 3) for sy in np.arange(-1, 1, 1 / 3))
b5 = scan5(CE); n5 = [scan5(np.asarray(rotated(CE).data))[0] for _ in range(25)]
say(f'\ndet5 (CERN film, shift unknown): largest k over 36 shifts {b5[0]:.2f} at {np.round(b5[1:], 2)}; same scan on 25 turned films: {np.mean(n5):.2f} +- {np.std(n5):.2f}, max {max(n5):.2f}')
add('det5, CERN square 2.0 (best shift, biased up)', t5, cKDTree(CE + b5[1:]), .25)
D = pd.DataFrame(rows); D.to_csv(f'{out}/strength.csv', index=False); say(D.round(3).to_string())
g = D[D.what.str.match(r'det6 zone \d')].copy(); g.index = g.what.str.extract(r'zone (\d)')[0].astype(int)
for zs in ((2, 4, 5), (1, 2, 4, 5)):
    q = g.loc[list(zs)]; W_ = 1 / q.err ** 2; km = (q.k * W_).sum() / W_.sum(); V = 1 / q.loss_err ** 2; lm = (q.loss * V).sum() / V.sum()
    say(f'\nzones {zs}: one k for all (loss follows the pillar area) k = {km:.2f} +- {W_.sum() ** -.5:.2f}, chi2 {((q.k - km) ** 2 * W_).sum():.1f}/{len(zs) - 1};  same loss in every zone (pattern irrelevant) {lm:.2f} points, chi2 {((q.loss - lm) ** 2 * V).sum():.1f}/{len(zs) - 1}')
    if len(zs) == 3: say('loss with the common k [points]:', {z: f'{km * g.meanC[z]:.1f} +- {W_.sum() ** -.5 * g.meanC[z]:.1f}' for z in g.index})
say('\nspot size dependence of k per zone'); 
for sig in (.4, .5, .6): say(sig, {z: '%.2f+-%.2f' % tuple(strength(t6[t6.zone == z], tr6, .25, sig, 200)[q] for q in ('k', 'err')) for z in (1, 2, 4, 5)}, 'det2 %.2f+-%.2f' % tuple(strength(t2, tr2, .4, sig, 200)[q] for q in ('k', 'err')))
n1 = int((t6.src == 0).sum()); say('det6 tracks from the long run', n1, 'of', len(t6))
fig, ax = plt.subplots(1, 2, figsize=(14, 5.6)); col = {1: '#4269d0', 2: '#efb118', 4: '#ff725c', 5: '#3ca951'}
for z in g.index: ax[0].errorbar(g.meanC[z], g.loss[z], g.loss_err[z], fmt='o', ms=8, color=col[z], capsize=3, label=f"zone {z}, {Z[z]['lattice']} {Z[z]['pitch_mm']:.2f} mm")
x = np.linspace(0, 7, 5); q = g.loc[[2, 4, 5]]; W_ = 1 / q.err ** 2; km = (q.k * W_).sum() / W_.sum(); ke = W_.sum() ** -.5
ax[0].plot(x, x, 'k:', label='k = 1: exactly the drawn area'); ax[0].fill_between(x, (km - ke) * x, (km + ke) * x, color='k', alpha=.12, label=f'common k = {km:.2f} +- {ke:.2f} (zones 2, 4, 5)')
ax[0].set(xlabel='area covered by the drawn pillars [%]', ylabel='loss attached to the pillars [points]', title='det6: pillar loss, measured inside each pad', xlim=(0, 6), ylim=(-2, None)); ax[0].grid(alpha=.3); ax[0].legend(fontsize=9)
show = D[D.what.str.contains('zone [245]|signal|3.0 \\(all')]; y = np.arange(len(show))[::-1]; ax[1].errorbar(show.k, y, xerr=show.err, fmt='o', color='k', capsize=3, label='measured k'); ax[1].errorbar(show.null_mean, y - .25, xerr=show.null_rms, fmt='s', color='#9c9c9c', capsize=3, label='same estimate, film turned (null)')
ax[1].set_yticks(y); ax[1].set_yticklabels(show.what, fontsize=9); ax[1].axvline(0, color='k', lw=.8); ax[1].axvline(1, color='k', ls=':'); ax[1].set(xlabel='pillar strength k', title='0 = no effect, 1 = drawn area is lost'); ax[1].legend(fontsize=9); ax[1].grid(alpha=.3, axis='x')
plt.tight_layout(); plt.savefig(f'{out}/pillar_strength.png', dpi=110); say(out)
