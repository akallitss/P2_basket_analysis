#!/usr/bin/env python3
"""p2_charge_mc.py -- microscopic charge model of a P2 Micromegas pad for one muon (stage 60 and design scans).

A muon crosses the drift gap g at slope (tx, ty). Per track:
  primary clusters   Poisson(n_c * path) uniform along the path, cluster sizes from the Ar table (Fischle et al.,
                     1/n^2 tail, cut at N_MAX); n_c is a parameter (default 3.0 / mm for Ar/iC4H10 95/5 at the
                     cosmic momenta)
  drift              transverse diffusion sigma = D_T sqrt(z) (wet gas 0.6 % water, Magboltz, D_T = 0.042 sqrt(cm)
                     at 700-750 V/cm, i.e. 0.133 mm per sqrt(mm)); arrival time z / v_d
  small pillars      triangular (default) or square lattice (pitch p, diameter D); an electron that arrives within r_d = D/2 + delta of
                     a pillar centre is lost; optional soft zone: gain x (1 - a exp(-(r - r_d) / lam)) outside r_d
  avalanche          Polya (gamma, shape 1 + theta) per electron; track gain exp(lnG + N(0, s_smear))
  pads               square pads of PAD mm (random offset); the amplitude of a pad is the peak of
                     sum_e q_e h(t - t_e), h = box(T_ION) (x) CR-RC^3 shaper with peaking time TP
  floor              with probability f0 the track gives nothing (zero-signal floor of the bench, not physics)
  measured position  true mid-gap crossing point + N(0, s_p) per coordinate (pointing of the reference); a fraction
                     f_tail of the tracks with N(0, s_tail) instead (non-Gaussian tail of the reference pointing)
  partial charge     optional: a fraction f_part of the tracks keeps a uniform random fraction of its charge (a
                     pillar-independent low tail of unknown origin; alternative to the pointing tail)

Returns per track: amplitude of the largest pad (arbitrary charge units, 1 = one electron at gain 1 seen by a
point-like pulse), the measured and the true distance to the nearest small pillar, the share of the second pad.
Everything is vectorised with numpy; ~1 s per 100k tracks.
"""
import numpy as np

# Ar cluster-size distribution (probability in %, n = 1..19), then 21.6 / n^2 % (Fischle, Heintze, Schmidt 1991)
_P_HEAD = np.array([65.6, 15.0, 6.4, 3.5, 2.25, 1.55, 1.05, 0.81, 0.61, 0.49, 0.39, 0.30, 0.25, 0.20, 0.16,
                    0.12, 0.095, 0.075, 0.063])
N_MAX = 300
_n = np.arange(1, N_MAX + 1)
_p = np.concatenate([_P_HEAD, 21.6 / _n[19:] ** 2])
CLUSTER_P = _p / _p.sum()
CLUSTER_CDF = np.cumsum(CLUSTER_P)
MEAN_CLUSTER = float((_n * CLUSTER_P).sum())

D_T = 0.133          # mm / sqrt(mm)   (0.042 sqrt(cm), wet gas at ~750 V/cm)
V_D = 0.036          # mm / ns at 750 V/cm (wet gas; 4.4 mm / 118 ns measured on det2 at 680 V/cm: 0.037)
T_ION = 130.0        # ns, ion crossing of the amplification gap at 430 V (stage 54)
PAD = 12.0           # mm
DT_BIN = 5.0         # ns


def kernel(tp=180.0, t_ion=T_ION, dt=DT_BIN, n=3, length=1200.0):
    """Response to one electron: constant ion current over t_ion convolved with CR-RC^n of peaking time tp,
    normalised so that a point charge (all electrons at once) has peak 1 per unit charge."""
    t = np.arange(0, length, dt)
    tau = tp / n
    sh = (t / tau) ** n * np.exp(-t / tau)
    box = np.ones(max(1, int(round(t_ion / dt))))
    h = np.convolve(sh, box)[:len(t)]
    return h / h.max()


def lattice_vectors(pitch, angle_deg=-0.33, kind='hex'):
    """Triangular ('hex') or square lattice; det2's measured a1 = (3.0007, -0.0171) mm -> angle -0.33 deg."""
    a = np.deg2rad(angle_deg)
    a1 = pitch * np.array([np.cos(a), np.sin(a)])
    b = a + (np.pi / 2 if kind == 'square' else np.pi / 3)
    a2 = pitch * np.array([np.cos(b), np.sin(b)])
    return a1, a2


def nearest_dist(x, y, a1, a2):
    """Distance of points (x, y) to the nearest point of the lattice n1 a1 + n2 a2 (origin at 0)."""
    M = np.array([a1, a2]).T
    Minv = np.linalg.inv(M)
    c1 = Minv[0, 0] * x + Minv[0, 1] * y
    c2 = Minv[1, 0] * x + Minv[1, 1] * y
    f1, f2 = np.floor(c1), np.floor(c2)
    best = np.full(x.shape, np.inf)
    for i in (0, 1):
        for j in (0, 1):
            px = (f1 + i) * a1[0] + (f2 + j) * a2[0]
            py = (f1 + i) * a1[1] + (f2 + j) * a2[1]
            best = np.minimum(best, (x - px) ** 2 + (y - py) ** 2)
    return np.sqrt(best)


def simulate(tracks, par, geom, rng, tp=180.0, nc=3.0, v_d=V_D, d_t=D_T, t_ion=T_ION, noise=0.0):
    """tracks: dict of arrays gap [mm], tx, ty, lnG (one entry per simulated track).
    par: dict r_off (delta: r_d = D/2 + delta, mm), s_p (mm), theta (Polya), s_smear, f0, soft_a, soft_lam,
         gain (overall scale, default 1).
    geom: dict pitch, diam (mm); pitch = None -> no small pillars.
    Returns dict amp, amp2, d_meas, d_true."""
    gap = np.asarray(tracks['gap'], float)
    tx = np.asarray(tracks['tx'], float)
    ty = np.asarray(tracks['ty'], float)
    lnG = np.asarray(tracks['lnG'], float)
    N = len(gap)
    path = gap * np.sqrt(1 + tx ** 2 + ty ** 2)
    ncl = rng.poisson(nc * path)
    # cluster sizes
    tot_cl = ncl.sum()
    csize = np.searchsorted(CLUSTER_CDF, rng.random(tot_cl)) + 1
    trk_cl = np.repeat(np.arange(N), ncl)
    zfrac = rng.random(tot_cl)                       # position along the track (0 = mesh, 1 = window)
    # electrons
    trk_e = np.repeat(trk_cl, csize)
    zf_e = np.repeat(zfrac, csize)
    z_e = zf_e * gap[trk_e]                          # depth above the mesh
    # true crossing point at mid gap: uniform in a large square (lattice and pads are periodic)
    xc = rng.random(N) * 60.0
    yc = rng.random(N) * 60.0
    sig = d_t * np.sqrt(z_e)
    xe = xc[trk_e] + (z_e - gap[trk_e] / 2) * tx[trk_e] + rng.normal(size=z_e.size) * sig
    ye = yc[trk_e] + (z_e - gap[trk_e] / 2) * ty[trk_e] + rng.normal(size=z_e.size) * sig
    w = rng.gamma(1 + par['theta'], 1.0 / (1 + par['theta']), size=z_e.size)
    out_d_true = np.full(N, np.nan)
    out_d_meas = np.full(N, np.nan)
    if geom.get('pitch'):
        a1, a2 = lattice_vectors(geom['pitch'], kind=geom.get('lattice', 'hex'))
        r_d = geom['diam'] / 2 + par['r_off']
        de = nearest_dist(xe, ye, a1, a2)
        w = np.where(de < r_d, 0.0, w)
        if par.get('soft_a', 0) > 0:
            w = w * (1 - par['soft_a'] * np.exp(-np.clip(de - r_d, 0, None) / par['soft_lam']))
        out_d_true = nearest_dist(xc, yc, a1, a2)
        sp = np.where(rng.random(N) < par.get('f_tail', 0.0), par.get('s_tail', 2.0), par['s_p'])
        xm = xc + rng.normal(size=N) * sp
        ym = yc + rng.normal(size=N) * sp
        out_d_meas = nearest_dist(xm, ym, a1, a2)
    g_trk = np.exp(lnG + rng.normal(size=N) * par.get('s_smear', 0.0)) * par.get('gain', 1.0)
    w = w * g_trk[trk_e]
    # pads: random grid offset per track
    ox = rng.random(N) * PAD
    oy = rng.random(N) * PAD
    pix = np.floor((xe + ox[trk_e]) / PAD).astype(np.int64)
    piy = np.floor((ye + oy[trk_e]) / PAD).astype(np.int64)
    key = (trk_e.astype(np.int64) * 1000 + (pix % 1000)) * 1000 + (piy % 1000)
    ukey, inv = np.unique(key, return_inverse=True)
    grp_trk = ukey // 1000000
    # time histogram per (track, pad)
    t_e = z_e / v_d
    nb = int(np.ceil(t_e.max() / DT_BIN)) + 2 if t_e.size else 2
    tb = np.minimum((t_e / DT_BIN).astype(np.int64), nb - 1)
    G = len(ukey)
    H = np.zeros((G, nb))
    np.add.at(H, (inv, tb), w)
    h = kernel(tp=tp, t_ion=t_ion)
    # peak of H (x) h: Toeplitz product, max over time
    L = nb + len(h)
    T = np.zeros((nb, L))
    for i in range(nb):
        T[i, i:i + len(h)] = h
    peak = np.zeros(G)
    for s in range(0, G, 50000):
        peak[s:s + 50000] = (H[s:s + 50000] @ T).max(axis=1)
    # largest and second pad per track
    amp = np.zeros(N)
    amp2 = np.zeros(N)
    order = np.lexsort((-peak, grp_trk))
    gt = grp_trk[order]
    pk = peak[order]
    first = np.r_[True, gt[1:] != gt[:-1]]
    amp[gt[first]] = pk[first]
    second = np.r_[False, (gt[1:] == gt[:-1])] & np.r_[False, first[:-1]]
    amp2[gt[second]] = pk[second]
    if noise > 0:
        amp = amp + rng.normal(size=N) * noise
    if par.get('f_part', 0) > 0:
        part = rng.random(N) < par['f_part']
        amp[part] *= rng.random(part.sum())
        amp2[part] *= rng.random(part.sum())
    floor = rng.random(N) < par.get('f0', 0.0)
    amp[floor] = 0.0
    amp2[floor] = 0.0
    return dict(amp=amp, amp2=amp2, d_meas=out_d_meas, d_true=out_d_true, ncl=ncl)
