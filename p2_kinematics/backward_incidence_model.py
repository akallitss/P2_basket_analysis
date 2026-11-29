#!/usr/bin/env python3
"""Incidence angle of P2/BASKET signal electrons on the backward Micromegas wheels.

Simple model, written 29 Nov 2026 while the collaboration field map / wheel positions are not
at hand (the P2Sim field maps and STL geometry are git-LFS objects on drf-gitlab.cea.fr that need
credentials):

* Physics: elastic e-p at E = 155 MeV, theta sampled 128-162 deg and weighted with the
  Rosenbluth cross section (dipole form factors, G_M = 2.793 G_D), phi uniform, vertex uniform
  along the 600 mm lH2 target on the beam axis. No energy loss / multiple scattering (both small
  against the configuration spread: ~1 deg of theta smear, a few % of momentum).
* Field: air-core finite solenoid, current sheet R = 1.2 m, L = 3.3 m, centred at z = 0 (the
  coil parameters of P2Sim fieldmaps/*/SolenoidFieldmap.info), exact loop field (elliptic
  integrals), normalised to B_z(0,0) = 0.6 T x scale. Variant "hard": uniform B0 inside the coil
  length with a 5 cm tanh edge (paraxial B_r), a crude stand-in for an iron yoke that clamps the
  fringe field. The real FOPI/P2 map with its yoke lies between / must replace these.
* Geometry (P2Sim 'basket' branch, analysis/BASKET/RunAnalysis.sh configs
  sb_Target_500_Det0_<z>_Diff_300_B_<scale>): target centre z_T = +500 mm, first wheel at
  z = -2000 ... -2700 mm, wheels 300 mm apart (SPS test: 310 mm). Beam along +z, so backward
  electrons go to -z. Active area r = 120-590 mm (CERN bulk mask).
* Tracking: RK4 in path length, dp/ds = 0.2998 q (p_hat x B) [GeV/c, m, T]. Electrons lost if
  r > 1.15 m (coil/cryostat bore) before the last wheel.

Incidence angle alpha = angle between the momentum and the wheel normal (z axis), split into
alpha_r (in the r-z plane, along the pad's radial direction) and alpha_phi (tangential).

Usage:  .venv/bin/python p2_kinematics/backward_incidence_model.py [--n 20000]
Outputs: p2_kinematics/out/summary.csv, summary.md, figures *.png
"""
import argparse
import itertools
import os

import numpy as np
from scipy.special import ellipe, ellipk

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")

E_BEAM = 0.155          # GeV
M_P = 0.938272          # GeV
MU_P = 2.793
C_LIGHT = 0.299792458   # GeV/c per (T m)
Q_E = -1.0              # electron

COIL_R, COIL_L, B_NOM = 1.2, 3.3, 0.6
R_ACT = (0.120, 0.590)
BORE_R = 1.15
T_LEN = 0.6


# ----------------------------------------------------------------------------------- field
class GridField:
    """B_r, B_z on an (r, z) grid, bilinear interpolation, vectorised."""

    def __init__(self, r, z, br, bz):
        self.r0, self.dr, self.nr = r[0], r[1] - r[0], len(r)
        self.z0, self.dz, self.nz = z[0], z[1] - z[0], len(z)
        self.br, self.bz = br, bz

    def __call__(self, x, y, zz):
        r = np.hypot(x, y)
        fr = np.clip((r - self.r0) / self.dr, 0, self.nr - 1.001)
        fz = np.clip((zz - self.z0) / self.dz, 0, self.nz - 1.001)
        i, j = fr.astype(int), fz.astype(int)
        u, v = fr - i, fz - j

        def interp(a):
            return ((1 - u) * (1 - v) * a[i, j] + u * (1 - v) * a[i + 1, j]
                    + (1 - u) * v * a[i, j + 1] + u * v * a[i + 1, j + 1])
        brv, bzv = interp(self.br), interp(self.bz)
        with np.errstate(invalid="ignore", divide="ignore"):
            c = np.where(r > 0, x / r, 1.0)
            s = np.where(r > 0, y / r, 0.0)
        return brv * c, brv * s, bzv


def air_coil_grid(scale, nloops=331):
    r = np.arange(0.0, 2.0001, 0.01)
    z = np.arange(-5.0, 5.0001, 0.01)
    R, Z = np.meshgrid(r, z, indexing="ij")
    br = np.zeros_like(R)
    bz = np.zeros_like(R)
    a = COIL_R
    for z0 in np.linspace(-COIL_L / 2, COIL_L / 2, nloops):
        dz = Z - z0
        den = (a + R) ** 2 + dz ** 2
        m = 4 * a * R / den
        K, E = ellipk(m), ellipe(m)
        q = (a - R) ** 2 + dz ** 2
        bz += (K + (a * a - R * R - dz * dz) / q * E) / np.sqrt(den)
        with np.errstate(invalid="ignore", divide="ignore"):
            brl = dz / (R * np.sqrt(den)) * (-K + (a * a + R * R + dz * dz) / q * E)
        br += np.where(R > 0, brl, 0.0)
    br = np.nan_to_num(br, nan=0.0, posinf=0.0, neginf=0.0)   # grid points on the sheet itself
    bz = np.nan_to_num(bz, nan=0.0, posinf=0.0, neginf=0.0)   # (r = R) lie outside the bore cut
    norm = B_NOM * scale / bz[0, np.argmin(abs(z))]
    return GridField(r, z, br * norm, bz * norm)


def hard_edge_grid(scale, w=0.05, z_end=None):
    r = np.arange(0.0, 2.0001, 0.01)
    z = np.arange(-5.0, 5.0001, 0.01)
    R, Z = np.meshgrid(r, z, indexing="ij")
    b0 = B_NOM * scale
    ze = COIL_L / 2 if z_end is None else z_end   # upstream (-z) end of the field; +z end at +L/2
    f = 0.5 * (np.tanh((Z + ze) / w) - np.tanh((Z - COIL_L / 2) / w))
    dfdz = 0.5 / w * (1 / np.cosh((Z + ze) / w) ** 2 - 1 / np.cosh((Z - COIL_L / 2) / w) ** 2)
    inside = R < COIL_R
    return GridField(r, z, np.where(inside, -0.5 * R * b0 * dfdz, 0.0), np.where(inside, b0 * f, 0.0))


# ------------------------------------------------------------------------------- kinematics
def sample_events(n, rng, th_lo=128.0, th_hi=162.0, zt=0.5):
    th = np.radians(rng.uniform(th_lo, th_hi, n))
    ep = E_BEAM / (1 + E_BEAM / M_P * (1 - np.cos(th)))
    q2 = 4 * E_BEAM * ep * np.sin(th / 2) ** 2
    tau = q2 / (4 * M_P ** 2)
    gd = 1 / (1 + q2 / 0.71) ** 2
    ge, gm = gd, MU_P * gd
    mott = np.cos(th / 2) ** 2 / np.sin(th / 2) ** 4 * ep / E_BEAM / E_BEAM ** 2
    xs = mott * ((ge ** 2 + tau * gm ** 2) / (1 + tau) + 2 * tau * gm ** 2 * np.tan(th / 2) ** 2)
    w = xs * np.sin(th)
    phi = rng.uniform(0, 2 * np.pi, n)
    zv = zt + rng.uniform(-T_LEN / 2, T_LEN / 2, n)
    p = ep  # ultra-relativistic electron
    mom = np.stack([p * np.sin(th) * np.cos(phi), p * np.sin(th) * np.sin(phi), p * np.cos(th)], 1)
    pos = np.stack([np.zeros(n), np.zeros(n), zv], 1)
    return pos, mom, np.degrees(th), w / w.mean()


def track(field, pos, mom, planes, ds=0.004, smax=8.0):
    """RK4 to each z plane (planes in decreasing z). Returns dict plane -> (pos, mom), NaN if lost."""
    n = len(pos)
    x, p = pos.copy(), mom.copy()
    pabs = np.linalg.norm(p, axis=1)[:, None]
    alive = np.ones(n, bool)
    res = {zp: (np.full((n, 3), np.nan), np.full((n, 3), np.nan)) for zp in planes}
    done = {zp: np.zeros(n, bool) for zp in planes}

    def deriv(xx, pp):
        bx, by, bz = field(xx[:, 0], xx[:, 1], xx[:, 2])
        u = pp / pabs
        f = C_LIGHT * Q_E * np.stack([u[:, 1] * bz - u[:, 2] * by,
                                      u[:, 2] * bx - u[:, 0] * bz,
                                      u[:, 0] * by - u[:, 1] * bx], 1)
        return u, f

    s = 0.0
    while s < smax and alive.any():
        k1x, k1p = deriv(x, p)
        k2x, k2p = deriv(x + 0.5 * ds * k1x, p + 0.5 * ds * k1p)
        k3x, k3p = deriv(x + 0.5 * ds * k2x, p + 0.5 * ds * k2p)
        k4x, k4p = deriv(x + ds * k3x, p + ds * k3p)
        xn = x + ds / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
        pn = p + ds / 6 * (k1p + 2 * k2p + 2 * k3p + k4p)
        for zp in planes:
            cross = alive & ~done[zp] & (x[:, 2] > zp) & (xn[:, 2] <= zp)
            if cross.any():
                t = ((x[cross, 2] - zp) / (x[cross, 2] - xn[cross, 2]))[:, None]
                res[zp][0][cross] = x[cross] + t * (xn[cross] - x[cross])
                res[zp][1][cross] = p[cross] + t * (pn[cross] - p[cross])
                done[zp][cross] = True
        x = np.where(alive[:, None], xn, x)
        p = np.where(alive[:, None], pn, p)
        s += ds
        alive &= (np.hypot(x[:, 0], x[:, 1]) < BORE_R) & (x[:, 2] > planes[-1] - 0.05) & (p[:, 2] < 0.05)
        alive &= ~done[planes[-1]]
    return res


def angles(ppos, pmom):
    r = np.hypot(ppos[:, 0], ppos[:, 1])
    er = ppos[:, :2] / r[:, None]
    pr = (pmom[:, :2] * er).sum(1)
    pphi = er[:, 0] * pmom[:, 1] - er[:, 1] * pmom[:, 0]
    pz = np.abs(pmom[:, 2])
    pt = np.hypot(pmom[:, 0], pmom[:, 1])
    return (r, np.degrees(np.arctan2(pt, pz)), np.degrees(np.arctan2(pr, pz)),
            np.degrees(np.arctan2(pphi, pz)))


def wq(v, w, qs):
    o = np.argsort(v)
    c = np.cumsum(w[o]) / w.sum()
    return np.interp(qs, c, v[o])


# --------------------------------------------------------------------------------- checks
def self_checks(rng):
    """Uniform field: alpha must equal 180 - theta; air coil: B on axis vs analytic formula."""
    r = np.arange(0, 2.0001, 0.01)
    z = np.arange(-5, 5.0001, 0.01)
    uni = GridField(r, z, np.zeros((len(r), len(z))), np.full((len(r), len(z)), 0.6))
    pos, mom, th, _ = sample_events(2000, rng, 140, 150, zt=0.0)
    res = track(uni, pos, mom, [-1.0])
    ok = np.isfinite(res[-1.0][0][:, 0])
    _, a, _, _ = angles(res[-1.0][0][ok], res[-1.0][1][ok])
    dev = np.abs(a - (180 - th[ok])).max()
    f = air_coil_grid(1.0)
    zz = np.array([0.0, 1.65, 2.5])
    bz_num = f(np.zeros(3), np.zeros(3), zz)[2]
    an = lambda z0: ((z0 + COIL_L / 2) / np.hypot(z0 + COIL_L / 2, COIL_R)
                     - (z0 - COIL_L / 2) / np.hypot(z0 - COIL_L / 2, COIL_R))
    bz_an = B_NOM * an(zz) / an(0.0)
    return dev, bz_num, bz_an


# ----------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=20000)
    args = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(20261129)

    dev, bnum, ban = self_checks(rng)
    print(f"check uniform field: max |alpha - (180-theta)| = {dev:.3f} deg")
    print(f"check air coil on axis Bz(0,1.65,2.5 m) = {np.round(bnum, 4)} vs analytic {np.round(ban, 4)}")

    fields = {}
    rows = []
    store = {}
    configs = list(itertools.product(["air", "hard"], [0.97, 0.85, 0.70], [0.5, 0.0], [-2.0, -2.5, -2.7]))
    for kind, scale, zt, det0 in configs:
        if kind == "hard" and zt != 0.5:
            continue
        key = (kind, scale)
        if key not in fields:
            fields[key] = air_coil_grid(scale) if kind == "air" else hard_edge_grid(scale)
        f = fields[key]
        planes = [det0, det0 - 0.31, det0 - 0.62]
        pos, mom, th, w = sample_events(args.n, rng, zt=zt)
        res = track(f, pos, mom, planes)
        sig = (th >= 140) & (th <= 150)
        per = []
        for zp in planes:
            pp, pm = res[zp]
            ok = np.isfinite(pp[:, 0])
            r = np.full(len(th), np.nan)
            a = np.full(len(th), np.nan)
            ar = np.full(len(th), np.nan)
            aphi = np.full(len(th), np.nan)
            r[ok], a[ok], ar[ok], aphi[ok] = angles(pp[ok], pm[ok])
            per.append((r, a, ar, aphi))
        inact = np.ones(len(th), bool)
        for r, *_ in per:
            inact &= np.isfinite(r) & (r > R_ACT[0]) & (r < R_ACT[1])
        bz_plane = [float(f(np.array([0.35]), np.array([0.0]), np.array([zp]))[2][0]) for zp in planes]
        for ip, zp in enumerate(planes):
            r, a, ar, aphi = per[ip]
            sel = sig & inact
            if sel.sum() < 20:
                continue
            q = wq(a[sel], w[sel], [0.05, 0.16, 0.5, 0.84, 0.95])
            rows.append(dict(field=kind, scale=scale, B0=round(B_NOM * scale, 3), z_target=zt, det0=det0,
                             plane=ip, z_plane=round(zp, 3), Bz_plane_T=round(bz_plane[ip], 4),
                             acc_140_150=round(w[sel].sum() / w[sig].sum(), 3),
                             alpha_mean=round(np.average(a[sel], weights=w[sel]), 2),
                             alpha_rms=round(np.sqrt(np.cov(a[sel], aweights=w[sel])), 2),
                             alpha_p05=round(q[0], 1), alpha_p16=round(q[1], 1), alpha_med=round(q[2], 1),
                             alpha_p84=round(q[3], 1), alpha_p95=round(q[4], 1),
                             alpha_r_mean=round(np.average(ar[sel], weights=w[sel]), 2),
                             alpha_phi_mean=round(np.average(aphi[sel], weights=w[sel]), 2),
                             alpha_phi_rms=round(np.sqrt(np.cov(aphi[sel], aweights=w[sel])), 2),
                             r_med_mm=round(1000 * wq(r[sel], w[sel], [0.5])[0], 0),
                             r_p05_mm=round(1000 * wq(r[sel], w[sel], [0.05])[0], 0),
                             r_p95_mm=round(1000 * wq(r[sel], w[sel], [0.95])[0], 0),
                             spread_4mm_gap_mm=round(4 * np.tan(np.radians(np.average(a[sel], weights=w[sel]))), 2)))
        store[(kind, scale, zt, det0)] = (th, w, per, inact, sig)
        r1 = per[0][0][sig]
        print(f"{kind} B0={B_NOM*scale:.2f} zT={zt} det0={det0}: acc(all 3 wheels in r 120-590) ="
              f" {w[sig & inact].sum() / w[sig].sum():.3f}; reach wheel1 {np.isfinite(r1).mean():.2f},"
              f" r1 median {1000*np.nanmedian(r1):.0f} mm;"
              f" alpha med per wheel {[rw['alpha_med'] for rw in rows if rw['field']==kind and rw['scale']==scale and rw['z_target']==zt and rw['det0']==det0]}")

    import csv
    with open(os.path.join(OUT, "summary.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    pass  # checks are printed to the log
    make_plots(store, fields)


def make_plots(store, fields):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # field on axis and at r = 0.35 m
    fig, ax = plt.subplots(figsize=(7, 4))
    z = np.linspace(-4, 2, 600)
    for (kind, scale), f in fields.items():
        if scale != 0.97:
            continue
        for rr, ls in [(0.0, "-"), (0.35, "--")]:
            bz = f(np.full_like(z, rr), np.zeros_like(z), z)[2]
            ax.plot(z, bz, ls, label=f"{kind} coil, r = {rr:.2f} m")
    for zp, c in [(-2.0, "C2"), (-2.5, "C3"), (-2.7, "C4")]:
        ax.axvspan(zp - 0.62, zp, color=c, alpha=0.08)
    ax.axvspan(0.2, 0.8, color="k", alpha=0.15, label="target (z_T = +0.5 m)")
    ax.set_xlabel("z [m] (beam -> +z)")
    ax.set_ylabel("B_z [T]")
    ax.set_title("Model field (0.6 T x 0.97); shaded: wheel sets for Det0 = -2.0/-2.5/-2.7 m")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "field_profile.png"), dpi=130)
    plt.close(fig)

    # alpha distributions, nominal geometry, first wheel
    fig, axs = plt.subplots(1, 3, figsize=(13, 4))
    for key, lab in [(("air", 0.97, 0.5, -2.5), "air coil 0.58 T, Det0 -2.5"),
                     (("air", 0.85, 0.5, -2.5), "air coil 0.51 T, Det0 -2.5"),
                     (("air", 0.97, 0.5, -2.0), "air coil 0.58 T, Det0 -2.0"),
                     (("air", 0.97, 0.5, -2.7), "air coil 0.58 T, Det0 -2.7"),
                     (("hard", 0.97, 0.5, -2.5), "hard edge 0.58 T, Det0 -2.5")]:
        if key not in store:
            continue
        th, w, per, inact, sig = store[key]
        sel = sig & inact
        r, a, ar, aphi = per[0]
        axs[0].hist(a[sel], bins=np.arange(0, 50, 1), weights=w[sel], histtype="step", density=True, label=lab)
        axs[1].hist(ar[sel], bins=np.arange(-40, 20, 1), weights=w[sel], histtype="step", density=True)
        axs[2].hist(1000 * r[sel], bins=np.arange(0, 700, 10), weights=w[sel], histtype="step", density=True)
    axs[0].set_xlabel("incidence angle to wheel normal [deg] (first wheel)")
    axs[1].set_xlabel("radial component alpha_r [deg] (<0: towards the beam axis)")
    axs[2].set_xlabel("hit radius on first wheel [mm]")
    for x in R_ACT:
        axs[2].axvline(1000 * x, color="k", ls=":")
    axs[0].legend(fontsize=7)
    fig.suptitle("Elastic e-p, 155 MeV, theta 140-150 deg, tracks inside r = 120-590 mm on all 3 wheels")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "alpha_distributions.png"), dpi=130)
    plt.close(fig)

    # alpha vs theta and vs hit radius, nominal
    key = ("air", 0.97, 0.5, -2.5)
    th, w, per, inact, sig = store[key]
    r, a, ar, aphi = per[0]
    ok = np.isfinite(a)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    sc = axs[0].scatter(th[ok], a[ok], s=1, c=1000 * r[ok], cmap="viridis", vmin=0, vmax=900)
    axs[0].set_xlabel("scattering angle theta [deg]")
    axs[0].set_ylabel("incidence angle, first wheel [deg]")
    axs[0].axvspan(140, 150, color="k", alpha=0.07)
    plt.colorbar(sc, ax=axs[0], label="hit radius [mm]")
    axs[1].scatter(1000 * r[ok], a[ok], s=1, c=th[ok], cmap="coolwarm")
    axs[1].set_xlabel("hit radius [mm]")
    axs[1].set_ylabel("incidence angle [deg]")
    for x in R_ACT:
        axs[1].axvline(1000 * x, color="k", ls=":")
    fig.suptitle("Air coil 0.58 T, target +0.5 m, first wheel at -2.5 m (all theta 128-162 deg)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "alpha_vs_theta_radius.png"), dpi=130)
    plt.close(fig)


def scan(n):
    """Wide scan: which configurations put the 140-150 deg electrons on the pads, and with what alpha."""
    import csv
    rng = np.random.default_rng(7)
    rows = []
    cfgs = []
    for scale in [0.70, 0.80, 0.85, 0.90, 0.97, 1.05, 1.15]:
        for zt in [0.5, 0.0]:
            for det0 in [-1.8, -2.0, -2.2, -2.5, -2.7, -3.0]:
                cfgs.append(("air", scale, None, zt, det0))
                for ze in [1.65, 1.9, 2.2]:
                    if det0 < -ze:
                        cfgs.append(("hard", scale, ze, zt, det0))
    cache = {}
    for kind, scale, ze, zt, det0 in cfgs:
        k = (kind, scale, ze)
        if k not in cache:
            cache.clear()
            cache[k] = air_coil_grid(scale) if kind == "air" else hard_edge_grid(scale, z_end=ze)
        f = cache[k]
        planes = [det0, det0 - 0.31, det0 - 0.62]
        pos, mom, th, w = sample_events(n, rng, 140, 150, zt=zt)
        res = track(f, pos, mom, planes)
        inact = np.ones(n, bool)
        per = []
        for zp in planes:
            pp, pm = res[zp]
            ok = np.isfinite(pp[:, 0])
            out = [np.full(n, np.nan) for _ in range(4)]
            for o, v in zip(out, angles(pp[ok], pm[ok])):
                o[ok] = v
            per.append(out)
            inact &= ok & (out[0] > R_ACT[0]) & (out[0] < R_ACT[1])
        acc = w[inact].sum() / w.sum()
        row = dict(field=kind, scale=scale, B0=round(B_NOM * scale, 3), z_field_end=ze, z_target=zt, det0=det0,
                   Bz_wheel1_axis=round(float(f(np.zeros(1), np.zeros(1), np.array([det0]))[2][0]), 4),
                   acc=round(acc, 3))
        if inact.sum() >= 30:
            for ip in range(3):
                r, a, ar, aphi = per[ip]
                q = wq(a[inact], w[inact], [0.05, 0.5, 0.95])
                row.update({f"a{ip}_p05": round(q[0], 1), f"a{ip}_med": round(q[1], 1), f"a{ip}_p95": round(q[2], 1),
                            f"ar{ip}_mean": round(np.average(ar[inact], weights=w[inact]), 1),
                            f"aphi{ip}_mean": round(np.average(aphi[inact], weights=w[inact]), 1)})
        rows.append(row)
        print(row)
    keys = []
    for rw in rows:
        keys += [k for k in rw if k not in keys]
    with open(os.path.join(OUT, "scan.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys)
        wr.writeheader()
        wr.writerows(rows)


def plot_scan():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    d = pd.read_csv(os.path.join(OUT, "scan.csv"))
    d = d[d.acc >= 0.15]
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5))
    for kind, m in [("air", "o"), ("hard", "s")]:
        g = d[d.field == kind]
        axs[0].errorbar(g.acc, g.a0_med, yerr=[g.a0_med - g.a0_p05, g.a0_p95 - g.a0_med], fmt=m, ms=4,
                        alpha=0.6, label={"air": "air coil (fringe field at the wheels)",
                                          "hard": "field clamped before the wheels (yoke-like)"}[kind])
        axs[1].scatter(g.ar0_mean, g.aphi0_mean, marker=m, s=14, alpha=0.7, label=kind)
    axs[0].set_xlabel("fraction of 140-150 deg electrons on r = 120-590 mm on all 3 wheels")
    axs[0].set_ylabel("incidence angle, first wheel [deg]\n(median, bars 5-95 %)")
    axs[0].axhspan(10, 20, color="k", alpha=0.06)
    axs[0].legend(fontsize=8)
    axs[1].set_xlabel("mean radial component alpha_r [deg] (<0: towards the axis)")
    axs[1].set_ylabel("mean tangential component alpha_phi [deg]")
    axs[1].legend(fontsize=8)
    fig.suptitle("Scan: B0 0.42-0.69 T, field end, target z, wheel z (configs with >= 15 % on the pads)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "scan_alpha_vs_acceptance.png"), dpi=130)


if __name__ == "__main__":
    import sys
    if "--plot-scan" in sys.argv:
        plot_scan()
        sys.exit()
    if "--scan" in sys.argv:
        os.makedirs(OUT, exist_ok=True)
        scan(int(sys.argv[sys.argv.index("--scan") + 1]))
    else:
        main()
