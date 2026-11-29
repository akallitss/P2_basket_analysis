#!/usr/bin/env python3
"""Incidence angle of BASKET signal electrons with the collaboration's field map (cross-check of the model).

Same physics and tracking as backward_incidence_model.py, but the field is the P2Sim map
P2_calc_V2_07T (B_z(0) = 0.704 T; the map the BASKET runs use, RunBatchModeHydrogen_args.sh on the P2Sim
basket branch; P2_calc_V2_06T has the same shape at 0.606 T) (drf-gitlab p2/p2simulation/p2fieldmaps, columns: x, r, z [mm], B_r, B_z [T]; read as in
P2Sim src/Field.cc, non-"_rot" branch, i.e. no flip), multiplied by fieldmap_scaling_factor (--bscale; the BASKET
runs label it B_xx: B_85 = 0.85 x 0.704 = 0.60 T, B_81 = 0.57 T, B_70 = 0.49 T).

Geometry: p2geometry branch basket_geometries, sb_Target_500_Det0_-2700_Diff_300 (Gailliard, Jun 2026):
target hull offset +500 mm (lH2 z = 200-800 mm), MM gas at z = -2700 / -3000 / -3300 mm, r = 100-600 mm.
Coil r = 1.36-1.38 m, z = +-1525 mm; FOPI yoke barrel to z = +-1920 mm (magnet_coil.stl, fopi_yoke.stl).

Usage: .venv/bin/python p2_kinematics/backward_incidence_fieldmap.py --map <.../SolenoidFieldmap.dat> [--n 20000]
Outputs: p2_kinematics/out_map/summary.csv, figures.
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import backward_incidence_model as M  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out_map")
DEFAULT_MAP = os.path.expanduser(
    "~/Documents/PostDocSaclay/cea_gitlab_ref/p2fieldmaps/P2_calc_V2_07T/SolenoidFieldmap.dat")


def map_field(path, scale):
    d = np.loadtxt(path)
    r = np.unique(d[:, 1]) / 1000.0
    z = np.unique(d[:, 2]) / 1000.0
    ir = np.searchsorted(r, d[:, 1] / 1000.0)
    iz = np.searchsorted(z, d[:, 2] / 1000.0)
    br = np.zeros((len(r), len(z)))
    bz = np.zeros((len(r), len(z)))
    br[ir, iz] = d[:, 3]
    bz[ir, iz] = d[:, 4]
    assert len(d) == len(r) * len(z), "map is not a full grid"
    return M.GridField(r, z, br * scale, bz * scale)


def run(field, det0, zt, n, rng, spacing=0.30, r_act=(0.120, 0.590)):
    planes = [det0, det0 - spacing, det0 - 2 * spacing]
    pos, mom, th, w = M.sample_events(n, rng, 128, 162, zt=zt)
    res = M.track(field, pos, mom, planes)
    per = []
    inact = np.ones(n, bool)
    for zp in planes:
        pp, pm = res[zp]
        ok = np.isfinite(pp[:, 0])
        out = [np.full(n, np.nan) for _ in range(4)]
        for o, v in zip(out, M.angles(pp[ok], pm[ok])):
            o[ok] = v
        per.append(out)
        inact &= ok & (out[0] > r_act[0]) & (out[0] < r_act[1])
    sig = (th >= 140) & (th <= 150)
    return planes, th, w, per, inact, sig


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--map", default=DEFAULT_MAP)
    ap.add_argument("--n", type=int, default=20000)
    ap.add_argument("--scales", default="0.85,0.83,0.81,0.72,0.70")
    ap.add_argument("--tag", default="07T")
    a = ap.parse_args()
    global OUT
    OUT = OUT + "_" + a.tag
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(1129)

    rows, store = [], {}
    for scale in [float(x) for x in a.scales.split(",")]:
        f = map_field(a.map, scale)
        b0 = float(f(np.zeros(1), np.zeros(1), np.zeros(1))[2][0])
        for det0 in [-2.7, -2.5, -2.4, -2.35, -2.1, -2.0]:
            planes, th, w, per, inact, sig = run(f, det0, 0.5, a.n, rng)
            sel = sig & inact
            acc = w[sel].sum() / w[sig].sum()
            store[(scale, det0)] = (planes, th, w, per, inact, sig)
            line = f"scale {scale:.2f} (B0 {b0:.3f} T) det0 {det0:+.2f}: acc {acc:.3f}"
            for ip, zp in enumerate(planes):
                r, al, ar, aphi = per[ip]
                bz = float(f(np.array([0.35]), np.zeros(1), np.array([zp]))[2][0])
                row = dict(scale=scale, B0_T=round(b0, 4), det0=det0, plane=ip, z_plane=round(zp, 3),
                           Bz_r350_T=round(bz, 4), acc_140_150=round(acc, 3), n_sel=int(sel.sum()))
                if sel.sum() >= 30:
                    q = M.wq(al[sel], w[sel], [0.05, 0.16, 0.5, 0.84, 0.95])
                    qr = M.wq(r[sel], w[sel], [0.05, 0.5, 0.95])
                    row.update(alpha_p05=round(q[0], 1), alpha_p16=round(q[1], 1), alpha_med=round(q[2], 1),
                               alpha_p84=round(q[3], 1), alpha_p95=round(q[4], 1),
                               alpha_mean=round(np.average(al[sel], weights=w[sel]), 2),
                               alpha_r_mean=round(np.average(ar[sel], weights=w[sel]), 2),
                               alpha_phi_mean=round(np.average(aphi[sel], weights=w[sel]), 2),
                               alpha_phi_rms=round(np.sqrt(np.cov(aphi[sel], aweights=w[sel])), 2),
                               r_p05_mm=round(1000 * qr[0]), r_med_mm=round(1000 * qr[1]),
                               r_p95_mm=round(1000 * qr[2]))
                    line += f" | w{ip} med {q[2]:.1f} [{q[0]:.1f},{q[4]:.1f}] ar {row['alpha_r_mean']:.1f} aphi {row['alpha_phi_mean']:.1f}"
                rows.append(row)
            print(line, flush=True)

    keys = []
    for rw in rows:
        keys += [k for k in rw if k not in keys]
    with open(os.path.join(OUT, "summary.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys)
        wr.writeheader()
        wr.writerows(rows)
    plots(store, a.map)


def plots(store, mapfile):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # field: real map vs the air-coil model, on axis and at r = 0.35 m
    fm = map_field(mapfile, 0.85)
    fa = M.air_coil_grid(0.97)
    z = np.linspace(-4, 2, 601)
    fig, ax = plt.subplots(figsize=(7.5, 4))
    for f, lab, c in [(fm, os.path.basename(os.path.dirname(mapfile)) + " x 0.85", "C0"), (fa, "air-coil model (R 1.2, L 3.3 m)", "C1")]:
        for rr, ls in [(0.0, "-"), (0.35, "--")]:
            ax.plot(z, f(np.full_like(z, rr), np.zeros_like(z), z)[2], ls, color=c, label=f"{lab}, r = {rr} m")
    ax.axvspan(-3.3, -2.7, color="C2", alpha=0.12, label="baseline wheels -2.7/-3.0/-3.3 m")
    ax.axvspan(0.2, 0.8, color="k", alpha=0.12, label="target")
    ax.axvline(-1.525, color="k", ls=":", lw=0.8)
    ax.set_xlabel("z [m]")
    ax.set_ylabel("B_z [T]")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "field_map_vs_model.png"), dpi=130)
    plt.close(fig)

    fig, axs = plt.subplots(1, 3, figsize=(14, 4))
    for key, lab in [((0.85, -2.7), "B_85, wheels -2.7/-3.0/-3.3 (sb_..._-2700 geometry)"),
                     ((0.81, -2.35), "B_81, wheels -2.35/... (LaunchAcceptanceJob)"),
                     ((0.85, -2.35), "B_85, wheels -2.35/..."),
                     ((0.81, -2.7), "B_81, wheels -2.7/...")]:
        if key not in store:
            continue
        planes, th, w, per, inact, sig = store[key]
        sel = sig & inact
        if sel.sum() < 30:
            continue
        r, a, ar, aphi = per[0]
        acc = w[sel].sum() / w[sig].sum()
        axs[0].hist(a[sel], bins=np.arange(0, 45, 1), weights=w[sel], histtype="step", density=True,
                    label=f"{lab} (acc {acc:.2f})")
        axs[1].hist(ar[sel], bins=np.arange(-40, 20, 1), weights=w[sel], histtype="step", density=True)
        axs[2].hist(1000 * r[sel], bins=np.arange(0, 700, 10), weights=w[sel], histtype="step", density=True)
    axs[0].set_xlabel("incidence angle, first wheel [deg]")
    axs[1].set_xlabel("radial component alpha_r [deg] (<0: towards the axis)")
    axs[2].set_xlabel("hit radius, first wheel [mm]")
    axs[0].legend(fontsize=6.5)
    fig.suptitle("Real P2 field map: elastic e-p 155 MeV, theta 140-150 deg, on r = 120-590 mm on all 3 wheels")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "alpha_distributions_map.png"), dpi=130)
    plt.close(fig)

    planes, th, w, per, inact, sig = store[(0.85, -2.7)]
    fig, axs = plt.subplots(1, 3, figsize=(15, 4))
    for ip in range(3):
        r, a, ar, aphi = per[ip]
        ok = np.isfinite(a)
        sc = axs[ip].scatter(1000 * r[ok], a[ok], s=1, c=th[ok], cmap="coolwarm", vmin=128, vmax=162)
        for x in (120, 590):
            axs[ip].axvline(x, color="k", ls=":")
        axs[ip].set_xlabel(f"hit radius, wheel {ip} (z = {planes[ip]:.1f} m) [mm]")
        axs[ip].set_ylabel("incidence angle [deg]")
    plt.colorbar(sc, ax=axs[2], label="theta [deg]")
    fig.suptitle("Real map, B_85, wheels -2.7/-3.0/-3.3 m: incidence angle vs radius, all theta 128-162 deg")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "alpha_vs_radius_map.png"), dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()
