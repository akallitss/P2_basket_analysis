#!/usr/bin/env python3
"""Reference tables of the BASKET signal-electron incidence angle (real P2 field map), for reuse in other studies.

Writes p2_kinematics/reference/:
  incidence_events_B85_baseline.csv  one row per (electron, wheel): signal e- (elastic e-p, 155 MeV, theta 140-150 deg)
                                     that land on r = 120-590 mm on all three wheels. Azimuthally symmetric, so no
                                     hit phi. Columns: wheel, z_m, r_mm, alpha_deg (to the wheel normal),
                                     alpha_r_deg (<0: towards the beam axis), alpha_r_deg, alpha_phi_deg, theta_deg, E_MeV, weight
                                     (cross-section weight; use it when sampling or histogramming).
  incidence_hist.json                weighted histograms for plotting (baseline and the alternative configurations).
Baseline: P2_calc_V2_07T x 0.85 (B_85 = 0.60 T), sb_Target_500_Det0_-2700_Diff_300 (wheels z = -2.70/-3.00/-3.30 m,
target lH2 z = 0.2-0.8 m). See README.md.
"""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import backward_incidence_fieldmap as F  # noqa: E402
import backward_incidence_model as M  # noqa: E402

OUT = os.path.join(HERE, "reference")


def hist(v, w, edges):
    h, _ = np.histogram(v, bins=edges, weights=w)
    return (h / max(h.sum(), 1e-30)).round(5).tolist()


def main(n=100000):
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(20261129)
    a_edges = np.arange(0, 31, 1.0)
    r_edges = np.arange(100, 621, 20.0)
    band_edges = [120, 200, 300, 400, 500, 590]
    out = {"meta": {"alpha_edges": a_edges.tolist(), "r_edges": r_edges.tolist(), "band_edges": band_edges,
                    "map": "P2_calc_V2_07T", "geometry": "sb_Target_500_Det0_-2700_Diff_300 (+ Det0 variants)",
                    "selection": "elastic e-p 155 MeV, theta 140-150 deg, r 120-590 mm on all 3 wheels"},
           "configs": {}}
    cfgs = [("B_85, wheels -2.70 m (baseline)", 0.85, -2.70, "map"), ("B_85, wheels -2.35 m", 0.85, -2.35, "map"),
            ("B_81, wheels -2.35 m", 0.81, -2.35, "map"), ("B_85, wheels -2.00 m", 0.85, -2.00, "map"),
            ("model: air coil 0.58 T, wheels -2.70 m", 0.97, -2.70, "air"),
            ("model: field clamped at coil end, -2.70 m", 0.97, -2.70, "hard")]
    for label, scale, det0, kind in cfgs:
        f = (F.map_field(F.DEFAULT_MAP, scale) if kind == "map" else
             M.air_coil_grid(scale) if kind == "air" else M.hard_edge_grid(scale))
        nn = n if label.endswith("(baseline)") else n // 3
        planes, th, w, per, inact, sig = F.run(f, det0, 0.5, nn, rng)
        sel = sig & inact
        cfg = {"acceptance": round(float(w[sel].sum() / w[sig].sum()), 3), "wheels": []}
        for ip in range(3):
            r, a, ar, aphi = per[ip]
            r_mm = 1000 * r
            q = M.wq(a[sel], w[sel], [0.05, 0.16, 0.5, 0.84, 0.95])
            bands = []
            for lo, hi in zip(band_edges[:-1], band_edges[1:]):
                s = sel & (r_mm >= lo) & (r_mm < hi)
                share = float(w[s].sum() / w[sel].sum())
                bands.append({"lo": lo, "hi": hi, "share": round(share, 3),
                              "q": [round(x, 1) for x in M.wq(a[s], w[s], [0.05, 0.5, 0.95])] if s.sum() >= 20 else None})
            cfg["wheels"].append({"z": planes[ip], "alpha_hist": hist(a[sel], w[sel], a_edges),
                                  "alpha_r_hist": hist(-ar[sel], w[sel], a_edges),
                                  "alpha_phi_hist": hist(np.abs(aphi[sel]), w[sel], a_edges),
                                  "r_hist": hist(r_mm[sel], w[sel], r_edges),
                                  "q": [round(x, 1) for x in q], "bands": bands,
                                  "alpha_phi_mean": round(float(np.average(aphi[sel], weights=w[sel])), 2)})
        out["configs"][label] = cfg
        print(label, "acc", cfg["acceptance"], "wheel medians", [wh["q"][2] for wh in cfg["wheels"]], flush=True)

        if label.endswith("(baseline)"):
            with open(os.path.join(OUT, "incidence_events_B85_baseline.csv"), "w", newline="") as fh:
                wr = csv.writer(fh)
                wr.writerow(["wheel", "z_m", "r_mm", "alpha_deg", "alpha_r_deg", "alpha_phi_deg",
                             "theta_deg", "E_MeV", "weight"])
                ep = 1000 * M.E_BEAM / (1 + M.E_BEAM / M.M_P * (1 - np.cos(np.radians(th))))
                for i in np.flatnonzero(sel):
                    for ip in range(3):
                        r, a, ar, aphi = per[ip]
                        wr.writerow([ip, planes[ip], round(1000 * r[i], 1), round(a[i], 2), round(ar[i], 2),
                                     round(aphi[i], 2), round(th[i], 2), round(ep[i], 2), round(w[i], 4)])
    with open(os.path.join(OUT, "incidence_hist.json"), "w") as fh:
        json.dump(out, fh)


if __name__ == "__main__":
    main()
