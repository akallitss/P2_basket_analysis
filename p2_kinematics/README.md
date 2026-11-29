# Incidence angle of P2 backward (BASKET) signal electrons on the wheels — first model, 29 Nov 2026

Rough answer while waiting for the collaboration's field map and wheel positions.

## Answer

**Signal electrons (elastic e-p, θ = 140–150°, 155 MeV, E' ≈ 119 MeV) hit the wheels at ≈ 10–20° from the
normal (typical median 13–17°, 5–95 % envelope ≈ 5–25°, extremes 2–33°).** The inclination is almost purely
**radial, pointing towards the beam axis**: the hit radius shrinks from wheel 1 to wheel 3, e.g. 540 → 470 → 400 mm.
The tangential (φ) component is ≈ 0 if the field is gone at the wheels. It is 2–5° in an air-coil fringe of
0.07–0.13 T and up to 10–13° if the wheel still sits in ≳ 0.25 T.

This holds in every configuration of a wide scan (B0 0.42–0.69 T; field clamped at the coil end or 0.25/0.55 m
behind it, or a free air-coil fringe; target centre at 0 or +500 mm; first wheel at z = −1.8 … −3.0 m) that puts
≥ 15 % of the 140–150° electrons on r = 120–590 mm on all three wheels (`out/scan_alpha_vs_acceptance.png`).
Configurations that put more of them on the pads do not shift the angle (no trend in the left panel).

The 30–40° of earlier notes is the angle *inside* the uniform 0.6 T bore (α = 180° − θ, conserved). It applies
only if the wheels sit in the full field, which is not what the collaboration simulates (wheels 0.35–1.4 m beyond
the coil end). The picture behind the 10–20°:

- Leaving the solenoid, the canonical angular momentum of an electron from the axis is zero, so where B → 0 the
  azimuthal momentum vanishes (Busch). The track becomes a straight line in a plane containing the beam axis,
  inclined by the radial momentum it had at the exit.
- Only the helix phases that come back *inwards* land on three wheels 0.62 m apart inside r = 120–590 mm.
  That requires tan α ≲ 0.47 m / 0.62 m and selects ~10–20°.
- In a slowly falling fringe field (air coil), the adiabatic invariant p_T²/B gives the same 10–17°, with a small
  tangential remainder.

## Model (`backward_incidence_model.py`)

| Item | Assumption | Source |
|---|---|---|
| Physics | elastic e-p at 155 MeV, Rosenbluth with dipole FF, θ 140–150°, φ uniform, vertex uniform over the 600 mm lH2 on the axis; no dE/dx, multiple scattering or radiative tail (≈ 1° and a few % of p) | P2 TDR (arXiv:1802.04759) |
| Field | finite air-core current sheet R = 1.2 m, L = 3.3 m, centred at z = 0, normalised to B_z(0) = 0.6 T × scale (exact loop fields). Variant "hard": uniform B0 ending with a 5 cm tanh edge at the coil end or 0.25/0.55 m beyond it (a stand-in for an iron yoke / end cap) | coil numbers from P2Sim `fieldmaps/*/SolenoidFieldmap.info`; the real map `P2_calc_V2_06T` and the FOPI yoke are **not** in the model |
| Geometry | target centre +500 mm (also 0), beam along +z; three wheels 310 mm apart starting at z = −2.0 … −2.7 m (scan −1.8 … −3.0 m); active pads r = 120–590 mm; tracks lost beyond r = 1.15 m | P2Sim `basket` branch, `analysis/BASKET/RunAnalysis.sh` configs `sb_Target_500_Det0_<z>_Diff_300_B_<scale>`; SPS plane spacing 320/630/940 mm; CERN bulk mask |
| Checks | uniform field: α = 180° − θ to 0.000°; on-axis B_z at 1.65 / 2.5 m vs analytic finite solenoid: 0.3499 / 0.1427 vs 0.3486 / 0.1419 T | `out/main.log` |

Outputs: `out/summary.csv` (nominal configurations, per wheel: acceptance, α percentiles, α_r, α_φ, hit radius,
lateral spread over a 4 mm gap), `out/scan.csv` (wide scan), figures `field_profile.png`,
`alpha_distributions.png`, `alpha_vs_theta_radius.png`, `scan_alpha_vs_acceptance.png`.

Run: `.venv/bin/python p2_kinematics/backward_incidence_model.py --n 20000` (≈ 5 min), `--scan 3000` (≈ 30 min),
`--plot-scan`.

## Caveats

- **Acceptance is not predicted.** In this model the pads catch at most 20–70 % of the 140–150° electrons, mainly on
  r = 350–590 mm. The real field map and wheel z must put them on the pads more fully. The incidence angle did not
  depend on that in the scan, but the inner rings deserve a look with the real map. Along a wheel, α correlates
  with radius (`alpha_vs_theta_radius.png`), and in this model the inner radii are reached by θ < 140° at 25–35°.
- With the wheels inside the uniform field (not the simulated layout), α would be 30–40°.
- At the wheels, low-energy background (Møller and δ electrons, Compton electrons from the 50–150 keV photons) has
  its own, much broader angular distribution. This note covers signal electrons only.

## Questions for the collaboration (tomorrow)

1. Wheel z positions (first wheel, spacing) and target centre in the field-map frame: are the
   `sb_Target_500_Det0_-2000…-2700_Diff_300_B_70…85` runs the current baseline, and what is `B_xx`?
2. The `P2_calc_V2_06T` field map, B on the wheels: does it include the FOPI yoke? Access to the LFS objects of
   `drf-gitlab.cea.fr/p2/p2fieldmaps` and `p2geometry` (`solenoid_backangle_micromega` STLs) would let this
   model be replaced by the real map in an hour.
3. The momentum direction of signal electrons at the MM planes from the existing P2Sim BASKET output (the
   `MM*_drift` trees have x, y; are px, py, pz stored?). That would be the direct answer.

## What it means for the design (connect to the bench numbers)

- A 10–20° track crosses a 4 mm drift gap over 0.7–1.5 mm laterally (`spread_4mm_gap_mm`), radially. That is
  3–6 × the pillar dead radius at the nominal point (0.18–0.33 mm, repo CLAUDE.md §3). The pillar-shadow no-hit
  loss, which on the bench is 5 % for vertical tracks and ~1 % above 16°, should be in the bench's 10–20° columns.
  Stage 52 (`AUDIT_det2_deformation_20261127.md` §8): at 4 mm, 2.4 % / 1.7 % lost for 10–15° / 15–20° against
  5.3 % at 0–5°, time spread 22–24 ns. **Normal-incidence beam tests (SPS) are the pessimistic case for P2**;
  tilting a chamber by ~15° about a tangential axis would reproduce P2.
- The smearing is along r, across the 11.43 mm radial pad pitch: ~10 % of tracks share a ring boundary at 15°
  in 4 mm, almost none share in φ.
- Time spread scales as k(θ) T_d with k = 0.166–0.174 at 10–20° (stage 52), ~5 % worse than at normal incidence.
- The angle sign matters for any stand that emulates P2: tracks converge towards the beam axis.
