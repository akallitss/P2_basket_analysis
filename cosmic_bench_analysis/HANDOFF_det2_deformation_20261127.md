# HANDOFF — det2 deformation study, 27 Nov 2026 (night), updated 28 Nov

> **28 Nov:** stages 51 (scan waveforms) and 52 (time resolution vs lost muons) are in the audit, sections
> 12-13; the thin-centre depth is now a range (section 14). Nothing earlier was reversed.

**Read `AUDIT_det2_deformation_20261127.md` first** (findings, evidence, numbers, open points) and
`P2_basket_analysis/CLAUDE.md` section 7 (rules). This file only says where things are and how to rerun.

## State

| what | where | state |
|---|---|---|
| code | `P2_basket_analysis` `main`: stages 43-52, `p2_deform.py`, `p2_deform_model.py`, `gas_studies/water_scan/` | committed |
| det2 products | `…/Analysis/det2/p2_det2_long_run_430_repositioned_11-25-26/long_run_det2_430_730/{43_deformation, 45_deform_local_z, 46_deform_fe55_vs_mip, 47_deform_pulse_maps, 48_deform_microtpc, 49_deform_decomposition}` | final re-run with the committed code |
| det2 scan products | `…/Analysis/det2/p2_det2_alignment_mesh_drift_scan_long_run_430_11-24-26/{44_deform_scan_regions, 50_deform_scan_microtpc, 51_deform_scan_waveforms}` | done; 51 holds per-sub-run `wf_table.pkl`/`wf.npy` (not in git) |
| scan waveforms (raw) | `decoded_root` of the 24 Nov sub-runs copied from rays to the LaCie data tree (32 sub-runs, 13.8 GB, verified) | done |
| trade-off | `…/long_run_det2_430_730/52_deform_tradeoff/` (`tradeoff.csv`, `tradeoff.png`, `tracks.pkl` cache) | done, dry gap scale |
| det1 / det5 cross-check | same folder names under `det1/…/long_run_det1_415_615/` and `det5/…/long_run_det5_420_820/` (43, 47, 48, 49) | first pass only (audit section 9) |
| CERN note | `cern-site/notes/2026-11-27-how-det2-is-bent-reading-a-detectors-shape-from-its-pulses.html` (sections 8, 10, 12 carry stages 51/52; pushed) | **deployed and live**: pedagogical page with cartoons, an interactive pulse builder and charts drawn from `49_deform_decomposition` (data bundle built by a scratch script from pads.csv, classes.csv, regions*.csv, 45/48 tables; regenerate the numbers by hand if the stages are re-run). The 26 Nov note is unchanged. |

## Rerun (det2)

```
cd cosmic_bench_analysis ; PY=../.venv/bin/python
$PY 43_deformation_waveforms.py det2_long_repos        # 15-30 min, reads decoded_root once; needs 34
$PY 47_deform_pulse_maps.py det2_long_repos --t-ref 125
$PY 48_deform_microtpc.py det2_long_repos
$PY 45_deform_local_z.py                               # reads 47's pad_gap_prelim.csv
$PY 44_deform_scan_regions.py                          # 24 Nov scans, hit level
$PY 49_deform_decomposition.py det2_long_repos --scan-dir <…/44_deform_scan_regions>
$PY 48_deform_microtpc.py det2_long_repos --dt-scale=0.85   # wet-gas diffusion -> 48_deform_microtpc_dt0.85/
$PY 50_deform_scan_microtpc.py                          # pad pairs at every scan point (hits only)
(cd ../gas_studies/water_scan && $PY joint_gap_water.py)  # gap vs water, with the operating-point drift time
$PY 51_deform_scan_waveforms.py                         # scan waveforms; 1-2 h first time, cached afterwards
$PY 52_deform_tradeoff.py                               # trade-off; --gap-scale 1.11 relabels the gap axis only
```

For another chamber: 34 (alignment) must exist for the run key; `47` takes `--ref-conn` (connectors used as
the reference zone) and `--amp-min`; `49` takes `--s-radius 20` when the gain varies on a short scale
(det1). Without `--scan-dir` stage 49 uses the dry-gas table and does not correct the collection vs field.
`43_deformation/wf.npy` + `wf_table.pkl` are 100-150 MB per run and are NOT in git (Analysis tree).

## What to look at first

`49_deform_decomposition/summary.txt`, `deformation_maps.png` (gap, drift time, spread, amplitude,
intrinsic gain, amplification gap, ion tail, delay), `consistency.png` (two days / methods, ion tail vs
gain, which surface), `effects.png` (lost muons, pillar shadow, amplitude, time spread vs gap),
`ridge_profile.png`; per-pad table `pads.csv`.

## Open, in suggested order

1. Bench check of the ridge on both faces (audit section 10.1), and a 1 h run at another gas overpressure.
2. det5: drift time 1.5 x det2's from the pad pairs. Check the drawings / gas of September before using any
   det5 drift-field or timing number; then redo 47 with `--amp-min 120` (low gain).
3. Put the deformation into the efficiency story: stage 27's loss table and the 27 Nov pillar audit quote
   chamber averages over an uneven gap; the shadow model of stage 36 should take the local gap.
4. Gas: ~0.7 % water reproduces the drift scan (audit section 8). Confirm with a hygrometer / flow scan; it sets
   the common mm scale of the gap map (factor 1.0-1.18). Repeat 62 and 125 V/cm at the end of a drift scan
   (amplitude loss at low field is not attachment).
5. July Fe55 open points (gain contrast, neighbour-pad signal), amplification-gap number from Garfield++.
6. Ion crossing time: the mesh scan says < ~40-100 ns, textbook mobilities 240-350 ns (audit section 12).
   Garfield++ ion transport for 150 um at 430 V; it also gives the expected ion-tail slope of section 5.
7. Thin-centre depth (audit section 14): a 2 h run at dV 100-125 V would fix it.
8. If the trade-off feeds a design choice: re-run stage 52 on the next chamber with a drift scan, since its
   pillar layout and threshold set the absolute losses (only the gap scaling transfers).
