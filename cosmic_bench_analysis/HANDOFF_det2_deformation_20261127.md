# HANDOFF — det2 deformation study, 27 Nov 2026 (night), updated 28 Nov

> **28 Nov:** stages 51 (scan waveforms) and 52 (time resolution vs lost muons) are in the audit, sections
> 12-13; the thin-centre depth is now a range (section 14).
>
> **28 Nov, evening (follow-ups, stages 53-58, audit sections 14 and 16-20):** one conclusion is REVISED: the
> gain map is only about half amplification gap (ion transit 130 ns from the pulse shape, stage 54; d ln G / d gap
> -0.033..-0.040 per um, stage 57), so the amplification-gap rms is ~6 um (5-8), not 10 um (audit section 5 carries
> the correction block). New: the low-field amplitude loss is charge capture at the pillars ~1/E (55); the delay map
> is one third trigger light path (56); the Fe55 second pad is a DREAM-chip artefact, 1.30 of the 1.56 gain
> contrast unexplained, water in every chamber's scan (57); det5's drift gap is ~6.6 mm (58).

**Read `AUDIT_det2_deformation_20261127.md` first** (findings, evidence, numbers, open points) and
`P2_basket_analysis/CLAUDE.md` section 7 (rules). This file only says where things are and how to rerun.

## State

| what | where | state |
|---|---|---|
| code | `P2_basket_analysis` `main`: stages 43-52, `p2_deform.py`, `p2_deform_model.py`, `gas_studies/water_scan/` | committed |
| det2 products | `…/Analysis/det2/p2_det2_long_run_430_repositioned_11-25-26/long_run_det2_430_730/{43_deformation, 45_deform_local_z, 46_deform_fe55_vs_mip, 47_deform_pulse_maps, 48_deform_microtpc, 49_deform_decomposition}` | final re-run with the committed code |
| det2 scan products | `…/Analysis/det2/p2_det2_alignment_mesh_drift_scan_long_run_430_11-24-26/{44_deform_scan_regions, 50_deform_scan_microtpc, 51_deform_scan_waveforms}` | done; 51 holds per-sub-run `wf_table.pkl`/`wf.npy` (not in git) |
| scan waveforms (raw) | `decoded_root` of the 24 Nov sub-runs copied from rays to the LaCie data tree (32 sub-runs, 13.8 GB, verified) | done |
| trade-off | `…/long_run_det2_430_730/52_deform_tradeoff/` (`tradeoff.csv`, `tradeoff.png`, `tracks.pkl` cache) and `52_deform_tradeoff_gs1.11/` (best-estimate mm) | done |
| follow-ups 28 Nov | long run: `53_deform_thin_centre/`, `56_deform_delay_map/` (`m3_raw/` 3.7 GB, not in git), `57_deform_gain_contrast/`; 24 Nov scan folder: `54_deform_ion_transit/`, `55_deform_lowfield_amplitude/`; det5 drift scan: `det5/p2_det5_alignment_mesh_drift_scan_9-8-26/drift_scan/58_deform_det5_gap/`; Garfield ion transport `gas_studies/ion_transit/` | done |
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
$PY 53_deform_thin_centre.py                            # thin / nominal estimators on the same pads
$PY 54_deform_ion_transit.py                            # ion transit fits (Garfield in gas_studies/ion_transit, lxplus run_lxplus.sh)
$PY 55_deform_lowfield_amplitude.py                     # low-field charge vs pillars (24 Nov scan)
$PY 56_deform_delay_map.py det2_long_repos              # delay map vs trigger light path, trace lengths
$PY 57_deform_gain_contrast.py                          # gain contrast, Fe55 second pad, water elsewhere (Magboltz cached)
$PY 58_deform_det5_gap.py                               # det5 drift scan: gap vs gas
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

1. Bench check of the ridge on both faces (audit section 10.1, sheet in section 15), and a 1 h run at another
   gas overpressure.
2. det5: measure the drift gap mechanically (frame height / feeler gauge, or window-mesh capacitance); the
   cosmic data say ~6.6 mm (stage 58, audit section 20). Then redo 47 with `--amp-min 120` (low gain).
3. Put the deformation into the efficiency story: stage 27's loss table and the 27 Nov pillar audit quote
   chamber averages over an uneven gap; the shadow model of stage 36 should take the local gap. Below ~500 V/cm
   the pillars also capture charge (stage 55).
4. Water: a hygrometer on the exhaust and a flow scan (fraction ~ 1 / flow). Every scan fitted so far has
   0.6-1.5 % (audit section 19 C).
5. Bench-time items that settle several points at once: an Fe55 run in RAW mode at the November settings on
   the muon electronics (gain contrast 1.30, the Fe55 second-pad artefact, the July/November response change,
   the gap part of the gain map); one DREAM pulser run (`Feu_Pulser_Enable`, peaking time); a 2 h run at dV
   100-125 V (thin-centre depth) with 62 / 125 V/cm repeated at the end (pillar charging, stage 55); the board
   turned by 90-180 deg (trigger vs trace length, stage 56).
6. Ion transit 130 ns (data) vs 296 ns (Garfield, textbook mobility): needs a broadband-amplifier Fe55
   waveform or a measured Ar/iC4H10 ion mobility (audit section 18).
7. If the trade-off feeds a design choice: use `52_deform_tradeoff_gs1.11/` (true mm); re-run stage 52 on the
   next chamber with a drift scan, since its pillar layout and threshold set the absolute losses.
8. lxplus scratch dirs `~/stage54_ion`, `~/stage57_lx`, `~/stage57_sps_water`, `~/stage58_*` can be deleted once
   the results are committed (copies are in the output folders).
