# Stage catalogue — DREAM cosmic bench analysis (29 Nov 2026)

Every script in this directory, what it is for, what it needs and whether it is part of the standard procedure.
Inputs: CH = combined_hits_root, M3 = m3_tracking_root, DEC = decoded_root (6.6 GB / run), HR = hits_root,
HV = hv_monitor.csv. "key" = takes a run key (`p2_qa_config.get_config`, Python RUNS or `detector_db/runs/*.json`).
Class: **STD** = standard procedure (`run_standard_qa.sh`), **QA** = standard-type QA run by hand, **SCAN** = voltage
scans, **STUDY** = bespoke study (keep, do not run routinely), **REP** = report builder, **LIB** = library,
**OLD** = superseded (kept for provenance, CLAUDE.md §6: never delete a stage whose conclusion changed).

## Standard procedure (STD-QA v1)

| script | what | inputs |
|---|---|---|
| `run_standard_qa.sh <key> [--census-only\|--skip-pipeline] [--with-lattice]` | the driver | |
| `std_census.py` | automatic read-out defects with no hand config: cabling of every half (any connector, any order), dead / dead-noisy / weak / hot / silent pads, big-pillar pads (class `pillar`), shorted groups; own trimmed alignment and plane-z scan; `defects_proposed.json`, `compare_config.txt`, `census.png` | CH, M3, HV |
| `std_bench_channels.py` | bench vs chamber attribution of every defect across all runs with a census; `<Analysis>/_bench_dream/`, per-run `attribution.json` | census outputs |
| `std_qa_summary.py` | one `std_qa/qa_summary.json` per run for the detector database (operating point, settings, efficiency, accidentals, denominator, defects, flags, figures, sources) | stage outputs |
| `run_p2_pipeline.sh <key>` | stages 02-10, 12, 27, 28, 30-33, 27, 19 (called by the driver); `--scan mesh\|drift` for scans | |
| `p2_study_cache.py` + `34_clustering_matching.py` | robust alignment, pointing, accidental-corrected efficiency (called by the driver) | CH, M3 |
| `41_pillar_lattice.py` | model-free pillar lattice (driver `--with-lattice`; required before any pillar statement, CLAUDE.md §1) | 34 cache |

Validated 29 Nov 2026: with no hand config `std_census` reproduces every hand-found det2 defect on `det2_long_repos`
(45/45 dead channels, 8/8 shorted groups, c9 top flip, the 3 weak pads), det5's c8 top flip, det1's dead connector 2
and hot pads, det3's noisy pad 510. `std_bench_channels` then shows that the det2 dead pin row, the c9 top "flip",
11 of the 13 dead-but-noisy pads, the weak pads and 2 of the 8 shorts are **bench** channels (same FEU channel bad on
det5 in September through a different chamber connector).

Correction 10 Dec 2026: the "weak pads" 327 / 631 / 635 / 954 are not bench channels. They are weak on every chamber through
DIFFERENT FEU channels; each has one of the 5 big insulation pillars (6.15 mm, mask Gerber) on it: ~20 % response within
r + 1 mm of the pillar, the chamber's normal response away from it. `std_census` now tests this from the data (`--pillar-guard`,
`--pillar-margin`) and classes them `pillar`: kept in the denominator (stage 27 books the loss, 0.20-0.24 pt), not a defect,
not attributed; `std_bench_channels` counts `pillar` as a healthy channel. On det2_long_repos pad 327 stays dead_noisy (no
response away from the pillar either; FEU 6 ch 248, bad on det5 and det2 between 8 Sep and 25 Nov, healthy on 19 Jul and 8 Dec).

## Standard-type QA stages (run by the pipeline unless noted)

| stage | what | inputs | class | notes |
|---|---|---|---|---|
| 02 | pad-map validation: occupancy, amplitude, silent pads, order comparison | CH | QA | `--compare-strategies` plot is by eye; cabling is now `std_census` |
| 03 | P2 to M3 rotation / mirror scan, z-theta scan | CH, M3 | QA | plain Procrustes (scale 0.974 on det2): use 34 / census for z |
| 04 | M3 reference QA | M3 | QA | |
| 05 | deep QA: hit map, firing fraction, multiplicity, hot pads | CH | QA | |
| 06 | efficiency maps, ray list, footprint, dead tiles | CH, M3 | QA | no accidental subtraction (in 34) |
| 07 | HV spark QA | HV, CH | QA | |
| 08 | per-pad micro-spark and noise flags (`flagged_pads.csv`) | CH | QA | |
| 09 | pedestal QA | HR | QA | skipped without hits_root |
| 10 | sliding-window efficiency map | 06 | QA | |
| 12 | structural validation, 7 PASS/FLAG tests | CH, M3 | QA | |
| 13 | waveform timing algorithms | DEC, CH | QA (hand) | |
| 19 | per-pad timing map | CH, 06 | QA | a timing map is drift + ion tail + delay (CLAUDE.md §7) |
| 20 | charging-up (efficiency vs time) | 06, CH | QA (hand) | |
| 26 / 29 | crosstalk / shorted-channel waveforms and illustration | DEC, 06 | QA (hand) | shorts now found by `std_census` without DEC |
| 27 | loss breakdown | 06, 31 | QA | its "small pillars" row uses the Gerber 4 mm lattice: void on Saclay chambers |
| 28 | efficiency vs M3 chi2 | CH, M3 | QA | |
| 30 | miss anatomy | 06, DEC | QA | degrades without DEC |
| 31 | pillar shadow vs angle | 06, 30 | OLD | 4 mm Gerber lattice (CLAUDE.md §1); 41/42 replace it |
| 32 | mis-reco anatomy | 06, CH | QA | |
| 33 | M3-vs-P2 blame, event mixing | 06, CH | QA | |
| 34 | robust alignment, pointing, clustering variants, accidentals | cache | STD | default key det2 |
| 41 | pillar lattice (Fourier) | 34 | STD (opt.) | finds triangular lattices only (not the CERN square mask) |
| `p2_channel_qa.py` (+`run_p2_qa.sh`) | raw per-FEU channel QA from a hits path | CH | QA | path based, not run key |

## Voltage scans

| stage | what | notes |
|---|---|---|
| 11 | efficiency vs mesh HV | sub_run naming `mesh_scan_*` |
| 16 | efficiency vs drift (or mesh) HV | reads the DRY gas table: fit drift scans with the wet family (CLAUDE.md §7) |
| 18 | Fe55 spectra, gain vs HV | fe55 keys |
| 25 | time slices inside drift points | |
| `build_hv_scan_pdf.py`, `build_drift_scan_pdf.py` | scan reports | output name per detector: a second scan overwrites the first; det1 text |

## Bespoke studies (keep; not part of the routine)

| stages | topic | notes |
|---|---|---|
| 14, 15, zz_timing_gaussian | Garfield timing simulation, kinematics | 14 hard-codes a 3 mm gap (OLD for absolute numbers) |
| 17 | det3 lifetime autopsy | det3 only, no cfg |
| 21, 22 | combined / conference figures | hard-coded July keys (OLD) |
| 23, 24 | timing-surface bow, timing vs VMM Fe55 gain | det-specific paths |
| 35-40, `nohit_checks/` | det2 alignment 3D, pillar extrapolation, alignment validation, no-hit studies | 38 and `nohit_checks/` fold on the Gerber (OLD per CLAUDE.md §1); 36 uses the measured lattice |
| 42 | pillar shadow vs drift field / mesh V | scan + 41 |
| 43-58 | det2 deformation (drift-gap / gain / delay maps, water, ion transit, det5 gap) | see `AUDIT_det2_deformation_20261127.md`; 49 gives the per-pad drift-gap map |
| 59 | VMM threshold emulation on DREAM data | det2 audit of 29 Nov |
| 60 | VMM efficiency outlook: charge model (`p2_charge_mc.py`) fitted to det2, design scans (gap, pillars, gain, threshold) | `STUDY_vmm_efficiency_outlook_20261129.md` |
| 62 | pillar-lattice search on the LOW-field / low-gain points of a scan series (pad frame, targeted det2 lattice + pitch scan 2.5-4.5 mm); det2 control S 96-130, det4 nothing (14 Dec) | `DEFORM_det1_det5_20261208.md` (14 Dec section) |
| 63 | pillar fold / injection / time slices / `fitlattice` (rotation+pitch+origin from the Fourier phases, writes `<run>/63_lattice_fit/lattice_pad.npz`). det4 HAS the 3.005 mm lattice (S 38-47, +0.3 deg vs det2); stage 42 on it: dead radius 0.08 mm at 200-400 V/cm vs det2 0.51 (14 Dec). Reverses the "no lattice" of stage 62 | `DEFORM_det1_det5_20261208.md` (14 Dec section) |
| 64 | edge band: any-hit fraction vs distance from the outer pad edge per side + every scan point. det5: ~4 mm dead strip on bottom/right, field-independent (14 Dec) | `CHECKLIST_microscope_mechanical_20261214.md` D |
| 65 | efficiency per pillar-mask zone vs mesh and drift voltage + 2-min timeline of one scan point (V3B_final chambers, det6; 17 Dec) | `<long run>/65_zone_scans/` |
| 66 | dead area per zone from the Gerbers (V3B_final, Saclay V1 drawn / measured 3.0 mm, CERN), sliding map with zones, pillar search at the drawn positions, loss per pillar, same-connector controls (det6; 17 Dec) | `<long run>/66_zone_pillars/` |
| 67 | pillar strength k = within-pad slope of the misses on the drawn pillar coverage (pad background free, so gain patches / detachment drop out); det6 zones, det2, det5; closure in 67b (17 Dec) | `<det6 long run>/67_pillar_strength/` |
| 68 | lifted-mesh patches marked on the det6 integration video (registered to the pad frame) against efficiency and signal; loss per pad against pillar area (17 Dec) | `<det6 long run>/68_mesh_detachment_video/` |
| `hv_live_monitor.py`, `hv_trainer.py` | DAQ-side HV tools | not analysis |
| `m3_comparison.py`, `m3_signal_diagnostic.py`, `run_m3_pipeline.sh` | one-off M3 zero-suppression test of 17 Jun | OLD |

## Report builders

| script | state |
|---|---|
| `build_final_pdf.py <key>` | long-run PDF from 02-10, 27-33; voltages (420/600) and the "key observations" text are det1's; output `<RUN>_final_qa.pdf` collides between sub-runs of one run. To generalise (plan phase C). |
| `build_det_report.py --det N` | curated per-detector PDF from hard-coded July/August paths, det1-det4 only. Superseded for new chambers by the dashboard. |
| `build_det1_report.py` | OLD |
| `run_all_reprocessed.sh` | August batch of 18 July/August keys (minimal-cuts profile) |
| `run_stage19_pass.sh` | OLD (stage 19 is in the pipeline) |
| `check_radii.py`, `dump_cuts.py` | tooling: radius guard, `CUTS.md` |

## Libraries

`p2_qa_config` (run registry + `detector_db/runs/*.json` fallback + `STD_PROFILE`), `p2_io`, `p2_align`, `p2_mapping`,
`p2_sparks`, `p2_pad_sparks`, `p2_waveforms`, `p2_study_common`, `p2_study_cache`, `p2_deform`, `p2_deform_model`,
`p2_provenance`.

## Known stale assumptions (do not trust without checking)

- Gerber 4 mm lattice in 27, 31, 38, the overlays of 05/06/10 (Saclay chambers have 3.0 mm, CLAUDE.md §1).
- `drift_gap_mm=4.0` on the det5 keys (measured 6.0-6.75 mm, stage 58) and 3 mm in stage 14.
- Dry Magboltz defaults in 16 and 49, `--dt-scale 1.0` in 48 (use wet gas, CLAUDE.md §7).
- Only `det2_long_repos` carries the std profile (trimmed fit, 2/2 mm guards); every other Python key is historical
  (plan phase C re-runs them).
- The det2 keys' hand defect lists mix chamber and bench channels (see the bench page / `_bench_dream/README.md`);
  for efficiency they must all be dropped regardless, but repairs on the chamber should target only the chamber ones.
