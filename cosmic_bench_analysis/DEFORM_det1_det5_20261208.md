# Deformation chain (stages 43-49) on det1 and det5, STD-v1 (8 Dec 2026)

Same chain as det2 (`HANDOFF_det2_deformation_20261127.md`), on the STD-v1 alignment of 7 Dec
(trimmed fit 15 mm, plane z det1 710 / det5 246, census defect lists; `RERUN_STD_V1_20261207.md`).
The first pass of 27 Nov (old alignment, det5 with the 66 bench channels inside) is in
`<run>/_deform_firstpass_20261127/` and is void.

Runs: det1_long5 (415/615 V, 19 Jul, decoded chunks 000-002, 008, 009: 51k tracked events), det5_long1
(420/820 V, 9 Sep, 20 files: 70k). Scans: det1 7-19 mesh + drift (`det1_initial1`, `det1_meshscan1`,
`det1_driftscan2`), det5 9-8 (`det5_initial1`, `det5_meshscan1`, `det5_driftscan1`).

## Code changes (det2 output byte-identical, checked)
- 44: `--det det1|det2|det5`, HV channels from run_config.json, zero-field / repeatability points from the
  data; drift points whose measured mesh is > 5 V off the setting are dropped; warning when there is no
  zero-field point.
- 50: `--drift-key` (drift scan in another run folder), `--gap-max`; alignment voltages from the sub-run name.
- 49: `--gap0` (chamber nominal gap: class edges, v_d calibration regions, stage-44 field axis and gaps
  rescaled from 4 mm), `--water` (wet-gas Magboltz family of `gas_studies/water_scan` for v_d).
- Stage 37 must run before 45 on a new key (it writes `34_study_cache/clusters_cc20.pkl`).
- Stage 47 with `--amp-min` other than 300 writes `47_deform_pulse_maps_amp<N>`; 48/45/49 read the default
  folder, so the main run uses 300 ADC (det5 at 120 ADC kept as a cross-check).

## det1 (P2_1): no gap structure resolved; the timing map is the gain gradient
Commands: `47 det1_long5` (T_ref 113.6 ns, dry Magboltz at 500 V/cm), `48` (+ `--dt-scale=0.85`), `37`, `45`,
`44 --det det1`, `49 det1_long5 --water 0.7 --s-radius 20 --scan-dir <det1 44>`.
- Pad-pair drift time (48, wet diffusion), chamber: **109-116 ns** at 415/615 V (agrees with T_ref).
  4 mm with 0.7 % water gives 98 ns, so the chamber-mean gap is ~4.4-4.7 mm on the wet scale (dry scale
  4.0 mm), the same as the det2 nominal zone (4.4, 4.1-4.7).
- The pulse-shape "gap" map (median 4.66 mm, 5-95 % 4.20-5.08) is **not a gap**:
  against the drift scan per region r = -0.11 (timing) and +0.01 (amplitude stretch); the pad-pair drift
  time runs the wrong way over the preliminary classes (137 / 118 / 110 ns from "thin" to "thick"); the
  track height moves 4.5 mm per mm of "gap" (chi2 ~1400). The ion-tail term follows the gain instead:
  r = -0.78 over 24 regions, -0.90 within connectors, -42 +- 7 ns per e-fold (det2: -16 +- 5).
- Intrinsic gain spread ln G 0.37 (det2 ~0.2, det5 0.20-0.23): 13 um rms if all amplification gap.
- No-hit 2.6 % on 97k tracks; logistic: gain -1.5 per e-fold, angle -3.2 per tan, gap term +0.5 +- 0.5 (n.s.).
- The 7-19 drift scan has **no zero-field point** (sub-run 415_415 was taken at mesh 363 V, dV 49 V), so v_d
  cannot be calibrated in the chamber; v_d is the 0.7 % water table (dry-table variant: `summary_dryvd.txt`).
- Reading: det1 is flat within what this method resolves on a chamber with a 2x gain gradient; quote "no
  gap deformation seen, sensitivity limited by the gain gradient", not "flat to x um".

## det5 (P2_5, 6+ mm frame): gap map confirmed by the drift scan; absolute scale open
Commands: `47 det5_long1 --t-ref 203`, `48` (+0.85), `37`, `45`, `44 --det det5`,
`49 det5_long1 --gap0 6.4 --water 1.5 --scan-dir <det5 44>`. Variant with `--t-ref 170` (stage 58) and v_d
calibrated from the scan: `<run>/_variant_tref170_scanvd/`.
- Pad-pair drift time (48, wet diffusion), chamber: **183-207 ns** at 420/820 V (t_l20 183 +- 3, t_pk 191-207),
  against 170 ns from the stage-58 scan fit. The micro-TPC dilution factor is for 0.5-0.75 % water; det5
  had ~1.5 %, so 48's absolute number is itself uncertain at ~10 %.
- Absolute gap: **6-8 mm, not resolved** (7.7 mm median with T_ref 203 + 1.5 % water; 5.55 mm with T_ref 170 +
  scan v_d on the dry anchor; stage 58: 6.0-6.75 mm). The water and the gap trade against each other
  (CLAUDE.md section 7); do not quote one number.
- Relative map (solid): 5-95 % = 0.92-1.07 of the median (wet variant) to 0.85-1.14 (scan-v_d variant).
  **Thin zone** of ~90-140 pads centred at pad (438-449, 161-173) mm, minimum 0.72-0.85 of the median.
  Connector 8 is the thickest, connector 1 the thinnest.
- Confirmed by the drift scan of the day before, per region: r = +0.79 (timing) and +0.80 (amplitude-curve
  stretch). The ion tail does not follow the gain (r = -0.07), so unlike det1 the timing map is a gap map.
- Which side moves (stage 45, pad level, first variant): b = -0.19 to -0.35 mm of mid-gap height per mm of gap,
  between "board only" (-0.5) and "both" (0); the window is excluded (+0.5 at delta-chi2 26-101).
- Gain spread ln G 0.20-0.23 (7-8 um if all amplification gap). Time spread 28-31 ns per class (single pad,
  l20), consistent with 0.16 x T_d for T_d 175-195 ns.
- No-hit 2.1 % on 51k tracks; logistic: gain -4.2 per e-fold (dominant), angle -0.7, gap -1.4 to -2.4 per
  ln(gap) (thicker = fewer losses, as det2 stage 52).
- 40 isolated weak pads (scattered over the chamber, many on chip-edge channels 63 / 127 / 191; low gain,
  17 % no-hit) fall into the "thinnest" class in the wet variant. They are not a thin zone; check them in the
  census.

## Open
- det5 absolute gap: needs one of a frame measurement, a gas with known water, or a zero-field point taken
  with more statistics (the 9-8 zero point has 13 pulses > 300 ADC).
- det1: a drift scan with a real zero-field point would allow the in-chamber v_d calibration.
- Stages 50-52 not run on det1/det5 (50 needs stage-49 pads.csv with a usable gap class; 52 is det2-specific).
- det4 (being recorded this week) and det3 when data exist: `43 <key>`, then this chain with `44 --det <det>`
  after adding a SETUPS entry.

## Gas and amplification gap (added 8 Dec, afternoon)
- Stage 50 (pad-pair drift time at every drift-scan point, Magboltz Ar/iC4H10 95/5 + water family, zone = all pads):
  `50 det1_initial1 det1_long5 --drift-key det1_driftscan2`: kappa 0.76 -> **0.80 % water (0.65-0.90), gap 4.2 mm
  (4.0-4.4)**, chi2 13.6/9; dry gas best chi2 53. Agrees with stage 57 C (0.72 %, 0.55-0.75 with T_op).
  `50 det5_initial1 det5_long1 --gap-max 9`: only 5 points with pairs; kappa 0.76 -> **1.15 % (0.75-1.8), gap 8.0 mm
  (6.8-9.0)**; kappa 0.85 -> 1.5 %, 6.9 mm; dry best chi2 34 vs 9. Consistent with stage 58 (1.5 %, 6.5-6.75 mm).
  The nominal zone (dry-scale 3.6-4.4 mm of stage 49) is empty on both chambers; use the "all" zone.
- Amplification gap vs gain map (stage 49 S-vs-lnG slope against the stage-54 prediction for a gain map that is all
  amplification gap: -33 to -43 ns per e-fold, I = 125 ns, 1 e-fold = 34.5 um):
  det1 -42 +- 7 (24 regions; -36 +- 5 on 48; -41 within connectors) -> share 0.5-1 (0.5-0.8 if det1's July response
  had det2's July ion transit of 190 ns), amplification-gap rms ~7-13 um. det2 -16 +- 5 -> 0.4-0.5 (~6 um).
  det5 -3 +- 8 (+18 within connectors) -> share < 0.5 at 2 sigma, best 0: det5's gain variation is not the gap.
- Efficiency maps (deck section 4): det1's 7 config noisy pads stay in the denominator at ~20 % (cost 0.6 pt);
  pads 327 / 631 / 635 / 954 are 40-60 % on det1, det2 and det5 (bench channels, 0.2 pt each). Not applied; to decide.
  **Correction 10 Dec:** these four pads are NOT bench channels (different FEU channels on different chambers): each has a
  big insulation pillar on it (std_census class `pillar`). Design loss, kept in the denominator (stage 27: 0.20-0.24 pt). See STAGES.md.
- Real pulses (`deck/make_figs_pulses.py`, leading pad, d_trk < 4 mm, 200-3000 ADC). Same gain (|ln G| < 0.2), drift gap
  class: det2 ridge (x1.59) vs nominal +22 ns at 20 %, rise +10, FWHM +9, amplitude 1400 vs 1100; det5 corner -> thick (+-6 %)
  +17 ns at 20 %. Same gap (+-3 %), lowest vs highest 20 % ln G: det1 rise -6, FWHM -6 ns (d ln G 0.72); det2 -3 / -4
  (0.70); det5 rise +3, FWHM +3 (0.34) and arrival +7-8 ns (delay, no shape change; same at +-2 %). Agrees with the S slopes.
- Pulse model (NOT VALIDATED, removed from the deck on the user's request; data-only slides instead) (`deck/make_figs_pulse_model.py`, stage-54 shaper and ion transit tuned on det2; v_d Magboltz 0.6 % water;
  I ~ g^1.85; d ln G/dg -0.035/um). Not fitted to the changes. Predictions vs measured (20 % time / rise / FWHM, ns):
  det2 ridge drift gap +14 / +15 / +13 vs +22 / +10 / +9; det1 gain as 21 um of amp. gap -5 / -7 / -7 vs -5 / -6 / -6;
  det2 same prediction vs -1 / -3 / -4 (about half); det5 (10 um) -3 / -3 / -3 vs +7 / +3 / +3 (opposite: not amp. gap).
  Agrees with the det1 Fe55 deck waveform slide (fe55_analysis/deck/make_figs_waveforms.py: Fe55 gain quarters -9 ns peak, -5 FWHM).
- Data-only signatures (`deck/make_figs_pulses.py`, pulses_signatures.png): difference of amplitude-normalised mean pulses.
  Drift gap (det2 ridge, det5): negative before the peak, positive after (later, wider): amp x1.27 / x1.21, 20 % time +22 +- 2 /
  +17 +- 3, rise +9.9 / +8.7, FWHM +9.7 / +11.1 ns. Gain at fixed drift gap: det1 the reverse (x1.88, -4.8, -6.3, -6.5 ns),
  det2 the same at ~1/2 (x1.56, -1.1, -3.1, -4.3), det5 the drift-gap sign (x1.26, +7.0, +3.5, +2.4).
- Deck (user request: slide-12 style of the Fe55 deck): average pulses, top in ADC, bottom scaled to 1 (pulses_avg_gap/gain.png).
  Drift gap: det2 thin (x0.85) vs ridge (x1.59) x1.52, peak +50 ns, FWHM +16; det5 corner vs thicker x1.21, +30, +14 (corner
  class 179 pulses). Gain at fixed drift gap: det1 x1.88, peak -10, FWHM -6; det2 x1.56, 0, -4; det5 x1.26, +20, +3.
  Single-pulse slides moved to backup; the difference/bar slide dropped.

## det4 (P2_4), added 10 Dec 2026: ~5.5 mm gap with a thin zone, 0.35 % water

Runs: `det4_long3` (24 h, 430/730 V, 9-10 Dec, connectors 3-6, 8, 9), drift scan `det4_driftscan3` at mesh 430 V,
alignment `det4_initial3` (12-8-26 series). The decoded_root on rays had been cleaned up; the long-run FEU 6/7 raw files
were decoded locally (LaCie `.../long_run_det4_430_730/decoded_root`, 40 files, 14 GB). Alignment: stage-34 trimmed fit,
plane z 244 mm. Commands:

    43_deformation_waveforms.py det4_long3
    48_deform_microtpc.py det4_long3 [--dt-scale=0.85]
    47_deform_pulse_maps.py det4_long3 --t-ref 144
    37_alignment_validation.py det4_long3 ; 45_deform_local_z.py det4_long3
    44_deform_scan_regions.py --det det4            (new SETUPS entry)
    50_deform_scan_microtpc.py det4_initial3 det4_long3 --gap-max 9
    49_deform_decomposition.py det4_long3 --water 0.35 --gap0 5.6 --scan-dir <44 out>

- Drift time at 430/730 V (pad pairs, wet diffusion x0.85): 144 ns all pads (det2 118 ns at the same voltages).
- Gas fit (stage 50, all pads, 23 scan points): 0.35 % water and 5.6 mm at kappa 0.76 (chi2 14.5/21); kappa 0.67-0.85
  gives 0.25-0.45 % and 6.5-5.0 mm; dry gas chi2 33. det4 is slower than det1/det2 at every drift field, which more water
  cannot do (water makes the gas faster at high field): the gap is thicker. Quote 5.6 mm (5.0-6.5).
- Gap map (stage 49, sliding 18 mm, 767 pads): median 5.46 mm, 5-95 % 4.58-6.11 mm; thin zone (108 pads > 0.5 mm below
  the median) centred at pad (325, 237) mm, 0.85 of the median. Confirmed by the pad-pair drift time per zone (stage 48:
  132 / 147 / 156 ns in the thin / median / thick zones, wet diffusion) and by the drift-scan amplitude stretch per
  region (r = +0.62). The drift-scan TIMING check per region is not available: the zero-field point is too weak
  (38 % efficiency, median 66 ADC), so the per-region t0 is not measured.
- Real pulses (deck/make_figs_pulses.py, same gain): thicker zone (x1.10) vs thin (x0.89): x1.36 amplitude, +13 ns at
  20 %, +6.5 ns rise, +8 ns FWHM. Higher gain at the same gap: x1.88, arrival +0.4 +- 0.8 ns, rise -2.4, FWHM -2.6 ns.
- Gain map: ln G spread 0.28-0.29. Ion tail vs gain: -13.4 +- 5.4 ns per e-fold (24 regions), -15.6 within connectors,
  r(S, ln G) = -0.38 per pad -> share 0.3-0.4 of the stage-54 prediction, amplification-gap rms ~5 um (4-5.5), like det2.
- Which surface moves (stage 45, pad level): b = +0.17 to +0.39 over the estimators (board = -0.5, window = +0.5);
  region fit chi2 136/22. Tentatively the window side; det2 and det5 were the board side. Not a result yet.
- Losses: no-hit 0.70 %; logistic fit: gain -1.20 +- 0.15 per e-fold, gap and angle not significant. det4 is the
  thickest Saclay gap and has the fewest lost muons, as stage 52 (gap scaling) expects.
- Time spread per pad (single-pad, l20): 19.7 / 21.2 / 23.3 ns in the thin / median / thick classes = 0.14-0.15 x T_d.

## Fields, det4 at low field, det5 frame, crosstalk (added 10 Dec 2026, afternoon)

- **Field axes.** Stage 16 converts every drift scan with the run's `DRIFT_GAP_MM`, which is 4.0 mm for every key, so its
  V/cm are 40 % too high for det4 (5.6 mm) and 60 % for det5 (6.4 mm). The config was NOT changed (it also feeds stages
  31/42, the study cache and the QA summary); the deck figure (`deck/make_figs_overview.py`) now divides by the measured
  gap of each chamber: det1 4.2, det2 4.4 (nominal zone), det4 5.6, det5 6.4 mm (stage 58), det3 4 mm design. The gas-fit
  figure keeps dV on the x axis on purpose (the gap is what the fit finds).
- **det4 at low field** (stage-16 tables, mesh 430 V, measured gaps): amplitude / plateau 0.65 / 0.96 / 0.98 at 45 / 89 /
  134 V/cm, efficiency 97 / 98 / 99 %; det2 0.53 / 0.75 / 0.78 at 57 / 114 / 170 V/cm, 68 / 81 / 87 %, plateau only at
  ~800 V/cm. det4 plateau signal 1.2x det2 (461 vs 381 ADC). det2's low-field loss is pillar capture (stage 55), so
  det4's drier gas (0.35 % water; the user notes det4 had a somewhat higher gas flow) does not by itself explain it;
  gas flow does not change the field. Stage 41 on det4_long3: 164 vertical no-hit tracks of 30,339 (0.54 %), no peak above
  the 4.6 sigma ceiling (det2: 5 %, 3.0 mm lattice at 10 sigma) - excludes a det2-size shadow, not the pillars. Next test:
  lattice search on the det4 zero-field point (~1300 misses) and a microscope look.
- **det5 gap vs frame.** Frame P2_Frame_V2.0 (P2_Geant_Garfield docs/P2_GEOMETRY.md section 5): 8.000 mm tall, drift foil
  on the ledge at 4.0 mm, window on the 8.0 face, so board-to-window <= ~7.9 mm. Stage 58 (6.0-6.75 mm; 5.0-7.75 over all
  gases) fits under it; the "6.5-8 mm" quoted before (stage-50 fit on 5 points, and the 203 ns pad-pair T_ref) touched the
  frame height and is dropped from the deck. The bow (stage 23, 0.7-1.2 mm) explains the map (thin corner 0.72-0.85), not
  the mean. SPS logbook 28 Jul: det5's drift frame needed modification for the old HV connection, i.e. it is not the
  standard frame: the most likely cause is the foil position / frame, to be measured (detector_db Q11).
- **Crosstalk** (stage 26, ~500 source pulses each): ch +-1/+-2 0.82 / 0.85 / 0.80 / 0.85 / 0.80 % on det1 / det2 / det3 /
  det4 / det5, +-3 0.09-0.16 %, far control -0.09..0.00 %: the DREAM read-out, the same on every chamber.

## Measured gaps in the config, re-runs, det4 pillars at low field (added 14 Dec 2026)

- **Config.** `p2_qa_config.MEASURED_DRIFT_GAP_MM` (by det_tag) is now the default `DRIFT_GAP_MM`: det1 4.2, det2 4.4, det4 5.6,
  det5 6.4 mm, det3 4.0 (design, not measured). These are BENCH MEASUREMENTS (drift-scan fits); the design is 4.0 mm on every
  chamber and none is checked mechanically (Q11, Q18 tentative; `CHECKLIST_microscope_mechanical_20261214.md`). The source string
  is in `cfg.DRIFT_GAP_SOURCE`, the QA summary and the drift-scan PDF. Also fixed: `build_drift_scan_pdf.py` drew v_d on a 3 mm
  slab and titled every chamber "Detector 1"; stage 25 divided by a fixed 4 mm.
- **Stage 16** re-run on all six drift-scan keys. Best timing on the measured gap: det1 615 V = 476 V/cm, 20.9 ns; det2 705 V =
  625 V/cm, 25.0 ns; det3 900 V = 1200 V/cm (4 mm), 63.3 ns; det4 655 V = 402 V/cm, 23.1 ns; det5 820 V = 625 V/cm, 35.3 ns.
- **Stage 42** (det2, 24 Nov scans) on 4.4 mm: r_eff 0.70 / 0.51 / 0.34 / 0.29 / 0.26 / 0.24 mm in 200 V/cm bins from 0 to 1200;
  nominal 430/730 = 682 V/cm, 0.18 mm. The "rise above 1200 V/cm" of the 4 mm version is out of range now. 4 mm output kept in
  `42_pillar_shadow_vs_field_det2_initial2_gap4mm_20261127/`.
- **Stage 23** (bow): det5 on 6.4 mm: timing swing unchanged (36.5 ns peak-to-peak) but v_d at the operating field (625 instead of
  1000 V/cm) is 54.5 instead of 34 um/ns, so the dome is **1.1-2.0 mm = 17-31 % of the gap** (was 0.7-1.2 mm on 4 mm; same relative
  size). det1: the bow model still does not describe it (saddle, 33 % explained). 4 mm outputs in `23_drift_gap_bow_gap4mm_20261214/`.
  Stage 31 is OLD (Gerber lattice) and was not re-run.
- **Stage 62 (new), det4 pillars at low field.** Lattice search on the pooled scan points where a shadow is deepest, pad frame,
  vertical interior tracks. det4: drift 0-179 V/cm (5 points, 3,120 tracks, 13 % no-hit) and mesh 340-370 V (4 points, 2,564
  tracks, 20 % no-hit): no 60-deg triplet; targeted det2 3.0 mm lattice |F|/sigma 0.1-1.9; lattice power S (Gamma(3,1)) max 10.6 /
  12.8 over pitch 2.5-4.5 mm and +-2 deg (1 % global threshold 17.9), 7.7-7.8 at 4.0 mm. Control det2 (same statistics, 40 % / 22 %
  no-hit): S = 96 / 130 at exactly 3.00 mm, targeted 5.3-7.5 sigma. So det4 loses 13-20 % of vertical muons at low field / gain
  but NOT at pillars on a 2.5-4.5 mm triangular lattice: a det2-like capture zone is excluded; the microscope decides why.
- **Noisy pads and the denominator** (checked 14 Dec): `NOISY_PADS` and the auto hot pads (`HOT_PAD_RATIO` 5) drop the pad's HITS
  only (`p2_io.drop_pads_for`); the pad's cell stays in the denominator (only `DEAD_CONNECTORS` / `DEAD_CHANNELS` leave the map,
  `p2_mapping.build_channel_table`). Same on every chamber; it matters for det1_long5 (7 noisy pads, -0.6 pt), det3 (pad 510) and
  det4_long2 (pad 702); det2, det5, det4_long3 have none.

### 14 Dec, later: stage 62 corrected (det4 has the pillars), det5 edge strip

- **Correction to stage 62 above:** det4 does have the 3 mm lattice. `63_pillar_fold_sensitivity.py fitlattice` rotates
  and scales the det2 basis and maximises S: det4_long3 S 37.9, det4_long2 S 47.2, both at 3.005 mm, +0.25 / +0.35 deg
  from det2 (single-trial p 3e-14 / 4e-18, ~2,500 trials). Stage 62 tested det2's orientation only, and stage 41's blind
  search needs each direction above 4.6 sigma alone (det4: 3.3-3.8).
- Stage 42 on det4's own lattice (`42_pillar_shadow_vs_field.py det4_initial3 det4_long3 <lattice_pad.npz>`): dead
  radius 0.34 mm below 200 V/cm, 0.08 at 200-400, ~0 above; 0.61 at mesh 340 V, ~0 from 400 V. det2: 0.70 / 0.51 /
  0.24-0.34; 0.70 at 340 V. det4's pillars capture only when the signal margin is tiny.
- Fold on each chamber's own lattice (`fold --own-lattice`): det2 flat-p 1e-20 / 1e-39 (low field / low gain), det4
  0.06 / 0.65.
- det4 July vs December: lattice origins 0.8 mm apart (two alignments). The July time slices (5 x 2,673 tracks) give S
  13-23, no trend with charging (S 41 pooled).
- **det5 border (stage 64):** on the bottom/right sides the outer ~3 mm of the pads give 5 % any-hit, 29 % at 3-4.5,
  86 % at 4.5-6, 95 % beyond; the < 6 mm band stays at 38-54 % over the whole drift and mesh scan. Left side and det4
  normal. A dead strip (mesh / coverlay / frame), not acceptance, statistics, method or field.
- det5 frame: standard 4 mm (user); the 6.4 mm bench gap is therefore a deformation (inflation candidate) or unmodelled gas.
