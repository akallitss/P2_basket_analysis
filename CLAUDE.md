# P2_basket_analysis — project rules for analysis sessions

These are lessons from the det2 cosmic-bench audit of 27 Nov 2026
(`cosmic_bench_analysis/AUDIT_det2_pillar_lattice_20261127.md`). They exist so the
same mistakes are not made again. Read them before any efficiency, pillar or
no-hit study.

## 1. Never trust a drawing for a geometry test: measure it from the data first

- The Saclay-bulked P2 chambers (det1-det4) have their small pillars on a
  **3.0 mm** triangular lattice, not the 4.0 mm of the Gerber
  (`Detector_Drawings/Version_Apr26/Insulation_masks/V1|V2`), and the mask film
  is shifted about (-2, +1) mm in the pad frame. Every bulk sheet and slide says
  "Mask_M2_V2, 4 mm"; the data say otherwise. Until a microscope check is on
  record, the Gerber is wrong for pillar positions.
- Before folding tracks on ANY assumed structure (pillar lattice, mesh, pad
  pattern, mask), run the model-free search: `41_pillar_lattice.py` (2D Fourier
  of the no-hit positions, all wavelengths and directions). A real periodic
  shadow shows up as a 60- or 90-degree set of peaks well above the
  sqrt(2 ln N_trials) noise ceiling. Only then fold.
- A negative result from a folded/offset scan ("no shadow at the Gerber
  positions, nor for any shift within a cell") only excludes THAT lattice. It
  says nothing about a lattice with a different pitch. Say so explicitly in the
  write-up instead of concluding "no pillar effect".
- Pillar lattices are fixed to the board: carry them between runs of the same
  chamber in the PAD frame (`41_pillar_lattice/lattice_pad.npz`), and
  cross-check the origin by the Fourier phase on the new run.

## 2. Cross-check a "mechanism is open" conclusion against the simplest geometry

- The no-hit loss had every signature of a sub-mm periodic dead structure
  (depends on lateral spread 4 mm * tan theta, uniform in position at the 0.7 mm
  scale, present in 87 % of cases as "charge never arrives"). The handoff listed
  pillars as excluded on the strength of the folded test above. When the
  signatures point at one mechanism and one test excludes it, re-examine the
  test's assumptions before looking for exotic mechanisms.
- A fit that prefers an unphysically wide edge (stage 31's big-pillar sigma 2.4
  mm against a 0.7 mm pointing) is a registration problem until proven
  otherwise. Fit each object separately (centre, radius, edge) before fitting
  them jointly at drawn positions.

## 3. The shadow depth is not geometry alone

- The effective dead radius of the pillars moves with the signal margin: 0.70 mm
  at low drift field (< 200 V/cm) or low gain, 0.24-0.26 mm at 800-1200 V/cm, 0.18-0.33 mm
  at the nominal 430/730 point (682 V/cm on det2's 4.4 mm) depending on the run (gas quality,
  charging state). Fields are on each chamber's bench-measured gap
  (`p2_qa_config.MEASURED_DRIFT_GAP_MM`, since 14 Dec 2026; numbers before that used 4 mm,
  i.e. det2 fields 10 % too high, det4 40 %, det5 60 %). The "rise above 1200 V/cm" of the
  4 mm version is gone: det2's scan ends at ~1200 V/cm on 4.4 mm.
  Never quote a pillar loss without the operating point and the run; use
  `42_pillar_shadow_vs_field.py` on the scan series.
- Run-to-run efficiency differences at identical voltages are first a shadow
  depth question, not a position or alignment question.
- Design extrapolations use loss = pi (r_drawn + delta)^2 / cell with delta from
  the measured margin table (audit section 5), never the drawn radius alone and
  never a model fitted on the wrong lattice (old stage 36 numbers are void).

## 4. Alignment and denominators (unchanged rules, still easy to get wrong)

- Pad->M3 alignment: always the trimmed fit (`fit_transform(..., trim_mm=15)`);
  the plain least squares is biased by second particles (scale 0.978, apparent
  pointing 3 mm instead of 0.7 mm). The det2 keys carry it; other keys still
  need switching and a full re-run before numbers are compared side by side.
- Guards: 2 mm at dead tiles and the outer edge with the trimmed alignment.
  The old 6 mm guard was compensating misalignment.
- Quote live-area efficiency AND the excluded fraction (det2: 322 of 1280 pads
  outside the denominator). A fixed-hardware number is a different number.
- Efficiency definition: closest CC-20 cluster within 20 mm of the track, with
  the event-mixing accidental subtraction (0.94 %). Seed thresholds remove the
  soft-edge pillar tracks first (50 ADC costs 0.8 pt) - do not add one.

- Spark veto (fixed 17 Dec 2026): `vetoed_ids_from_hits` now vetoes every trigger in a spark window, using the event times
  of the M3 files. Before, events without P2 hits stayed in as misses (det6 at 410 V -7.7 pt, det5 long run -0.3 pt,
  other chambers <= 0.05). A new veto must never be built from the hits file alone.

## 5. Clustering: do not spend more sessions on it

- Tile adjacency and 20 mm links are identical on P2 (12 mm pads, no charge
  spreading); timing does not separate in-time second particles; neighbour-
  seeded thresholds find nothing (0.05 sub-threshold neighbours per hit).
- The only recoverable loss below the hit finder's 5-sigma threshold is a
  matched-filter second pass on the pad under the track: +0.4 pt at 3 sigma,
  +0.28 at 4 sigma, angle- and pillar-independent (Landau low tail). It is
  track-guided, so it is a bench-only number; keep it separate if ever used.

## 6. Bookkeeping

- Write the lattice/alignment/guard assumptions of every number into the
  summary file the stage produces; a handoff that says "no shadow" must say on
  which lattice.
- When a stage's conclusion is reversed, leave the stage, add the correction to
  the handoff banner and the audit, and point the CERN note at a correction
  block rather than silently re-deploying.
- Git: work on `main`, commit at wrap-up, push with
  `git push https://github.com/akallitss/P2_basket_analysis.git main`
  (the `origin` SSH remote has no key here; never the CEA GitLab remotes).
- Python: `P2_basket_analysis/.venv/bin/python`; `run_p2_pipeline.sh` by
  absolute path; `garfield_inputs/*.csv*` are git-ignored.

## 7. Deformation, drift gap and pulse timing (audit of 27 Nov 2026)

Source: `cosmic_bench_analysis/AUDIT_det2_deformation_20261127.md`. Read it before any timing-map,
gain-map or position-dependent efficiency study.

- The drift gap of det2 is **not 4 mm**: 3.3 mm in the centre, 4.0 mm over most of the area, 6-7 mm in a
  ridge along the left side (per-pad table: `<run>/49_deform_decomposition/pads.csv`). Anything that
  depends on the drift field, the primary charge or the lateral spread of a track (pillar shadow,
  efficiency, time resolution, amplitude) changes with it. Quote such numbers per drift-gap class, or say
  that they are chamber averages over an uneven gap.
- A map of peak time, rise time or pulse width is three things at once (drift time, ion tail, delay). Do
  not read it as one of them. Use the quantities that isolate one: the pulse-to-pulse time spread on
  single-pad events and the pad-pair time difference vs the M3 slope (drift only), the mean-pulse cross fit
  (drift if the response is the same), the zero-drift-field point and the early quantiles (delay).
  Stages 47, 48, 44.
- A muon amplitude map is not a gain map. Divide by the primary charge (proportional to the local gap) and
  the collection at the local field first (stage 49 `lnG`). The uncorrected map correlates with the gap
  at r = 0.5.
- Convert a drift time into a gap with the drift velocity measured in the chamber's own drift scan
  (`49_deform_decomposition.py --scan-dir <44 output>`), anchored at the nominal field. The dry Magboltz
  table for Ar/iC4H10 95/5 is right above 600 V/cm and 5-35 % too fast between 500 and 250 V/cm on the bench.
  The bench gas behaves like Ar/iC4H10 with ~0.7 % water (`gas_studies/water_scan/`): slow at low field and,
  18 % faster than dry gas at 750 V/cm. A drift scan alone cannot separate more water from a thinner gap (a
  valley: 0.9 % at 3.5 mm to 0.5 % at 5.0 mm), but a gap cannot replace the water. The drift time at the
  operating point from the pad pairs breaks the tie, but its dilution factor depends on the transverse
  diffusion, i.e. again on the water: use the wet-gas diffusion in the model (`48 --dt-scale=0.85`, stage 50
  kappa 0.76). det2: 0.6 % water (0.55-0.70), nominal zone 4.4 mm (4.1-4.7). Gap RATIOS between zones are
  solid; the millimetres of stage 49 are on the dry-gas scale, best factor 1.11 (1.04-1.19).
- Time spread from all hits contains pad sharing (a pad that sees only part of the gap fires early or late).
  The intrinsic number is on single-pad events.
- To say which surface is displaced, use the M3 track height per gap class with estimators that do not use
  the amplitude ratio of two pads (stage 45). Stage 35's tilt and bow numbers are void (corner-touching pads
  were counted as neighbours).
- Two independent absolute drift times now agree for the det2 nominal zone at 430/730 V: 118 ns from the pad
  pairs with wet diffusion (stage 48) and 118 ns from the scaling of the time spread over the scan waveforms
  (stage 51). The cross-fit of mean pulses between scan points (stage 51 profile) does NOT fix the absolute
  scale with 30 min per point (it trades against a delay of the lowest-field pulse); do not quote its 153 ns.
- Time spread = 0.16 x drift time (single pad, includes the trigger), constant to 4 % over 20 drift fields;
  use it to scale a time resolution to another gap or field, with the drift velocity measured in the chamber.
- For a drift-gap choice use stage 52 (two-component miss model fitted on the long run and all scan points):
  +1 mm of gap removes 40-50 % of the lost muons and costs ~5 ns. Its absolute losses are det2's (pillar
  layout, threshold, day state); only the gap and angle scaling transfers.
- The thin centre of det2 has the least certain depth (0.87-0.98 of the nominal drift time over 16 estimators,
  i.e. 0.4 +- 0.2 mm thinner, audit section 14, stage 53); quote it as a range. A drift-time ratio is not a gap
  ratio: convert with the measured v_d at the LOCAL field.
- The amplification-gap map is at most half the gain map (stage 54, audit section 18): the pulse shape gives an
  ion transit of ~130 ns at 430 V (Garfield with textbook mobilities: 296 ns, unresolved), so a pure-gap map
  would make -35 ns of ion tail per e-fold of gain against -16 +- 5 measured. With d ln G / d gap = -0.033..-0.040
  per um (Magboltz with Penning r ~ 0.4, stage 57) the gap rms is ~6 um (5-8). Do not quote the 10 um of stage 49
  as a measurement; it is the all-gap upper limit on the old -0.029 per um. The DREAM shaper is 150-180 ns
  (5-100 %); the "228 ns" reading of the peaking-time setting is excluded by the pulse shape.
- The low-field amplitude loss is charge captured at the small pillars (stage 55, audit section 16): the dead
  area per pillar grows as ~1/E_drift below ~500 V/cm, nothing is lost far from them at 125-250 V/cm. It is not a
  gain transient, attachment or mesh transparency. Any amplitude or efficiency number below ~500 V/cm depends on
  the pillar layout; the drift-scan amplitude curve is not a mesh collection curve.
- The smooth +-6 ns delay map of stage 49 is one third trigger light path (bottom counter, 8.4 ns/m along M3 y;
  stage 56, audit section 17) and otherwise grows with the trace length. The trigger adds < 0.5 ns to the time
  spread: quote stage 52 as is. A per-event slope test (P2 and M3 times vs track slope) separates trigger from
  board; a map regression alone cannot (trace length and position correlate at r = 0.84 on det2).
- Do not compare pulse SHAPES of the July Fe55 runs with November muons: det2's response changed (July rise
  181 vs 152 ns predicted, stage 54). The July Fe55 second-pad signal is an acquisition artefact inside each
  64-channel DREAM chip (stage 57), not charge sharing. Gain maps still compare (r = 0.81), with a 1.30 July
  muon / Fe55 contrast factor that is not explained.
- Water is in every drift scan fitted so far (det1 July 0.7 %, SPS 0.85-1.5 % rising over days, det5 Sep
  ~1.5 %, det2 Nov 0.6 %; stages 57, 58): fit any chamber's drift scan with the wet-gas Magboltz family
  (`gas_studies/water_scan/`), never with the dry table.
- det5 (P2_5) has a 6.0-6.75 mm drift gap, not 4 mm (stage 58; no gas hypothesis fits 4 mm), drift time 170 ns
  at 420/820 V. Use these for any det5 timing or drift-field number until the frame is measured.
- Do not re-read `decoded_root` for a pulse-shape question: stage 43 writes every hit and track-near
  waveform of a run once (`43_deformation/wf_table.pkl`, `wf.npy`); `p2_deform.load(run_key)` returns it
  with the shape features.

## 8. VMM stand against the DREAM bench (audit of 29 Nov 2026)

Source: `cosmic_vmm_analysis/AUDIT_det2_vmm_missed_muons_20261129.md`. Read it before any statement of the kind
"the VMM loses x % that is not explained".

- Before calling a silent share of the stand unexplained, cut the chamber's own DREAM spectrum at the VMM threshold:
  `cosmic_bench_analysis/59_vmm_threshold_emulation.py` (per-track largest-pad amplitude, hit or not) and
  `cosmic_vmm_analysis/det2_audit_breakdown.py` (prediction per stand muon). det2 at P2_MID: 13.8 % silent =
  4.1 chamber + 6.2 threshold tail + 1.1 pads + 0.7 dead time / chain / window + 1.6 not attributed (measured pedestals,
  29 Nov; it was 7.2 / 0.7 with the old lever - 4.5 estimate). det5 at the same position: +2.6 +- 0.6 on connector 5.
  A leftover of 1.5-2.5 points at P2_MID is NOT a measured VMM loss (det2 moved 2.5 points between two bench days).
- The pdo pedestal is not one number (40-51 ADC by chip on VMM 8-13, +-5 by channel) and the threshold edge is not
  40 + 1.07 x dist_mV (REF on P2_MID: 63.5 ADC, not 58). Use the measured edge of each channel's noise spike and the
  pedestal MEASURED with the test pulser on 29 Nov (`vmm_stand_audit_20261129/pedestal/pedestal_direct.csv`, per gain
  3 / 4.5 / 6 and channel, all chips 2-19; `det2_audit_pedestal_run.py`), range +-1.5 ADC; 3 ADC of pedestal is 1 point
  of silent. It is 1.1 ADC below the lever pedestal (not 4.5). It belongs to the chip (+0.2 ADC with the chambers at
  200 V) and moved < 1 ADC in 13 days. P2_MID threshold = 0.14 of the median recorded muon signal at gain 3 / 4.5 / 6
  (0.13-0.15). Re-measure after any change of chips, gain or firmware: `~/trim_work/pedestal_20261129.sh` on the stand
  (25 min, LV on, HV off; the first warm resets after LV on fail for a few minutes - retry).
- Compare pulse heights of two electronics, two stands or two days only in units of the LOCAL median signal (DREAM
  gain map, median of found muons within 14 mm of the pad; det2 varies by 33 % rms over connectors 3-5) and re-weighted
  to the same track angles. Raw spectra of differently illuminated pads do not have the same shape, and a fit of
  scale + pedestal + missing fraction on them returns a missing fraction that is not there.
- A test made at one threshold does not transfer to another. "Silent is flat in angle, so it is not the pillars" was
  true at DREAM's threshold and false at the VMM's: at 14-17 % of the signal the pillar ring out to 1 mm (3 mm lattice)
  carries half of the tail and hardly fades with angle.
- Per-channel thresholds and per-pad gains are noisy (pedestal +-5-8 ADC per channel, gain map +-10 %, predicted pad
  = true pad for two thirds of the muons). A fit of the silent share against the predicted loss per pad or per channel
  returns a flattened slope and a constant that is too large. Quote the mean difference, with the reference day.
- The chamber is not the same every day: at identical voltages det2 lost 2 points more at any threshold on 25 Nov than
  on 24 Nov. Always name the DREAM run used as reference; a difference below ~2.5 points between stand and bench is
  not a measurement of the electronics.
- The scintillator logic channels (VMM 0: 0:40 = coincidence of 0:41, 0:44, 0:45) are an asynchronous test pulse:
  P(single recorded | coincidence recorded) measures the hit loss of the chain at random clock phase
  (`det2_audit_scint_pairs.py`: 0.11 % per hit). Use it before suspecting the read-out.
- The "< 10 µs channel / < 1 µs chip" dead-time cuts of the audit are look-back WINDOWS, not VMM dead times. VMM3a in
  SRS continuous mode: ~250 ns conversion + read-out per channel (busy ~0.3-1 µs with our 200 ns peaking), no chip-wide
  dead time. At P2's ~20 kHz per pad: ~1 % loss (0.6-2 %); the limit is the FEC Gigabit Ethernet (20.8 Mhits/s per FEC,
  one chamber = 25.6 Mhits/s at 20 kHz on every pad). Source: `cosmic_vmm_analysis/NOTE_vmm_rate_capability_P2_20261129.md`.
- Stand bookkeeping: `bscan_hvon10/50` configurations put 19-50 % of P2_MID muons in "far" (do not use their found
  share); VMM 9 ch 19-63 were blind before the `sl 1` bit of 13 Nov; VMM 10 ch 29, 43, 59, 60, 62 (and 11:48) are bad
  on the read-out side (same with det5); a channel with one noise hit per chunk counts as live.
- Do not re-read the pcapng files for a per-muon question on runs 181-230, 268-388 or 391-406: the tables of
  `det2_audit_ntuple.py` exist (`.../Analysis/det2/vmm_stand_audit_20261129/ntuple|wk2/ntuple|det5/ntuple`,
  `det2_audit_lib.load`). New runs: one HTCondor job per run (`det2_audit_ntuple_job.sh`); a job that dies on
  "No such file" for a file that exists on EOS is a transient, resubmit it.

## 9. Standard chamber QA and the detector database (29 Nov 2026)

Source: `PLAN_detector_qa_and_db.md`, `cosmic_bench_analysis/STAGES.md`, `detector_db/README.md`.

- A new chamber goes through `cosmic_bench_analysis/run_standard_qa.sh` (register the run with `detector_db/p2db.py
  register-run`, `--census-only` first, `p2db accept-defects`, full run, `p2db ingest-qa`, `p2db build-site`). Do not
  hand-write a Python RUNS entry for it, and do not read defects off plots: `std_census.py` finds dead / weak / noisy /
  hot pads, shorted groups and flipped or moved connector halves from the data with no hand config.
- A defect seen through a FEU channel can be the bench's. Before booking a defect on a chamber (or asking for a
  repair), check `<Analysis>/_bench_dream/README.md` (`std_bench_channels.py`): a FEU channel bad on two chambers is
  the bench; the same pad bad through two FEU channels is the chamber. The det2 "connector 5 pin row" and "c9 top
  flip" of 26 Nov are bench channels (FEU 6 conn 7, FEU 7 conn 8), bad since between 19 Jul and 8 Sep.
- Only runs where the chamber responds (median half response >= 0.7) vote on the attribution; rate is judged against
  the neighbouring pads (the M3 acceptance makes edge pads fire less without being bad).
- The bench reads 8 of 10 connectors per run; say which ones next to any whole-chamber statement.
- New stages of the standard procedure carry the `std_` prefix; numbered stages are studies.
- The database is the place for history: add events with `p2db add-event` (with a source), never by editing the site.
- Production chambers are `P2_PROD_<YYYYMMDD of bulking>` (`p2db add-detector --bulk-date`); det1-det5 keep their names.
- When sources disagree or a fact is missing, record it (`p2db question add`) instead of choosing; resolve with
  `p2db question resolve` (use `--tentative` for "I think" answers).
- QA flags compare a run with the chambers measured so far (`detector_db/acceptance.json`), not with fixed cuts; re-derive
  the limits (`p2db derive-limits`) when good production chambers are added.

## 10. Incidence angle of P2/BASKET signal electrons on the wheels (29 Nov 2026) — default numbers

Source: `p2_kinematics/README.md`. Use these by default whenever a study needs the angle of the incident signal
particles in P2. Do not re-derive them, and do not use the older placeholders "~10°", "30–40°" or "scan 0–40°".

- **Baseline:** collaboration field map `P2_calc_V2_07T` at B_85 (0.60 T; `B_xx` = `--bscale` in %), geometry
  `sb_Target_500_Det0_-2700_Diff_300` (wheels at z = −2.70 / −3.00 / −3.30 m, lH2 at z = 0.2–0.8 m).
  Signal = elastic e-p at 155 MeV, θ = 140–150°, E' = 118–120 MeV.
  50 % of the signal lands on r = 120–590 mm on all three wheels.
- **Angle to the wheel normal:** median **13°**, 16–84 % 10–16.5°, 5–95 % 8–18°, the same on all three wheels.
  - Almost purely **radial, pointing towards the beam axis** (the hit radius shrinks from wheel to wheel).
  - Tangential component 2.5° / 1.4° / 0.8° on wheels 1 / 2 / 3.
- **It depends on radius:** ~17° in the innermost occupied band, falling to 6–10° at the outer edge
  (table in the README, `p2_kinematics/reference/incidence_hist.json`).
- **Other wheel positions** the collaboration simulated (Det0 −2.0 … −2.5 m, B_81–85): median 13–19°, tangential
  part up to 5–9° when the first wheel sits at −2.0 to −2.35 m. B_70/72 put no signal on the pads.
- **To sample angles:** use `p2_kinematics/reference/incidence_events_B85_baseline.csv` (per electron and wheel: r, α,
  α_r, α_φ, θ, E', cross-section weight; always apply the weight).
- **For a new wheel z or field:** re-run `p2_kinematics/backward_incidence_fieldmap.py`. The inputs are read-only clones
  in `~/Documents/PostDocSaclay/cea_gitlab_ref/`; the repos live under drf-gitlab `p2/p2simulation/`, are read-only for
  us and never pushed to.
- **Design reading:**
  - Bench angle columns 10–15° / 15–20° (stage 52, §7). Normal incidence (SPS beam, vertical cosmics) is the
    pessimistic case for pillar losses.
  - Lateral spread is 4 mm × tan α ≈ 0.7–1.3 mm, along r.
  - Time spread k = 0.166–0.174 × T_d.
- **Not covered:** background electrons (Compton, δ, Møller), which have a much broader angular distribution.
- **Open:** a full-Geant4 check from any P2Sim BASKET output, whose MM-plane trees store
  `trackingPlaneMomentumTheta/Phi` (M. Gailliard, CC-IN2P3).

## 11. VMM efficiency outlook and board design (stage 60, 29 Nov 2026)

Source: `cosmic_bench_analysis/STUDY_vmm_efficiency_outlook_20261129.md`, handoff `HANDOFF_vmm_efficiency_outlook_20261129.md`.

- Design constraints (user): small pillars >= 0.5 mm drawn (+0.05 mm lamination growth); pitch <= 4.11 mm (V3B_final test
  mask: the mesh detached on the 4.91 and 5.93 mm zones, c7-8 and c5-6); mesh at 430 V is the maximum; VMM thresholds are at
  the noise baseline (x = 0.140 with the measured pedestals). Do not propose higher mesh voltage or lower thresholds as levers.
- Expected efficiency (stand definition, P2 electrons in brackets): det2 today 86.2 (87.5); read-out fixes 87.5 (88.7); new board
  0.5 mm on 4.11 mm hex 92.7-93.8 (93.1-93.9); + 6 mm drift gap 94.3-94.6 (94.5-94.7), sigma_t 22 -> 30 ns. Ceiling ~95 %.
- Any new design question: use the scorer of `60_vmm_design_study.py` (model `p2_charge_mc.py`, stand thresholds, P2 angle
  sample), carry both model variants and both pillar-scaling rules, and quote ranges. det5 (CERN square 2 mm grid, 6.4 mm gap)
  is the out-of-sample check.
- Stage 60 reads the VMM audit breakdown (`mid_muons.pkl`, `results.json`); if the audit is re-run, re-run stage 60 and update
  its `X_VMM` / `VMM_TERMS` constants.

