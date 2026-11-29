# AUDIT — det2 on the VMM cosmic stand, 29 Nov 2026 (night): where the missed muons go, and how much of it is the VMM

> **CORRECTION, 29 Nov afternoon: the pedestal was measured (section 11).** A pulser run on the stand (all chips,
> neighbour read-out, HV off and at 200 V) gives the pdo pedestal of every channel of VMM 8-13, the chips that read det2:
> it is 1.1 ADC below the lever value (gains 3 / 4.5 / 6: 0.9 / 1.1 / 0.7), not 4.5. With each channel's measured
> pedestal (±1.5 ADC) the threshold sits at **x = 0.140** of the median muon signal (0.131-0.150), not 0.166, and the
> budget becomes: chamber **4.1**, threshold **6.2** (5.8-6.7), pads **1.1**, dead time / chain / window **0.7**,
> **not attributed 1.6** (1.1-2.1). det5 at the same position, recomputed with the same measured pedestals, is
> +2.6 ± 0.6 points above its prediction on connector 5 (was +0.4). So "the VMM adds no loss of its own beyond its
> threshold" is too strong: about 1.6-2.6 points are left on both chambers at P2_MID, uniform in angle, chip and pad.
> They are smaller than det2's own day-to-day change on the bench (2.5 points between 24 and 25 Nov), so they are not
> a measured VMM loss either; a common ~2-point excess at P2_MID (position, its iseg HV supply, the chips, or the day)
> is open. Sections 1-10 are left as written; their numbers use pedestal = lever - 4.5 ADC.

**Question (Alexandra, 28 Nov evening).** det2 is now understood on the DREAM cosmic bench (pillar lattice, drift gap,
gain map: `cosmic_bench_analysis/AUDIT_det2_pillar_lattice_20261127.md`, `AUDIT_det2_deformation_20261127.md`). Do the
same missed-muon breakdown for the same chamber on the VMM cosmic stand, where it sat at P2_MID until 23 Nov: is the VMM
itself producing inefficiency, or can all of it be explained in other ways?

**Short answer.** On the stand 13.8 % of the tagged muons leave no hit in det2 (REF, gain 3 and gain 6 configurations,
49,482 muons). With the DREAM data of the same chamber taken two days after it left the stand, this splits into

| share of the tested muons | points | what it is |
|---|---|---|
| nothing for DREAM either | **4.1** | the chamber: small pillars on the 3 mm lattice, big pillars, zero-signal floor |
| VMM threshold cutting the low tail of det2's pulse-height spectrum | **7.2** (6.1 – 8.3) | threshold at 17 % of the median muon signal; DREAM's is at 2.5 % |
| pads far above the prediction | **1.1** | of which 0.9 on six VMM channels (five on chip 10); four of them are bad again with det5 on the same hybrid: read-out side |
| dead time of the channel / chip | 0.12 | previous hit < 10 µs / < 1 µs before |
| hit lost in the read-out chain | 0.11 | measured with the asynchronous scintillator logic pulses (and 0.15 with test pulses, 19 Nov) |
| HV events of the P2_MID supply | 0.00 | no excess within 10 s of a current spike |
| hit outside the 140-310 ns window | 0.50 | early / late hits |
| **not attributed** | **0.7** (−0.4 … +1.8) | uniform; the range is the pdo-pedestal uncertainty alone |
| total | 13.8 | |

So: **the VMM adds no loss mechanism of its own beyond its threshold and a handful of bad channels.** Eleven of the
13.8 points are the chamber's own signal spectrum, read once at a 2.5 % threshold (DREAM, 4.1 lost) and once at a 17 %
threshold (VMM, 11.3 lost). The "8-10 points that leave no signal at all and are not explained" of the 20 Nov handoff
were an artefact of placing the threshold at 11 % of the signal (edge taken as 40 + 1.07 x dist_mV ADC) and of not having the
chamber's spectrum below the VMM threshold; DREAM supplies that spectrum.

What still limits the statement is in section 9: the pdo pedestal of the P2_MID chips is known to ±3.5 ADC only
(1 point of silent per 3 ADC), and the chamber itself changed by 2.5 points between 24 and 25 Nov on the bench at
identical voltages (with the 24 Nov spectrum as reference the unattributed part would be 3.3 points).

Everything below is from `det2_audit_breakdown.py` (summary:
`…/data/Cosmic_Bench/Analysis/det2/vmm_stand_audit_20261129/breakdown/summary.txt`) unless stated.

## 1. Data and method

- **Stand data.** Weekend 19-22 Nov 2026, runs 268-388 (121 runs, 13 electronics configurations; pulser runs and the
  `bscan` configurations are left out of the muon numbers: in `bscan_hvon10/50` 19-50 % of the P2_MID muons are "far",
  the tag positions are not reliable there; their silent share is the same 13-14 %). det2 = P2_MID, VMM chips 8-13,
  connectors 3-5 (384 pads), 430 / 730 V on the iseg supply. Threshold scan of 3-5 Nov (runs 181-230, global threshold
  offset K = −16 … +64 DAC counts) as a long lever arm. det5 at the same position, runs 391-406 (23-24 Nov), as a control.
- **Per-muon table** (`det2_audit_ntuple.py`, HTCondor, one job per run): the selection and classes of
  `muon_funnel.py` (scintillator 0:40, clean time-group tags in P2_IN and P2_OUT, straight line, pointing radius
  14.4 mm, edge margin 5.5 mm, paddle cut), but one row per tagged muon with the prediction, the track slopes, the tags,
  every hit of the chamber within −1 … +3 µs, the dead-time context and the wall clock. It reproduces the funnel counts
  exactly on the 14 REF runs of the 22 Nov summary (found 9468, silent 1552, far 702, late 90).
- **DREAM reference** (`cosmic_bench_analysis/59_vmm_threshold_emulation.py`, stage-43 waveform table of
  `det2_long_repos`, 25 Nov, 430 / 730 V): for every M3 track ≥ 2 mm inside the live area (trimmed alignment, plane z
  246) the largest pad amplitude within 22 mm and anywhere in the event, whatever its size (noise 5.9 ADC, DREAM's own
  hit rule = 28 ADC = 2.5 % of the median 1142 ADC), with the distance to the measured 3.0 mm pillar lattice, the local
  drift gap and gain. 13,711 tracks on connectors 3-5. The 24 Nov alignment run and all scan points from the stage-51
  tables, det1 and det5 from their stage-43 tables.
- **Comparing the two electronics.** Pulse heights are compared in units of the LOCAL median muon signal
  (z = amplitude / median of the found DREAM muons within 14 mm of the pad): the gain map of det2 varies by 33 % rms
  (ln) over connectors 3-5 and the stand and the bench illuminate the pads differently; without this normalisation the
  two spectra do not have the same shape. The DREAM spectrum is re-weighted to the stand's track-angle distribution.
  For every stand muon the predicted loss is the DREAM probability of z < z_T in its angle class, with
  z_T = (threshold of the predicted channel) / (gain × k × local median). k (VMM charge unit per DREAM ADC, 0.028) comes
  from matching the upper quantiles of the two spectra.

## 2. The scales (measured, not assumed)

1. **pdo pedestal and threshold edge.** The pedestal is not one number (37-48 ADC by chip, ±6-8 by channel; about 40
   on average for P2_MID), and the threshold edge is not 40 + 1.07 x dist_mV: at REF it is at 63.5 ADC, not 58. The threshold edge of every channel (centre of the noise spike of its all-hits
   spectrum, ±1 ADC; real muon hits switch on within ±1 ADC of it) slides linearly with the set threshold over the
   3-5 Nov scan and the four gains (9-90 mV, rms 1.1-1.5 ADC), slope 1.11 ADC per monitor-mV on P2_MID. Sliding the edge
   down by the set distance gives the "lever" pedestal: chip medians 45 / 45 / 41 / 43 / 52 / 47 ADC for VMM 8-13,
   ±6-8 ADC between channels. The only direct pedestals (pulser-triggered neighbour read-out of 16 Nov, chips 2 and 3)
   are 5.0 ± 1.0 and 1.2 ± 1.1 ADC below the lever value; the same test pulse at gain 4.5 and 9 says 10 ± 4. Adopted:
   pedestal = lever − 4.5 ADC, range 1-8 (`calib/summary.txt`, `det2_audit_calib_*.py`).
   The muon gain lever (same quantile of the tested muons at gain 3 / 4.5 / 6) is linear to < 1 ADC with an intercept
   of 48-53 ADC, but it assumes the nominal gain ratios; it cannot decide between 41 and 50.
2. **Threshold on the muon scale.** With that pedestal the P2_MID threshold sits at **x = 0.166 of the median recorded
   muon pulse height** (5.5 charge units for a median of 33.3; REF and gain 3 / 6 alike), 0.143 for Δ = 1 ADC and 0.189
   for Δ = 8. The 0.11 (S/T = 9) of the 24 Nov S/N note used pedestal 40 and 1.07 ADC/mV without the 4.5 ADC offset.
   Gain 9: 0.25-0.29. Controls at REF: P2_IN 0.125, P2_OUT 0.22.
3. **The thresholds behave as set** (VMM only): applying the per-channel thresholds of configuration B to the muons
   recorded in REF predicts B's silent share to ≤ 1.5 points for all gain 3 / 6 configurations (thresholds × 1.3 or
   × 1.6 would overshoot by 2-5 points). Gain 9 loses 1.6-4.3 points more than its thresholds predict (the late hits and
   busy channels of the 19-20 Nov handoffs).
4. **Gain settings and linearity.** The "9 mV/fC" setting is 0.91-0.94 × 9 relative to gain 3; the pdo response
   compresses above ~300 ADC (0.98 / 0.94 / 0.90 / 0.84 of linear at 300 / 500 / 700 / 900 ADC).

## 3. The chamber read by DREAM at a VMM-like threshold (stage 59)

Loss on connectors 3-5 against the threshold x (fraction of the median signal), long run of 25 Nov:

| threshold | lost | small pillars | big pillars | low tail far from pillars | hit only far from the track |
|---|---|---|---|---|---|
| DREAM rule (x = 0.025) | 4.33 | 1.90 | 0.45 | 1.19 | 0.79 |
| x = 0.11 | 8.29 | 4.45 | 0.52 | 2.48 | 0.84 |
| x = 0.15 | 10.23 | 5.32 | 0.52 | 3.53 | 0.86 |
| x = 0.20 | 13.08 | 6.16 | 0.50 | 5.52 | 0.91 |
| x = 0.25 | 16.55 | 6.85 | 0.49 | 8.25 | 0.96 |

- The spectrum of det2 has a long low tail: 4 % of the tracks lie between DREAM's threshold and 11 % of the median,
  9 % below 20 %. Half of it is the **soft edge of the small pillars** (median amplitude 360 ADC within 0.5 mm of a
  lattice point, 920 at 0.5-1 mm, 1300 beyond 1.25 mm; the ring 0.5-1 mm holds 30 % of the area), half is an
  **angle-independent low tail of the charge spectrum** far from pillars (2.1 % of the tracks with no signal, 3.8 %
  between 3 and 22 % of the pad median; it grows in the thin-gap zone and on low-gain pads: log-odds −1.7 per ln(gap),
  −1.2 per e-fold of gain).
- This is why the VMM silent share is nearly flat in angle while DREAM's own loss falls steeply: at x = 0.2 the loss is
  13.8 / 15.4 / 12.1 / 10.1 % for tan θ 0-0.1 / 0.1-0.2 / 0.2-0.3 / 0.3-0.4, against 6.1 / 5.0 / 3.8 / 2.5 % at DREAM's
  threshold. The 20-22 Nov argument "flat in angle, so not a geometric hole" was right about the threshold tail and
  wrong as an argument against pillars: at a 17 % threshold the pillar ring out to 1 mm matters and it hardly fades
  with angle.
- **Day to day.** At identical voltages the 24 Nov alignment run loses 2.0 points less at every x (median 11 % higher;
  DREAM no-hit 3.1 against 4.3 %). At fixed x the loss is the same from mesh 430 down to 380 V (the spectrum scales with
  the gain); at a fixed absolute threshold 10 V less on the mesh costs 4-6 points.

## 4. Stand against prediction

Silent share of det2 on the stand against the prediction per muon (gain ≤ 6, bad channels of section 5 excluded,
48,442 muons; DREAM long-run spectrum, largest pad anywhere in the event):

| | silent | DREAM sees nothing | predicted at the measured threshold | difference |
|---|---|---|---|---|
| all | 12.94 | 4.10 | 11.30 | +1.6 |
| tan θ 0-0.05 | 14.7 ± 0.5 | 6.4 | 12.5 ± 1.3 | +2.2 |
| 0.05-0.10 | 14.3 ± 0.3 | 5.3 | 11.5 ± 0.8 | +2.8 |
| 0.10-0.15 | 13.4 ± 0.3 | 4.3 | 12.5 ± 0.7 | +1.0 |
| 0.15-0.20 | 13.0 ± 0.4 | 4.2 | 12.2 ± 0.7 | +0.8 |
| 0.20-0.25 | 11.8 ± 0.4 | 3.2 | 10.5 ± 0.6 | +1.3 |
| 0.25-0.30 | 10.5 ± 0.5 | 2.2 | 9.7 ± 0.7 | +0.8 |
| 0.30-0.40 | 10.2 ± 0.5 | 1.4 | 8.1 ± 0.6 | +2.1 |

- Per configuration (REF, gain 3 R2/R10/R50, gain 6 R2/R10/R50): silent 12.1-15.1 %, predicted 10.4-12.9 %,
  differences +0.8 … +2.4. Per chip: +2.3 / +2.7 / +1.4 / +1.5 / −0.1 / +3.5 (VMM 8-13; the chip pedestals are not
  known to better than ±4 ADC).
- **Threshold scan of 3-5 Nov** (pads without masked / dead / blind neighbours; thresholds = REF thresholds shifted by
  (K + 12) × 0.8 mV): silent 11.3 / 14.7 / 18.1 / 27.0 / 21.9 / 39.4 % at K = −12 / 0 / +12 / +24 / +40 / +64 against
  10.9 / 14.6 / 18.7 / 23.0 / 28.9 / 37.3 % predicted. The VMM silent share follows the DREAM integral spectrum of
  det2 from x = 0.17 to 0.6 with the right slope. Below K = 0 the silent share falls by 1.6 ± 1.2 points (13.1 % for
  K −16 … −4 against 14.7 % at K 0 on the clean pads; predicted 2-3) and the found share does not move (77.3 ± 1.0
  against 77.6 %).
- **Pulse-height spectra.** Above z ≈ 0.3 the stand records 0.87-0.98 of the DREAM density per bin and the two
  survival curves agree to 1-2 points from z = 0.55 up (47.7 against 48.6 % above the local median). Below, the VMM
  curve leaves the DREAM curve where the thresholds are (z 0.1-0.25).
- **An additive loss or a wrong threshold scale?** A threshold scale alone (no constant) needs s = 1.15 and fits badly
  (χ² 224 for 28 cells of threshold × angle); thresholds as measured plus a constant c₀ = 2.0 % gives χ² 118; the best
  fit puts half the threshold dependence and c₀ = 5.8 % (χ² 35). The per-channel thresholds and the per-pad gains are
  noisy (single-channel pedestal ±5-8 ADC, gain map ±10 %, predicted pad ≠ true pad for a third of the muons), which
  flattens any dependence on z_T; the MEAN difference is the robust number, not the slope.
- **det5 at the same position** (`det2_audit_det5_control.py`, 12,430 muons, DREAM det5_long1 of 9 Sep, thick gap,
  CERN pillars): its stand signal is half of det2's in VMM units, so the same thresholds sit at z_T = 0.35. On
  connector 5 (chips 12, 13) silent is 11.1 ± 0.6 % against 10.7 % predicted. On connectors 3-4 it is 19.2 % against
  9.9 %: 38 pads more than 4σ above the prediction carry 5.0 points (10:38-62 mostly, 9:22-38, 11:45-63) — contacts on
  det5's connectors 3-4 (the Kapton card), as the read-out swap of 24 Nov showed (the loss stayed with det5). The MID
  position as such does not lose muons.

## 5. Pads

- 276 pads with ≥ 50 muons; χ²/ndf against (prediction + constant) 9.2, and 1.8 without the 10 pads more than 3σ above.
- **VMM 10 channels 29, 43, 59, 60, 62 and 11:48**: 40-62 % silent (prediction 7-13 %). The DREAM bench sees these
  pads normally, they are 40-80 mm from any big pillar, 10:59 has its baseline 60 mV off (threshold 76 mV); and
  10:29 / 43 / 60 / 62 are bad again with det5 on the same hybrid. Read-out side (chip 10 or its adaptation card):
  0.9 points of det2's silent share.
- 9:56 sits on a big pillar (2.4 mm from the fitted centre; "dead and noisy" on the bench): chamber. 9:17 and 9:49 are
  two of the pads shorted in pairs (bench crosstalk study): 19-27 % silent. 9:27 (24 %) is another bench "dead-noisy"
  pad. Together 0.2 points.
- The other 11 pads the bench lists as dead-but-noisy on connector 3 and the 32 pads of the bench's dead pin row on
  connector 5 are normal on the stand (7-21 % silent): bench cabling, not the board.

## 6. What the remaining difference is not

| test | result |
|---|---|
| dead time | muons with the chip hit < 1 µs or the channel < 10 µs before: 0.5 % of the muons, 36 % silent → 0.12 points |
| read-out chain, asynchronous pulses | whenever the 3-fold coincidence 0:40 is recorded, each single-paddle logic pulse (0:41, 0:44, 0:45; constant height, random clock phase) is missing in 0.11 % (387k coincidences, 121 runs); 0.03 % of the coincidence hits carry a glitched time stamp |
| hits at a wrong time | hits of pads within 14.4 mm of the prediction, ±3.2 ms, folded on the 92.16 µs frame: 186 for 165 expected at multiples of the frame for the 6,841 silent muons of all 58 runs (+21 ± 13, i.e. 0.3 % of the silent muons) → < 0.05 points |
| BCID frame phase, marker phase | P2_MID flat (χ²/ndf 1.3 and 0.8), P2_OUT flat; **P2_IN not** (see section 8) |
| HV (iseg, 5 s log) | mesh 430.00 V median, 9 events per hour (current +0.1 µA or 1 V); muons within 10 s after / 5 s before: 12.9 % silent against 12.9 % |
| time clustering | P(silent │ previous muon silent) 12.8 % against 13.0 %; 17 REF runs 10.2-15.9 %, χ²/ndf 2.0 |
| second particles / wrong tags | events with ≥ 2 hits in a tag chamber: far 10.9 % against 5.7 %, silent 13.0 ± 0.5 against 12.9 %; silent flat in tag pulse height (12.4-13.3 %) and in the paddle-miss distance |
| edges | prediction 5-10 mm from the edge of the read-out area: +5.9 ± 1.0, 10-15 mm: +3.2; ≥ 20 mm: +1.0 … +1.5 (0.2 points overall). Tags ≥ 50 mm inside their chambers: −0.0 ± 0.7 |

The "far" class (6.3 %) is not a det2 loss: 1.4 points are the pointing tail (14.4-20 mm), the rest are muon-like hits
20-600 mm away, twice as frequent when a tag chamber has a second hit (two-particle events). They do not add silent
muons.

## 7. Answer to the question, with its limits

- **Is the VMM itself producing inefficiency?** Its threshold is: 7 of the 13.8 points exist only because the VMM
  discriminates at 17 % of the median signal where DREAM records down to 2.5 %. Six channels are bad on the read-out
  side (0.9 points). Dead time, chain losses and timing together are 0.7 points. There is no evidence of a further
  loss: 0.7 points are unattributed, −0.4 to +1.8 for the pedestal range.
- **Can the rest be explained?** Yes: 4.1 points are the chamber as DREAM sees it (on the bench's own angle mix 4.3:
  small pillars 1.9, big pillars 0.45, zero-signal floor 1.2, hit only far from the track 0.8), and the 7.2 threshold
  points are the chamber's low tail: about 3.7 pillar soft edge and 3.0 low charge tail far from pillars (stage-59
  budget between the DREAM rule and x = 0.166, interpolated).
- **In efficiency terms** (any in-time hit in the chamber, per tested muon): 86.2 % on the stand; the DREAM data of
  det2 give 95.9 % at DREAM's threshold and 88.7 % when cut at the VMM thresholds; the 2.5 points between 88.7 and 86.2
  are the bad pads (1.1), dead time / chain / window (0.7) and the unattributed 0.7. The "found" share (79.3 %) is lower
  by the far class, which is the stand's tracking, not det2.
- **What would move det2's VMM efficiency.** Every 0.01 in x is 0.4-0.5 points. The spectrum scales with the gain, so
  +10 V on the mesh (gain × 1.5) at the same thresholds is worth ~3 points (stage 59: −6.9 points per unit of ln gain
  at 186 ADC). The VMM gain setting does not help: the thresholds in charge are set by the noise and stay at 5.5 units
  at gain 3, 4.5 and 6 (20 Nov gain scan, confirmed here). The pillar soft edge at this threshold costs
  5-6 points on a 3 mm lattice: the pitch and diameter table of the pillar audit (section 5 there) applies with the
  "poor margin" column, not the nominal one. A thicker drift gap moves the whole spectrum up (det5: half the VMM
  signal of det2 at its voltages but 2 % DREAM loss and a 3 % loss at x = 0.15).

## 8. Side findings

- **P2_IN (det3) loses muons in step with the BCID frame**: silent 7.8-12.8 % against the phase within the 92.16 µs
  frame (χ²/ndf 6.2 over 16 bins), carried by chip 6 (14.5-26.8 %, χ²/ndf 8.0) and chips 5, 7. P2_MID and P2_OUT
  are flat. A read-out-phase effect on those chips (noise synchronous with the frame, or their read-out), not
  followed up here: at least 2 points of P2_IN's silent share.
- The `bscan_hvon10` / `hvon50` configurations put 50 % / 19 % of the P2_MID muons in "far": do not use their found
  share; the silent share is unaffected.
- wk2 scan: VMM 9 channels 19-63 (45 pads) were blind before the `sl 1` bit of 13 Nov (found 14-16 %), the reason for
  the low "band" of det2 in the early-November maps.
- Bench: the 13 "dead-but-noisy" pads of det2 (connector 3 top) and the dead pin row on connector 5 are bench-side.

## 9. Open points and the measurements that would close them

How to do each of these (configurations, scripts, expected outcome): `HANDOFF_det2_vmm_audit_20261129.md` section 2.

1. ~~pdo pedestal of chips 8-13~~: measured on 29 Nov, section 11.
2. **State of the chamber**: the bench itself moved by 2.5 points at the VMM threshold between 24 and 25 Nov. A DREAM
   run of det2 with a hygrometer reading, or simply the next bench run, tells which state is the usual one.
3. **Chip 10 channels 29, 43, 59, 60, 62 (and 11:48)**: look at the hybrid / adaptation card of H5; they followed the
   electronics from det2 to det5.
4. **P2_IN chip 6 frame-phase dependence** (section 8).
5. det1 and det3 at P2_OUT / P2_IN were not compared quantitatively: their DREAM runs are from July at other voltages
   (det1_long5 415 / 615 V: 5.1 / 6.7 / 8.8 % lost at x = 0.11 / 0.15 / 0.20; the stand has 8.4 % silent at x = 0.22).
6. The efficiency definition of the stand stays on hold (user); nothing here changes the funnel classes.

## 11. The pedestal run of 29 Nov (open point 1 closed)

Stand, 29 Nov 16:16-16:41, dedippcy245 (`~/trim_work/pedestal_20261129.sh`, `pedestal_retry_20261129.sh`; copies in
`analysis_local/pedestal_20261129/`). LV on, chips 2-19 configured with the weekend files (REF trimmed_Km18_v1_hvm,
gain 3 and gain 6 gscan_hvon10_hvm) with thresholds +40 DAC, `sng 1`, test pulse on every third channel (3 phases), two
amplitudes (sdp10 80, 160), 2 s per capture; noise-triggered captures (no pulse, REF thresholds, 30 s); the gain 4.5 set
and the noise capture again with all six HV channels at 200 V. HV down, setpoints back to the operating values, LV off.
The first warm resets after an LV power-up fail ("1 hybrid not ready") for about 1-5 minutes and then pass: 12
captures were retaken by the retry script.

Layout on 29 Nov: VMM 2-7 = det3 (P2_IN), **VMM 8-13 = det1 (P2_OUT)**, VMM 14-19 = det5 (P2_MID) (read-out swap of
24 Nov: the cards moved with their cables, connector for connector). VMM 8-13 are the same chips, cards and channels that
read det2 on 19-22 Nov; the pedestal belongs to them, the detector on their inputs is det1 today.

Method (`det2_audit_pedestal_run.py`, products in `.../vmm_stand_audit_20261129/pedestal/`): the neighbours of the pulsed
channels are read out at the pulse time; their ADC is pedestal + noise + crosstalk; a straight line in the pulse
amplitude through the two amplitudes, intercept = the pedestal of the channel. ~22,000 samples per channel and
amplitude; every pulse seen (10.84 kHz).

| | result |
|---|---|
| lever - direct, VMM 8-13 | **+1.1 ADC** at gain 4.5 (chips +1.5 / +1.7 / +1.8 / +0.5 / +1.1 / +0.6), +0.9 at gain 3, +0.7 at gain 6; per-channel rms 5.5 (the lever's own scatter) |
| all chambers at 200 V | pedestal +0.2 ADC (no effect); noise sigma 2.97 -> 4.45 ADC |
| stability | VMM 2 / 3 direct pedestal 16 Nov -> 29 Nov: +0.6 / +0.8 ADC; today's threshold edges (noise hits at REF) -0.7 ADC from the weekend e_mode |
| 16 Nov offsets, same lever | VMM 2 +4.1, VMM 3 -0.6 (the 5.0 / 1.2 of section 2 were against the K-scan lever, 0.8 / 1.8 ADC higher) |
| noise-triggered neighbours | +12.6 ADC above the pedestal (the October "baseline" method: biased by correlated noise, confirmed) |
| VMM 6 (det3) | measured 64 ADC against a lever of 39: the chip whose silent share follows the read-out frame (section 8) |

Adopted: every channel its own measured pedestal (same gain), range ±1.5 ADC (stability). `det2_audit_breakdown.py`
uses `pedestal/pedestal_direct.csv` when present (`--ped-syst 1.5`); `det2_audit_det5_control.py` likewise for det5
(read by the same VMM 8-13 on 23-24 Nov). Results before the change: `breakdown_lever_before_pedestal_20261129/`.

| term (points of the tested muons) | lever - 4.5 ADC | measured pedestal |
|---|---|---|
| x = threshold / median muon | 0.166 | **0.140** (0.131-0.150) |
| nothing for DREAM either | 4.1 | 4.1 |
| VMM threshold | 7.2 | **6.2** (5.8-6.7) |
| pads far above prediction | 1.1 (10 pads) | 1.1 (12 pads) |
| dead time, chain, HV, window | 0.7 | 0.7 |
| not attributed | 0.7 | **1.6** (1.1-2.1) |
| ... with the 24 Nov DREAM spectrum | 3.3 | 4.1 |
| residual per configuration (gain 3-6) | +0.8 ... +2.4 | +2.1 ... +3.2 |
| det5, connector 5: silent - predicted | +0.4 | **+2.6 ± 0.6** |

Reading: the threshold is lower than thought, so it explains less, and a uniform ~1.6-point leftover appears on det2,
with a similar +2.6 on det5 at the same position. It is below det2's own day-to-day change on the bench, so it is not
assigned to the VMM. What would decide: a DREAM run of det2 (hygrometer reading) to fix the reference state, and the
MID-OUT HV-channel swap (P2_MID is the only chamber on the iseg NHR) with a chamber of known DREAM spectrum at P2_MID.

## 10. Code and products

| file (`cosmic_vmm_analysis/` unless stated) | what |
|---|---|
| `det2_audit_ntuple.py` (+ `det2_audit_ntuple_job.sh`, `.sub`, `det2_audit_det5_ntuple_*`) | per-muon table of a run, HTCondor |
| `det2_audit_lib.py` | loader, hit summaries, class tables |
| `det2_audit_calib_{hist,edges,muons,x,turnon}.py` | threshold edge, pedestal, x per channel and configuration |
| `det2_audit_wk2_{configs,table}.py`, `det2_audit_wk2_job.sh`, `.sub` | threshold scan of 3-5 Nov |
| `det2_audit_shifted_hits.py`, `det2_audit_scint_pairs.py` (+ job files) | wrong-time search; asynchronous logic-pulse test |
| `det2_audit_breakdown.py` | everything in sections 2, 4-6 and the budget; `breakdown/summary.txt`, `results.json` |
| `det2_audit_det5_control.py`, `det2_audit_figures.py` | det5 control; figures `breakdown/fig_*.png` |
| `cosmic_bench_analysis/59_vmm_threshold_emulation.py` | DREAM per-track tables, integral spectra, tail anatomy, day / voltage dependence |

Outputs: `…/data/Cosmic_Bench/Analysis/det2/vmm_stand_audit_20261129/` (`ntuple/`, `calib/`, `wk2/`, `dream_emu/`,
`det5/`, `hv/`, `shift/`, `scint/`, `breakdown/`); on EOS
`…/vmm_cosmic_run_oct26/analysis_lxplus/weekend_20261119/analysis/det2_audit/`, `…/wk2_det2_audit/`,
`…/night_20261123/analysis/det2_audit/`. Stage 59 also writes to
`…/long_run_det2_430_730/59_vmm_threshold_emulation/`.

Assumptions behind every number are in the `summary.txt` of each output directory: funnel cuts, DREAM denominator
(tracks ≥ 2 mm inside the live area, trimmed alignment, vetoed events out), measured 3.0 mm pillar lattice (stage 41),
non-uniform drift gap (stage 49, dry-gas mm scale), pedestal = lever − 4.5 ADC, k = 0.028.
