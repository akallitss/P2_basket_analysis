# AUDIT — det2 (P2_2) deformation from the cosmic-bench data, 27 Nov 2026

Question asked: the board is deformed in two ways (drift gap, amplification gap) that the hit-level data
could not separate. Can the waveforms isolate the drift gap, and what exactly is the deformation and what
does it do to the signal? Data: `det2_long_repos` (25 Nov, 430/730 V, 7.6 h, waveforms) and the 24 Nov
alignment / drift-scan / mesh-scan series (hits only). New stages 43-52, all outputs in `43_...`-`52_...`
folders of the run (51 in the 24 Nov scan folder). Stages 51-52 and the thin-centre check were added on 28 Nov
(sections 12-14), the follow-ups 53-58 on the evening of 28 Nov (sections 14, 16-20). Rules distilled from this audit are in `P2_basket_analysis/CLAUDE.md` section 7.

## 1. The findings in one page

1. **Yes, the waveforms separate the two.** A muon pulse is `box(T_d) (x) ion tail (x) shaper`, with
   `T_d = gap / v_d` the time the charge takes to arrive from the whole drift gap. The mean pulse length
   cannot tell the drift box from the ion tail (convolution commutes), which is why hit-level timing was
   ambiguous. Three things can: (a) the **pulse-to-pulse spread** of the arrival time is pure drift
   (where the primary clusters sit along the gap), the ion tail and the electronics are the same for every
   pulse; (b) pulses of two places with the same response differ only by the box, so the mean pulse of one is the
   mean pulse of the other with a longer box, and a cable delay would shift the start instead (it does not:
   the pulses start at the same time); (c) for an inclined track that crosses two pads, the pad holding the
   upper part of the track fires later by about `T_d / 2` (**micro-TPC**), with the sign given by the M3 slope.
2. **Drift gap.** It is not uniform: about 4.0 mm over most of the chamber (60 % of the pads within
   3.6-4.4 mm), **3.3 mm in the centre** (minimum 3.0 mm, zone centred at pad (378, 279) mm), and **6-7 mm in a
   ridge along the left side** (peak 7.2 mm, 8.2 mm with the dry-gas table; 71 pads above 5.5 mm). Five
   independent measurements agree (section 3). The ratios between zones are the solid result (centre 0.85 x,
   ridge 1.6 x the nominal zone, 1.8 x at its peak). The millimetres quoted in this document use the dry-gas
   drift velocity at 750 V/cm. The gas is not dry: the drift scan together with the drift time at the operating
   point gives 0.6 % of water (0.55-0.70) and a common scale factor of 1.11 (1.04-1.19) (section 8), i.e.
   nominal zone 4.4 mm (4.1-4.7), centre 3.7 mm, ridge 7.0 mm (class mean) to 8.0 mm (peak).
3. **Shape.** The thick zone is a ridge parallel to the left side of the fan, about 400 mm long end to end
   (240 mm above half height), peaking 60 mm inside the edge of the pad array, falling back both towards
   the edge and towards the interior (3.9 mm at 118 mm from the edge), and back to 3.6-3.8 mm about
   200 mm either side of its middle (section 4).
4. **Which surface.** The M3 tracks say the mid-height of the gap does not move where the gap opens:
   -0.14 +- 0.26 mm between the nominal and the thickest gap class (+3.0 mm of gap with the dry-gas
   table, +2.6 mm with the measured velocity). So **both faces move apart**, the window up by
   1.4 +- 0.26 mm and the board (mesh) down by 1.7 +- 0.26 mm (1.2 and 1.4 mm with the measured velocity). A window-only bulge and a board-only sag are each excluded at more than 5 sigma.
   (In the thin centre the same test cannot decide.)
5. **Amplification gap.** After removing what the drift gap does to the amplitude, the intrinsic gain
   still varies by 0.29 in ln G (robust sd), with large-scale structure: low at the top of the fan, high in
   the two lower corners. Where the gain is lower the ion tail is longer (-16 +- 5 ns per e-fold of gain,
   r = -0.5 to -0.6), which is what a larger amplification gap does and what a transparency or electronics
   gain difference would not do. The size is compatible with the mesh-scan sensitivity. If it is all gap: rms
   10 um, 5-95 % range -21 to +16 um around the nominal 150 um.
   **CORRECTION (28 Nov, stages 54 and 57, sections 18-19):** with the ion transit measured from the pulse shape
   (130 ns) a pure-gap map would give -35 ns per e-fold; the measured -16 is about half of that, and Magboltz with
   Penning transfer gives d ln G / d gap = -0.033..-0.040 per um. **About half of the gain variance is gap; rms
   ~6 um (5-8).** The 10 um above is the all-gap upper limit. July Fe55 data show the same gain map (r = 0.81) and the
   same gain-rise relation on other electronics channels (section 5).
6. **Effects.** Amplitude follows the drift gap (982 / 1104 / 1452 / 1859 ADC for 3.4 / 4.0 / 4.8 / 6.3 mm),
   the time resolution follows the drift time in proportion (19.8 / 21.1 / 24.7 / 32.4 ns), and the lost
   muons fall with the gap: 3.8 / 3.4 / 2.4 / 0.9 % of the tracks without a hit; near a pillar, for vertical
   tracks, 23 / 21 / 15 / 4 % (section 6). The pillar shadow depends on the local drift gap, and at a
   given gap the loss follows the intrinsic gain (4.7 / 3.2 / 2.1 % for low / mid / high gain).
7. **Static.** Same pattern on 24 and 25 Nov (r = 0.97, the chamber was moved in between) and constant
   over the 7.6 h of the long run. No electronics delay is involved (zero-drift-field offsets 4.6 ns rms).
8. **Scan waveforms (stage 51, 28 Nov).** A second, independent absolute drift time: the pulse-to-pulse time
   spread scales with the drift time down to 62 V/cm, and it closes only for a nominal-zone drift time of
   **118 ns (115-120)** at the operating point, the same as the pad pairs (118 +- 3 ns). So 0.6 % water and
   4.4 mm stand. The time spread is 0.160 x the drift time, constant to 4 % over 20 drift fields. The mesh
   scan shows the -16 ns per e-fold of section 5 is not a generic "more gain, shorter pulse" effect (section 12).
9. **Time resolution against lost muons (stage 52).** At 750 V/cm and det2's median gain, each extra mm of
   drift gap removes 40-50 % of the lost muons at every angle and costs about 5 ns (25 %) of time spread;
   at 4 mm and vertical incidence 4.9 of the 5.3 % lost are the pillar shadow (section 13).
10. **Low drift field (stage 55).** The amplitude loss below ~250 V/cm is charge captured at the small pillars,
    with a dead area ~1/E_drift below ~500 V/cm; not a gain transient, attachment or transparency (section 16).
11. **Delay map (stage 56).** One third is the light path in the bottom trigger counter (8.4 ns/m); the rest grows
    with the readout-trace length. Time spread unaffected (< 0.5 ns), stage 52 stands (section 17).
12. **Fe55 and water (stage 57).** The July Fe55 second pad is an artefact within each DREAM chip; of the 1.56 x
    gain contrast, 1.11 is the steeper November gain curve and 1.30 (July muons vs July Fe55) is unexplained.
    Water at 0.6-1.5 % is in every chamber's drift scan since July, on two gas systems (section 19).
13. **det5 (stage 58).** Its drift gap is 6.0-6.75 mm (5.0-7.75 over all gas hypotheses; 4.0 mm
    excluded), its September gas held ~1.5 % water; drift time 170 ns at 420/820 V. All drawings say 4 mm (section 20).

## 2. Why the hit-level data were ambiguous, and what the waveforms add

For a pulse on one pad, `SER` being the response to one electron (ion drift across the amplification gap,
then the DREAM shaper):

| quantity | drift gap +1 ns of T_d | ion tail +1 ns | cable delay +1 ns |
|---|---|---|---|
| peak time | +0.47 ns (drift scan) | about +0.5 ns | +1 |
| 30 % leading-edge time | +0.35 ns (drift scan) | small | +1 |
| rise (peak - 30 %) | +0.10 ns (drift scan) | large | 0 |
| pulse-to-pulse spread s68 | **proportional to T_d** | **0** | **0** |
| amplitude | more primary charge | gain falls if the gap is the cause | 0 |
| time difference of a pad pair under an inclined track | **T_d / 2** | 0 | cancels in the antisymmetrisation |

The peak-time map alone (stage 19/23) mixes all three columns. The forward model
(`p2_deform_model.py`: HEED clusters, Magboltz drift, ion box, shaper, 60 ns sampling) gives the same
pattern and was only used for response factors that the data could not give directly.

Model-free evidence that the late band of the stage-19 map is drift and not a delay:

- Quantiles of the 10 % leading-edge time, band (connector 9, y 150-350 mm) against connectors 2-7:
  1 % +8 ns, 16 % +13, 50 % +18, 84 % +34, 99 % +67 ns. The earliest pulses arrive at the same time; the
  distribution is stretched from a fixed start.
- The mean pulses (sum of waveforms on a 10 ns grid, using the trigger fine time) start together; the band's
  pulse is the reference pulse convolved with a longer box: fit of `box(T_ref) (x) M_band = box(T_band) (x)
  M_ref` with everything free gives T_ref = 125 ns, T_band = 189 ns, extra delay -1.4 ns, residual 0.09 %
  of the peak. 125 ns is what Magboltz gives for 4.0 mm at 750 V/cm (128 ns).
- On single-pad events the spread is proportional to the drift time (gap classes: spread ratios 0.94 / 1 /
  1.17 / 1.54 for T_d ratios 0.89 / 1 / 1.16 / 1.48).

## 3. The drift gap: five measurements

| # | method | data | what it needs | thin centre | nominal | thick ridge |
|---|---|---|---|---|---|---|
| 1 | mean-pulse fit against a reference pulse (stage 47) | 25 Nov waveforms | same SER in both places | 107-120 ns | 125 ns (ref) | 170-184 ns (region), 203 ns (ridge pads) |
| 2 | pulse-to-pulse spread, single-pad events (47) | 25 Nov waveforms | nothing about the SER | 113-123 ns | 125 ns (ref) | 159-182 ns (region), 212 ns (ridge pads) |
| 3 | pad-pair time difference, micro-TPC (48) | 25 Nov waveforms + M3 slopes | diffusion/threshold factor from the model | 113 +- 7 ns | **129 +- 3 ns (absolute)** | 174 +- 6 ns |
| 4 | regional peak time vs drift field, relative to the zero-field time (44) | 24 Nov hits | v_d(E) | 3.3 mm | 4.0 mm (assumed mean) | 5.8-6.1 mm |
| 5 | stretch of the amplitude-vs-drift-voltage curve (44) | 24 Nov hits | none (field scaling) | 0.81-0.88 x | 1 | 1.35-1.52 x |

Checks that the long drift time is a thicker gap and not slower drift in the same gap: the amplitude is
1.68 x larger and the Landau narrower in the ridge (ln-width 0.79 against 0.96); the amplitude curve is
stretched in voltage (method 5: the local field is lower by the same factor); inclined tracks (tan theta
0.24-0.32) fire two pads in 19.4 +- 1.5 % of the cases against 8.1 +- 0.4 % (forward model: 14.6 % for
7 mm, 7.8 % for 4 mm, 7.7 % for slow drift in 4 mm).

Final per-pad gap (stage 49): fine structure from method 1, large-scale level tied to method 2 (so that the
ion tail cannot leak in), converted with **the drift velocity the chamber itself shows** in the drift scan
(nominal-gap regions, ratio to the nominal field; only the anchor at 750 V/cm is from Magboltz and is
confirmed by method 3). With it the 24-region comparison with method 4 is 1 : 1 (slope 1.02, offset
-0.06 mm, rms 0.28 mm, r = 0.92) and with method 5 slope 0.89, rms 0.27 mm.

Measured v_d / dry Magboltz [um/ns]: 26.1 / 40.6 at 250 V/cm, 30.8 / 39.8 at 312, 33.8 / 38.2 at 375,
33.5 / 35.2 at 500, 32.7 / 32.9 at 625, 31.2 / 31.2 at 750 (anchor), 29.3 / 30.0 at 875, 27.5 / 27.9 at 1312.
The dry-gas table is right above 600 V/cm and too fast below (section 8); with it the ridge would come out
6.7 mm (class mean) and 8.2 mm (peak) instead of 6.3 and 7.2 mm.

Uncertainties: statistical +-0.1 mm per pad (sliding 18 mm). Drift-time scale: the nominal zone is 125 ns
(mean-pulse fit), 129 +- 3 ns (micro-TPC with the model's dilution factor; the raw plateau alone gives
>= 112 ns). Millimetre scale: drift time x v_d(750 V/cm), and v_d there is 31.2 um/ns in dry gas but
36.7 um/ns with 0.7 % water (section 8), so the common scale factor of all gaps is 1.0 (dry, nominal zone
3.96 mm, the design value) to 1.18 (wet, 4.7 mm). The drift scan alone trades gap against water fraction;
with the operating-point drift time it gives a factor 1.11 (1.04-1.19), section 8. Ratios between zones are
not affected. The micro-TPC numbers of the table above use dry-gas diffusion in the model; with the diffusion
of the wet gas they are 12 % lower (102 / 118 / 166 ns). In the
ridge the three time estimates differ by +-4 % (174 / 186 / 189 ns), i.e. +-0.3 mm. Lowering the amplitude
cut of the timing sample from 300 to 150 ADC moves the regional drift times by < 0.5 ns (mean-pulse fit)
and <= 3 ns (spread).

**Depth of the thin centre (added 28 Nov, section 14).** The thin centre is real in every method, but its
depth is the least certain number of the map: its drift time relative to the nominal zone is 0.85 in the
stage-49 map and 0.87-0.98 over 16 estimators (mean 0.93); in gap, with the lower drift velocity at its higher
field, 3.53 +- 0.19 mm dry, i.e. 0.4 +- 0.2 mm thinner than the nominal zone, rather than a firm 0.6 mm. The
nominal zone and the ridge agree between methods to a few %.

## 4. Shape and surfaces

- Ridge (stage 49, `ridge_profile.png`): axis at 61 deg in the pad frame through pad (222, 257) mm, i.e.
  parallel to the left side of the fan (connectors 9-10). Across it (central 140 mm): 3.9 mm at 117 mm from
  the edge of the pad array, 4.2 at 105, 4.7 at 94, 5.4 at 82, 6.3 at 71, **6.8 at 60**, 6.7 at 48, 6.5 at 36,
  5.8 mm at 23 mm (last live pads; connector 10 beyond is unplugged, so the last 23 mm are not seen; the
  single-pad drift times 203 -> 186 -> 168 ns confirm that it falls towards the edge). Along it: 3.8 / 4.3 /
  5.2 / 5.5 / 6.4 / 6.6 / 6.9 / 6.9 / 6.8 / 6.3 / 5.9 / 5.2 / 4.5 / 3.7 / 3.6 mm in 30 mm steps, i.e. an arch
  that is back to nominal about 200 mm either side of its middle (the low-radius corner beyond it is at
  4.2 mm).
- Thin zone: 130 pads more than 0.5 mm below the median, centred at (378, 279) mm.
- Orientation: the pad holding the higher part of the track fires later (D > 0 for every slope bin), so
  the window is on the upper side and the mesh below (M3 z up).
- Surfaces (stage 45, pad-level fit of the track height against the gap; slope -0.5 = only the board moves,
  +0.5 = only the window moves): boundary step on single-pad events -0.04 +- 0.10, centroid of single-pad
  clusters -0.02 +- 0.04 (response 0.54 in the toy), centroid x and y -0.05 +- 0.05 (gap = the preliminary
  dry-gas map of stage 47; with the measured velocity the slopes scale by 1.15). Delta-chi2 for
  -0.5 / 0 / +0.5: 19 / 0.2 / 27, 120 / 0.2 / 138, 73 / 0.8 / 106. Stable against a tilt (changes by <= 0.09)
  and against dropping the two apex regions.
  Estimators that use the amplitude ratio of two pads sit about 2 mm lower and are not used: the charge
  from the upper part of the gap diffuses more and leaks to the neighbour, so the mesh-side pad gets the larger
  share (in pad pairs with |slope| > 0.15 the larger pulse is on the mesh side in 57 % of the cases).
- The run_config describes this chamber as "bulked 25-6-26 with misaligned wall". Whether that is related
  is for the bench: the data only say that along the middle of the left side the two faces stand 3 mm
  further apart than they should, symmetrically, and that this does not change with time or handling.

## 5. The amplification gap

Amplitude decomposition per pad (stage 49): `A = primary charge (gap) x collection(E_local) x ballistic(T_d)
x G`. Collection vs field is the chamber amplitude curve of the drift scan (F(450)/F(750) = 0.98,
F(900) = 0.96, F(1200) = 0.84). After the correction ln G does not depend on the gap (r = +0.06; ln A
vs ln gap was +0.50) and the class means are flat (-0.05 / -0.01 / +0.10 / +0.05).

- Spread of ln A 0.39, of ln G 0.29 (robust sd, sliding 18 mm). Same map on the other day from the
  amplitude-curve collapse (g/s): r = 0.91.
- Ion tail: S = T_fit - T_spread (the part of the mean-pulse length that is not drift), 5-95 % -8 to
  +12 ns. S against ln G: -16 +- 5 ns per e-fold (48 regions, r = -0.48), -19 within connectors, -17 with the
  other day's gain (24 regions, r = -0.56), pad level r = -0.56. With 24 regions of this run alone it is
  -11 +- 7.
- Expected if the gain variation is the amplification gap (nominal gap 150 um; an earlier version of this
  audit used 128 um, see the note at the end of this section): Magboltz gives d ln G / d gap = -0.029 per um
  at 430 V (1 e-fold = 35 um = 23 % of the gap, so the ion transit time x 1.52). The mesh scan gives the
  pulse response to the ion transit: the peak moves by -0.4 to -1.3 ns per 10 V at fixed amplitude (2.3 % of
  transit time), i.e. 9-29 ns of peak shift, 18-58 ns of box-equivalent, per e-fold. The measured 16 +- 5 ns
  is at the lower edge of that range. So the intrinsic gain variation is compatible with being mostly
  amplification gap, and the ion tail does not require all of it to be.
  **Revised by stage 54 (section 18):** with the ion transit measured from the pulse shape (130 ns at 430 V)
  and the mesh-scan centroid corrected for the creation profile, a pure-gap gain map would give -33 to -39 ns
  per e-fold (-86 ns with the Garfield low-field transit, 296 ns). The measured -16 +- 5 is 0.4-0.5 (+-0.15) of
  that: **about half of the intrinsic gain variance is amplification gap, not all of it**. Stage 57 (section 19)
  also moves d ln G / d gap to -0.033..-0.040 per um (Penning transfer r ~ 0.4 needed to match the measured gain
  curve), which shortens an e-fold to 25-30 um and raises the share to ~0.6 (0.45-0.75). Together: **amplification-gap
  rms ~6 um (5-8)** rather than 10 um; the micron numbers below are the all-gap upper limits on the old slope.
- Caveat (stage 54): det2's pulse response changed between July and November (July Fe55 rise 181 ns where the
  November response predicts 152 ns; July 9 muons on the same FEU 7 board 173 against 159 ns). Comparisons of
  July Fe55 and November muon pulse shapes mix two responses; the gain-map correlation is not affected.
- Fe55 (July, P2_OUT position, FEU 3, other channels; stage 46 + this audit): gain map vs November
  intrinsic gain r = 0.81 (sliding 18 mm, 469 pads of connectors 4-7); Fe55 rise vs Fe55 gain -12 to -15 ns
  per e-fold (point-like charge, no drift box); November muon rise with the drift part removed vs July
  Fe55 rise r = 0.72-0.74; ln(muon / Fe55) vs ln(gap): slope 1.16, r = 0.60 (primary charge proportional to
  the gap, with an independent gain).
  Not understood: the November gain contrast is 1.5 x the July one (slope of ln G vs ln G_Fe55), and in
  July 70-89 % of the photopeak events have one neighbour pad at 44-60 % of the amplitude.
  **Stage 57 (section 19):** the 1.56 +- 0.15 is real and splits into November vs July muons 1.11 +- 0.06
  (explained: steeper November gain curve) and July muons vs July Fe55 1.30 +- 0.10 (not explained; the July drift
  gap is the main suspect). The Fe55 neighbour pad is an acquisition artefact of the July self-trigger runs, confined
  to each 64-channel DREAM chip, and does not bias the Fe55 map.
- **Amplification gap 150 um, not 128 um** (Alexandra, 27 Nov). It enters only the conversion of the gain
  spread into microns and the expected ion-tail slope: d ln G / d gap -0.036 -> -0.029 per um, det2 rms
  8 -> 10 um (6.3 -> 6.8 % of the gap), 5-95 % range -16..+12 -> -21..+16 um; det1 12 -> 14 um, det5 5 -> 6.5 um.
  The drift-gap map, the surfaces, the gain map itself (ln G), the ion-tail slope and all efficiency and
  timing numbers do not use it.
- Electronics-sized terms: per-connector medians of S -5 to +7 ns, of the fitted delay -3 to +3 ns; the
  fitted delay map is smooth (-6 to +5 ns across the chamber), not connector-shaped. **Stage 56 (section 17):**
  about a third of its variance is the light path in the bottom trigger counter (8.4 ns/m), the rest grows with
  the readout-trace length within connectors (not fully established); it adds < 0.5 ns to the time spread.

## 6. What it does to the signal (stage 49, `effects.png`, `classes.csv`)

| drift-gap class | pads | gap | T_d | local field | time spread s68 | amplitude (median) | below 300 ADC | lost muons, all / 0-8 / 8-14 / > 14 deg | near a pillar, 0-8 deg |
|---|---|---|---|---|---|---|---|---|---|
| < 3.6 mm | 195 | 3.36 mm | 114 ns | 890 V/cm | 19.8 ns | 982 | 12.6 % | 3.78 / 5.2 / 3.7 / 2.4 % | 22.5 +- 2.7 % |
| 3.6-4.4 | 577 | 3.96 | 128 | 760 | 21.1 | 1104 | 10.9 % | 3.35 / 5.2 / 3.3 / 1.7 % | 21.3 +- 1.6 % |
| 4.4-5.5 | 112 | 4.81 | 148 | 630 | 24.7 | 1452 | 7.1 % | 2.42 / 4.4 / 1.8 / 1.2 % | 15.3 +- 3.0 % |
| > 5.5 | 71 | 6.32 | 189 | 480 | 32.4 | 1859 | 5.3 % | 0.88 / 2.0 / 0.8 / 0.1 % | 3.9 +- 1.9 % |

Far from the pillars (> 1.25 mm) the no-hit rate is 1.3-2.1 % in every class. Lattice: the measured 3.0 mm
one (stage 41, pad frame). Tracks at least 2 mm inside the live area, trimmed alignment, no-hit = no P2 hit
in the event. Time spread: single-pad pulses, 20 % leading edge, pad medians removed, includes the trigger.

- Both components matter for the lost muons. Logistic fit on 40,513 tracks: log-odds of no hit =
  a - (1.75 +- 0.20) ln(gap / 4 mm) - (1.13 +- 0.10) ln(G / median) - (4.8 +- 0.3) tan(theta). One e-fold of
  intrinsic gain multiplies the odds of losing a muon by 0.32, a gap 1.5 x thicker by 0.49. Within the
  nominal-gap class, by gain tercile (ln G = -0.36 / -0.04 / +0.30): 4.7 / 3.2 / 2.1 % lost (6.3 / 5.6 /
  3.7 % below 8 deg). Near a pillar (< 0.6 mm) the dependences are steeper (gap -2.4 +- 0.3, gain
  -1.3 +- 0.2); far from the pillars (> 1.2 mm) the gain term is the same (-1.1 +- 0.2) and the gap term
  weaker (-1.0 +- 0.4).
- The pillar shadow is set by the local drift gap: a thicker gap gives more primary charge, more lateral
  spread of an inclined track (gap x tan theta) and more transverse diffusion. This is the position
  dependence of the shadow depth that the 27 Nov audit left open.
- For the design: a 6.3 mm gap loses 0.9 % of the muons where a 4.0 mm gap loses 3.4 %, and pays for it
  with 32 ns instead of 21 ns of time spread.

## 7. Electronics, time and day stability

- Zero-drift-field point (dV = 0.5 V): regional time offsets 4.6 ns rms, within their errors; at
  625-1312 V/cm the regional offsets are 9.8 ns rms and scale with the drift time (stage 44).
- 24 Nov vs 25 Nov, 24 regions: peak-time offsets r = 0.97, slope 1.03; spreads r = 0.97; amplitude ratio
  0.90-1.06.
- Long run in four slices of 1.9 h: T_d of the ridge 190 / 191 / 195 / 191 ns, of the thin zone
  105.7 / 105.8 / 106.6 / 106.5 ns.

## 8. Drift velocity at low field

What the data say (stage 44, hits of the 24 Nov drift scan, mesh 430 V):

- Above about 500 V/cm the chamber follows dry-gas Magboltz for a 4 mm gap: (median peak time - zero-field
  time) / T_gas is 0.49 at 500 V/cm and 0.48 at 1312 V/cm.
- Below it the electrons are slower than dry gas, more and more so: in the nominal-gap regions v_d is 33.8
  instead of 38.2 um/ns at 375 V/cm, 30.8 instead of 39.8 at 312, 26.1 instead of 40.6 at 250; chamber-wide
  the implied drift time is about 370 ns at 125 V/cm and 780 ns at 62 V/cm against 108 and 174 ns. The
  velocity maximum sits near 400-500 V/cm instead of 200. A constant voltage offset does not describe it
  (the implied offset grows from 19 V at dV = 25 V to 54 V at 75 V).
- The same behaviour was seen on det1 in July and at the SPS in another gas (`RESULTS_gap_timing.md`, part B),
  so it is not specific to det2 or to this week. **Fitted with the water family (stage 57 C, section 19):** det1
  19 Jul 0.72 % (0.55-0.75 % with its own drift time), SPS Ar/CO2/iC4H10 93/5/2 0.85-1.0 % (25 Jul) rising to
  1.15-1.5 % (26-28 Jul), det5 September ~1.5 % (stage 58): water is everywhere it can be measured, on two gas
  systems.

Consequence for this audit: none on the method, a 7 % smaller ridge than the dry-gas table would give
(section 3), because stage 49 uses the measured velocity.

Cause (Magboltz scan, `gas_studies/water_scan/`, Garfield++ / Magboltz 11.19 on lxplus, 21 gases):

| gas model, chamber, d = 4 mm | chi2 / ndf (with 2 ns per-point syst.) | verdict |
|---|---|---|
| dry Ar/iC4H10 95/5 | 9223 / 21 | excluded, also misses the high-field slope |
| + water, fraction fitted | **0.70 %**: 167 / 20 (17.7 / 20) | fits the whole scan, 62-1312 V/cm |
| + air (N2/O2) | 7540 / 20 (3339 / 20) | excluded |
| more isobutane (up to 20 %) | 2308 / 20 (353 / 20) | disfavoured |

- Water at 0.7 % (0.5-1.2 % over data sets and variants) reproduces the drift-time curve with one gas and one
  gap; the nominal-gap regions alone give 0.78 %. With the gap free the fit trades it against the water
  fraction (3.3 mm at 1.0 %, 4.8 mm at 0.5 % with a free response scale), so the scan does not fix the
  absolute gap.
- **Gap or water?** (`gas_studies/water_scan/joint_gap_water.py`, response scale and time offset free, 2 ns
  per-point systematic.) A thicker gap cannot replace the water: dry gas with any gap from 3 to 6 mm has
  chi2 > 1000 (water: 8-14 for 19 dof), because a gap only rescales the curve while the data need the velocity
  maximum at 450 V/cm instead of 200. What the scan leaves open is a valley: more water with a thinner gap
  or less water with a thicker one (0.90 % at 3.5 mm, 0.75 % at 4.0 mm, 0.60 % at 4.5 mm, 0.50 % at 5.0 mm;
  68 % region 0.35-0.85 %, 3.7-5.7 mm). Along that valley the drift time at the operating point changes:
  96 / 108 / 120 / 132 ns. It is measured independently of the scan and of any pulse-shape response by the
  pad pairs (stage 48) and by the mean-pulse fit (stage 47, 125 ns).
- **The pad-pair number depends on the transverse diffusion, which depends on the water.** The dilution
  factor (D = kappa T / 2) is 0.67 with dry-gas diffusion and 0.76 with the diffusion of 0.5-0.75 % water
  (Magboltz: 0.83-0.88 of dry) for |slope| > 0.15. The measured S-curve rises faster than the dry-diffusion
  model and matches the smaller diffusion (D at slope 0.18 / 0.23 relative to the plateau: data 0.90 / 0.94,
  dry model 0.75 / 0.88, diffusion x 0.7-0.85: 0.83-0.90 / 0.94-0.96). Consistent treatment: nominal zone
  T = 118 +- 3 ns (129 +- 3 with dry diffusion); thin 102 +- 7, ridge 166 +- 5 ns.
- **Joint result**, T(300 V) = 120 +- 6 ns (covers 118 and 125): **0.60 % water (0.55-0.70), nominal-zone gap
  4.4 mm (4.1-4.7)**, the same for the chamber and for the nominal-gap regions (4.6 mm).
- **Independent repeat on the other day, hits only** (stage 50): the pad-pair time difference at every point
  of the 24 Nov drift scan (no pulse response, no zero-time reference; 19-180 pairs per point) gives, for the
  nominal-gap pads, 0.70 % water (0.60-0.80) and 4.0 mm (3.9-4.2) with kappa = 0.76, and 0.55 % / 4.6 mm with
  kappa = 0.67; all pads: 0.55 % / 4.4 mm. Dry gas with any gap: chi2 60 against 25 (19 dof). With kappa free
  the shape alone does not fix the gap (statistics of the low-field points).
- So the trade-off is pinned to about +-0.3 mm (4.0-4.7 mm, 0.55-0.75 % water) and what limits it is one
  number, the dilution factor of the pad pairs. Other variables in the data were looked at and do not help:
  the time spread per unit drift time and the Landau width (both depend on the number of clusters, i.e. on
  the gap in mm, but only by 5 % per mm and with unknown extra broadening); the rate of two-pad events
  against track angle (a pure geometric ruler in principle, but data and model differ by a factor two in
  absolute rate); the July Fe55 gain (other voltages, electronics and gas state).
- Water moves the velocity maximum to ~450 V/cm and makes the gas 18 % faster at 750 V/cm (36.7 against
  31.1 um/ns). That is the scale uncertainty of section 3.
- The amplitude drop at low field (0.27 / 0.57 / 0.75 of the 750 V/cm value at 62 / 125 / 187 V/cm) is NOT
  attachment: explaining it needs eta = 5.9 / 2.2 / 1.3 per cm, which would remove the charge from the
  cathode side and bring the median peak time at 62 V/cm from 365 ns (measured) to 177 ns. The timing allows
  at most a quarter of that (about 0.3 % air). The longer pulses account for 0.64 / 0.86 / 0.96; the rest is
  a depth-independent loss, not understood (the low-field points were taken first, right after the mesh
  scan: repeating 62 and 125 V/cm at the end of a scan would test a gain transient).
  **Resolved by stage 55 (section 16):** it is a real loss of charge (the pulse integral drops too), static (no
  trend inside any sub-run), and at 125-250 V/cm it sits entirely around the small pillars of the 3.0 mm lattice:
  the area each pillar captures grows as ~1/E_drift below ~500 V/cm. The measured ballistic factor is 0.75 / 0.90 /
  0.97 / 1.00 at 62 / 125 / 188 / 250 V/cm (the MC above overestimated it at 62 V/cm).
- Caveats: Magboltz's water cross-sections are good to 10-20 % (maps one to one onto the fraction); the
  response model has one pad and no track angle; the zero-drift time wants a +6 to +17 ns shift. Not shown:
  where the water comes from. Permeation through the 50 um window gives the right order at low flow; a
  hygrometer on the exhaust and a flow scan (fraction proportional to 1 / flow) would settle it.

## 9. Other chambers

Stages 43, 47, 48, 49 were also run on `det1_long5` (P2_1, Saclay bulk, July, 415/615 V) and `det5_long1`
(P2_5, CERN bulk, September, 420/820 V), without a drift scan (dry-gas table, no collection correction).
They are a check that the method tells the two components apart, not a finished study of those chambers.

| | det2 (this audit) | det1 | det5 |
|---|---|---|---|
| drift time from the spread, 24 regions | 113-182 ns | 107-125 ns | 124-155 ns |
| drift time from the mean-pulse fit, 24 regions | 107-184 ns | 77-146 ns | 100-176 ns |
| micro-TPC, nominal zone (dry Magboltz for 4 mm) | 129 +- 3 (128) | 116 +- 4 (114) | see below (137) |
| pad-pair time difference at large slope | 55-59 ns | 45-50 ns | 80-86 ns |
| ion-tail term S against ln G | -16 +- 5 ns per e-fold, r = -0.48 | -35 +- 5, r = -0.71 | not usable (see below) |
| spread of intrinsic ln G | 0.29 | 0.40 | 0.18 |

- **det1 is the opposite case of det2.** Its drift time is nearly flat (spread 107-125 ns, gap 3.5-4.7 mm at
  5-95 %, and part of that follows the gain, so it is an upper limit), while its mean-pulse length varies by
  a factor 1.9 and follows the gain. So the det1 timing map is the amplification gap (rms 14 um if all
  gap), as the October study (`RESULTS_gap_timing.md`) suspected from the Fe55 correlation. For det1 the
  gap map needs `--s-radius 20`: the gain varies on a shorter scale than the default 45 mm and the
  mean-pulse fit follows the ion tail (it would say 2.5-5.7 mm).
  Not understood: in det1's highest-gain zone the micro-TPC gives 137 +- 6 ns (chi2 17/4) where the spread
  gives 108 ns.
- **det5 needs its own study.** Its gain is low (median 350 ADC, 40 % of the hits below the 300 ADC cut of
  the timing sample), so the mean pulse and the spread are selected on amplitude and the ion-tail term is
  not usable. The spread gives a dome of +-12 % (124-156 ns), smaller than the peak-time dome of stage 23
  suggested. The pad-pair time difference saturates at 80-86 ns against 55-59 ns in det2, which is a
  model-light number: a drift time of at least 165 ns, more likely 190-250 ns (the model fit gives 240-255 ns with a poor chi2), against 137 ns for 4 mm at
  1000 V/cm. Either det5's gap is 5-6.5 mm or its gas was different in September. Worth a check against
  the drawings before any det5 timing or drift-field number is used. **Answered by stage 58 (section 20): it is
  the gap, 6.0-6.75 mm, with ~1.5 % water.**


## 10. Open points

1. The mechanical cause of the ridge. Bench checks that would settle it: a straight edge or dial gauge
   across the left side at mid-length on both faces (expected: window +1.5 mm, back -1.8 mm relative to the
   centre, over a 100 mm wide strip); the same with the gas flow off and at a higher bubbler level (a
   pressure effect would change the ridge; the drift-time map of a 1 h run is enough to see 0.2 mm).
2. The thin centre: its depth (-0.4 +- 0.2 mm, section 14) and whether the window or the board moved
   (+0.07 +- 0.25 mm of mid-height). A 2 h run at a low drift field (dV = 100-125 V, where the spread is 2x
   larger and the pad pairs have a longer lever arm) would fix the depth.
3. The last 23 mm before the left edge (connector 10) and connector 1 are not read out.
4. Gain contrast: of the 1.56 x, the July muon vs July Fe55 factor 1.30 +- 0.10 is unexplained (section 19).
   Settles it: a November Fe55 map in raw mode on the muon electronics, a measured July drift-gap map, or a
   track-matched July muon map. The Fe55 neighbour-pad artefact (same DREAM chip only) needs the raw Fe55 waveforms
   (not on disk) or a short raw-mode Fe55 run to identify which online processing step makes it.
5. The smooth +-6 ns fitted-delay map: one third trigger light path (section 17); the trace-length part beyond
   the ~3 ns of propagation, and the split between trace length and position (r = 0.84 on this board), need the
   board turned by 90 or 180 deg on the bench, a pulser on pads of different trace length, and the measured z and
   PMT position of the bottom counter.
6. Amplification-gap numbers assume all the intrinsic gain variation is gap; with the stage-54 ion transit
   the ion-tail slope supports about half (0.4-0.5 +- 0.15 of the variance, section 18). What the other half
   is (mesh tension / transparency, pillar density, electronics gain) is open; an Fe55 map at the November
   settings and electronics would separate the gap (it changes the ion tail) from the rest.
7. The millimetre scale of the gap map: best estimate 1.11 x the dry-gas scale used here (1.04-1.19), from
   the joint fit of section 8. It rests on Magboltz's water cross-sections and diffusion and on the micro-TPC
   dilution model. Measurements that would fix it independently: a hygrometer on the exhaust (water
   directly); the capacitance between window and mesh (about 250 pF, proportional to the mean of 1/gap: a
   10 % scale change is 25 pF); Fe55 at the voltages and electronics settings of the cosmic run (number of
   primary electrons of a muon, proportional to the gap); a long drift scan with waveforms (20x the pair
   statistics at low field would let stage 50 fit the dilution factor instead of assuming it). The scan
   waveforms of 24 Nov (30 min per point, stage 51) already give a second absolute drift time (118 ns, from
   the spread scaling), which removes the dependence on the dilution model but assumes s68 / T_d does not
   change with the field.
8. The amplitude loss at low drift field: charge capture at the pillars, ~1/E_drift (section 16). Open: at
   62 V/cm the split between pillar capture and a cell-wide loss; what makes the capture (a positive charge of
   ~1.6e6 e per pillar would give the 1/E law and fade at ~570 V/cm: interpretation only, needs a field
   simulation with a charged pillar top and a low-field point repeated late in a run or on another day; the
   24 Nov scan only went upwards).
9. The ion crossing time of the amplification gap (section 18): the pulse shape gives 130 ns (106-143) at
   430 V, Garfield++ with the low-field mobility 296 ns (259-379). The shaper cannot hide a 300 ns box and the
   228 ns peaking-time reading is excluded (150-181 ns, 5-100 %, fits). Open: a spread of transit times of
   +-50-80 % would allow a 300 ns mean (no known mechanism); no direct mobility measurement for Ar/iC4H10; the
   DREAM peaking-time register bits are undocumented. Settles it: a broadband-amplifier Fe55 waveform of det2
   (bare ion current), the DREAM datasheet register 1, or one pulser run (`Feu_Pulser_Enable`).
10. The trade-off of section 13 is for det2 as built (0.8 mm pillars on a 3 mm lattice, its threshold and
   gain); for another pillar layout only the threshold part and the gap scaling of the shadow transfer.
11. det5's frame: the cosmic data say a 6.0-6.75 mm drift gap (section 20), every document says 4 mm. Measure it
   (frame height, feeler gauge or window-mesh capacitance) before any det5 timing or drift-field number is used.

## 11. Code and products

| stage | what | time |
|---|---|---|
| `43_deformation_waveforms.py` | one pass over the decoded files: waveform of every hit pad and of every pad within 22 mm of a track (`wf_table.pkl`, `wf.npy`, `regions.csv`) | 15-30 min |
| `p2_deform.py` | loader and pulse-shape features | |
| `p2_deform_model.py` | forward model (HEED, Magboltz, ion box, shaper, sampling; pad pairs) | |
| `44_deform_scan_regions.py` | hit-level drift/mesh scan by region: timing vs field, zero-field offsets, amplitude-curve collapse | 1 min |
| `45_deform_local_z.py` | track height (mid-gap) per region and per gap class, centroid and pad-boundary methods, toys | 4 min |
| `46_deform_fe55_vs_mip.py` | July Fe55 per pad vs November muons | few min |
| `47_deform_pulse_maps.py` | drift time per pad: mean-pulse fit, spread, variance | 6 min |
| `48_deform_microtpc.py` | pad-pair time difference vs slope, with the model | 2 min |
| `49_deform_decomposition.py` | gap, ion tail, intrinsic gain, amplification gap, surfaces, effects; needs `--scan-dir <44 output>` for the measured v_d and the collection curve | 1 min |
| `48_deform_microtpc.py --dt-scale=0.85 [--ser I,tau,f]` | pad pairs with the wet-gas diffusion; `--ser` swaps the single-electron response (228 ns shaper variants: `_ser40_228_0.3`, `_ser100_228_0.3`; the 228 ns reading is excluded by stage 54, kept as a robustness check) | 2 min |
| `50_deform_scan_microtpc.py` | pad pairs at every point of the 24 Nov drift scan (hits only) -> water and gap | 2 min |
| `51_deform_scan_waveforms.py` | waveforms of the 24 Nov scan sub-runs (from rays, LaCie): drift time per field, spread scaling, cross-fit profile, mesh-scan pulse shape | 1-2 h first time (extraction), then minutes |
| `52_deform_tradeoff.py [--gap-scale 1.11]` | two-component miss model on all tracks of the long run + scans, timing by gap and angle, trade-off tables | 5 min (cached tracks) |
| `53_deform_thin_centre.py [--no-model]` | all thin / nominal drift-time estimators on the same pads, gap conversion with the measured v_d | 1 min |
| `54_deform_ion_transit.py` | ion transit: Garfield++ physics (`gas_studies/ion_transit/`, lxplus `run_lxplus.sh`), shape fits of the 430 V pulse with free and documented shapers, mesh-scan centroid and cross-convolution, July Fe55 / July 9 muons, expected stage-49 slope | ~5 min (fits cached) |
| `57_deform_gain_contrast.py` | A: Nov muon vs July muon vs July Fe55 gain maps, Magboltz Townsend (lxplus); B: Fe55 neighbour pad by DREAM chip / connector, SPS and muon controls; C: water family fits of det1 July and SPS drift scans | minutes (cached; Magboltz in `A_townsend/`, `C_water/`) |
| `55_deform_lowfield_amplitude.py` | 24 Nov scan: charge vs amplitude per drift point, time trends, distance to the pillars, capture-disc fit, transparency / neighbour / selection checks | ~20 min first time (cached tracks) |
| `56_deform_delay_map.py [key]` | the stage-49 delay map against trigger light path (per-event slope test on P2 and the 8 M3 planes), Gerber trace lengths, zero-field times, det1 / det5 | ~10 min (M3 decode cached in `m3_raw/`, 3.7 GB) |
| `58_deform_det5_gap.py [--rebuild] [--no-lowiso]` | det5 drift scan: hit timing vs dV, water x gap grid, low-iso / CO2 / N2 / air families (tables in `magboltz_lowiso/`), det2 refit with the low-iso family | minutes (tables cached) |
| `gas_studies/ion_transit/` | Garfield++ avalanche + ion drift in 150 um (`run_lxplus.sh`, `run_local.sh`) for stage 54 | lxplus |
| `gas_studies/water_scan/` | Magboltz with water / air / other isobutane fractions against the drift scan | |

Order: 34 (alignment) -> 43 -> 47 -> 48 -> 45 -> 44 (scan run) -> 49 -> 48 --dt-scale=0.85 -> 50 -> 51 -> 52. Outputs: `<run>/4x_.../summary.txt`
first; the per-pad table is `49_deform_decomposition/pads.csv` (gap, T_d, S, lnG, dgap_amp_um, f_prim,
f_field, f_ball, time spread, amplitude), figures `deformation_maps.png`, `consistency.png`, `effects.png`,
`ridge_profile.png`.

## 12. The scan waveforms (stage 51, 28 Nov)

Data: the waveforms of the 24 Nov alignment, drift-scan (20 points, dV 50-525 V) and mesh-scan (340-430 V)
sub-runs, copied from rays (32 sub-runs, 13.8 GB, verified against the source; 430_1000, 430_980 and the
24 Nov long run took no data). Zones = pads of the stage-49 drift-gap classes of the 25 Nov run (thin < 3.6,
nominal 3.6-4.4, ridge > 5.5 mm). Leading pad per event, amplitude > 150 ADC, not saturated. Output:
`…/p2_det2_alignment_mesh_drift_scan_long_run_430_11-24-26/51_deform_scan_waveforms/summary.txt`.

- **Absolute drift time from the spread scaling.** If s68 = k T_d with k independent of the field, the spreads
  at dV = 50-125 V relative to 300 V must equal the drift-time ratios, and these ratios depend on the
  reference drift time (the low-field drift times come from the cross-fit relative to it). Nominal zone:
  **T(300 V) = 118 ns (115-120)**, chi2 2.3 for 4 points, chi2 89 at 150 ns. Ridge 159 ns (155-165, pad pairs
  166 +- 5). Thin 115 ns (chi2 6.5 / 4; pad pairs 102 +- 7, section 14). Independent of the pad-pair dilution
  model, so the two timing methods now agree from different effects: **0.6 % water and a nominal-zone gap of
  4.4 mm (4.1-4.7) stand**, and the dry-scale millimetres stay about 11 % low.
- **The cross-fit method does not fix the absolute scale on these data.** Fitting box(T_j) (x) M_k =
  box(T_k) (x) M_j over all points gives 153 +- 5 ns without delays, but the profile is driven by the dV = 50 V
  point: with a free delay per point the summed residual is flat from 80 to 150 ns, and a +16 ns delay of the
  50 V pulse alone makes 115 ns fit as well. The method closes on simulated pulses; with 30 min per point it
  does not. Its gas fit (0.35 % water, 5.4 mm) inherits the 153 ns and is not used.
- **The time-spread law at other fields** (the open caveat of the trade-off): single-pad s68 / T_d = 0.160 in
  the nominal zone with an rms of 4 % over the 18 points dV 100-525 V (T_d 104-138 ns), 0.168 / 0.164 at 50 /
  75 V (up to 334 ns). Thin 0.178 (5 %), ridge 0.153 (8 %; 0.19-0.22 at 50-75 V where the ridge field is
  below 100 V/cm).
- **Mesh scan at constant drift field.** At fixed pulse height (250-700 ADC) the centroid moves by -4.8 ns and
  the FWHM by -16.6 ns per unit ln V: raising the gain by a factor e with the voltage (31 V, 0.073 in ln V)
  changes the width by about -1.2 ns, against -16 +- 5 ns per e-fold across the board (section 5). A gap
  change is the 7x stronger lever on the ion transit (T_ion ~ gap^2 / V: +52 % per e-fold through the gap,
  -7.5 % through the voltage), so the board slope supports the amplification-gap reading.
- **Ion crossing time (new open point).** An ion box I scaling as 1/V moves the centroid by -I/2 per unit ln V:
  the measured -10.8 ns (all amplitudes) gives I = 22 ns, < ~44 ns at 2 sigma; the FWHM narrowing gives ~100 ns,
  the board slope ~60 ns. Textbook mobilities (1.5-2.2 cm2/Vs) give 240-350 ns for 150 um at 430 V and would
  move the centroid by 27-40 ns over the scan; it moves by < 3 ns.
- **Response model.** The DAQ config has a 228 ns shaper setting, not the 174 ns of `p2_deform_model.py`. Pad
  pairs re-run with a 228 ns shaper and a short ion tail (I = 40 or 100 ns, `48 --ser`): nominal zone 114-120 ns
  over the three estimators (118 with the default), thin 105-113, ridge 164-170. At most 4 ns.

## 13. Time resolution against lost muons, by angle and drift gap (stage 52, 28 Nov)

The question: what a thicker drift gap buys in efficiency and costs in time resolution, by track angle.
det2 is a natural experiment (gap 3.3-7 mm across the board) and the 24 Nov scans vary the field and the
gain, which separates the gap from the field (at one voltage a thicker gap is also a lower field). Output:
`…/long_run_det2_430_730/52_deform_tradeoff/summary.txt`, `tradeoff.csv`, `tradeoff.png`.

- **Miss model** (maximum likelihood, 116,712 tracks: long run 40,513 + alignment, drift scan dV >= 100 V,
  mesh scan; 4.91 % without hit). P_miss = 1 - (1 - P_thr)(1 - P_sh): signal below threshold, logistic in
  ln Q = ln G + kV (V_mesh - 430) + ln(gap / 4) and the local field; pillar shadow, logistic in the same
  variables times exp(-gap tan theta / L0). Fitted: kV = 0.032 +- 0.002 per V (the amplitudes give 0.033, not
  an input), L0 = 0.82 +- 0.04 mm, c_gap = -1.69 +- 0.15, day offsets -1.0 (threshold) and -0.25 (shadow)
  between 24 and 25 Nov at identical voltages. 87 validation cells (sample x gap class x angle): chi2 92.
  A plain logistic model in the same variables is worse by 95 in ln L.
- **Timing** (long run, leading pad, 20 % edge, tracked muons, includes the trigger): s68 = k(theta) T_d with
  k = 0.156 / 0.160 / 0.166 / 0.174 / 0.173 for 0-5 / 5-10 / 10-15 / 15-20 / 20-30 deg (single-pad; all
  events 0.159-0.185), the same in the four gap classes to 0.003-0.005. Checked at 20 fields (section 12).
- **Trade-off at 750 V/cm** (drift voltage scaled with the gap), det2 median gain, long-run day; lost muons /
  time spread of the leading pad, all events (gap on the dry scale; x 1.11 for the best-estimate mm, and the
  field label becomes ~680 V/cm):

| gap (dry) | 0-5 deg | 5-10 | 10-15 | 15-20 | 20-30 |
|---|---|---|---|---|---|
| 3.5 mm | 7.2 % / 17.9 ns | 5.1 / 18.4 | 3.6 / 19.2 | 2.6 / 20.7 | 1.6 / 20.2 |
| 4.0 | 5.3 / 20.4 | 3.6 / 21.0 | 2.4 / 22.0 | 1.7 / 23.7 | 1.0 / 23.1 |
| 4.5 | 4.0 / 23.0 | 2.6 / 23.6 | 1.7 / 24.7 | 1.2 / 26.6 | 0.7 / 25.9 |
| 5.0 | 3.1 / 25.5 | 1.9 / 26.3 | 1.2 / 27.5 | 0.8 / 29.6 | 0.5 / 28.8 |
| 5.5 | 2.5 / 28.1 | 1.5 / 28.9 | 0.9 / 30.2 | 0.6 / 32.5 | 0.4 / 31.7 |
| 6.0 | 2.0 / 30.6 | 1.1 / 31.5 | 0.7 / 33.0 | 0.4 / 35.5 | 0.3 / 34.6 |
| 6.5 | 1.7 / 33.2 | 0.9 / 34.1 | 0.5 / 35.7 | 0.3 / 38.4 | 0.2 / 37.5 |

- **The same on the best-estimate millimetre scale** (`52_deform_tradeoff.py --gap-scale 1.11`, output
  `52_deform_tradeoff_gs1.11/`; true gap and true field 750 V/cm, i.e. dry-scale gap / 1.11 and field x 1.11 inside
  the model; drift times and time spreads are scale-independent). This is the table to use for a design choice:

| true gap | dV | 0-5 deg | 5-10 | 10-15 | 15-20 | 20-30 |
|---|---|---|---|---|---|---|
| 3.5 mm | 262 V | 8.1 % / 16.7 ns | 6.0 / 17.1 | 4.4 / 17.9 | 3.3 / 19.3 | 2.1 / 18.8 |
| 4.0 | 300 | 6.1 / 19.0 | 4.3 / 19.6 | 3.0 / 20.5 | 2.2 / 22.1 | 1.4 / 21.5 |
| 4.5 | 338 | 4.6 / 21.4 | 3.1 / 22.0 | 2.1 / 23.1 | 1.5 / 24.8 | 0.9 / 24.2 |
| 5.0 | 375 | 3.6 / 23.8 | 2.4 / 24.5 | 1.6 / 25.6 | 1.1 / 27.6 | 0.6 / 26.9 |
| 5.5 | 412 | 2.9 / 26.2 | 1.8 / 26.9 | 1.2 / 28.2 | 0.8 / 30.3 | 0.5 / 29.6 |
| 6.0 | 450 | 2.3 / 28.6 | 1.4 / 29.4 | 0.9 / 30.8 | 0.6 / 33.1 | 0.4 / 32.3 |
| 6.5 | 488 | 1.9 / 30.9 | 1.1 / 31.8 | 0.7 / 33.3 | 0.4 / 35.8 | 0.3 / 34.9 |

  A true 4.0 mm gap is 3.6 mm on the dry scale, i.e. thinner than det2's nominal zone, hence 6.1 instead of 5.3 %
  lost at 0-5 deg; the drift time of a true 4.0 mm gap at 750 V/cm is 120 ns, the nominal-zone value measured twice.
  The rule of thumb is unchanged.
  The fixed-voltage (300 V) table is in the summary. Each extra mm removes 40-50 % of the lost muons at every
  angle and costs ~5 ns (25 %). Above 15 deg the loss is already ~1 % at 4 mm. At 4 mm, 0-5 deg: 4.9 of the
  5.3 % are the pillar shadow, 0.4 % the threshold.
- Assumptions: det2 as built (0.8 mm pillars, 3.0 mm lattice, its threshold, gain, gas); misses = no hit in
  the event for a track >= 2 mm inside the live area (trimmed alignment); the model is fitted for dV >= 100 V;
  absolute losses differ by ~25 % between the two days at identical voltages (the day offset), the gap and
  angle dependence is what transfers. `--gap-scale` only relabels the gap axis.

## 14. Depth of the thin centre (stage 53, 28 Nov)

The 115 ns of the spread scaling against 102 +- 7 ns of the pad pairs (wet diffusion) was left open on 27 Nov.
Stage 53 puts every estimator on the same pads (stage-49 classes: thin < 3.6 mm, 195 pads; nominal 3.6-4.4 mm,
577 pads) in one table (`…/long_run_det2_430_730/53_deform_thin_centre/`).

| estimators | thin / nominal drift time | ridge / nominal |
|---|---|---|
| mean-pulse fit, pad and sliding (stage 47) | 0.880, 0.903 | 1.46, 1.48 |
| pad pairs, 3 estimators x 3 responses (48, wet diffusion, default and 228 ns shaper) | 0.865-0.964, mean 0.923 | 1.40-1.45 |
| pulse-to-pulse spread, long run (47, raw s68) | 0.949-0.956 | 1.52-1.55 |
| spread, scan day: scaling over the drift scan (51) / ratio at dV 175-525 V | 0.975 / 0.956 | 1.35 / 1.43 |
| all 16 | **0.930, sd 0.032** (0.865-0.975) | 1.43, sd 0.055 |

- **Drift time is not gap.** The thin centre has a higher local field (~850 against 760 V/cm), where the measured
  drift velocity is lower, so the gap ratio is smaller than the time ratio. Converted self-consistently
  (gap = T x v_d(dV / gap), measured v_d): **thin centre 3.53 +- 0.19 mm dry** (3.20-3.81 over the estimators),
  **0.4 +- 0.2 mm thinner** than the nominal zone (3.94 mm), 3.9 mm on the best-estimate scale (x 1.11). The
  stage-49 class median (3.38 mm) is at the deep end of that range. (The first version of this section, earlier on
  28 Nov, multiplied the gap by the time ratio and quoted 3.65 mm; that was wrong.)
- The 102 ns is the peak-time estimator of stage 48; the 20 % edge and the centroid give 110 and 111 +- 6.5 ns,
  the 228 ns shaper variants 105-113 ns. The thin zone has the fewest pairs (430 against 1963 nominal).
- The spread-scaling value is normalised to the single dV = 300 V point, where the thin / nominal spread ratio
  is 0.98; over the 15 points dV 175-525 V it is 0.96 (0.89-1.08 point to point).
- **Why the methods split.** The spreads read the thin centre shallower than the fits. Cluster statistics would
  do that: with HEED clusters and a fixed drift velocity the model gives s68 / T = 1.077 / 1.042 / 1 / 0.956 /
  0.892 for 3.3 / 3.6 / 4.0 / 4.8 / 6.3 mm, which would move the spread ratio from 0.958 to 0.890, onto the fits.
  But the same correction would move the ridge from 1.48 to 1.66, away from the fits (1.47) and the pad pairs
  (1.42). The data k (s68 / T) is the same in the three zones when the stage-51 absolute drift times are used
  (0.158 / 0.160 / 0.160). So the model's cluster effect is not borne out and is not applied; the 0.03 spread of
  the methods is the systematic.
- Selection on the same run biases a class mean by at most ~0.08 mm (per-pad statistics +-0.1 mm against a
  0.25 mm spread of true gaps in the zone).
- Consequence: the first row of the section 6 table is for a 3.4-3.8 mm gap (dry), not 3.36 mm. The thin centre
  is real in every method; it is the least certain zone of the map.
- What would settle it: 2 h at dV = 100-125 V (spread 2x larger, pad-pair lever arm 2x longer), or the bench
  measurement of section 15 at the thin-centre point.

## 15. Bench measurement sheet for the ridge and the thin centre (28 Nov)

What the data predict a mechanical measurement should find, relative to the nominal reference point, on the
best-estimate scale (dry-scale gap x 1.11), with the window / back-face split of stage 45 (the window takes 0.46
of the extra gap, the back face 0.54; measured class-wise, assumed the same along the ridge). Coordinates are the
pad-map (Gerber) frame of the readout board, in mm; the nearest pad is given so the point can be found on the board.
Expected precision of the prediction: +-0.1 mm per point (statistics), plus the common 4-19 % scale.

| point | pad frame x, y | nearest pad | drift gap dry / best est. | window up / back face down |
|---|---|---|---|---|
| nominal reference | 333, 104 | conn 3, ch 214 | 3.94 / 4.37 | 0 / 0 |
| ridge, -134 mm | 155, 141 | conn 7, ch 218 | 5.15 / 5.72 | +0.6 / +0.7 |
| ridge, -75 mm | 186, 192 | conn 8, ch 375 | 6.40 / 7.10 | +1.2 / +1.5 |
| ridge, -14 mm (peak) | 215, 245 | conn 9, ch 398 | 6.87 / 7.63 | +1.5 / +1.8 |
| ridge, +44 mm | 245, 295 | conn 9, ch 467 | 6.75 / 7.49 | +1.4 / +1.7 |
| ridge, +105 mm | 274, 348 | conn 9, ch 494 | 5.86 / 6.50 | +1.0 / +1.2 |
| ridge, +163 mm | 306, 397 | conn 9, ch 485 | 4.47 / 4.96 | +0.3 / +0.3 |
| ridge end, +228 mm | 342, 452 | conn 9, ch 508 | 3.60 / 4.00 | -0.2 / -0.2 |
| thin centre | 378, 279 | conn 7, ch 178 | 3.53 +- 0.19 / 3.9 (zone, section 14) | -0.4 +- 0.2 in total, split unknown |

Across the ridge at its middle (axis at 61 deg, perpendicular coordinate, positive towards the edge of the pad
array): gap 3.9 / 4.7 / 5.4 / 6.3 / 6.8 / 6.7 / 6.5 / 5.8 mm (dry) at -64 / -41 / -29 / -18 / -6 / +5 / +17 / +30 mm.

- How: a straight edge or dial gauge on both faces along the ridge axis and across it at the peak, chamber
  horizontal, gas flowing as in the run, then with the flow off (a pressure-driven window bulge would change; a
  board or frame deformation would not). The data say both faces move; a measurement of one face only is half of the
  test.
- If the back face is flat to 0.3 mm along the ridge, the M3 height result of section 4 is wrong and the ridge is a
  window bulge; if the window is flat, it is a board/mesh sag.

## 16. The amplitude loss at low drift field (stage 55, 28 Nov)

Data: the 24 Nov drift scan (mesh 430 V), every M3 track pointing within 5 mm of a pad centre, with or without a
hit (threshold-free means), charge = integral of the pad sum, amplitude = its peak. Nominal zone, relative to
750 V/cm (output `p2_det2_alignment_mesh_drift_scan_long_run_430_11-24-26/55_deform_lowfield_amplitude/`):

| E_drift [V/cm] | 62 | 125 | 188 | 250 |
|---|---|---|---|---|
| mean amplitude | 0.31 | 0.61 | 0.72 | 0.81 |
| mean charge (integral) | 0.41 | 0.68 | 0.74 | 0.81 |
| ballistic factor, measured (amplitude / charge) | 0.75 +- 0.06 | 0.90 +- 0.05 | 0.97 | 1.00 |
| charge near a pillar (< 0.6 mm) / far (> 1.2 mm) | 0.21 / 0.50 | 0.24 / 0.89 | 0.39 / 0.87 | 0.52 / 0.89 |
| half-capture radius of a pillar (0.44 mm at 750 V/cm) | 1.32 mm | 0.95 | 0.76 | 0.68 |

(+-0.02-0.03 on the means; the hit medians of section 8 differ by the threshold selection, at most 12 %.)

- **Charge is lost, not only peak height.** The pulse integral drops with the amplitude; the ballistic deficit of
  the longer pulses is measured directly and explains only the difference between the two rows.
- **It sits at the pillars.** One soft "capture disc" per pillar of the stage-41 3.0 mm lattice, with no loss
  elsewhere, fits all 21 drift points from 62 to 1312 V/cm (chi2 154 / 147). The extra dead fraction x E is
  constant (33-44 V/cm) from 62 to 438 V/cm and fades above ~500 V/cm: the captured area grows as ~1/E_drift.
  A pillar-independent level is excluded at 125-250 V/cm (>= 0.9-1.1 of the 750 V/cm value at dchi2 = 4); at
  62 V/cm up to ~40 % of the loss could be cell-wide (the fit trades the two). The same profile around the cell
  centres is inverted (null test). Whole tracks are captured: at 62 V/cm 33 % of far tracks keep < 10 % of the
  median charge (4 % at 750 V/cm).
- **Not gain-dependent:** over the mesh scan (gain x 0.05-1) near/far stays 0.47-0.71, flat (chi2 10.3 / 9). So
  it is a different thing from the gain-dependent no-hit dead radius of stage 42, which it complements: at low
  drift field the pillars swallow the charge, at low gain the signal falls under threshold near them.
- **Excluded:** a gain transient after the mesh scan (no slope inside any sub-run, chi2 27.2 / 22; at most 28 % of
  the deficit can be time-dependent at 2 sigma; gap zones at the same moment line up on the local field, chi2
  61.7 / 53, better than on the sub-run, 76.6 / 50); attachment (gap exponent at equal field +0.03 +- 0.18 against
  -0.7 needed; depth slope of the mean pulses +0.30 +- 0.09 against 2.2 / 0.8 / 0.6 needed); mesh transparency
  (E_drift / E_amp 0.002-0.009, on the plateau; it can only rise at low field and would be cell-wide; it does
  show where expected, charge 0.96-0.82 at 1000-1312 V/cm); charge spread to neighbours (centre pad = pad sum
  within 1-2 %); track or hit selection (all tracks kept).
- **Interpretation, not measured:** a fixed positive charge of ~1.6e6 e on each pillar top would collect the drift
  field lines over A = q / (eps0 E) and makes ~570 V/cm over the pillar, where the extra capture fades.
- **Consequence:** the low-field amplitude, and with it the drift-scan amplitude curve, is a pillar effect. Any
  efficiency or amplitude number below ~500 V/cm depends on the pillar layout (CLAUDE.md section 3); the
  amplitude-curve collapse of stage 44 must not be read as a collection-efficiency curve of the mesh.

## 17. The fitted-delay map and the trigger (stage 56, 28 Nov)

The smooth stage-49 delay map (955 pads, sd 3.55 ns, 5-95 % -5.1 .. +6.1 ns; output
`long_run_det2_430_730/56_deform_delay_map/`):

- **It is a real time offset.** The 24 Nov zero-drift-field times follow it (slope 0.75 +- 0.20 once the ion-tail /
  gain term is regressed out) and it is the same map on 24 and 25 Nov (r = 0.78).
- **One third is the trigger.** At a fixed place, the P2 and all 8 M3 plane times depend on the track slope as a
  light path in the bottom counter (the later of the two signals sets the event time), read out at the low-y end of
  M3 y: 8.4 +- 0.7 ns/m along M3 y (free fit 9.2 +- 1.0), 1.2 +- 0.7 along x, top counter 0.8 / 0.4 ns/m;
  effective light speed ~12 cm/ns. The M3 position gradient at fixed slope gives the same 8.1 +- 0.7 ns/m. The model
  predicts the slope term of det1 (July, P2 at z = 709 mm): +6.0 against +5.9 +- 0.7 ns per unit slope; det5 +1.8
  against +3.5 +- 1.1. The trigger part of the map has sd 1.2 ns (about half of the -2.1 ns / 100 mm gradient);
  removing it leaves sd 2.81 ns.
- **The time spread is not affected.** The light path is 1.1 ns rms per event; single-pad s68 21.62 -> 21.50 ns
  (19.37 -> 19.32 / 21.00 -> 20.92 / 24.78 -> 24.43 / 33.3 -> 32.1 ns by gap class). The time common to P2 and M3 in
  an event is 3.3 ns rms (< 4.3 at 2 sigma), < 0.45 ns of a 20 ns spread. Stage 52 stands as quoted.
- **The rest (sd 2.8 ns)** grows with the readout-trace length within connectors: 8.0 +- 0.6 ns/m (6.9 +- 0.6 with
  drift time and gain held fixed) against 5.9 ns/m expected for a 0.125 mm microstrip on 0.2 mm FR4. The routed
  lengths from the KiCad Gerbers are 1.04 x the straight line (39-531 mm, median 210), so there is no hidden
  detour, and the trace term is a pure shift (10 % and trailing-50 % times move together, rise and width by
  1-2 ns/m). A diagonal band left in the corrected map follows the ion tail S (r = -0.44), i.e. fit leakage
  (+4.1 ns per e-fold of lnG), not the drift gap (r = 0.10).
- **Not settled:** the board part beyond ~3 ns of propagation (det1 +2.7 +- 0.7, det5 -3.4 +- 1.0 ns/m, both
  dominated by leakage); trace length and position correlate at r = 0.84 on this board, so only the per-event
  slope test separates the trigger. Bottom counter assumed at z = -76 mm from the bench diagram (not measured).

## 18. The ion crossing time of the amplification gap (stage 54, 28 Nov)

Physics: Garfield++ microscopic avalanche (Magboltz, Ar/iC4H10 95/5, Penning 0.40) and ion drift in a 150 um
parallel-plate gap, 11 runs on lxplus (`gas_studies/ion_transit/`). Data: 24 Nov mesh scan (340-430 V) and
alignment-run mean pulses of the nominal zone, July Fe55 and July 9 muons. Output:
`…/p2_det2_alignment_mesh_drift_scan_long_run_430_11-24-26/54_deform_ion_transit/summary.txt`.

| quantity | value |
|---|---|
| Garfield, Blanc's law (K0 1.65; the drifting ion is an isobutane fragment, Ar+ transfers in ~1 ns) | **296 ns** at 430 V (259-379 over the mobility range) |
| Garfield, Ar+ in Ar (field-dependent, T ~ V^-0.80) | 395 ns |
| mobility measured in a 128 um Micromegas (T2K gas, D'Ago et al. JINST 20 (2025) C04006), scaled to 150 um | 188 ns |
| ion pulse shape (Garfield) | 11 % prompt electrons, ions start 16 um above the pad, mean ion time 0.456 T; the box formula holds to 1 % |
| **data, single-box ion current, 430 V pulse shape** | **130 +- 20 ns** (106-143), fits to 0.2 % of the peak |
| same fit with a 300 ns box | chi2 7,500-12,300 against 16-23 (110 dof); with T_d = 0 still 9,670 against 221 |
| shaper (DREAM = AFTER design, peaking time 5-100 %) | 150-181 ns in every good fit = the 180 ns reading; 228 ns excluded (wider than the pulse with no ions) |
| mesh-scan centroid | -12.8 +- 4.4 ns per unit ln V; no ion box rejected (chi2 826 against 124) |

- **The shaper does not hide a long ion box.** Documented DREAM, free 3-pole, CR-RC^n and bipolar shapers were all
  fitted with the ion time free; all fail at 300 ns, also with no drift box. Window (to 1300 ns), baseline,
  amplitude selection and saturation were checked.
- **The mesh-scan tension of section 12 was partly a reading error.** "-I/2 per unit ln V" left out that a higher
  gain starts the ions closer to the pad and lowers the prompt-electron fraction (+0.161 I against -0.406 p I for
  T ~ V^-p). The voltage dependence alone fixes a combination: p = 0.65 +- 0.09 for I = 125 ns, 0.50 +- 0.04 for
  296 ns; 300 ns with the Ar+-like p = 0.8 is excluded.
- **Data and physics disagree by a factor 2.3.** Either the mobility in Ar/iC4H10 at ~29 kV/cm is about twice
  the Blanc's-law value (no measurement exists; the T2K measurement in another gas is 1.6x faster), or the ion
  current is not one box: a spread of transit times of +-50-80 % would allow a 300 ns mean (chi2 66-163), but
  that needs ion species with 3x different mobilities or ions slowing in flight. Water is not in the Garfield runs.
- **Consequence for the amplification gap (section 5):** expected stage-49 slope for a pure-gap gain map -33 to
  -39 ns per e-fold (data transit; -86 with the physics transit), for a voltage-like gain change about -2 ns. The
  measured -16 +- 5 is 0.4-0.5 +- 0.15 of the gap expectation (0.19 with the physics transit): about half of the
  gain variance is amplification gap. The drift-gap map, the timing and the efficiency numbers do not use this.
- **det2's pulse response changed between July and November:** July Fe55 rise 181 ns where the November response
  predicts 152 ns (flat in voltage); July 9 muons on the same FEU 7 board (id 21) 173 against 159 ns, with a shape
  that gives 190 ns of ions if the July drift time was 107 ns. Cause open (gas state, or the mesh leak noted in the
  27 Nov handoffs). Stage 46's July-Fe55 against November-muon shape comparisons mix two responses.
- **Settles it:** a broadband-amplifier Fe55 waveform of det2 (bare ion current); the DREAM datasheet (peaking-time
  register 1, bits not documented in any source found) or one pulser run with `Feu_Pulser_Enable`; Fe55 at the
  November settings for the July/November response change.

## 19. Gain contrast, the Fe55 neighbour pad and water elsewhere (stage 57, 28 Nov)

Output: `long_run_det2_430_730/57_deform_gain_contrast/summary.txt` (Magboltz on lxplus: 48 Townsend jobs, 18
SPS-gas water jobs).

**A. The 1.5 x gain contrast.** Nov ln G on the July Fe55 map: 1.56 +- 0.15 (r 0.83; Fe55 split-half reliability
0.99, instrumental-variable slope 1.55, so no regression dilution). On the same pads it is two factors:

| factor | measured | expected for a gap-thickness map |
|---|---|---|
| Nov muons vs July muons (both drift-gap corrected; 1.21 uncorrected) | 1.11 +- 0.06 | 1.05 (Magboltz) - 1.22 (model-free): the Nov gain curve is steeper, 0.0398 vs 0.0352 per V |
| July muons vs July Fe55 (same month and gas, 430 vs 420 V) | **1.30 +- 0.10** | 1.00-1.07: **not explained** |

- Excluded for the July factor: a drift-gap term left in ln G (residual |r| < 0.02 against gap, field, ballistic),
  connector coverage (1.2-1.9 in each), Fe55 saturation (< 0.2 %) and threshold, muon saturation (can only hide
  contrast), the ion-tail term (+-3 %), the Fe55 neighbour artefact (the clean single-pad map has 0.99 +- 0.09 of the
  contrast), and any gain-dependent squeeze of the Fe55 signal: Fe55 and July muon gain curves have the same slope
  (0.0353 vs 0.0352 per V; a 20 % compression would give 0.029). It is a position-dependent factor. Main suspect:
  the July drift gap (the November map was used; the July result needs a gap-gain correlation ~3 x November's).
- Magboltz reproduces the measured slope only with Penning transfer r ~ 0.4; then **d ln G / d gap = -0.033 to
  -0.040 per um** (stage 49 used -0.029, dry gas without Penning): all-gap rms 7.5-9 um instead of 10.2.

**B. The Fe55 second pad is an acquisition artefact of the July Fe55 runs.** P(spatial neighbour fires | lead) is
0.246 on the same 64-channel DREAM chip, 0.025 on another chip and 0.021 on another connector; never a
channel-number neighbour. Controls on the same pads and wiring: SPS beam 0.025 / 0.025 / 0.020, muons July and
November 0.025-0.034 in every class. Not charge sharing (sharing would not stop at chip boundaries, and would need a
2.5-3 mm footprint), no resistive layer on P2, not a fixed crosstalk coefficient (broad per-pair ratio); same time (+1.8 ns)
and shape as the lead, and it adds signal (2-pad sum 1.36 x the 1-pad photopeak). The Fe55 runs alone used the
self-trigger with in-FEU pedestal and common-mode subtraction and zero suppression; which step does it needs the raw
waveforms (not on disk) or a raw-mode Fe55 run. It does not bias part A.

**C. Water in the other drift scans** (Magboltz water family, gap and response as in `joint_gap_water.py`):

| scan | water |
|---|---|
| det1 cosmic bench 19 Jul (4 mm) | 0.72 % (0.75 % free scale); 0.55-0.75 % with its own operating-point drift time |
| det2 24 Nov (closure) | 0.69-0.73 % at 4 mm; 0.60 % joint |
| SPS H4, Ar/CO2/iC4H10 93/5/2, det1 (4 mm) | 25 Jul 0.85-1.0 %; 27 Jul 1.15-1.3 %; 26 / 28 Jul 1.15-1.5 % (4 points); 0.35-1.5 % over a 3.5-5 mm gap; dry excluded |
| det5 Sep (stage 58, section 20) | 1.5 % (1.2-1.85) at 5 % iso |

Water at 0.6-1.5 % is present on two gas systems, in two gases, in three chambers and from July to November, and it
rises over days at the SPS: a contaminated bottle is unlikely; outgassing / permeation of the chambers (or of both
lines) at the flow used fits better. det3 (16 Jul) is not a usable scan, det4 shows no muon signal. The SPS values
rest on 4-6 points per run and on the unknown gap.

## 20. det5: a thicker drift gap, not another gas (stage 58, 28 Nov)

Data: det5 (P2_5, CERN bulk) drift scan of 8-9 Sep 2026 (`det5_driftscan1`, mesh 420 V, dV 0-400 V, 30 min per
point, hits only), and the 24 h long run 420/820 V. Output: `det5/p2_det5_alignment_mesh_drift_scan_9-8-26/drift_scan/
58_deform_det5_gap/summary.txt`. Fit conventions as `joint_gap_water.py` (response scale s, time offset, 2 ns per
point); Magboltz tables on lxplus (LCG_109).

Median peak time of the leading pad minus the zero-field time (418.1 +- 1.4 ns), A >= 150 ADC:

| dV | 150 V | 200 | 250 | 300 | 350 | 400 |
|---|---|---|---|---|---|---|
| det5 [ns] | 302 | 190 | 125 | 108 | 96 | 90 |
| det2 [ns] | 59 | 58 | 61 | 63 | 66 | 67 |

- **Drift time at the operating point, three ways:** pad-pair plateau 80-86 ns -> T >= 166 ns without any model;
  peak-time offset 90 ns / 0.52 response -> 173 ns; time spread 28.9 ns against det2's 21.0 ns at 118 ns -> 160-175 ns.
  T(420/820) = 170 ns (160-185); a 4 mm gap in 95/5 gives 137 ns.
- **Water family (iso 5 %):** dry gas chi2 1747 / 5, det2's gas (0.6 %) >= 165 at any gap 3-10 mm. The scan alone is a
  valley (2.8 % at 4 mm ... 1.0 % at 8.5 mm); its thin end needs s = 1.9-2.1 where the pulse MC gives 1 (det2
  0.8-1.0). With T_op: **gap 6.5-6.75 mm (5.75-7.75), water 1.5 % (1.2-1.85)**.
- **Quencher-poor or contaminated gas cannot rescue 4 mm.** New tables for 0.5-4 % iC4H10, dry and with 0.5-3 %
  water, plus 95/5 + CO2 / N2 / air. Less isobutane slows the high-field drift (dry, 4 mm, 1000 V/cm: 304 ns at 1 %,
  177 ns at 3 %) but moves the velocity maximum down to 60-150 V/cm, so the curve rises with dV where det5's falls
  3.4 x (dry low-iso at 4 mm: chi2 1680-2110). The steep shape needs ~3 % water, which makes the high field fast
  again: at 4 mm the best scan fit (3.5 % iso, 3 % water, chi2 7.7) needs s = 1.75 (s = 1: chi2 >= 331) and predicts
  102 ns against 165-180 ns; no 4 mm gas with scan chi2 < 30 exceeds 111 ns. CO2, N2 and air fail outright.
- **With iso free** det5 alone does not fix it (1-4 %, best 2 %; water 2.0-2.2 %, gap 5.75-6.25 mm); 5 % is worse
  by delta chi2 7-13, inside the systematics of a gas that was still changing (dV 250 V: 565 ns in the afternoon,
  542 ns at 23:32; the long run from 9 Sep 10:33 is flat to +-1 ns). **det2's scan does fix it: iso 5 % (4.5-5.0),
  0.60 % water, 4.4 mm (4.1-4.9): the det2 result is unchanged.**
- **Final det5 answer: drift gap 6.0-6.75 mm (5.0-7.75 over all gas hypotheses; 4.0 mm excluded), water 1.5 % at
  5 % iso (1.5-2.8 % if the iso were lower), drift time 170 ns (160-185) at 420/820 V.** Use 170 ns and the gap
  ~1.6 x design for any det5 timing or drift-field number.
- **Gain:** Magboltz alpha - eta at 26-30 kV/cm gives 1.1-1.3 x more gain for 1-3 % iso and 0.84 x for 1.5 % water;
  a quencher-poor gas would not explain det5's low gain either (weak argument: different bulk).
- **Documents:** every drawing and slide says 4 mm (frame V2.0, window ledge at z = 4.0 mm); CERN made only the bulk,
  so det5 most likely got a Saclay frame; the bulk slides note its drift-frame HV connection "had to be adapted".
  Nothing says which frame was mounted. A mechanical check of the frame / gap (or the window-mesh capacitance) is
  the decisive test.
- Caveats: ln v interpolated linearly in iso between nodes (up to -11 % at low field for 2 %); the response uses the
  95/5 longitudinal diffusion; hits only (no waveforms were kept); per-region breakdown not done.

