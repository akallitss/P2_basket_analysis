# Plan — standard detector QA on the DREAM cosmic bench, and a detector database / dashboard

> Handoff for the next session: `HANDOFF_std_qa_detector_db_20261129.md`.

Written 2026-11-29. Status of each item at the bottom (§7). Questions for Alexandra in §6.

Goal: every P2 chamber that comes out of the bulk lab (det1-det5 so far, 18 production chambers next)
goes onto the DREAM cosmic bench first, gets **one standard QA run** that tells us its state within the
day (dead / weak / noisy / shorted / cross-wired pads, live-area efficiency, maps), and everything we
ever do with a chamber lands in **one database** with a dashboard: who, what, when, with links to the
standard QA and to any bespoke study.

Nothing below changes a number already quoted for an existing run key: new code is additive, the
existing keys keep their settings until they are switched on purpose (CLAUDE.md §4).

---

## 1. What exists today (inventory of 29 Nov)

`cosmic_bench_analysis/` has ~60 stages. The full catalogue, with inputs, run-key handling and
class, is in `cosmic_bench_analysis/STAGES.md` (new). In short:

| class | stages | state |
|---|---|---|
| standard QA, in `run_p2_pipeline.sh` | 02-10, 12, 19, 27, 28, 30-33 | run on any key; 31 and the 27 pillar rows use the void 4 mm Gerber lattice |
| standard QA, **not** in a driver | 13, 20, 26/29 (crosstalk, shorts; need decoded_root), 34 (robust alignment, accidentals), 41 (pillar lattice), 43/47-49 (waveforms, drift-gap / gain maps), `p2_channel_qa.py` | run by hand |
| voltage scans | 11, 16, 18, 25 (+ `build_hv_scan_pdf`, `build_drift_scan_pdf`) | any key |
| bespoke det2/det3/det5 studies | 14, 15, 17, 21-24, 35-40, 42, 44-46, 50-59, `nohit_checks/` | many hard-code det2 keys/paths; keep as studies |
| report builders | `build_final_pdf` (any key, but det1 text and 420/600 V hard-coded), `build_det_report` (det1-4 July paths hard-coded) | need generalising |

The gaps that matter for production:

1. **Defects are found by eye and typed into `p2_qa_config.py`.** Only hot/noisy pads (05, 08) and
   pedestal outliers (09) are detected by code. The det2 dead pin row, the 13 dead-but-noisy pads,
   the connector 9 top flip and the 8 shorted groups were all read off plots and copied by hand into
   four run keys. There is no machine-readable defect list.
2. **A new chamber needs a hand-written Python config entry** before anything runs, and its defaults
   are the historical ones (plain alignment fit, no guards, Gerber 4 mm lattice, 4 mm drift gap).
3. **The validated improvements live on one key.** Trimmed alignment (15 mm), 2 mm dead/edge guards,
   the accidental subtraction (only in 33/34/37/59, not in 06) and the measured 3 mm lattice are
   carried by `det2_long_repos` only; no standard stage records them in its summary (CLAUDE.md §6).
4. **Summaries are text files** parsed by regex (`build_final_pdf`), not something a database can read.
5. Report names collide (`p2_<det>_hv_scan.pdf` for every scan of a detector; `<RUN>_final_qa.pdf`
   for every sub-run of a run).

## 2. Standard bench QA procedure ("STD-QA v1")

### 2.1 What the operator does for a new chamber

```
1. take the bench runs: alignment/initial (~1 h), mesh scan, drift scan, long run (>= 8 h) at the working point
2. register the run:      python3 p2db.py register-run det7 <run_dir> <sub_run> --key det7_long1 [--scan mesh|drift]
3. run the standard QA:   cosmic_bench_analysis/run_standard_qa.sh det7_long1
4. review the proposed defects (60_census/defects_proposed.json + census.png), accept:  p2db.py accept-defects det7_long1
5. the driver re-runs with the accepted defect list and writes qa_summary.json
6. ingest:                p2db.py ingest-qa det7_long1     (adds a timeline event + the QA card)
7. publish:               p2db.py build-site && (cern-site) scripts/deploy.sh
```

### 2.2 New stages

| stage | what | output (machine readable) |
|---|---|---|
| `60_detector_census.py` | **automatic defect finder** on a raw channel table (nothing dropped, default order). Per pad: rate, amplitude, rate off-track (noise), own-pad response to M3 tracks; per connector half: own-pad response under each channel order (finds flipped halves); per neighbouring electronics pair: co-fire fraction and amplitude ratio (finds shorted groups / solder bridges). Classes: `unwired`, `silent`, `dead_low_rate`, `dead_noisy`, `weak`, `hot`, `shorted`, `ok`. Needs only combined_hits_root + m3_tracking_root. | `60_census/pads.csv`, `halves.csv`, `pairs.csv`, `defects_proposed.json`, `compare_config.txt` (diff against the hand config), `census.png` |
| `61_qa_summary.py` | collects the standard products into one JSON with the operating point, the settings that made the number (alignment fit, guards, lattice, accidentals, match radius, defect list version), live-area efficiency AND excluded fraction, accidental-corrected efficiency, alignment (z, scale, rotation, RMS), pointing, sparks, pedestal noise, defect counts, links to every figure | `qa_summary.json` + thumbnails for the dashboard |
| `run_standard_qa.sh` | one driver: 60 → (accepted defects) → 02-10, 12, 19, 27, 28, 30, 34 → 61 → report PDF. Scans: 11/16 + scan PDF. Optional `--with-waveforms` adds 26/29/43/47-49 when decoded_root is fetched | log + exit status per stage |

### 2.3 Configuration as data

- New file per run key: `detector_db/runs/<key>.json` (run dir, sub_run, det, plane z, defects
  file, scan type). `p2_qa_config.get_config` falls back to it when the key is not in the Python
  `RUNS` dict, so a new chamber needs no Python edit. Existing keys stay in Python unchanged.
- Defects per chamber live in `detector_db/detectors/<det>.json` (`defects` block, versioned with
  date and source run) and are applied to every run key of that chamber unless the run overrides
  them (cabling differs per bench slot: det1 connector 2 dead only at the far plane).
- **Standard profile for new keys** = the det2-validated settings: `fit_trim_mm 15`,
  `dead_guard_mm 2`, `edge_guard_mm 2`, `cluster_link_mm 20`, plane z from the 34 slope fit,
  accidentals from event mixing, wet-gas tables for any drift conversion, pillar lattice measured by
  41 (never the Gerber). Each is recorded in `qa_summary.json`. → **question Q1**.

### 2.4 Validation of the census before it is trusted

Run 60 with NO hand config on the runs where we found the defects by hand, and require it to find
them:

| key | hand-found truth |
|---|---|
| `det2_long_repos` | conn 9 top flipped; FEU 6 even 384-446 dead row; 13 dead-but-noisy (FEU 6 odd 217-227, even 246-254, FEU 7 254, 281); 8 shorted groups; weak FEU 6 452/456, FEU 7 261 |
| `det2_initial2` | same defects, other day |
| `det5_long1` | conn 8 top flipped; (stand: bench FEU 6 / conn 7 even row dead) |
| `det1_long5` | connector 2 reads nothing at the far slot |
| `det3_initial1` | pad 510 noisy |

### 2.5 Clean-up (no numbers change)

- `cosmic_bench_analysis/STAGES.md`: the catalogue (every script, class, inputs, status,
  superseded-by), and `README.md` for the directory (there is none today).
- Mark superseded stages in their docstrings (31 pillar fit, 38, `nohit_checks/`, 21/22, 14's 3 mm
  slab, `build_det1_report`, `run_stage19_pass.sh`, `m3_comparison`, `m3_signal_diagnostic`) rather
  than deleting them (CLAUDE.md §6: leave the stage, add the correction).
- `build_final_pdf`: voltages and observations from the config / qa_summary, not det1's text;
  output names carry the sub_run so they stop overwriting each other.
- Later (needs re-running, so a separate step with your go-ahead): switch the old keys to the
  standard profile and re-run (CLAUDE.md §4 item, handoff §5 items 1 and 4).

## 3. Detector database

Plain JSON in git (`P2_basket_analysis/detector_db/`), written through a small CLI so nobody edits
JSON by hand. No server: the dashboard is generated from it.

```
detector_db/
  README.md                 how to add things (the procedure)
  schema.md                 field definitions, event types
  detectors/<det>.json      static facts + defects + events (timeline)
  runs/<key>.json           bench run registrations for keys not in p2_qa_config.RUNS
  qa/<det>/<key>.json       ingested qa_summary.json (copied, so the DB is self-contained)
  links.json                bespoke notes / audits / handoffs, tagged by detector
p2db.py                     CLI: list, show, add-event, set, register-run, accept-defects, ingest-qa, check, build-site
```

- **Detector record:** id (`det2`), aliases (`P2_2`, SPS "P2_IN", stand "P2_MID" with dates), bulk
  site / date / people / mask / tension, measured pillar lattice, drift gap, current status and
  location, defects (from the accepted census), notes.
- **Event:** date (with `approx` flag), type (`bulked`, `inspection`, `hv_training`, `cosmic_dream`,
  `cosmic_vmm`, `beam_test`, `xray_fe55`, `repair`, `defect_found`, `status_change`, `analysis`,
  `note_published`, `other`), title, details, run keys, numbers (efficiency, operating point), links,
  source (file:line or commit), who added it.
- **Seed:** det1-det5 + the shared campaign events, compiled on 29 Nov from the registry, handoffs,
  audits, the SPS logbook, the bulk-lab R&D slides, the feedback decks and the VMM stand docs; each
  event carries its source. Conflicting sources are flagged, not resolved (→ Q4).

## 4. Dashboard

Static, self-contained HTML (cern-site rule: no CDN), generated by `p2db.py build-site` into
`cern-site/notes/unlisted/detectors/` (behind CERN SSO), deployed with the usual `scripts/deploy.sh`.

- **Overview:** one card per chamber — status / location, last activity, latest standard QA
  (live-area efficiency, excluded fraction, defect counts), traffic light.
- **Activity feed:** all events of all chambers, newest first, filter by chamber / type.
- **Detector page:** facts, timeline, defect table, standard QA card per run (efficiency, maps,
  census figure, operating point and settings), scans, links to the bespoke studies (audits, CERN
  notes, handoffs).
- **Production view** (when the 18 arrive): a table of all chambers × standard QA quantities, sortable.

## 5. Phases

| phase | content | needs |
|---|---|---|
| A (now) | plan, stage catalogue, census stage 60 + validation on det2/det5/det1, qa_summary 61, driver, DB seed, CLI, dashboard prototype built locally | — |
| B | your answers to §6; deploy the dashboard; register-run fallback in `p2_qa_config` | Q1-Q3 |
| C | generalise `build_final_pdf`; switch old keys to the standard profile and re-run det1-det5 long runs | Q1, your go-ahead (hours of CPU) |
| D | VMM stand: per-chamber standard numbers (silent share at a named threshold, dead channels) ingested the same way | Q5 |
| E | production: one run → one QA → one DB entry, for each of the 18 | — |

## 6. Questions

- **Q1 standard settings.** For new chambers, use the det2-validated profile (trimmed fit, 2/2 mm
  guards, measured lattice, accidentals) by default? Your rule was to validate on a second det2
  dataset first (`det2_initial2`); I can run that as part of the census validation.
- **Q2 who sees the dashboard.** `notes/unlisted/` is owner-only (CERN SSO). For the team it needs an
  e-group in the `.htaccess` rule, or a separate path. Who should have access?
- **Q3 naming.** How will the 18 production chambers be named (det6...det23, P2_6..., a bulk-lab serial)?
  Is there a production log (bulk sheets) I should read the dates from?
- **Q4 history conflicts** (in `detector_db/README.md` §open): det1 bulk 10 or 11 Jun; det3 bulk 2 Jul or
  25 Jun; det4 bulk 8 or 9 Jul; which chambers were on the 18 Jul Fe55 run; det3's death (gas or drift
  contact); det1 HV-contact repair date; locations between campaigns (det4 after 26 Jul, det5 Sep-Nov);
  det5 bulk date.
- **Q5 VMM stand.** Should the stand get its own standard per-chamber numbers in the DB now, or after
  the DREAM procedure is in use?

## 7. Status (29 Nov 2026, end of session)

Phase A done. Stage numbers 60+ are left to the studies (another session plans a "stage 60"); the standard procedure
uses the `std_` prefix instead of the names in §2.2: `std_census.py` (= "60"), `std_qa_summary.py` (= "61"), plus
`std_bench_channels.py` (new, see below) and `run_standard_qa.sh`.

| item | state |
|---|---|
| stage catalogue `cosmic_bench_analysis/STAGES.md`, directory `README.md` | done |
| `std_census.py` | done; on 16 runs; det2 hand defects reproduced exactly (45/45 dead channels, 8/8 shorts, c9 top flip, 3 weak pads), det5 c8 top flip, det1 dead c2 + hot pads, det3 pad 510; 1 h runs find most (det2_initial2: 38/45, 5/8, the flip) |
| `std_bench_channels.py` | done; **finding**: the bench FEU 6 DREAM conn 7 even row (dead since between 19 Jul and 8 Sep), the FEU 7 conn 8 order flip (same window), 11 of det2's 13 dead-but-noisy pads, the weak FEU 6 452/456 + FEU 7 261 and 2 of det2's 8 shorts are BENCH channels (bad on det5 in Sep through another chamber connector); det2's c2 bot 140-143 and c3 top 332/334 shorts and det1's 754/756, 1021/1023 are CHAMBER shorts (same pads through different FEUs in July and Nov); det2's 4 c8 shorts are open (c8 not read in July) |
| `std_qa_summary.py` | done; 10 runs summarised |
| `run_standard_qa.sh` | done; `--census-only` / `--skip-pipeline` tested; full run on a JSON-registered copy of det2_long_repos (`zz_regtest`) launched as the end-to-end test |
| `p2_qa_config`: `detector_db/runs/*.json` fallback + `STD_PROFILE` | done (Python RUNS untouched) |
| `detector_db/`: seed det1-det5 (75 events + 14 shared + bench), CLI `p2db.py`, 10 QA records ingested | done |
| dashboard `p2db_site.py` → cern-site `notes/unlisted/detectors/` (18 pages) | built locally, **not deployed, not committed in cern-site** (needs your OK; Q2); `build_hub.py` learned `visibility=subpage` |
| plan phases B-E | open |

New for production (from this work):
- The bench reads 8 of 10 connectors: a chamber's QA needs a second cabling for connectors 1 and 10.
- Bench channel health must be tracked as its own object; before each production chamber the bench page says which
  FEU channels are already bad, so they are not booked on the chamber. A periodic pulser / reference-chamber run
  would make this independent of the chambers (suggestion).
- Flags in `qa_summary.json` use provisional thresholds (eff >= 95 %, <= 10 % read-out pads excluded, <= 2 % chamber
  defects, 0 validation flags, <= 5 sparks/h, pedestal RMS <= 8 ADC): the production acceptance criteria are yours to set.

## 8. Decisions of 29 Nov (Alexandra) and what was done with them

| question | answer | done |
|---|---|---|
| Q1 standard profile for new chambers | yes | `STD_PROFILE` is the default of every `register-run` key |
| Q2 dashboard access | owner only for now | deployed to cern-site `notes/unlisted/detectors/` (CERN SSO, owner) |
| Q3 naming | `P2_PROD_<date of bulking>` | `p2db add-detector --bulk-date D` makes `P2_PROD_YYYYMMDD` (`_b`, `_c` for same-day bulks) |
| Q4 history | det1 bulked 11 Jun, det3 25 Jun; det1-3 have Fe55 data (not certain); det4 in a box at the cosmic bench since July; conflicts must be recorded and resolvable on the fly | `questions.json` + `p2db question add / list / resolve` (sets the field and moves the event in one command); 16 seed conflicts moved in, answers applied (Q1, Q3 resolved; Q5, Q6, Q9 tentative); a follow-up Q17 opened (which board are the slides' 1-2 Jul rows if det3 was bulked 25 Jun) |
| Q5 acceptance | use what the current chambers give | `acceptance.json` from the latest long runs of det1, det2, det4, det5: ok / watch / attention vs the reference median and worst, small tolerances; `std_qa_summary.py` flags = attention |
| Q6 VMM stand | fold it in now | `vmm/<det>/*.json` (7 chamber-periods, 19-25 Nov), `p2db ingest-vmm` (funnel summary) / `add-vmm`; stand page + per-chamber table on the dashboard |
