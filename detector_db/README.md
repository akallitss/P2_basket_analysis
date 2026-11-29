# P2 detector database

Every P2 chamber, what was done with it (timeline), and its standard DREAM-cosmic-bench QA. Plain JSON in git, written
through `p2db.py`; the dashboard is a static site generated from it (`p2db.py build-site`) into the cern-site private
area (`notes/unlisted/detectors/`, behind CERN SSO). Plan and context: `../PLAN_detector_qa_and_db.md`.

```
detectors/<det>.json          facts + known issues + events          (p2db add-detector / set / add-event)
shared_events.json            campaign events of several chambers    (p2db add-event shared ...)
bench/dream_bench.json        the DREAM bench and its own events     (p2db add-event bench ...)
bench/dream_bench_channels.json  bench vs chamber attribution        (p2db ingest-bench)
runs/<key>.json               bench runs registered as data          (p2db register-run / accept-defects)
vmm/<det>/<id>.json           VMM cosmic-stand periods               (p2db ingest-vmm / add-vmm)
questions.json                open / tentative / resolved questions  (p2db question add / resolve)
acceptance.json               limits from the chambers so far        (p2db derive-limits)
qa/<det>/<key>.json           standard QA records                    (p2db ingest-qa)
qa/<det>/<key>/*.jpg          thumbnails (git-ignored, re-made by ingest-qa)
seed/seed_20261129.py         the one-time seed of det1-det5 (provenance; do not re-run)
p2db.py, p2db_site.py         CLI and site generator
```

Python: `P2_basket_analysis/.venv/bin/python` (no extra packages). Below, `p2db` = `../.venv/bin/python p2db.py`.

## The procedure for a new chamber (production)

Production chambers are named **`P2_PROD_<YYYYMMDD of bulking>`** (decided 29 Nov 2026); a second chamber bulked the
same day gets `_b`. `add-detector` makes the name from `--bulk-date`, and the same name is the database id, the
`det_tag` of its runs and its folder under `Analysis/`.

```bash
# 0. the chamber exists (name made from the bulk date: P2_PROD_20261203)
p2db add-detector --bulk-date 2026-12-03 --bulk-site Saclay --people "Alex+Enzo" --mask "Saclay V1"
p2db add-event P2_PROD_20261203 --date 2026-12-05 --type hv_training --title "HV training in air, 800 V, no sparks" --source "bulk sheet"

# 1. bench runs taken (alignment ~1 h, mesh scan, drift scan, long run >= 8 h); register the long run
p2db register-run P2_PROD_20261203_long1 --det P2_PROD_20261203 --run <run dir> --sub-run <sub_run> --det-name <name in run_config>
#    (--mask cern for CERN-bulked chambers; --plane-z if known; --set match_r=40 at the far slot)

# 2. first look (< 1 min): defects, cabling, alignment, nothing hand-configured
cosmic_bench_analysis/run_standard_qa.sh P2_PROD_20261203_long1 --census-only
#    review <Analysis>/P2_PROD_20261203/.../std_census/census.png and compare_config.txt; the bench page says which
#    defects are the bench's (do NOT book those on the chamber)

# 3. accept the proposed defect list (dead channels, shorted groups, order overrides), then the full QA
p2db accept-defects P2_PROD_20261203_long1
cosmic_bench_analysis/run_standard_qa.sh P2_PROD_20261203_long1          # ~10 min for a 12 h long run

# 4. into the database and onto the dashboard
p2db ingest-qa P2_PROD_20261203_long1
p2db ingest-bench
p2db build-site
cd ../../cern-site && make hub && git add scripts notes/unlisted/detectors notes/index.html notes/notes.json notes/unlisted/index.html \
   && git commit -m "detector db: P2_PROD_20261203 standard QA" && scripts/deploy.sh && git push
```

Scans: register with `--scan mesh|drift` and run `cosmic_bench_analysis/run_p2_pipeline.sh <key> --scan mesh|drift`
(the standard QA record is for long / initial runs). The bench reads 2 FEUs = 8 of the 10 connectors: a full chamber
check needs a second cabling (connectors 1 and 10), registered as its own run key.

## Acceptance (what the flags mean)

There are no production criteria yet, so a run is compared with the chambers measured so far (`acceptance.json`,
`p2db derive-limits`; references = the latest long run of each working chamber: det1_long5, det2_long_repos,
det4_long2, det5_long1). Per quantity (live-area and any-pad efficiency, defective read-out pads, defective pads not on
the bench, sparks / h, pedestal RMS, validation FLAGs): **ok** = at least as good as the reference median, **watch** =
between the median and the worst reference, **attention** = worse than every reference chamber (with a small tolerance,
`TOLERANCE` in `p2db.py`). `std_qa_summary.py` turns "attention" into the run's flags. Re-derive after adding good
production chambers (`p2db derive-limits --ref KEY --ref KEY ...`) and fix real criteria when they exist.

## VMM cosmic stand

One record per chamber and stand period in `vmm/<det>/<id>.json` (schema `p2-vmm-stand/1`): position, read-out chips,
HV, configuration, muons, found / silent / far / late shares (`muon_funnel.py` classes), blind channels, notes, source.
Each record also puts a `cosmic_vmm` event on the chamber's timeline.

```bash
# from the funnel summary of a period (lxplus: muon_funnel_summary.py analysis/muon_funnel OUT.json)
p2db ingest-vmm --funnel OUT.json --group REF --map P2_IN=det3,P2_MID=det5,P2_OUT=det1 --period night_20261123 \
     --from 2026-11-23 --to 2026-11-24 --hv 430/730 --readout "P2_IN=VMM 2-7,P2_MID=VMM 8-13,P2_OUT=VMM 14-19"
# or by hand, with a source
p2db add-vmm swap_20261124_P2_MID --det det5 --position P2_MID --config "REF (g4.5 trimmed_Km18)" --from 2026-11-24 \
     --silent 0.170 --blind "VMM 17 ch 31" --source "HANDOFF_swap_20261127.md sec. 2a"
```

## Open questions (conflicting sources, missing facts)

Never guess a date or an identity: write the question down, with what each source says, and resolve it when the
answer comes. The dashboard's *Open questions* page lists them, each with the command that resolves it.

```bash
p2db question add det4 --question "det4 bulk date: 8 or 9 Jul?" --about bulk.date --event "Bulked at Saclay" \
     --says "9 Jul=bulk-lab slides" --says "8 Jul=run_config"
p2db question list                                   # open + tentative
p2db question resolve Q4 --answer "9 Jul" --set bulk.date=2026-07-09 --event-date "Bulked at Saclay=2026-07-09"
p2db question resolve Q5 --answer "probably det2 and det3" --tentative
```

## Adding history

```bash
p2db add-event det2 --date 2026-12-01 --type repair --title "Connectors 2, 3, 8 re-soldered" \
     --details "..." --source "logbook p. 12" [--run KEY] [--link "photo=https://..."] [--approx] [--location "bulk lab"]
p2db set det2 status.location "bulk lab, inspection"       # status.as_of is set to today
p2db set det2 status.state "HV off, mesh short under investigation"
p2db show det2 ; p2db list ; p2db check
```

Event types: produced, bulked, delivered, inspection, hv_training, cosmic_dream, qa (made by ingest-qa), cosmic_vmm,
beam_test, xray_fe55, repair, defect_found, status_change, analysis, note_published, other. Every event needs a
`source` (logbook page, file:line, commit, person). Approximate dates: `--approx`; disagreeing sources: `--conflict`.

## Fields (schema)

Detector: `id`, `name`, `aliases` {setup: label}, `bulk` {site, date, date_approx, date_conflict, people,
tension_N_per_cm, mask, notes}, `geometry` {pillar_lattice, drift_gap, amplification_gap} (measured, with the stage),
`status` {as_of, location, state, source}, `known_issues` [text], `events` [event].
Event: `date` (YYYY-MM-DD or YYYY-MM), `type`, `title`, optional `id` (unique, used by ingest-qa: `qa:<key>`),
`date_approx`, `details`, `location`, `runs` [run keys], `numbers` {eff, eff_any, eff_corr, mesh_V, drift_V, ...},
`links` [{label, href}] (href absolute, or relative to the site root), `conflict`, `source`, `added`.
QA record: `std_qa/qa_summary.json` (schema `p2-std-qa/1`, see `cosmic_bench_analysis/std_qa_summary.py`) plus
`attribution_channels`, `thumbs`, `ingested`.

## Seed provenance

`seed/seed_20261129.py` (det1-det5, shared and bench events), `seed/questions_20261129.sh` (the seed's conflicts as
questions + Alexandra's answers of 29 Nov: det1 bulked 11 Jun, det3 25 Jun, det4 stored in a box at the cosmic bench
since July, Fe55 chambers tentative), `seed/vmm_20261129.sh` (the stand periods of 19-25 Nov). Do not re-run them.
