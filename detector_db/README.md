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
qa/<det>/<key>.json           standard QA records                    (p2db ingest-qa)
qa/<det>/<key>/*.jpg          thumbnails (git-ignored, re-made by ingest-qa)
seed/seed_20261129.py         the one-time seed of det1-det5 (provenance; do not re-run)
p2db.py, p2db_site.py         CLI and site generator
```

Python: `P2_basket_analysis/.venv/bin/python` (no extra packages). Below, `p2db` = `../.venv/bin/python p2db.py`.

## The procedure for a new chamber (production)

```bash
# 0. the chamber exists
p2db add-detector det6 --name P2_6 --bulk-date 2026-12-03 --bulk-site Saclay --people "Alex+Enzo" --mask "Saclay V1"
p2db add-event det6 --date 2026-12-05 --type hv_training --title "HV training in air, 800 V, no sparks" --source "bulk sheet"

# 1. bench runs taken (alignment ~1 h, mesh scan, drift scan, long run >= 8 h); register the long run
p2db register-run det6_long1 --det det6 --run p2_det6_long_run_12-08-26 --sub-run long_run_det6_430_730 --det-name P2_6
#    (--mask cern for CERN-bulked chambers; --plane-z if known; --set match_r=40 at the far slot)

# 2. first look (< 1 min): defects, cabling, alignment, nothing hand-configured
cosmic_bench_analysis/run_standard_qa.sh det6_long1 --census-only
#    review <Analysis>/det6/.../std_census/census.png and compare_config.txt; the bench page says which
#    defects are the bench's (do NOT book those on the chamber)

# 3. accept the proposed defect list (dead channels, shorted groups, order overrides), then the full QA
p2db accept-defects det6_long1
cosmic_bench_analysis/run_standard_qa.sh det6_long1            # ~1-3 h for a long run

# 4. into the database and onto the dashboard
p2db ingest-qa det6_long1
p2db ingest-bench
p2db build-site
cd ../../cern-site && make hub && git add -A notes && git commit -m "detector db: det6 standard QA" && scripts/deploy.sh
```

Scans: register with `--scan mesh|drift` and run `cosmic_bench_analysis/run_p2_pipeline.sh <key> --scan mesh|drift`
(the standard QA record is for long / initial runs). The bench reads 2 FEUs = 8 of the 10 connectors: a full chamber
check needs a second cabling (connectors 1 and 10), registered as its own run key.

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

## Open questions in the seed (29 Nov 2026) -- please answer, then `p2db set` / `add-event`

1. det1 bulk date: 10 Jun (bulk-lab slides) or 11 Jun (run_config "Bulked at 11-6-26")?
2. det1 mesh-HV contact repair: which day between 10 and 19 Jul, by whom?
3. det3 bulk date: 2 Jul (slides, Fe55 config) or 25 Jun (run_config, probably copied from det2)?
4. det4 bulk date: 8 or 9 Jul (the slides say 8 Jul was the failed 5th board)?
5. Fe55 run of 18 Jul: which chambers were on FEU 3 / FEU 4 (run_config: det2 / det3; chamber_history.py disputes it)?
6. det3's death on 16 Jul: gas / water front (autopsy) or drift-electrode contact (feedback deck)? Was the contact found open?
7. SPS 26 Jul Kapton at P2_IN: on det4 or det2?
8. Locations between campaigns: det1-3 from ~2 Aug to 22 Oct; det4 after 26 Jul; det5 from 10 Sep to 23 Nov.
   Which chamber was used for the 29 Sep - 7 Oct cable-length study?
9. det5: bulk date, bulk sheet, mask Gerber version, frame height (the measured drift gap is 6.0-6.75 mm).
10. Microscope check of the 3 mm pillar pitch on any Saclay board (all bulk sheets say 4 mm).
11. 30 Oct gain loss on the stand: gas or HV?
12. Soldering / window-gluing / HV-in-air records for det1, det3, det4, det5.
13. The 2025 prototypes (SPS TbSPS25 "P2 Large", "P2 Small 1 & 3", DREAM "P2_SPS25"): add as chambers?
