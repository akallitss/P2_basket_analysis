# cosmic_bench_analysis — P2 chambers on the Saclay DREAM cosmic bench

M3 telescope (4 planes) + P2 chamber read by two DREAM FEUs (8 of its 10 connectors per run). Analysis rules for
this directory: `../CLAUDE.md` (read first). Every script: `STAGES.md`. Plan for the standard procedure and the
detector database: `../PLAN_detector_qa_and_db.md`; the database: `../detector_db/README.md`.

## A new chamber, the standard way

```bash
PY=../.venv/bin/python
$PY ../detector_db/p2db.py register-run det6_long1 --det det6 --run <run dir> --sub-run <sub_run> --det-name P2_6
./run_standard_qa.sh det6_long1 --census-only     # < 1 min: defects, cabling, alignment
$PY ../detector_db/p2db.py accept-defects det6_long1
./run_standard_qa.sh det6_long1                   # full QA + qa_summary.json
$PY ../detector_db/p2db.py ingest-qa det6_long1 && $PY ../detector_db/p2db.py build-site
```

## Where things are

| what | where |
|---|---|
| raw data | LaCie `.../data/Cosmic_Bench/<run>/<sub_run>/` (`p2_qa_config.DATA_ROOT`) |
| products | `~/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/<det>/<run>/<sub_run>/<stage>/` |
| standard QA record | `.../<sub_run>/std_qa/qa_summary.json`, census in `.../std_census/` |
| bench channel health | `.../Analysis/_bench_dream/` (`README.md`, `bench_channels.csv`, `bench_channels.png`) |
| audits / handoffs | `AUDIT_*.md`, `HANDOFF_*.md` here (newest: `HANDOFF_det2_20261127_evening.md` + the audits) |
| dashboard | cern-site `notes/unlisted/detectors/` (CERN SSO) |
