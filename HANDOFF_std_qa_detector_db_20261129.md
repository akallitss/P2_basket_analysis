# HANDOFF — standard chamber QA + P2 detector database / dashboard (29 Nov 2026)

**Start here** for anything about the standard DREAM-bench QA of a chamber, the detector database, the dashboard, or
production chambers. Plan and decisions: `PLAN_detector_qa_and_db.md` (§7 status, §8 Alexandra's decisions).
Rules: repo `CLAUDE.md` §9. How-to: `detector_db/README.md`. Every bench script: `cosmic_bench_analysis/STAGES.md`.

## 0. Where things are

| what | where | state |
|---|---|---|
| code | P2_basket_analysis `main`, commits `b1eaae1`, `c01f463` | pushed to GitHub |
| standard QA stages | `cosmic_bench_analysis/std_census.py`, `std_bench_channels.py`, `std_qa_summary.py`, `run_standard_qa.sh` | done, validated |
| run registry as data | `p2_qa_config.get_config` falls back to `detector_db/runs/<key>.json`; `STD_PROFILE`; `all_keys()` | done (no JSON run registered yet) |
| database | `detector_db/` (JSON + `p2db.py` CLI + `p2db_site.py`) | det1-det5 seeded, 10 QA records, 7 VMM stand records, 17 questions |
| dashboard | cern-site `notes/unlisted/detectors/` → https://alexandra-kallitsopoulou.web.cern.ch/notes/unlisted/detectors/index.html | deployed, CERN SSO owner-only (checked: 302 to login), cern-site `84e5ba5` pushed |
| products | `<Analysis>/<det>/<run>/<sub_run>/std_census/`, `.../std_qa/qa_summary.json`; bench: `<Analysis>/_bench_dream/` | 16 runs with a census |
| Python | `P2_basket_analysis/.venv/bin/python` (no extra packages); headless screenshots: `google-chrome --headless=new` | |

Another session works in the same repo (stage 60 = VMM design study, `p2_charge_mc.py`, `p2_kinematics/`). That is why
the standard procedure uses the `std_` prefix instead of stage numbers. Commit only your own paths (`git add <files>`).

## 1. What the standard procedure does

`run_standard_qa.sh <key> [--census-only | --skip-pipeline] [--with-lattice]`: std_census → std_bench_channels →
`run_p2_pipeline.sh` (02-10, 12, 19, 27, 28, 30-33) → cache + stage 34 (accidentals, pointing) → [41] → std_qa_summary.
~10 min for det2's 12 h long run (`--census-only` < 1 min).

- **std_census** (no hand config): cabling of every wired half against every connector half x order; pads classified
  silent / dead_low_rate / dead_noisy / weak / hot / shorted by own-pad response to M3 tracks and rate relative to the
  neighbours (30 mm; the M3 acceptance makes edge pads fire less); shorted groups from co-fire >= 0.8 at amplitude
  ratio 1 +- 15 %; own trimmed alignment with a +-20 mm plane-z scan; graceful rate-only fallback when the chamber does
  not respond. Validation: det2_long_repos 45/45 dead channels, 8/8 shorts, c9 top flip, 3 weak pads = the hand config;
  det5 c8 top flip; det1 dead c2 + hot pads; det3 pad 510.
- **std_bench_channels**: a FEU channel bad on >= 2 chambers = bench; the same pad bad through >= 2 FEU channels =
  chamber; else open. Only runs with median half response >= 0.7 vote. Finding: the det2 "c5 pin row" (FEU 6 conn 7
  even), the "c9 top flip" (FEU 7 conn 8), 11/13 dead-noisy pads, the weak pads and the 209/211, 236/238 shorts are
  BENCH (bad since between 19 Jul and 8 Sep); det2 c2 bot 140-143, c3 top 332/334 and det1 754/756, 1021/1023 shorts
  are CHAMBER; det2's four c8 shorts are open (c8 not read in July).
- **std_qa_summary**: operating point from run_config, the settings behind every number, live-area efficiency, the
  accidental-corrected value, denominator (unwired vs excluded-wired: the bench reads 8 of 10 connectors), census,
  attribution, sparks, pedestals, figures, sources, git commit; flags = "attention" vs `detector_db/acceptance.json`.
- End-to-end test (a JSON copy of det2_long_repos, removed afterwards) reproduced stage 06 exactly (95.9 %).

## 2. Database and dashboard

`p2db.py` commands: list, show, add-event, remove-event, set, add-detector (production: `--bulk-date` → `P2_PROD_YYYYMMDD`,
`_b` for same-day), register-run, accept-defects, ingest-qa, ingest-bench, question add/list/resolve, derive-limits,
add-vmm, ingest-vmm, check, build-site. Publish: `p2db build-site` → cern-site `make hub` → commit → `scripts/deploy.sh`
→ `git push` (Kerberos ticket akallits@CERN.CH was valid on 29 Nov).

Dashboard pages: chambers (cards + all QA runs table), activity feed (filters), detector pages (facts, issues, QA, VMM
stand, open questions, timeline, analyses), QA pages (numbers, reference comparison, figures, defects + attribution,
settings, sources), DREAM bench, VMM stand, open questions (copy-ready resolve commands). Sub-pages carry
`visibility=subpage` (new in cern-site `build_hub.py`), so only the index is listed in the private hub.

Decisions (Alexandra, 29 Nov): std profile default for new chambers; owner-only; names `P2_PROD_<bulk date>`; record
conflicts as questions and resolve on the fly; flags from the current chambers (refs det1_long5, det2_long_repos,
det4_long2, det5_long1; ok / watch / attention with tolerances); VMM stand folded in now. History answers applied:
det1 bulked 11 Jun, det3 25 Jun, det4 stored in a box at the cosmic bench since July, Fe55 chambers tentative.

## 3. Open items, in suggested order

1. **Open questions**: 12 open, 3 tentative (`p2db question list`), notably Q17 (if det3 was bulked 25 Jun, which board
   are the bulk-lab slides' 1-2 Jul rows; det3's people / tension / curing may be wrong), Q4 det4 bulk 8 or 9 Jul,
   Q11 det5 bulk details, Q2 det1 HV-contact repair date, Q7 det3's death. Ask Alexandra when she is around.
2. **det2 repairs**: tell the bulk lab / bench that the FEU 6 conn 7 and FEU 7 conn 8 ribbons/adapters are bad (bench),
   so the planned det2 re-solder of connectors 2/3/8 is only partly a chamber job (chamber shorts: c2 bot, c3 top; c8 open).
   Fix or swap the bench ribbons before the first production chamber, then re-run a census on a known chamber.
3. **First production chamber**: follow `detector_db/README.md` end to end; check that `det_tag` = `P2_PROD_...` flows
   through every pipeline stage (only tested with det2 data under a det2 tag). The second cabling for connectors 1/10
   needs its own run key.
4. **Plan phase C**: generalise `build_final_pdf.py` (det1 text, 420/600 V hard-coded, output names collide);
   switch the Python run keys to the std profile and re-run det1-det5 long runs (hours; ask first), then
   `p2db ingest-qa` + `derive-limits` again. Stage 34 was only run on det2/det5/det1_long5 (others: no accidentals).
5. **VMM stand**: future periods via `p2db ingest-vmm --funnel <muon_funnel_summary OUT.json>` (on lxplus);
   det3's night 23-25 Nov silent share and det2's per-gain numbers are not in the DB yet.
6. Optional: bench reference run (pulser or a known chamber) to track bench channel health independently of chambers;
   std_census finds only triangular pillar lattices via stage 41 (CERN square mask not detectable).

## 4. Gotchas

- `std_bench_channels.py` rewrites every run's `std_census/attribution.json`; re-run `p2db ingest-qa <keys>` and
  `ingest-bench` afterwards so the DB matches.
- Thumbnails (`detector_db/qa/*/*/*.jpg`) are git-ignored and re-made by `ingest-qa`; the site copies them.
- `p2db question resolve --event-date "part=DATE"` and `--event` match a title substring and must match exactly one event.
- The seed scripts in `detector_db/seed/` are provenance; do not re-run them.
- Run-to-run efficiency comparisons mix profiles (only det2_long_repos is std-v1); the dashboard shows the profile.
