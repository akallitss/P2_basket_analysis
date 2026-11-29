#!/bin/bash
# run_standard_qa.sh -- the standard DREAM-cosmic-bench QA of one P2 chamber run (STD-QA v1).
#
#   ./run_standard_qa.sh <run_key>                 census + full long-run pipeline + accidentals + summary
#   ./run_standard_qa.sh <run_key> --census-only   first look in < 1 min: defects, cabling, alignment
#   ./run_standard_qa.sh <run_key> --with-lattice  + stage 41 pillar-lattice search (CLAUDE.md rule 1)
#   ./run_standard_qa.sh <run_key> --skip-pipeline census + summary on existing products (re-ingest)
#
# Steps (see cosmic_bench_analysis/STAGES.md and PLAN_detector_qa_and_db.md):
#   1  std_census.py           automatic defects: dead / weak / noisy / hot pads, shorted groups, cabling
#   2  std_bench_channels.py   bench vs chamber attribution across every run with a census
#   3  run_p2_pipeline.sh      stages 02-10, 12, 19, 27, 28, 30-33 (unchanged)
#   4  p2_study_cache + 34     robust alignment, pointing, accidental-corrected efficiency
#   5  41 (optional)           model-free pillar lattice
#   6  std_qa_summary.py       qa_summary.json for the detector database
# then:  python3 ../detector_db/p2db.py ingest-qa <run_key>
#
# The run key must exist in p2_qa_config.RUNS or as detector_db/runs/<run_key>.json (p2db.py register-run).
# A census proposes a defect list (std_census/defects_proposed.json); the pipeline uses the ACCEPTED list
# (p2db.py accept-defects), so on a brand-new chamber run --census-only first, review, accept, then the rest.
set -e
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PY="${SCRIPT_DIR}/../.venv/bin/python"
[[ -x "${PY}" ]] || PY=python3

KEY=""; MODE=full; LATTICE=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --census-only)   MODE=census; shift ;;
        --skip-pipeline) MODE=skip; shift ;;
        --with-lattice)  LATTICE=1; shift ;;
        -*) echo "unknown option $1" >&2; exit 2 ;;
        *)  KEY="$1"; shift ;;
    esac
done
[[ -n "${KEY}" ]] || { echo "usage: $0 <run_key> [--census-only|--skip-pipeline] [--with-lattice]" >&2; exit 2; }
cd "${SCRIPT_DIR}"
LOG_DIR="$("${PY}" -c "import p2_qa_config as q; print(q.get_config('${KEY}').out_dir('std_qa'))")"
LOG="${LOG_DIR}/run_standard_qa.log"
echo "== STD-QA ${KEY}  ($(date '+%F %T'))  log: ${LOG}" | tee "${LOG}"

step () {   # step <name> <command...>
    local name="$1"; shift
    local t0=$(date +%s)
    echo ">> ${name}: $*" | tee -a "${LOG}"
    if "$@" >> "${LOG}" 2>&1; then
        echo "   ok ($(( $(date +%s) - t0 )) s)" | tee -a "${LOG}"
    else
        echo "   FAILED ($(( $(date +%s) - t0 )) s) -- see ${LOG}" | tee -a "${LOG}"
        return 1
    fi
}

step census "${PY}" std_census.py "${KEY}"
step attribution "${PY}" std_bench_channels.py
grep -E "^(dead|short|order|moved|hot|weak|classes|align)" "${LOG}" | tail -9 | sed 's/^/   /'

if [[ "${MODE}" == full ]]; then
    # the long-run pipeline re-execs itself under a memory cap; its own failures do not stop the summary
    step pipeline "${SCRIPT_DIR}/run_p2_pipeline.sh" "${KEY}" || true
    step cache "${PY}" p2_study_cache.py "${KEY}" --rebuild || true
    step accidentals "${PY}" 34_clustering_matching.py "${KEY}" || true
    if [[ ${LATTICE} == 1 ]]; then step lattice "${PY}" 41_pillar_lattice.py "${KEY}" || true; fi
fi
step summary "${PY}" std_qa_summary.py "${KEY}"
grep "^\[std_qa\]" "${LOG}" | tail -2 | sed 's/^/   /'
echo "== next: ${PY} ${SCRIPT_DIR}/../detector_db/p2db.py ingest-qa ${KEY}" | tee -a "${LOG}"
