#!/usr/bin/env python3
"""p2db.py -- the P2 detector database: chambers, their history, and their standard bench QA.

Plain JSON files in git, written through this CLI (see README.md for the procedure, schema.md for the fields):

  detectors/<det>.json      facts (aliases, bulk, geometry, status, known issues) + events (the timeline)
  shared_events.json        campaign events that concern several chambers (beam tests, stand changes)
  bench/dream_bench.json    the DREAM bench itself (its channel defects belong to no chamber)
  runs/<key>.json           bench runs registered as data (keys not in p2_qa_config.RUNS)
  qa/<det>/<key>.json       ingested std_qa/qa_summary.json (+ thumbnails, git-ignored)

Commands:
  list                                   chambers, status, last event, last QA
  show <det>                             facts + timeline
  add-event <det|shared|bench> --date YYYY-MM-DD --type T --title "..." [--details ..] [--run KEY]..
                                         [--link LABEL=URL].. [--source ..] [--approx] [--location ..]
  set <det> <field.path> <value>         e.g. set det2 status.location "DREAM bench P1"
  remove-event <det> --match "title part" --reason ".."   (git keeps the history)
  add-detector --bulk-date D [--bulk-site S] [--people P] [--mask M]   -> P2_PROD_<YYYYMMDD> (prototypes: <det> --name)
  register-run <key> --det det6 --run <run dir name> --sub-run <sub_run> --det-name P2_6 [--mask saclay_v1|cern|v3b_final]
                                         [--plane-z Z] [--profile std-v1|historical] [--set k=v]..
  accept-defects <key>                   copy std_census/defects_proposed.json into runs/<key>.json
                                         (for a Python RUNS key: print the snippet for p2_qa_config.py)
  ingest-qa <key>                        copy qa_summary.json + thumbnails, add/refresh the 'qa' event
  ingest-bench                           copy the std_bench_channels result into bench/
  question add <det> --question ".." [--about bulk.date] [--says "claim=source"].. [--event "title part"]
  question list [--all]                  open (and tentative) questions
  question resolve Q3 --answer ".." [--set bulk.date=2026-06-11] [--event-date "Bulked=2026-06-11"] [--tentative]
  derive-limits [--ref KEY]..            acceptance from the chambers measured so far (acceptance.json)
  add-vmm <id> --det .. --position P2_MID --config .. --from D [--found --silent --far --late --n] --source ..
  ingest-vmm --funnel OUT.json --map P2_IN=det3,P2_MID=det5,P2_OUT=det1 --period ID --from D [--group REF]
  check                                  validate every file
  build-site [--out DIR]                 static dashboard (default: ../../cern-site/notes/unlisted/detectors)
"""
import argparse
import datetime as dt
import glob
import json
import os
import re
import shutil
import sys

DB = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(DB)
BENCH_CODE = os.path.join(REPO, 'cosmic_bench_analysis')
DEFAULT_SITE = os.path.join(os.path.dirname(REPO), 'cern-site', 'notes', 'unlisted', 'detectors')

EVENT_TYPES = ['produced', 'bulked', 'delivered', 'inspection', 'hv_training', 'cosmic_dream', 'qa', 'cosmic_vmm',
               'beam_test', 'xray_fe55', 'repair', 'defect_found', 'status_change', 'analysis', 'note_published',
               'other']
DATE_RE = re.compile(r'^\d{4}-\d{2}(-\d{2})?$')


# --------------------------------------------------------------------------- io
def _load(path, default=None):
    try:
        with open(path) as f:
            return json.load(f)
    except FileNotFoundError:
        return default


def _save(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(obj, f, indent=1, ensure_ascii=False)
        f.write('\n')
    os.replace(tmp, path)


def det_path(det):
    return os.path.join(DB, 'detectors', f'{det}.json')


def detectors():
    out = {}
    for p in sorted(glob.glob(os.path.join(DB, 'detectors', '*.json')), key=_natkey):
        d = _load(p)
        out[d['id']] = d
    return out


def _natkey(s):
    return [int(t) if t.isdigit() else t for t in re.split(r'(\d+)', s)]


def shared():
    return _load(os.path.join(DB, 'shared_events.json'), dict(events=[]))


def bench():
    return _load(os.path.join(DB, 'bench', 'dream_bench.json'), dict(id='dream_bench', events=[]))


def qa_records():
    out = {}
    for p in glob.glob(os.path.join(DB, 'qa', '*', '*.json')):
        r = _load(p)
        out[r['run_key']] = r
    return out


def target(name):
    """(path, object) of a detector, 'shared' or 'bench'."""
    if name == 'shared':
        p = os.path.join(DB, 'shared_events.json')
        return p, shared()
    if name == 'bench':
        p = os.path.join(DB, 'bench', 'dream_bench.json')
        return p, bench()
    p = det_path(name)
    d = _load(p)
    if d is None:
        sys.exit(f'unknown detector {name!r} (known: {", ".join(detectors())}; add it with add-detector)')
    return p, d


def _qa():
    sys.path.insert(0, BENCH_CODE)
    import p2_qa_config as qa  # noqa
    return qa


def _now():
    return dt.datetime.now().strftime('%Y-%m-%d %H:%M')


def _sort_events(evs):
    return sorted(evs, key=lambda e: (e['date'], e.get('type', '')))


# --------------------------------------------------------------------------- commands
def cmd_list(a):
    qa = qa_records()
    for k, d in detectors().items():
        ev = _sort_events(d.get('events', []))
        last = ev[-1] if ev else {}
        q = sorted([r for r in qa.values() if r['det'] == k], key=lambda r: r['operating_point'].get('start_time') or '')
        qs = (f"QA {q[-1]['run_key']}: {q[-1]['efficiency']['eff_within']:.1%} [{q[-1]['verdict']}]"
              if q and q[-1].get('efficiency') else 'no std QA')
        print(f"{k:6s} {d.get('name', ''):6s} | {d.get('status', {}).get('location', '?')[:45]:45s} | "
              f"last {last.get('date', '-')} {last.get('title', '')[:40]:40s} | {qs}")


def cmd_show(a):
    _, d = target(a.det)
    for k in ('id', 'name', 'aliases', 'bulk', 'geometry', 'status', 'known_issues'):
        if k in d:
            print(f'{k:12s}: {json.dumps(d[k], ensure_ascii=False)}')
    print('events:')
    for e in _sort_events(d.get('events', [])):
        print(f"  {e['date']}{'~' if e.get('date_approx') else ' '} {e['type']:14s} {e['title']}")


def cmd_add_event(a):
    p, d = target(a.det)
    if not DATE_RE.match(a.date):
        sys.exit('date must be YYYY-MM-DD (or YYYY-MM)')
    if a.type not in EVENT_TYPES:
        sys.exit(f'type must be one of {EVENT_TYPES}')
    e = dict(date=a.date, type=a.type, title=a.title)
    if a.approx:
        e['date_approx'] = True
    for k in ('details', 'location', 'conflict'):
        if getattr(a, k):
            e[k] = getattr(a, k)
    if a.run:
        e['runs'] = a.run
    if a.link:
        e['links'] = [dict(label=l.split('=', 1)[0], href=l.split('=', 1)[1]) for l in a.link]
    e['source'] = a.source or 'p2db add-event'
    e['added'] = f'{_now()} {os.environ.get("USER", "")}'.strip()
    d.setdefault('events', []).append(e)
    d['events'] = _sort_events(d['events'])
    _save(p, d)
    print(f'added to {a.det}: {a.date} {a.type} {a.title}')


def cmd_set(a):
    p, d = target(a.det)
    keys = a.field.split('.')
    o = d
    for k in keys[:-1]:
        o = o.setdefault(k, {})
    try:
        v = json.loads(a.value)
    except ValueError:
        v = a.value
    o[keys[-1]] = v
    if keys[0] == 'status':
        d['status']['as_of'] = dt.date.today().isoformat()
    _save(p, d)
    print(f'{a.det}.{a.field} = {v!r}')


def production_name(bulk_date):
    """P2_PROD_<YYYYMMDD of bulking>; a second chamber bulked the same day gets _b, then _c ..."""
    if not re.match(r'^\d{4}-\d{2}-\d{2}$', bulk_date or ''):
        sys.exit('a production chamber needs --bulk-date YYYY-MM-DD (its name is P2_PROD_<date of bulking>)')
    base = 'P2_PROD_' + bulk_date.replace('-', '')
    name, i = base, 0
    while os.path.exists(det_path(name)):
        i += 1
        name = f'{base}_{"bcdefghij"[i - 1]}'
    return name


def cmd_add_detector(a):
    if not a.det:
        a.det = production_name(a.bulk_date)
    a.name = a.name or a.det
    p = det_path(a.det)
    if os.path.exists(p):
        sys.exit(f'{a.det} exists')
    d = dict(id=a.det, name=a.name, aliases={}, bulk=dict(site=a.bulk_site, date=a.bulk_date, people=a.people,
                                                          mask=a.mask),
             geometry=dict(pillar_lattice='not measured', drift_gap='not measured'),
             status=dict(as_of=dt.date.today().isoformat(), location=a.location or 'bulk lab', state='new'),
             known_issues=[], events=[])
    if a.bulk_date:
        d['events'].append(dict(date=a.bulk_date, type='bulked', title=f'Bulked at {a.bulk_site or "?"}',
                                source='p2db add-detector', added=_now()))
    _save(p, d)
    print('created', p)


def cmd_register_run(a):
    qa = _qa()
    if a.key in qa.RUNS:
        sys.exit(f'{a.key} is already a Python key in p2_qa_config.RUNS')
    d = dict(key=a.key, det_tag=a.det, det_name=a.det_name, run=a.run, sub_run=a.sub_run,
             profile=a.profile, mask=a.mask, registered=_now(), config={}, defects={})
    if a.plane_z is not None:
        d['config']['plane_z'] = a.plane_z
    for kv in a.set or []:
        k, v = kv.split('=', 1)
        try:
            d['config'][k] = json.loads(v)
        except ValueError:
            d['config'][k] = v
    if a.scan:
        d['scan'] = a.scan
    p = os.path.join(DB, 'runs', f'{a.key}.json')
    _save(p, d)
    cfg = qa.get_config(a.key)
    print(f'registered {a.key}: {cfg}')
    for what, path in (('run_config', cfg.run_config_path), ('combined hits', cfg.combined_hits_dir),
                       ('M3 tracks', cfg.m3_tracking_dir), ('HV monitor', cfg.hv_monitor_csv)):
        print(f'  {what:14s} {"ok " if os.path.exists(path) else "MISSING"} {path}')
    print(f'next: cosmic_bench_analysis/run_standard_qa.sh {a.key} --census-only')


def cmd_accept_defects(a):
    qa = _qa()
    cfg = qa.get_config(a.key)
    prop = _load(os.path.join(cfg.OUT_BASE, 'std_census', 'defects_proposed.json'))
    if prop is None:
        sys.exit('no std_census/defects_proposed.json: run std_census.py first')
    defects = {k: prop[k] for k in ('dead_connectors', 'dead_channels', 'shorted_channels', 'strategy_overrides',
                                    'noisy_pads')}
    defects['accepted'] = _now()
    defects['from'] = f'std_census {prop["made"]}'
    defects['weak_pads_kept'] = prop.get('weak_pads_kept', [])
    if prop.get('cabling_moved'):
        print('WARNING: halves read on another connector (cabling_moved) -- fix run_config.json, not the defect list:')
        for m in prop['cabling_moved']:
            print('   ', m)
    if getattr(cfg, 'DB_RUN_FILE', None):
        d = _load(cfg.DB_RUN_FILE)
        old = d.get('defects', {})
        d['defects'] = defects
        if 'plane_z' not in d.get('config', {}) and prop.get('alignment', {}).get('plane_z'):
            d.setdefault('config', {})['plane_z'] = prop['alignment']['plane_z']
            print(f'plane z set to the census fit: {prop["alignment"]["plane_z"]}')
        _save(cfg.DB_RUN_FILE, d)
        print(f'accepted into {cfg.DB_RUN_FILE}: {len(defects["dead_channels"])} dead channels, '
              f'{len(defects["shorted_channels"])} shorted groups, overrides {defects["strategy_overrides"]}, '
              f'dead connectors {defects["dead_connectors"]} (was {len(old.get("dead_channels", []))} dead channels)')
        print(f'next: cosmic_bench_analysis/run_standard_qa.sh {a.key}')
    else:
        print(f'{a.key} is a Python key: the hand config stays authoritative. To adopt the census, put in p2_qa_config.py:')
        so = ', '.join(f"({k.split(',')[0]}, '{k.split(',')[1]}'): '{v}'" for k, v in defects['strategy_overrides'].items())
        print(f"    dead_connectors={tuple(sorted(set(defects['dead_connectors']) | set(cfg.DEAD_CONNECTORS)))},")
        print(f"    dead_channels={tuple(tuple(x) for x in defects['dead_channels'])},")
        print(f"    shorted_channels={tuple(tuple(tuple(x) for x in g) for g in defects['shorted_channels'])},")
        print(f"    strategy_overrides={{{so}}},")
        print(f"    noisy_pads={tuple(defects['noisy_pads'])},")
        print(f'(see {os.path.join(cfg.OUT_BASE, "std_census", "compare_config.txt")})')


def _thumb(src, dst, width=1100):
    try:
        from PIL import Image
        im = Image.open(src)
        im = im.convert('RGB')
        if im.width > width:
            im = im.resize((width, int(im.height * width / im.width)), Image.LANCZOS)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        im.save(dst, 'JPEG', quality=82, optimize=True)
        return True
    except Exception as e:                              # noqa: BLE001
        print(f'  thumbnail failed for {src}: {e}')
        return False


def cmd_ingest_qa(a):
    qa = _qa()
    for key in a.keys:
        cfg = qa.get_config(key)
        src = os.path.join(cfg.OUT_BASE, 'std_qa', 'qa_summary.json')
        r = _load(src)
        if r is None:
            print(f'{key}: no {src} (run run_standard_qa.sh {key})')
            continue
        det = r['det']
        if not os.path.exists(det_path(det)):
            sys.exit(f'{det} is not in the database: p2db.py add-detector {det} --name {r["det_name"]}')
        at = _load(os.path.join(cfg.OUT_BASE, 'std_census', 'attribution.json'))
        if at:
            r['attribution_channels'] = at['channels']
        r['ingested'] = _now()
        thumbs = {}
        for name, path in (r.get('figures') or {}).items():
            for i, pth in enumerate(path if isinstance(path, list) else [path]):
                nm = name if not isinstance(path, list) else f'{name}_{i}'
                dst = os.path.join(DB, 'qa', det, key, f'{nm}.jpg')
                if os.path.isfile(pth) and _thumb(pth, dst):
                    thumbs[nm] = os.path.relpath(dst, os.path.join(DB, 'qa', det))
        r['thumbs'] = thumbs
        r['acceptance'] = evaluate(r)
        _save(os.path.join(DB, 'qa', det, f'{key}.json'), r)
        # timeline event, idempotent on its id
        p, d = target(det)
        date = (r['operating_point'].get('start_time') or '')[:10] or _date_from_run(r['run'])
        e = r.get('efficiency') or {}
        op = r['operating_point']
        title = (f"Standard QA {key}: " + (f"{e['eff_within']:.1%} live area" if e.get('eff_within') is not None
                                           else 'no efficiency') +
                 (f" at {op.get('mesh_V')}/{op.get('drift_V')} V" if op.get('mesh_V') else '') + f" [{r['verdict']}]")
        ev = dict(id=f'qa:{key}', date=date, type='qa', title=title, runs=[key],
                  numbers={k: v for k, v in dict(eff=e.get('eff_within'), eff_any=e.get('eff_any_pad'),
                                                eff_corr=(r.get('accidentals') or {}).get('eff_corrected'),
                                                mesh_V=op.get('mesh_V'), drift_V=op.get('drift_V')).items()
                           if v is not None},
                  details='; '.join(r['flags']) if r['flags'] else 'no flags',
                  links=[dict(label='QA page', href=f'qa/{key}.html')],
                  source=f'std_qa/qa_summary.json of {key} ({r["made"]})', added=_now())
        d['events'] = _sort_events([x for x in d.get('events', []) if x.get('id') != ev['id']] + [ev])
        _save(p, d)
        print(f'ingested {key} -> qa/{det}/{key}.json ({len(thumbs)} thumbnails); event "{title}"')


def _date_from_run(run):
    m = re.search(r'(\d{1,2})-(\d{1,2})-(\d{2})(?!\d)', run)
    return f'20{m.group(3)}-{int(m.group(1)):02d}-{int(m.group(2)):02d}' if m else dt.date.today().isoformat()


def cmd_ingest_bench(a):
    qa = _qa()
    src = os.path.join(qa.ANALYSIS_ROOT, '_bench_dream')
    if not os.path.isdir(src):
        sys.exit(f'no {src}: run std_bench_channels.py')
    import csv
    out = dict(made=_now(), source=src, summary=_load(os.path.join(src, 'summary.json')))
    for name in ('bench_channels', 'shorted_groups', 'halves', 'dead_halves'):
        p = os.path.join(src, f'{name}.csv')
        out[name] = list(csv.DictReader(open(p))) if os.path.isfile(p) else []
    _save(os.path.join(DB, 'bench', 'dream_bench_channels.json'), out)
    if os.path.isfile(os.path.join(src, 'bench_channels.png')):
        _thumb(os.path.join(src, 'bench_channels.png'), os.path.join(DB, 'bench', 'bench_channels.jpg'), width=1600)
    print(f'bench: {sum(r["verdict"] == "bench" for r in out["bench_channels"])} bench channels, '
          f'{len(out["halves"])} half verdicts, {len(out["shorted_groups"])} shorted-group rows')


# --------------------------------------------------------------------------- open questions
# Conflicting sources and missing facts are recorded as questions (questions.json) instead of being guessed. A question
# can point at a field (`about`, e.g. bulk.date) and at an event (title substring); resolving it can set fields and move
# event dates in the same command, and leaves the answer (who, when) on the question and on the event.
Q_PATH = os.path.join(DB, 'questions.json')


def questions():
    return _load(Q_PATH, dict(questions=[]))['questions']


def _save_q(qs):
    _save(Q_PATH, dict(questions=qs))


def _set_field(d, field, value):
    o = d
    keys = field.split('.')
    for k in keys[:-1]:
        o = o.setdefault(k, {})
    try:
        v = json.loads(value)
    except ValueError:
        v = value
    o[keys[-1]] = v
    return v


def _match_events(d, match):
    return [e for e in d.get('events', []) if match.lower() in e['title'].lower()]


def cmd_q_add(a):
    qs = questions()
    qid = f'Q{1 + max([int(q["id"][1:]) for q in qs] or [0])}'
    q = dict(id=qid, det=a.det, about=a.about or '', question=a.question,
             says=[dict(claim=s.split('=', 1)[0].strip(), source=(s.split('=', 1)[1].strip() if '=' in s else ''))
                   for s in a.says or []],
             status='open', opened=_now(), opened_by=a.by or os.environ.get('USER', ''))
    if a.event:
        p, d = target(a.det)
        ev = _match_events(d, a.event)
        if len(ev) != 1:
            sys.exit(f'--event {a.event!r} matches {len(ev)} events of {a.det}; make it unique')
        ev[0]['question'] = qid
        q['event'] = ev[0]['title']
        _save(p, d)
    qs.append(q)
    _save_q(qs)
    print(f'{qid} [{a.det}] {a.question}')


def cmd_q_list(a):
    for q in questions():
        if a.all or q['status'] != 'resolved':
            print(f"{q['id']:4s} {q['status']:9s} [{q['det']}] {q['question']}")
            for s in q.get('says', []):
                print(f"            - {s['claim']}  ({s['source']})")
            if q.get('answer'):
                print(f"            answer: {q['answer']}  ({q.get('resolved_by', '')}, {q.get('resolved', '')})")


def cmd_q_resolve(a):
    qs = questions()
    q = next((x for x in qs if x['id'] == a.id), None)
    if q is None:
        sys.exit(f'no question {a.id}')
    applied = []
    if a.set or a.event_date:
        p, d = target(q['det'])
        for sv in a.set or []:
            f, v = sv.split('=', 1)
            applied.append(f'{f} = {_set_field(d, f, v)!r}')
        for ed in a.event_date or []:
            m, date = ed.rsplit('=', 1)
            ev = _match_events(d, m)
            if len(ev) != 1:
                sys.exit(f'--event-date {m!r} matches {len(ev)} events of {q["det"]}')
            applied.append(f'event "{ev[0]["title"]}" date {ev[0]["date"]} -> {date}')
            ev[0]['date'] = date
            ev[0].pop('date_approx', None)
        for e in d.get('events', []):
            if e.get('question') == a.id:
                e['resolution'] = f'{a.answer} ({a.by or os.environ.get("USER", "")}, {dt.date.today()})'
                if not a.tentative:
                    e.pop('conflict', None)
        d['events'] = _sort_events(d.get('events', []))
        _save(p, d)
    else:
        p, d = target(q['det'])
        hit = False
        for e in d.get('events', []):
            if e.get('question') == a.id:
                e['resolution'] = f'{a.answer} ({a.by or os.environ.get("USER", "")}, {dt.date.today()})'
                if not a.tentative:
                    e.pop('conflict', None)
                hit = True
        if hit:
            _save(p, d)
    q.update(status='tentative' if a.tentative else 'resolved', answer=a.answer, resolved=_now(),
             resolved_by=a.by or os.environ.get('USER', ''), applied=applied)
    _save_q(qs)
    print(f'{a.id} {q["status"]}: {a.answer}' + ''.join(f'\n   {x}' for x in applied))


# --------------------------------------------------------------------------- acceptance from the chambers we have
# No production criteria exist yet (29 Nov 2026), so a new chamber is compared with the chambers measured so far:
# per quantity the reference median and the worst reference value. ok = at least as good as the median, watch =
# between the median and the worst, attention = worse than every reference chamber.
ACC_PATH = os.path.join(DB, 'acceptance.json')
DEFAULT_REFS = ['det1_long5', 'det2_long_repos', 'det4_long2', 'det5_long1']


def _metric_values(r):
    e, den = r.get('efficiency') or {}, r.get('denominator') or {}
    att = (r.get('attribution') or {}).get('counts', {})
    nw = (r.get('census') or {}).get('n_wired_pads')
    ch = att.get('chamber', 0) + att.get('open', 0) + att.get('bench+chamber', 0)
    return dict(
        eff_live=e.get('eff_within'), eff_any_pad=e.get('eff_any_pad'),
        readout_defect_fraction=(sum((r.get('census') or {}).get('counts', {}).get(c, 0) for c in
                                     ('silent', 'dead_low_rate', 'dead_noisy', 'shorted', 'weak')) / nw) if nw else None,
        chamber_defect_fraction=(ch / nw) if nw and r.get('attribution') else None,
        sparks_per_h=(r.get('sparks') or {}).get('per_h'),
        pedestal_rms_median=(r.get('pedestal') or {}).get('rms_median'),
        validation_flags=(r.get('validation') or {}).get('n_flags'))


METRICS = dict(eff_live=('higher', 'live-area efficiency'), eff_any_pad=('higher', 'any pad fired'),
               readout_defect_fraction=('lower', 'defective read-out pads (census, bench included)'),
               chamber_defect_fraction=('lower', 'defective pads not on the bench'),
               sparks_per_h=('lower', 'sparks per hour'), pedestal_rms_median=('lower', 'pedestal RMS median [ADC]'),
               validation_flags=('lower', 'validation FLAGs'))
# a difference smaller than this is not a difference (the reference spread can be tiny, e.g. pedestals 5.62-5.67 ADC)
TOLERANCE = dict(eff_live=0.005, eff_any_pad=0.005, readout_defect_fraction=0.005, chamber_defect_fraction=0.005,
                 sparks_per_h=1.0, pedestal_rms_median=0.5, validation_flags=0)


def acceptance():
    return _load(ACC_PATH)


def evaluate(r, acc=None):
    acc = acc or acceptance()
    if not acc:
        return None
    out = {}
    vals = _metric_values(r)
    for m, spec in acc['metrics'].items():
        v = vals.get(m)
        if v is None or spec.get('median') is None:
            continue
        hi = spec['better'] == 'higher'
        tol = spec.get('tolerance', 0)
        better_eq = (lambda x, y: x >= y - tol) if hi else (lambda x, y: x <= y + tol)
        lvl = 'ok' if better_eq(v, spec['median']) else ('watch' if better_eq(v, spec['worst']) else 'attention')
        out[m] = dict(value=v, median=spec['median'], worst=spec['worst'], level=lvl)
    return out


def cmd_derive_limits(a):
    refs = a.ref or DEFAULT_REFS
    qa = qa_records()
    missing = [k for k in refs if k not in qa]
    if missing:
        sys.exit(f'not ingested: {missing}')
    M = {}
    for m, (better, label) in METRICS.items():
        vals = {k: _metric_values(qa[k])[m] for k in refs}
        v = [x for x in vals.values() if x is not None]
        if not v:
            continue
        v.sort()
        med = v[len(v) // 2] if len(v) % 2 else 0.5 * (v[len(v) // 2 - 1] + v[len(v) // 2])
        M[m] = dict(better=better, label=label, values=vals, median=med, worst=(min(v) if better == 'higher' else max(v)),
                    tolerance=TOLERANCE.get(m, 0))
    acc = dict(made=_now(), refs=refs, metrics=M,
               rule='ok: at least as good as the reference median; watch: between the median and the worst reference; '
                    'attention: worse than every reference chamber (each comparison with a small tolerance, TOLERANCE). References = the latest long run of each chamber '
                    'measured so far, all on the std-v1 settings profile since 7 Dec 2026.')
    _save(ACC_PATH, acc)
    for m, s in M.items():
        print(f'{m:26s} median {s["median"]:.4g}  worst {s["worst"]:.4g}  ({s["better"]} is better)')
    # refresh the stored evaluations
    for k, r in qa.items():
        r['acceptance'] = evaluate(r, acc)
        _save(os.path.join(DB, 'qa', r['det'], f'{k}.json'), r)


# --------------------------------------------------------------------------- VMM cosmic stand
# One record per chamber and stand period (position, read-out, HV, threshold configuration): the shares of the
# scintillator-tagged muons predicted on the chamber that are found / silent / far / near-but-late (muon_funnel.py
# classes, as in the CERN note "Where do the missed muons go?"). From a muon_funnel_summary.py JSON (ingest-vmm) or by
# hand with a source (add-vmm).
VMM_DIR = os.path.join(DB, 'vmm')
PKEYS = ['found', 'probe_silent', 'probe_far', 'probe_near_late']


def vmm_records():
    out = []
    for p in sorted(glob.glob(os.path.join(VMM_DIR, '*', '*.json'))):
        out.append(_load(p))
    return out


def _save_vmm(rec):
    _save(os.path.join(VMM_DIR, rec['det'], f'{rec["id"]}.json'), rec)
    p, d = target(rec['det'])
    s = rec['shares']
    parts = [f"{s[k]:.1%} {k}" for k in ('found', 'silent') if s.get(k) is not None]
    title = (f"VMM stand {rec['position']}, {rec['config']}: {', '.join(parts)}"
             + (f" ({rec['n_muons']:,} muons)" if rec.get('n_muons') else ''))
    ev = dict(id=f'vmm:{rec["id"]}', date=rec['period']['from'], type='cosmic_vmm', title=title,
              numbers={k: v for k, v in dict(found=s['found'], silent=s['silent'], mesh_V=(rec.get('hv') or {}).get('mesh_V'),
                                             drift_V=(rec.get('hv') or {}).get('drift_V')).items() if v is not None},
              details=f"runs {rec.get('runs', '?')}; read-out {rec.get('readout', '?')}" +
                      (f"; {rec['notes']}" if rec.get('notes') else ''),
              location='Saclay VMM stand', links=[dict(label='stand page', href='vmm.html')],
              source=rec['source'], added=_now())
    d['events'] = _sort_events([x for x in d.get('events', []) if x.get('id') != ev['id']] + [ev])
    _save(p, d)


def _hv(s):
    if not s:
        return None
    m, dr = s.split('/')
    return dict(mesh_V=int(m), drift_V=int(dr))


def cmd_add_vmm(a):
    rec = dict(schema='p2-vmm-stand/1', id=a.id, det=a.det, position=a.position, config=a.config,
               period={'from': a.date_from, 'to': a.date_to}, runs=a.runs, readout=a.readout, hv=_hv(a.hv),
               n_muons=a.n, shares=dict(found=a.found, silent=a.silent, far=a.far, late=a.late),
               blind_channels=a.blind or [], notes=a.notes, source=a.source, added=_now())
    _save_vmm(rec)
    print(f'vmm {a.id} -> {a.det}')


def cmd_ingest_vmm(a):
    F = _load(a.funnel)
    g = F['groups'][a.group]
    m = dict(x.split('=') for x in a.map.split(','))
    ro = dict(x.split('=') for x in a.readout.split(',')) if a.readout else {}
    runs = sorted(set(g['runs']))
    for probe, det in m.items():
        on = g['probes'][probe]['on']
        n = sum(on.get(k, 0) for k in PKEYS)
        if not n:
            continue
        sh = {k.replace('probe_', '').replace('near_late', 'late'): on.get(k, 0) / n for k in PKEYS}
        rec = dict(schema='p2-vmm-stand/1', id=f'{a.period}_{probe}', det=det, position=probe, config=a.group if
                   a.group != 'REF' else 'REF (g4.5 trimmed_Km18)', period={'from': a.date_from, 'to': a.date_to},
                   runs=f'{runs[0]}-{runs[-1]} ({len(runs)} runs)', readout=ro.get(probe), hv=_hv(a.hv), n_muons=n,
                   shares=dict(found=sh['found'], silent=sh['silent'], far=sh['far'], late=sh['late']),
                   probe_radius_mm=g['probes'][probe].get('probe_r'), margin_mm=g['probes'][probe].get('margin_mm'),
                   blind_channels=[], notes=a.notes, source=f'{a.funnel} group {a.group}', added=_now())
        _save_vmm(rec)
        print(f'{rec["id"]} -> {det}: n {n}, found {sh["found"]:.3f}, silent {sh["silent"]:.3f}')


def cmd_remove_event(a):
    p, d = target(a.det)
    ev = _match_events(d, a.match)
    if len(ev) != 1:
        sys.exit(f'{a.match!r} matches {len(ev)} events of {a.det}; make it unique')
    d['events'].remove(ev[0])
    _save(p, d)
    print(f'removed from {a.det}: {ev[0]["date"]} {ev[0]["title"]}  (reason: {a.reason})')


def cmd_check(a):
    n_err = 0

    def err(msg):
        nonlocal n_err
        n_err += 1
        print('ERROR', msg)
    dets = detectors()
    for k, d in dets.items():
        for f in ('id', 'name', 'bulk', 'status', 'events'):
            if f not in d:
                err(f'{k}: missing {f}')
        if d.get('id') != k:
            err(f'{k}: id {d.get("id")!r} != file name')
    srcs = [(k, e) for k, d in dets.items() for e in d.get('events', [])] + \
           [('shared', e) for e in shared()['events']] + [('bench', e) for e in bench().get('events', [])]
    ids = set()
    for k, e in srcs:
        if not DATE_RE.match(e.get('date', '')):
            err(f'{k}: bad date {e.get("date")!r} in {e.get("title")!r}')
        if e.get('type') not in EVENT_TYPES:
            err(f'{k}: bad type {e.get("type")!r} in {e.get("title")!r}')
        if not e.get('title'):
            err(f'{k}: event without title on {e.get("date")}')
        if not e.get('source'):
            err(f'{k}: event without source: {e.get("title")!r}')
        if e.get('id'):
            if (k, e['id']) in ids:
                err(f'{k}: duplicate event id {e["id"]}')
            ids.add((k, e['id']))
    for p in glob.glob(os.path.join(DB, 'runs', '*.json')):
        r = _load(p)
        for f in ('key', 'det_tag', 'det_name', 'run', 'sub_run'):
            if f not in r:
                err(f'{p}: missing {f}')
        if r.get('det_tag') not in dets:
            err(f'{p}: detector {r.get("det_tag")} not in the database')
    for key, r in qa_records().items():
        if r.get('det') not in dets:
            err(f'qa {key}: detector {r.get("det")} not in the database')
    print(f'{len(dets)} detectors, {len(srcs)} events, {len(qa_records())} QA records, '
          f'{len(glob.glob(os.path.join(DB, "runs", "*.json")))} registered runs: {n_err} error(s)')
    return n_err


def cmd_build_site(a):
    if cmd_check(a):
        sys.exit('fix the errors first')
    import p2db_site
    p2db_site.build(a.out, dict(detectors=detectors(), shared=shared(), bench=bench(), qa=qa_records(),
                                bench_channels=_load(os.path.join(DB, 'bench', 'dream_bench_channels.json')),
                                questions=questions(), acceptance=acceptance(), vmm=vmm_records(), db=DB))


def main():
    ap = argparse.ArgumentParser(description='P2 detector database', formatter_class=argparse.RawTextHelpFormatter,
                                 epilog=__doc__.split('Commands:')[1])
    sp = ap.add_subparsers(dest='cmd', required=True)
    sp.add_parser('list').set_defaults(f=cmd_list)
    s = sp.add_parser('show'); s.add_argument('det'); s.set_defaults(f=cmd_show)
    s = sp.add_parser('add-event')
    s.add_argument('det'); s.add_argument('--date', required=True); s.add_argument('--type', required=True)
    s.add_argument('--title', required=True); s.add_argument('--details'); s.add_argument('--location')
    s.add_argument('--conflict'); s.add_argument('--run', action='append'); s.add_argument('--link', action='append')
    s.add_argument('--source'); s.add_argument('--approx', action='store_true'); s.set_defaults(f=cmd_add_event)
    s = sp.add_parser('remove-event'); s.add_argument('det'); s.add_argument('--match', required=True)
    s.add_argument('--reason', required=True); s.set_defaults(f=cmd_remove_event)
    s = sp.add_parser('set'); s.add_argument('det'); s.add_argument('field'); s.add_argument('value')
    s.set_defaults(f=cmd_set)
    s = sp.add_parser('add-detector', help='production chamber: give only --bulk-date, the name is P2_PROD_<date>')
    s.add_argument('det', nargs='?'); s.add_argument('--name')
    s.add_argument('--bulk-date'); s.add_argument('--bulk-site'); s.add_argument('--people'); s.add_argument('--mask')
    s.add_argument('--location'); s.set_defaults(f=cmd_add_detector)
    s = sp.add_parser('register-run'); s.add_argument('key'); s.add_argument('--det', required=True)
    s.add_argument('--run', required=True); s.add_argument('--sub-run', required=True)
    s.add_argument('--det-name', required=True); s.add_argument('--mask', default='saclay_v1', choices=['saclay_v1', 'cern', 'v3b_final'])
    s.add_argument('--plane-z', type=float); s.add_argument('--profile', default='std-v1', choices=['std-v1', 'historical'])
    s.add_argument('--scan', choices=['mesh', 'drift']); s.add_argument('--set', action='append')
    s.set_defaults(f=cmd_register_run)
    s = sp.add_parser('accept-defects'); s.add_argument('key'); s.set_defaults(f=cmd_accept_defects)
    s = sp.add_parser('ingest-qa'); s.add_argument('keys', nargs='+'); s.set_defaults(f=cmd_ingest_qa)
    sp.add_parser('ingest-bench').set_defaults(f=cmd_ingest_bench)
    sp.add_parser('check').set_defaults(f=cmd_check)
    s = sp.add_parser('question', help='open questions: add / list / resolve')
    qp = s.add_subparsers(dest='qcmd', required=True)
    q = qp.add_parser('add'); q.add_argument('det'); q.add_argument('--question', required=True)
    q.add_argument('--about'); q.add_argument('--says', action='append', help='"claim=source", repeat per source')
    q.add_argument('--event', help='title substring of the event it concerns'); q.add_argument('--by')
    q.set_defaults(f=cmd_q_add)
    q = qp.add_parser('list'); q.add_argument('--all', action='store_true'); q.set_defaults(f=cmd_q_list)
    q = qp.add_parser('resolve'); q.add_argument('id'); q.add_argument('--answer', required=True)
    q.add_argument('--set', action='append', help='field=value on the detector, e.g. bulk.date=2026-06-11')
    q.add_argument('--event-date', action='append', help='"title substring=YYYY-MM-DD"')
    q.add_argument('--tentative', action='store_true', help='answered, but not certain'); q.add_argument('--by')
    q.set_defaults(f=cmd_q_resolve)
    s = sp.add_parser('derive-limits'); s.add_argument('--ref', action='append'); s.set_defaults(f=cmd_derive_limits)
    s = sp.add_parser('add-vmm'); s.add_argument('id'); s.add_argument('--det', required=True)
    s.add_argument('--position', required=True); s.add_argument('--config', required=True)
    s.add_argument('--from', dest='date_from', required=True); s.add_argument('--to', dest='date_to')
    s.add_argument('--runs'); s.add_argument('--readout'); s.add_argument('--hv'); s.add_argument('--n', type=int)
    for k in ('found', 'silent', 'far', 'late'):
        s.add_argument('--' + k, type=float)
    s.add_argument('--blind', action='append'); s.add_argument('--notes'); s.add_argument('--source', required=True)
    s.set_defaults(f=cmd_add_vmm)
    s = sp.add_parser('ingest-vmm'); s.add_argument('--funnel', required=True); s.add_argument('--group', default='REF')
    s.add_argument('--map', required=True, help='P2_IN=det3,P2_MID=det5,P2_OUT=det1')
    s.add_argument('--period', required=True); s.add_argument('--from', dest='date_from', required=True)
    s.add_argument('--to', dest='date_to'); s.add_argument('--readout'); s.add_argument('--hv'); s.add_argument('--notes')
    s.set_defaults(f=cmd_ingest_vmm)
    s = sp.add_parser('build-site'); s.add_argument('--out', default=DEFAULT_SITE); s.set_defaults(f=cmd_build_site)
    a = ap.parse_args()
    sys.path.insert(0, DB)
    r = a.f(a)
    sys.exit(1 if (a.cmd == 'check' and r) else 0)


if __name__ == '__main__':
    main()
