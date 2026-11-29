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
  add-detector <det> --name P2_6 [--bulk-date D] [--bulk-site S] [--people P] [--mask M]
  register-run <key> --det det6 --run <run dir name> --sub-run <sub_run> --det-name P2_6 [--mask saclay_v1|cern]
                                         [--plane-z Z] [--profile std-v1|historical] [--set k=v]..
  accept-defects <key>                   copy std_census/defects_proposed.json into runs/<key>.json
                                         (for a Python RUNS key: print the snippet for p2_qa_config.py)
  ingest-qa <key>                        copy qa_summary.json + thumbnails, add/refresh the 'qa' event
  ingest-bench                           copy the std_bench_channels result into bench/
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


def cmd_add_detector(a):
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
                                db=DB))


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
    s = sp.add_parser('set'); s.add_argument('det'); s.add_argument('field'); s.add_argument('value')
    s.set_defaults(f=cmd_set)
    s = sp.add_parser('add-detector'); s.add_argument('det'); s.add_argument('--name', required=True)
    s.add_argument('--bulk-date'); s.add_argument('--bulk-site'); s.add_argument('--people'); s.add_argument('--mask')
    s.add_argument('--location'); s.set_defaults(f=cmd_add_detector)
    s = sp.add_parser('register-run'); s.add_argument('key'); s.add_argument('--det', required=True)
    s.add_argument('--run', required=True); s.add_argument('--sub-run', required=True)
    s.add_argument('--det-name', required=True); s.add_argument('--mask', default='saclay_v1', choices=['saclay_v1', 'cern'])
    s.add_argument('--plane-z', type=float); s.add_argument('--profile', default='std-v1', choices=['std-v1', 'historical'])
    s.add_argument('--scan', choices=['mesh', 'drift']); s.add_argument('--set', action='append')
    s.set_defaults(f=cmd_register_run)
    s = sp.add_parser('accept-defects'); s.add_argument('key'); s.set_defaults(f=cmd_accept_defects)
    s = sp.add_parser('ingest-qa'); s.add_argument('keys', nargs='+'); s.set_defaults(f=cmd_ingest_qa)
    sp.add_parser('ingest-bench').set_defaults(f=cmd_ingest_bench)
    sp.add_parser('check').set_defaults(f=cmd_check)
    s = sp.add_parser('build-site'); s.add_argument('--out', default=DEFAULT_SITE); s.set_defaults(f=cmd_build_site)
    a = ap.parse_args()
    sys.path.insert(0, DB)
    r = a.f(a)
    sys.exit(1 if (a.cmd == 'check' and r) else 0)


if __name__ == '__main__':
    main()
