#!/usr/bin/env python3
"""p2db_site.py -- static dashboard of the P2 detector database (called by `p2db.py build-site`).

Self-contained HTML (no CDN, cern-site rule), colours from cern-site assets/site.css (light + dark). Pages:
  index.html          chambers (cards), latest standard QA per chamber (table), recent activity
  feed.html           every event of every chamber, filterable by chamber and type
  det/<id>.html       facts, known issues, standard QA runs, timeline, linked analyses
  qa/<key>.html       one standard QA record in full (numbers, settings, defects + attribution, figures, sources)
  bench.html          the DREAM bench: channels bad on several chambers, cabling, its own timeline
Only index.html is listed in the cern-site private hub; the others carry <meta name="visibility" content="subpage">.
"""
import datetime as dt
import html
import json
import os
import shutil

E = html.escape

TYPE_LABEL = {'produced': 'produced', 'bulked': 'bulked', 'delivered': 'delivered', 'inspection': 'inspection',
              'hv_training': 'HV training', 'cosmic_dream': 'DREAM bench', 'qa': 'standard QA', 'cosmic_vmm': 'VMM stand',
              'beam_test': 'beam test', 'xray_fe55': 'Fe55 / X-ray', 'repair': 'repair', 'defect_found': 'defect',
              'status_change': 'status', 'analysis': 'analysis', 'note_published': 'note', 'other': 'other'}
TYPE_CLASS = {'bulked': 't-prod', 'produced': 't-prod', 'delivered': 't-prod', 'inspection': 't-prod',
              'hv_training': 't-hv', 'repair': 't-hv', 'cosmic_dream': 't-bench', 'qa': 't-qa', 'cosmic_vmm': 't-bench',
              'beam_test': 't-beam', 'xray_fe55': 't-bench', 'defect_found': 't-bad', 'status_change': 't-status',
              'analysis': 't-ana', 'note_published': 't-ana', 'other': 't-status'}

CSS = r"""
:root{--bg:#fbfaf7;--bg-elev:#fff;--fg:#1d1f24;--fg-muted:#5f6570;--fg-faint:#9aa0aa;--accent:#0b5cad;
--accent-soft:#e6f0fb;--border:#e3e0d8;--code-bg:#f1efe9;--radius:10px;
--shadow:0 1px 2px rgba(0,0,0,.04),0 6px 20px -8px rgba(0,0,0,.10);
--ok:#1f7a3a;--ok-bg:#e3f3e7;--warn:#8a5a00;--warn-bg:#fbefd5;--bad:#a32020;--bad-bg:#f8e1e1;--grey-bg:#eceae4;
--c-prod:#6b4fa0;--c-hv:#a85d00;--c-bench:#0b5cad;--c-qa:#1f7a3a;--c-beam:#b0306a;--c-bad:#a32020;--c-status:#5f6570;--c-ana:#00788a;
--font:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Helvetica Neue",Arial,sans-serif;
--mono:ui-monospace,SFMono-Regular,Menlo,Consolas,"Liberation Mono",monospace}
@media (prefers-color-scheme:dark){:root{--bg:#14161a;--bg-elev:#1c1f25;--fg:#e8e8e4;--fg-muted:#a5a9b1;--fg-faint:#6c717a;
--accent:#6fb0ff;--accent-soft:#1b2a3f;--border:#2b2f37;--code-bg:#22262e;--shadow:0 1px 2px rgba(0,0,0,.4),0 6px 20px -8px rgba(0,0,0,.6);
--ok:#7fd69a;--ok-bg:#183323;--warn:#f2c46b;--warn-bg:#3a2f14;--bad:#ff9a9a;--bad-bg:#3d1c1c;--grey-bg:#2a2d33;
--c-prod:#b9a2ea;--c-hv:#f0a656;--c-bench:#6fb0ff;--c-qa:#7fd69a;--c-beam:#f08cb9;--c-bad:#ff9a9a;--c-status:#a5a9b1;--c-ana:#5fd0de}}
*,*::before,*::after{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.55 var(--font)}
a{color:var(--accent);text-decoration:none}a:hover{text-decoration:underline}
img{max-width:100%;height:auto}
code{font-family:var(--mono);font-size:.9em;background:var(--code-bg);padding:.05em .35em;border-radius:4px}
.wrap{max-width:1180px;margin:0 auto;padding:24px 16px 64px}
header.top{display:flex;flex-wrap:wrap;align-items:baseline;gap:6px 18px;border-bottom:1px solid var(--border);
padding-bottom:12px;margin-bottom:20px}
header.top h1{font-size:1.5rem;margin:0;letter-spacing:-.01em}
header.top nav{display:flex;gap:14px;font-size:.95rem}
header.top .crumb{color:var(--fg-muted);font-size:.9rem}
h2{font-size:1.15rem;margin:28px 0 10px}h3{font-size:1rem;margin:18px 0 8px}
.muted{color:var(--fg-muted)}.faint{color:var(--fg-faint)}.small{font-size:.86rem}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(260px,1fr));gap:14px}
.card{background:var(--bg-elev);border:1px solid var(--border);border-radius:var(--radius);box-shadow:var(--shadow);padding:14px 16px}
.card h3{margin:0 0 2px;font-size:1.05rem}.card .sub{color:var(--fg-muted);font-size:.85rem;margin-bottom:8px}
.kv{display:grid;grid-template-columns:auto 1fr;gap:2px 12px;font-size:.88rem}.kv dt{color:var(--fg-muted)}.kv dd{margin:0}
.chip{display:inline-block;font-size:.75rem;font-weight:600;padding:.08em .55em;border-radius:999px;white-space:nowrap;
border:1px solid transparent}
.v-ok{color:var(--ok);background:var(--ok-bg)}.v-attention{color:var(--warn);background:var(--warn-bg)}
.v-incomplete,.v-none{color:var(--fg-muted);background:var(--grey-bg)}.v-bad{color:var(--bad);background:var(--bad-bg)}
.t{border-color:currentColor;background:transparent}
.t-prod{color:var(--c-prod)}.t-hv{color:var(--c-hv)}.t-bench{color:var(--c-bench)}.t-qa{color:var(--c-qa)}
.t-beam{color:var(--c-beam)}.t-bad{color:var(--c-bad)}.t-status{color:var(--c-status)}.t-ana{color:var(--c-ana)}
.big{font-size:1.6rem;font-weight:650;letter-spacing:-.02em;line-height:1.1}
.stats{display:flex;flex-wrap:wrap;gap:10px 28px;margin:6px 0 4px}.stats div{min-width:110px}
.stats .lab{color:var(--fg-muted);font-size:.8rem}
table{border-collapse:collapse;width:100%;font-size:.88rem}
.tbl{overflow-x:auto;border:1px solid var(--border);border-radius:var(--radius);background:var(--bg-elev)}
th,td{border-bottom:1px solid var(--border);padding:.42em .6em;text-align:left;vertical-align:top}
th{color:var(--fg-muted);font-weight:600;font-size:.82rem;background:var(--bg-elev);position:sticky;top:0}
td.num,th.num{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
tr:last-child td{border-bottom:0}
.feed{list-style:none;margin:0;padding:0}
.feed li{display:grid;grid-template-columns:92px 1fr;gap:4px 14px;padding:9px 0;border-bottom:1px solid var(--border)}
.feed .date{color:var(--fg-muted);font-variant-numeric:tabular-nums;font-size:.88rem;white-space:nowrap}
.feed .title{font-weight:550}.feed .meta{font-size:.82rem;color:var(--fg-muted);margin-top:2px}
.feed .det{font-weight:650;margin-right:6px}
.month{margin:22px 0 2px;font-size:.8rem;color:var(--fg-faint);text-transform:uppercase;letter-spacing:.06em}
.filters{display:flex;flex-wrap:wrap;gap:6px;margin:6px 0 10px}
.filters button{font:inherit;font-size:.8rem;padding:.15em .7em;border-radius:999px;border:1px solid var(--border);
background:var(--bg-elev);color:var(--fg);cursor:pointer}
.filters button[aria-pressed=false]{opacity:.45}
.figs{display:grid;grid-template-columns:repeat(auto-fill,minmax(320px,1fr));gap:12px}
.figs figure{margin:0}.figs figcaption{font-size:.8rem;color:var(--fg-muted);margin-top:4px}
.figs img{border:1px solid var(--border);border-radius:6px;background:#fff}
.warnbox{border-left:3px solid var(--warn);background:var(--warn-bg);padding:8px 12px;border-radius:6px;margin:10px 0;font-size:.9rem}
.note{border-left:3px solid var(--accent);background:var(--accent-soft);padding:8px 12px;border-radius:6px;margin:10px 0;font-size:.9rem}
ul.tight{margin:4px 0;padding-left:20px}ul.tight li{margin:2px 0}
pre.cmd{font-family:var(--mono);font-size:.8rem;background:var(--code-bg);padding:6px 8px;border-radius:6px;
white-space:pre-wrap;margin:6px 0 0;position:relative}
button.copy{font:inherit;font-size:.75rem;margin-left:8px;padding:.05em .6em;border-radius:6px;border:1px solid var(--border);
background:var(--bg-elev);color:var(--fg);cursor:pointer}
.lvl-ok{color:var(--ok)}.lvl-watch{color:var(--warn)}.lvl-attention{color:var(--bad);font-weight:650}
footer{margin-top:40px;font-size:.8rem;color:var(--fg-faint);border-top:1px solid var(--border);padding-top:10px}
@media (max-width:600px){.feed li{grid-template-columns:1fr}.big{font-size:1.35rem}}
"""


def pct(x, d=1):
    return '–' if x is None else f'{100 * x:.{d}f} %'


def chip(text, cls):
    return f'<span class="chip {cls}">{E(str(text))}</span>'


def tchip(t):
    return f'<span class="chip t {TYPE_CLASS.get(t, "t-status")}">{E(TYPE_LABEL.get(t, t))}</span>'


def page(title, body, rel, desc='', sub=True, crumb=''):
    vis = '<meta name="visibility" content="subpage">' if sub else ''
    nav = (f'<nav><a href="{rel}index.html">Chambers</a><a href="{rel}feed.html">Activity</a>'
           f'<a href="{rel}bench.html">DREAM bench</a><a href="{rel}vmm.html">VMM stand</a>'
           f'<a href="{rel}questions.html">Open questions</a></nav>')
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{E(title)}</title>
<meta name="description" content="{E(desc)}"><meta name="category" content="Detector R&amp;D">
<meta name="keywords" content="p2,micromegas,detector database,qa,cosmic bench">{vis}
<meta name="date" content="2026-11-29"><meta name="updated" content="{dt.date.today().isoformat()}">
<style>{CSS}</style></head><body><div class="wrap">
<header class="top"><h1>{E(title)}</h1>{nav}<span class="crumb">{crumb}</span></header>
{body}
<footer>Generated {dt.datetime.now():%Y-%m-%d %H:%M} by <code>detector_db/p2db.py build-site</code> from the JSON database in
P2_basket_analysis. Edit the database with the CLI (see detector_db/README.md), never this page.</footer>
</div></body></html>"""


def all_events(D):
    out = []
    for k, d in D['detectors'].items():
        for e in d.get('events', []):
            out.append(dict(e, det=k))
    for e in D['shared']['events']:
        out.append(dict(e, det='all'))
    for e in D['bench'].get('events', []):
        out.append(dict(e, det='bench'))
    return sorted(out, key=lambda e: e['date'], reverse=True)


def link_href(h, rel):
    if h.startswith(('http://', 'https://', '/')):
        return h
    return rel + h


def event_li(e, rel, show_det=True):
    det = e['det']
    dlab = ('<a class="det" href="%sdet/%s.html">%s</a>' % (rel, det, E(det))) if det not in ('all', 'bench') else \
        (f'<a class="det" href="{rel}bench.html">bench</a>' if det == 'bench' else '<span class="det">all</span>')
    bits = []
    if e.get('details'):
        bits.append(E(e['details']))
    if e.get('location'):
        bits.append('📍 ' + E(e['location']))
    if e.get('runs'):
        bits.append('runs ' + ', '.join(f'<a href="{rel}qa/{E(r)}.html">{E(r)}</a>' if e.get('_qa_keys') and r in e['_qa_keys']
                                        else f'<code>{E(r)}</code>' for r in e['runs']))
    if e.get('links'):
        bits.append(' · '.join(f'<a href="{E(link_href(l["href"], rel))}">{E(l["label"])}</a>' for l in e['links']))
    if e.get('conflict'):
        q = f' (<a href="{rel}questions.html#{E(e["question"])}">{E(e["question"])}</a>)' if e.get('question') else ''
        bits.append('<span style="color:var(--warn)">⚠ sources disagree: ' + E(e['conflict']) + '</span>' + q)
    elif e.get('question') and not e.get('resolution'):
        bits.append(f'<span style="color:var(--warn)">? open question <a href="{rel}questions.html#{E(e["question"])}">{E(e["question"])}</a></span>')
    if e.get('resolution'):
        bits.append(f'<span style="color:var(--ok)">✓ {E(e["resolution"])}</span>' +
                    (f' (<a href="{rel}questions.html#{E(e["question"])}">{E(e["question"])}</a>)' if e.get('question') else ''))
    src = f'<span class="faint">source: {E(e.get("source", ""))}</span>'
    date = E(e['date']) + ('~' if e.get('date_approx') else '')
    return (f'<li data-det="{E(det)}" data-type="{E(e["type"])}"><div class="date">{date}</div><div>'
            f'<div>{dlab if show_det else ""}{tchip(e["type"])} <span class="title">{E(e["title"])}</span></div>'
            f'<div class="meta">{"<br>".join(bits)}{"<br>" if bits else ""}{src}</div></div></li>')


def vmm_line(D, det):
    recs = sorted([v for v in D.get('vmm', []) if v['det'] == det], key=lambda v: v['period']['from'])
    if not recs:
        return '–'
    v = recs[-1]
    return E(f'{v["position"]}, {v["period"]["from"]}: {pct(v["shares"].get("silent"))} silent')


def latest_qa(D, det):
    rs = [r for r in D['qa'].values() if r['det'] == det]
    long_ = [r for r in rs if (r.get('efficiency') or {}).get('rays_active', 0) > 20000]
    pick = long_ or rs
    return sorted(pick, key=lambda r: r['operating_point'].get('start_time') or r['run'])[-1] if pick else None


def attribution_counts(r):
    c = (r.get('attribution') or {}).get('counts', {})
    return c.get('bench', 0), c.get('chamber', 0) + c.get('bench+chamber', 0), c.get('open', 0)


COPY_JS = """<script>document.querySelectorAll('button.copy').forEach(b=>b.addEventListener('click',()=>{
const t=document.getElementById(b.dataset.for).innerText;navigator.clipboard.writeText(t).then(()=>{b.textContent='copied';
setTimeout(()=>b.textContent='copy',1200)});}));</script>"""


def resolve_cmd(q):
    hint = ''
    if q.get('about'):
        hint = f' --set {q["about"]}=…'
    if q.get('event') and 'date' in (q.get('about') or ''):
        words = q['event'].split()
        part = ' '.join(words[:3]).rstrip(',;:(')
        hint += f' --event-date "{part}=YYYY-MM-DD"'
    return f'cd P2_basket_analysis/detector_db\n../.venv/bin/python p2db.py question resolve {q["id"]} --answer "…"{hint} [--tentative]'


def questions_block(qs, rel, dets=None, with_cmd=True):
    out = []
    for q in qs:
        if dets is not None and q['det'] not in dets:
            continue
        st = q['status']
        cls = {'open': 'v-attention', 'tentative': 'v-none', 'resolved': 'v-ok'}[st]
        says = ''.join(f'<li>{E(x["claim"])} <span class="faint">— {E(x["source"])}</span></li>' for x in q.get('says', []))
        det = (f'<a href="{rel}det/{E(q["det"])}.html">{E(q["det"])}</a>' if q['det'] not in ('shared', 'bench')
               else E(q['det']))
        ans = (f'<div class="small" style="color:var(--ok)">answer: {E(q["answer"])} <span class="faint">({E(q.get("resolved_by", ""))}, '
               f'{E(q.get("resolved", ""))})</span>' + ''.join(f'<br>applied: {E(x)}' for x in q.get('applied', [])) + '</div>') \
            if q.get('answer') else ''
        cmd = ''
        if with_cmd and st != 'resolved':
            cid = f'cmd-{q["id"]}'
            cmd = (f'<div class="small muted" style="margin-top:6px">resolve from the terminal <button class="copy" data-for="{cid}">copy</button></div>'
                   f'<pre class="cmd" id="{cid}">{E(resolve_cmd(q))}</pre>')
        out.append(f'<div class="card" id="{E(q["id"])}" style="margin-bottom:10px"><h3>{E(q["id"])} {chip(st, cls)} '
                   f'<span class="muted small">{det}{(" · " + E(q["about"])) if q.get("about") else ""}</span></h3>'
                   f'<div>{E(q["question"])}</div><ul class="tight small">{says}</ul>'
                   f'{("<div class=small>event: " + E(q["event"]) + "</div>") if q.get("event") else ""}{ans}{cmd}</div>')
    return ''.join(out)


LVL = {'ok': '✓ ok', 'watch': '◐ watch', 'attention': '✗ attention'}


def acceptance_table(r, D):
    acc = r.get('acceptance') or {}
    if not acc:
        return '<p class="muted small">No reference comparison (run <code>p2db.py derive-limits</code>).</p>'
    A = D.get('acceptance') or {}
    rows = ''.join(f'<tr><td>{E((A.get("metrics", {}).get(m) or {}).get("label", m))}</td><td class="num">{v["value"]:.4g}</td>'
                   f'<td class="num">{v["median"]:.4g}</td><td class="num">{v["worst"]:.4g}</td>'
                   f'<td class="lvl-{v["level"]}">{LVL[v["level"]]}</td></tr>' for m, v in acc.items())
    return (f'<div class="tbl"><table><thead><tr><th>quantity</th><th class="num">this run</th><th class="num">reference median</th>'
            f'<th class="num">worst reference</th><th>level</th></tr></thead><tbody>{rows}</tbody></table></div>'
            f'<p class="small muted">References: {E(", ".join(A.get("refs", [])))}. {E(A.get("rule", ""))}</p>')


def vmm_table(recs, rel, with_det=True):
    rows = []
    for v in sorted(recs, key=lambda v: (v['period']['from'], v['position'])):
        s = v['shares']
        rows.append(f'<tr>{("<td><a href=" + chr(34) + rel + "det/" + E(v["det"]) + ".html" + chr(34) + ">" + E(v["det"]) + "</a></td>") if with_det else ""}'
                    f'<td style="white-space:nowrap">{E(v["period"]["from"])}<br>→ {E(v["period"].get("to") or "")}</td><td>{E(v["position"])}</td>'
                    f'<td class="small">{E(v.get("readout") or "")}</td>'
                    f'<td class="num">{(str((v.get("hv") or {}).get("mesh_V", "–")) + "/" + str((v.get("hv") or {}).get("drift_V", "–")))}</td>'
                    f'<td class="num">{v["n_muons"] if v.get("n_muons") else "–"}</td>'
                    + ''.join(f'<td class="num">{pct(s.get(k))}</td>' for k in ('found', 'silent', 'far', 'late')) +
                    f'<td class="small">{E(v.get("runs") or "")}</td>'
                    f'<td class="small">{E("; ".join(v.get("blind_channels") or []))}{("<br>" + E(v["notes"])) if v.get("notes") else ""}'
                    f'<br><span class="faint">{E(v["source"])}</span></td></tr>')
    head = ('<th>chamber</th>' if with_det else '') + ('<th>period</th><th>position</th><th>read-out</th><th class="num">mesh/drift V</th>'
                                                        '<th class="num">muons</th><th class="num">found</th><th class="num">silent</th>'
                                                        '<th class="num">far</th><th class="num">late</th><th>runs</th><th>blind channels, notes, source</th>')
    return f'<div class="tbl"><table><thead><tr>{head}</tr></thead><tbody>{"".join(rows)}</tbody></table></div>'


# --------------------------------------------------------------------------------------------- pages
def build_index(D):
    dets = D['detectors']
    evs = all_events(D)
    qa_keys = set(D['qa'])
    cards = []
    for k, d in dets.items():
        q = latest_qa(D, k)
        last = next((e for e in evs if e['det'] == k), None)
        st = d.get('status', {})
        v = q['verdict'] if q else 'none'
        eff = pct((q or {}).get('efficiency', {}).get('eff_within')) if q else '–'
        b, c, o = attribution_counts(q) if q else (0, 0, 0)
        cards.append(f"""<div class="card"><h3><a href="det/{E(k)}.html">{E(k)}</a> <span class="muted">· {E(d.get('name', ''))}</span>
 {chip('QA ' + v if q else 'no std QA', 'v-' + v)}</h3>
<div class="sub">{E(d.get('bulk', {}).get('site') or '?')} bulk · {E(str(d.get('bulk', {}).get('date') or '?'))}</div>
<div class="stats"><div><div class="big">{eff}</div><div class="lab">live-area efficiency{(' · ' + E(q['run_key'])) if q else ''}</div></div>
<div><div class="big">{c + o if q else '–'}</div><div class="lab">chamber / open defects (+{b} bench)</div></div></div>
<dl class="kv"><dt>where</dt><dd>{E(st.get('location', '?'))}</dd><dt>state</dt><dd>{E(st.get('state', '?'))}</dd>
<dt>VMM stand</dt><dd>{vmm_line(D, k)}</dd>
<dt>last</dt><dd>{E(last['date']) + ' · ' + E(last['title']) if last else '–'}</dd></dl></div>""")
    rows = []
    for k, d in dets.items():
        for r in sorted([r for r in D['qa'].values() if r['det'] == k], key=lambda r: r['operating_point'].get('start_time') or ''):
            e, op, den = r.get('efficiency') or {}, r['operating_point'], r.get('denominator') or {}
            b, c, o = attribution_counts(r)
            rows.append(f"""<tr><td><a href="det/{E(k)}.html">{E(k)}</a></td><td><a href="qa/{E(r['run_key'])}.html">{E(r['run_key'])}</a></td>
<td>{E((op.get('start_time') or '')[:10])}</td><td class="num">{op.get('mesh_V', '–')}/{op.get('drift_V', '–')}</td>
<td class="num">{pct(e.get('eff_within'))}</td><td class="num">{pct((r.get('accidentals') or {}).get('eff_corrected'), 2)}</td>
<td class="num">{pct(e.get('eff_any_pad'))}</td><td class="num">{den.get('n_excluded_wired', '–')} / {den.get('n_wired', '–')}</td>
<td class="num">{c}</td><td class="num">{o}</td><td class="num">{b}</td>
<td class="num">{(r.get('sparks') or {}).get('per_h', '–')}</td><td>{E(r['settings']['profile'])}</td>
<td>{chip(r['verdict'], 'v-' + r['verdict'])}</td></tr>""")
    recent = ''.join(event_li(dict(e, _qa_keys=qa_keys), '') for e in evs[:18])
    nq = sum(q['status'] == 'open' for q in D.get('questions', []))
    nt = sum(q['status'] == 'tentative' for q in D.get('questions', []))
    n_qa = len(D['qa'])
    body = f"""<p class="muted">Every P2 chamber, what was done with it and its standard DREAM-bench QA.
{len(dets)} chambers · {n_qa} standard QA runs · {len(evs)} events · last activity {E(evs[0]['date']) if evs else '–'}.</p>
<div class="grid">{''.join(cards)}</div>
<h2>Standard DREAM-bench QA, all runs</h2>
<p class="small muted">Live-area efficiency = closest cluster within 20 mm of the M3 track, over the pads in the denominator;
<em>corr.</em> = after the event-mixing accidental subtraction (stage 34, only where it was run). Pads excluded = wired on this
run but outside the denominator (dead / shorted / noisy). Defects: chamber = same pad bad through different electronics,
open = one chamber only so far, bench = the same FEU channel bad on several chambers. Profile <code>std-v1</code> = trimmed
alignment + 2 mm guards; <code>historical</code> = the July settings (numbers not directly comparable, CLAUDE.md section 4).</p>
<div class="tbl"><table><thead><tr><th>chamber</th><th>run</th><th>date</th><th class="num">mesh/drift V</th><th class="num">eff</th>
<th class="num">eff corr.</th><th class="num">any pad</th><th class="num">pads excl.</th><th class="num">chamber</th><th class="num">open</th>
<th class="num">bench</th><th class="num">sparks/h</th><th>profile</th><th>verdict</th></tr></thead><tbody>{''.join(rows)}</tbody></table></div>
<div class="note">{nq} open and {nt} tentative <a href="questions.html">questions</a> about the history (conflicting
sources, missing facts). Answer them with <code>p2db.py question resolve</code>; each question page gives the command.</div>
<h2>Recent activity <span class="small"><a href="feed.html">all →</a></span></h2><ul class="feed">{recent}</ul>"""
    return page('P2 detector database', body, '', desc='All P2 chambers, their history and standard cosmic-bench QA',
                sub=False)


def build_feed(D):
    evs = all_events(D)
    qa_keys = set(D['qa'])
    dets = ['all'] + list(D['detectors']) + ['bench']
    types = sorted({e['type'] for e in evs}, key=lambda t: list(TYPE_LABEL).index(t) if t in TYPE_LABEL else 99)
    items, month = [], None
    for e in evs:
        m = e['date'][:7]
        if m != month:
            items.append(f'<li class="month" data-month>{dt.date(int(m[:4]), int(m[5:7]), 1):%B %Y}</li>')
            month = m
        items.append(event_li(dict(e, _qa_keys=qa_keys), ''))
    fb = ''.join(f'<button data-f="det" data-v="{E(d)}" aria-pressed="true">{E(d)}</button>' for d in dets)
    ft = ''.join(f'<button data-f="type" data-v="{E(t)}" aria-pressed="true" class="t {TYPE_CLASS.get(t, "")}">'
                 f'{E(TYPE_LABEL.get(t, t))}</button>' for t in types)
    js = """<script>
const st={det:new Set(),type:new Set()};
document.querySelectorAll('.filters button').forEach(b=>b.addEventListener('click',e=>{
 const f=b.dataset.f,v=b.dataset.v,on=b.getAttribute('aria-pressed')==='true';
 if(e.shiftKey||e.metaKey){document.querySelectorAll('.filters button[data-f='+f+']').forEach(x=>{x.setAttribute('aria-pressed',x===b?'true':'false');
  if(x!==b)st[f].add(x.dataset.v);else st[f].delete(x.dataset.v);});}
 else{b.setAttribute('aria-pressed',on?'false':'true');on?st[f].add(v):st[f].delete(v);}
 let lastMonth=null,shown=0;
 document.querySelectorAll('.feed li').forEach(li=>{
  if(li.hasAttribute('data-month')){if(lastMonth)lastMonth.hidden=!shown;lastMonth=li;shown=0;return;}
  const vis=!st.det.has(li.dataset.det)&&!st.type.has(li.dataset.type);li.hidden=!vis;if(vis)shown++;});
 if(lastMonth)lastMonth.hidden=!shown;}));
</script>"""
    body = f"""<p class="muted small">Click a chip to hide / show it; shift-click to show only that one. <em>all</em> = campaign
events that concern several chambers. A ~ after a date means it is approximate.</p>
<div class="filters">{fb}</div><div class="filters">{ft}</div><ul class="feed">{''.join(items)}</ul>{js}"""
    return page('Activity', body, '', desc='Every event of every P2 chamber', crumb='all chambers, newest first')


def build_det(D, k, d):
    rel = '../'
    qa_keys = set(D['qa'])
    b = d.get('bulk', {})
    g = d.get('geometry', {})
    st = d.get('status', {})
    al = ', '.join(f'{E(kk)}: {E(str(v))}' for kk, v in (d.get('aliases') or {}).items())
    facts = f"""<div class="grid"><div class="card"><h3>Production</h3><dl class="kv">
<dt>bulk</dt><dd>{E(str(b.get('site') or '?'))} · {E(str(b.get('date') or '?'))}{' ~' if b.get('date_approx') else ''}</dd>
<dt>people</dt><dd>{E(str(b.get('people') or '?'))}</dd><dt>tension</dt><dd>{E(str(b.get('tension_N_per_cm') or '?'))} N/cm</dd>
<dt>mask</dt><dd>{E(str(b.get('mask') or '?'))}</dd></dl>
{('<p class="small">' + E(b['notes']) + '</p>') if b.get('notes') else ''}
{('<div class="warnbox small">⚠ ' + E(b['date_conflict']) + '</div>') if b.get('date_conflict') else ''}</div>
<div class="card"><h3>Measured geometry</h3><dl class="kv">{''.join(f'<dt>{E(kk.replace("_", " "))}</dt><dd>{E(str(v))}</dd>' for kk, v in g.items())}</dl></div>
<div class="card"><h3>Now <span class="faint small">(as of {E(str(st.get('as_of', '?')))})</span></h3><dl class="kv">
<dt>where</dt><dd>{E(str(st.get('location', '?')))}</dd><dt>state</dt><dd>{E(str(st.get('state', '?')))}</dd>
<dt>aliases</dt><dd>{al}</dd></dl></div></div>"""
    issues = ''.join(f'<li>{E(x)}</li>' for x in d.get('known_issues', []))
    qrows = []
    for r in sorted([r for r in D['qa'].values() if r['det'] == k], key=lambda r: r['operating_point'].get('start_time') or '',
                    reverse=True):
        e, op = r.get('efficiency') or {}, r['operating_point']
        bb, cc, oo = attribution_counts(r)
        th = r.get('thumbs', {})
        im = ''.join(f'<img src="{rel}qa/{E(th[n])}" alt="{E(n)}" loading="lazy" style="max-height:180px;width:auto;margin:4px 6px 0 0">'
                     for n in ('census', 'efficiency_map') if n in th)
        qrows.append(f"""<div class="card"><h3><a href="{rel}qa/{E(r['run_key'])}.html">{E(r['run_key'])}</a> {chip(r['verdict'], 'v-' + r['verdict'])}</h3>
<div class="sub">{E((op.get('start_time') or '')[:16])} · {op.get('mesh_V', '?')}/{op.get('drift_V', '?')} V · {E(str(op.get('gas') or ''))} · profile {E(r['settings']['profile'])}</div>
<div class="stats"><div><div class="big">{pct(e.get('eff_within'))}</div><div class="lab">live-area efficiency</div></div>
<div><div class="big">{pct(e.get('eff_any_pad'))}</div><div class="lab">any pad</div></div>
<div><div class="big">{cc}/{oo}/{bb}</div><div class="lab">defects chamber / open / bench</div></div></div>
{('<div class="small" style="color:var(--warn)">' + E('; '.join(r['flags'])) + '</div>') if r['flags'] else ''}
<div class="small">vs the chambers so far: {' · '.join(f'<span class="lvl-{v["level"]}">{E(m.replace("_", " "))} {LVL[v["level"]].split()[0]}</span>' for m, v in (r.get('acceptance') or {}).items())}</div>
<div>{im}</div></div>""")
    links = []
    for e in d.get('events', []):
        for l in e.get('links', []):
            if not l['href'].startswith('qa/'):
                links.append(f'<li><a href="{E(link_href(l["href"], rel))}">{E(l["label"])}</a> — {E(e["title"])} <span class="faint">({E(e["date"])})</span></li>')
    tl = ''.join(event_li(dict(e, det=k, _qa_keys=qa_keys), rel, show_det=False)
                 for e in sorted(d.get('events', []), key=lambda e: e['date'], reverse=True))
    shared = [e for e in D['shared']['events']]
    body = f"""{facts}
<h2>Known issues</h2><ul class="tight">{issues or '<li class="muted">none recorded</li>'}</ul>
<h2>Standard DREAM-bench QA</h2>{''.join(qrows) or '<p class="muted">No standard QA run ingested yet.</p>'}
<h2>VMM cosmic stand</h2>{vmm_table([v for v in D.get('vmm', []) if v['det'] == k], rel, with_det=False) if any(v['det'] == k for v in D.get('vmm', [])) else '<p class="muted">Never on the VMM stand.</p>'}
<h2>Open questions</h2>{questions_block([q for q in D.get('questions', []) if q['status'] != 'resolved'], rel, dets={k}) or '<p class="muted">none</p>'}
<h2>Timeline</h2><ul class="feed">{tl}</ul>
<p class="small muted">Plus {len(shared)} campaign events shared by all chambers on the <a href="{rel}feed.html">activity page</a>.</p>
<h2>Bespoke analyses and notes</h2><ul class="tight">{''.join(links) or '<li class="muted">none linked</li>'}</ul>{COPY_JS}"""
    return page(f'{k} · {d.get("name", "")}', body, rel, desc=f'P2 chamber {k}', crumb=f'<a href="{rel}index.html">chambers</a> / {E(k)}')


def kv_table(dct, skip=('source',)):
    rows = ''.join(f'<tr><td class="muted">{E(str(k))}</td><td>{E(json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else str(v))}</td></tr>'
                   for k, v in dct.items() if k not in skip)
    return f'<div class="tbl"><table><tbody>{rows}</tbody></table></div>'


def build_qa(D, r):
    rel = '../'
    e, op, den = r.get('efficiency') or {}, r['operating_point'], r.get('denominator') or {}
    acc = r.get('accidentals') or {}
    c = r.get('census') or {}
    at = r.get('attribution') or {}
    figs = ''.join(f'<figure><a href="{E(p)}"><img src="{E(p)}" alt="{E(n)}" loading="lazy"></a><figcaption>{E(n.replace("_", " "))}</figcaption></figure>'
                   for n, p in sorted((r.get('thumbs') or {}).items(), key=lambda x: ('census', 'efficiency_map').index(x[0])
                                      if x[0] in ('census', 'efficiency_map') else 9))
    figs = figs.replace('src="', f'src="{rel}qa/').replace('href="', f'href="{rel}qa/').replace(f'href="{rel}qa/http', 'href="http')
    chans = r.get('attribution_channels') or []
    crow = ''.join(f'<tr><td class="num">{x["feu"]}</td><td class="num">{x["channel"]}</td><td class="num">{x["channel_id"]}</td>'
                   f'<td>{E(x["cls"])}</td><td>{chip(x["attribution"], "v-ok" if x["attribution"] == "bench" else ("v-bad" if "chamber" in x["attribution"] else "v-attention"))}</td></tr>'
                   for x in sorted(chans, key=lambda x: (x['attribution'], x['feu'], x['channel'])))
    halves = ''.join(f'<li>{E(h["dream"])} = {E(h["wired"])}: {E(h["verdict"])} → <b>{E(h["attribution"])}</b></li>' for h in at.get('halves', []))
    shorts = ''.join(f'<li><code>{E(s["members"])}</code> → <b>{E(s["verdict"])}</b></li>' for s in at.get('shorted', []))
    flags = ''.join(f'<li>{E(f)}</li>' for f in r['flags'])
    miss = ''.join(f'<li>{E(m)}</li>' for m in r['missing'])
    srcs = ''.join(f'<li><code>{E(v["source"])}</code></li>' for v in r.values() if isinstance(v, dict) and 'source' in v)
    body = f"""<p class="muted">{E(r['det'])} · {E(r['det_name'])} · run <code>{E(r['run'])}</code> / <code>{E(r['sub_run'])}</code>
· made {E(r['made'])} with code {E(str((r.get('code') or {}).get('commit')))}{' (dirty)' if (r.get('code') or {}).get('dirty') else ''} {chip(r['verdict'], 'v-' + r['verdict'])}</p>
<div class="stats card"><div><div class="big">{pct(e.get('eff_within'))}</div><div class="lab">live-area efficiency (within {e.get('match_r_mm', '?')} mm)</div></div>
<div><div class="big">{pct(acc.get('eff_corrected'), 2)}</div><div class="lab">after accidentals ({pct(acc.get('accidental_rate'), 2)})</div></div>
<div><div class="big">{pct(e.get('eff_any_pad'))}</div><div class="lab">any pad fired</div></div>
<div><div class="big">{den.get('n_live', '–')}</div><div class="lab">pads in the denominator ({den.get('n_excluded_wired', '–')} of {den.get('n_wired', '–')} read-out pads excluded; connectors read {E(str(den.get('connectors_read', '')))})</div></div>
<div><div class="big">{e.get('rays_active', '–')}</div><div class="lab">tracks in the live area</div></div></div>
{('<h2>Flags</h2><ul class="tight">' + flags + '</ul><p class="small muted">Provisional thresholds: ' + E(json.dumps(r.get('flag_rules'))) + '</p>') if flags else ''}
{('<div class="warnbox">Not available for this run: <ul class="tight">' + miss + '</ul></div>') if miss else ''}
<h2>Against the chambers measured so far</h2>{acceptance_table(r, D)}
<h2>Figures</h2><div class="figs">{figs}</div>
<h2>Read-out defects (std_census, no hand config)</h2>
<p class="small">Classes {E(json.dumps(c.get('counts', {})))}. Proposed: {len(c.get('dead_connectors', []))} dead connectors, {c.get('n_dead_channels', '–')} dead channels,
{c.get('n_shorted_groups', '–')} shorted groups, order overrides {E(json.dumps(c.get('strategy_overrides', {})))}, hot pads {E(str(c.get('hot_pads', [])))}.
Census alignment: z {c.get('alignment', {}).get('plane_z', '–')} mm, scale {c.get('alignment', {}).get('scale', '–')}, trimmed rms {c.get('alignment', {}).get('rms_trimmed', '–')} mm.</p>
<h3>Cabling</h3><ul class="tight">{halves or '<li>every half read as declared</li>'}</ul>
<h3>Shorted groups</h3><ul class="tight">{shorts or '<li>none</li>'}</ul>
<h3>Defective channels and their attribution</h3>
<p class="small muted">bench = the same FEU channel is bad on another chamber; chamber = the same pad is bad through different electronics;
open = only seen on this chamber through this electronics so far.</p>
<div class="tbl" style="max-height:420px"><table><thead><tr><th class="num">FEU</th><th class="num">channel</th><th class="num">pad</th><th>class</th><th>attribution</th></tr></thead><tbody>{crow}</tbody></table></div>
<h2>Operating point</h2>{kv_table(op)}
<h2>Settings that made these numbers</h2>{kv_table(r['settings'])}
<h2>Other standard numbers</h2>{kv_table(dict(efficiency=e, validation=r.get('validation'), sparks=r.get('sparks'), pedestal=r.get('pedestal'), occupancy=r.get('occupancy'), pointing_sigma_mm=r.get('pointing_sigma_mm')))}
<h2>Sources</h2><ul class="tight small">{srcs}</ul>"""
    return page(f'QA {r["run_key"]}', body, rel, desc=f'standard QA of {r["run_key"]}',
                crumb=f'<a href="{rel}index.html">chambers</a> / <a href="{rel}det/{E(r["det"])}.html">{E(r["det"])}</a> / {E(r["run_key"])}')


def build_bench(D):
    bc = D.get('bench_channels') or {}
    rows = [x for x in bc.get('bench_channels', []) if x.get('verdict') == 'bench']
    by = {}
    for x in rows:
        by.setdefault((x['feu'], x['dream_conn']), []).append(x)
    trs = ''.join(f'<tr><td class="num">{E(f)}</td><td class="num">{E(dc)}</td><td class="num">{len(xs)}</td>'
                  f'<td class="small">{E(", ".join(x["channel"] for x in xs))}</td>'
                  f'<td>{E(" ".join(sorted(set(" ".join(x["dets_bad"] for x in xs).split()))))}</td>'
                  f'<td style="white-space:nowrap">{E(min(x["first_bad"] for x in xs))}</td></tr>' for (f, dc), xs in sorted(by.items()))
    hv = ''.join(f'<tr><td>FEU {E(h["feu"])} conn {E(h["dream_conn"])}</td><td>{E(h["det"])} {E(h["wired"])}</td><td>{E(h["date"])}</td>'
                 f'<td>{E(h["verdict"])}</td><td>{E(h["attribution"])}</td><td class="small">{E(h["runs_declared_order_ok"])}</td></tr>'
                 for h in bc.get('halves', []))
    sg = {}
    for s in bc.get('shorted_groups', []):
        sg.setdefault(s['members'], []).append(s)
    srows = ''.join(f'<tr><td><code>{E(m)}</code></td><td>{E(", ".join(sorted({x["det"] for x in xs})))}</td>'
                    f'<td>{E(xs[0]["verdict"])}</td></tr>' for m, xs in sorted(sg.items()))
    tl = ''.join(event_li(dict(e, det='bench'), '') for e in sorted(D['bench'].get('events', []), key=lambda e: e['date'], reverse=True))
    img = '<figure><a href="bench_channels.jpg"><img src="bench_channels.jpg" alt="channel class per run"></a><figcaption>channel class of every FEU channel in every run with a census (rows: runs in date order)</figcaption></figure>' \
        if os.path.isfile(os.path.join(D['db'], 'bench', 'bench_channels.jpg')) else ''
    runs = (bc.get('summary') or {}).get('runs', [])
    rr = ''.join(f'<tr><td>{E(x["key"])}</td><td>{E(x["det"])}</td><td>{E(x["date"])}</td><td class="num">{(f'{x["half_resp_median"]:.2f}') if isinstance(x.get("half_resp_median"), (int, float)) and x["half_resp_median"] == x["half_resp_median"] else "–"}</td>'
                 f'<td>{"votes" if x.get("healthy") else "ignored (chamber not responding)"}</td></tr>' for x in runs)
    body = f"""<p class="muted">{E(D['bench'].get('description', ''))}</p>
<div class="note">A defect seen through an electronics channel can be in the chamber or in the bench (FEU, DREAM connector, ribbon,
adapter). The bench read-out is shared by every chamber, so the two separate across runs: a FEU channel that is bad on two
different chambers is the bench. Made by <code>std_bench_channels.py</code> ({E(str(bc.get('made', '–')))}).</div>
<h2>Timeline</h2><ul class="feed">{tl}</ul>
<h2>Channels bad on two or more chambers</h2><div class="tbl"><table><thead><tr><th class="num">FEU</th><th class="num">DREAM conn</th><th class="num">n</th><th>channels</th><th>chambers</th><th>first seen</th></tr></thead><tbody>{trs}</tbody></table></div>
<h2>Connector halves read in another order</h2><div class="tbl"><table><thead><tr><th>DREAM</th><th>chamber half</th><th>date</th><th>verdict</th><th>attribution</th><th>declared order OK on</th></tr></thead><tbody>{hv}</tbody></table></div>
<h2>Shorted groups</h2><div class="tbl"><table><thead><tr><th>members (FEU:channel)</th><th>chambers</th><th>verdict</th></tr></thead><tbody>{srows}</tbody></table></div>
<h2>Runs used</h2><div class="tbl"><table><thead><tr><th>run</th><th>chamber</th><th>date</th><th class="num">median half response</th><th></th></tr></thead><tbody>{rr}</tbody></table></div>
{img}"""
    return page('DREAM cosmic bench', body, '', desc='Read-out channel health of the DREAM cosmic bench', crumb='the bench itself')


def build_vmm(D):
    recs = D.get('vmm', [])
    periods = {}
    for v in recs:
        periods.setdefault((v['period']['from'], v['id'].rsplit('_P2_', 1)[0]), []).append(v)
    body = f"""<p class="muted">The Saclay VMM cosmic stand: three P2 chambers flat at the SPS spacing (P2_IN / P2_MID / P2_OUT,
z = 320 / 630 / 940 mm), scintillator trigger, VMM3a read-out. Per chamber and period: the scintillator-tagged muons predicted
on the chamber that are found / silent (no hit) / far / near but late (<code>muon_funnel.py</code> classes, REF electronics unless
stated). A silent share compares between chambers only at the same threshold and on the same day (repo CLAUDE.md section 8).</p>
{vmm_table(recs, '')}
<p class="small muted">Add a period: <code>p2db.py ingest-vmm --funnel &lt;muon_funnel_summary.py OUT.json&gt; --map P2_IN=det3,P2_MID=det5,P2_OUT=det1
--period &lt;id&gt; --from YYYY-MM-DD</code>, or by hand with <code>p2db.py add-vmm</code>.</p>"""
    return page('VMM cosmic stand', body, '', desc='P2 chambers on the VMM cosmic stand', crumb=f'{len(recs)} chamber-periods')


def build_questions(D):
    qs = D.get('questions', [])
    o = [q for q in qs if q['status'] == 'open']
    t = [q for q in qs if q['status'] == 'tentative']
    r = [q for q in qs if q['status'] == 'resolved']
    body = f"""<p class="muted">Conflicting sources and missing facts are written down here instead of being guessed. Add one with
<code>p2db.py question add &lt;det|shared&gt; --question "…" --says "claim=source" [--event "title part"] [--about bulk.date]</code>;
resolve it with the command under each question (it can set the field and move the event date at the same time).</p>
<h2>Open ({len(o)})</h2>{questions_block(o, '')}
<h2>Answered, not certain ({len(t)})</h2>{questions_block(t, '')}
<h2>Resolved ({len(r)})</h2>{questions_block(r, '', with_cmd=False)}{COPY_JS}"""
    return page('Open questions', body, '', desc='Open questions about the P2 chambers history', crumb=f'{len(o)} open')


def build(out, D):
    os.makedirs(os.path.join(out, 'det'), exist_ok=True)
    os.makedirs(os.path.join(out, 'qa'), exist_ok=True)
    files = {'index.html': build_index(D), 'feed.html': build_feed(D), 'bench.html': build_bench(D),
             'vmm.html': build_vmm(D), 'questions.html': build_questions(D)}
    for k, d in D['detectors'].items():
        files[f'det/{k}.html'] = build_det(D, k, d)
    for key, r in D['qa'].items():
        files[f'qa/{key}.html'] = build_qa(D, r)
    for name, txt in files.items():
        with open(os.path.join(out, name), 'w') as f:
            f.write(txt)
    # thumbnails
    n = 0
    for r in D['qa'].values():
        for rel in (r.get('thumbs') or {}).values():
            src = os.path.join(D['db'], 'qa', r['det'], rel)
            dst = os.path.join(out, 'qa', rel)
            if os.path.isfile(src):
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                shutil.copy2(src, dst)
                n += 1
    bj = os.path.join(D['db'], 'bench', 'bench_channels.jpg')
    if os.path.isfile(bj):
        shutil.copy2(bj, os.path.join(out, 'bench_channels.jpg'))
    print(f'site: {len(files)} pages, {n} figures -> {out}')
