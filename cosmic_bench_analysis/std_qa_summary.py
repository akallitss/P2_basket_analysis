#!/usr/bin/env python3
"""std_qa_summary.py -- one machine-readable QA record per bench run (STD-QA v1).

Collects what the standard stages wrote for a run key into <OUT_BASE>/std_qa/qa_summary.json, the file the
detector database ingests (p2db.py ingest-qa). It re-computes nothing; it reads:

  run_config.json      operating point (mesh / drift V from the sub-run HV table), gas, start time, run length
  p2_qa_config         the settings that made the numbers (CLAUDE.md section 6): alignment fit, guards, plane z,
                       match / active radius, cluster link, drift gap, mask, time window, defect lists
  06_efficiency        live-area efficiency (within R, any pad), rays, alignment, residual, stability in time
  34_clustering_...    accidental-corrected efficiency (event mixing) and pointing, if stage 34 was run
  12_validation        PASS / FLAG count, core sigma
  07 / 09 / 05         sparks, pedestal noise, occupancy
  std_census           defect classes, cabling verdicts, proposed defect list, its own alignment
  std_census/attribution.json   bench / chamber / open per defect (std_bench_channels.py)
  figures              paths of the standard figures (for the dashboard thumbnails)

Every quantity carries its source file. Missing stages are listed in `missing`, never guessed.
Flags use PROVISIONAL thresholds (FLAG_RULES below) until the production acceptance criteria are agreed.

Usage:  python3 std_qa_summary.py <run_key>
"""
import glob
import json
import os
import re
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_qa_config as qa      # noqa: E402
import p2_mapping as pmap      # noqa: E402

SCHEMA = 'p2-std-qa/1'

# provisional acceptance flags: FALLBACK only, used when detector_db/acceptance.json does not exist
FLAG_RULES = dict(eff_live_min=0.95, excluded_pads_max=0.10, chamber_defect_pads_max=0.02,
                  validation_flags_max=0, sparks_per_h_max=5.0, ped_rms_median_max=8.0)


def _num(pat, text, cast=float, default=None):
    m = re.search(pat, text)
    return cast(m.group(1).replace(',', '')) if m else default


def _read(path):
    try:
        with open(path) as f:
            return f.read()
    except OSError:
        return None


def git_state():
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        h = subprocess.check_output(['git', '-C', here, 'rev-parse', '--short', 'HEAD'], text=True).strip()
        # the analysis code only: the database files that ingest-qa rewrites must not mark the code dirty
        dirty = subprocess.check_output(['git', '-C', here, 'status', '--porcelain', '--untracked-files=no', '--', '.'],
                                        text=True).strip()
        return dict(commit=h, dirty=bool(dirty))
    except Exception:
        return dict(commit=None, dirty=None)


def operating_point(cfg):
    out = dict(source=cfg.run_config_path)
    try:
        rc = json.load(open(cfg.run_config_path))
    except (OSError, ValueError):
        return out
    det = next((d for d in rc.get('detectors', []) if d.get('name') == cfg.DET_NAME), None)
    out.update(gas=rc.get('gas'), start_time=rc.get('start_time'),
               description=(det or {}).get('description'), bulked_from=(det or {}).get('bulked_from'),
               slot_z_nominal=((det or {}).get('det_center_coords') or {}).get('z'))
    sr = next((s for s in rc.get('sub_runs', []) if s.get('sub_run_name') == cfg.SUB_RUN), None)
    if det and sr and 'hvs' in sr:
        hv = sr['hvs']

        def v(ch):
            card, c = (det.get('hv_channels') or {}).get(ch, (None, None))
            return (hv.get(str(card)) or {}).get(str(c))
        out.update(mesh_V=v('mesh'), drift_V=v('drift'), run_time_min=sr.get('run_time'))
    if out.get('mesh_V') is None:          # scans / multi sub-runs: from the sub_run name
        nums = [int(x) for x in re.findall(r'(\d{3})', cfg.SUB_RUN)]
        if len(nums) >= 2:
            out.update(mesh_V=nums[-2], drift_V=nums[-1], from_name=True)
    if out.get('mesh_V') is not None and out.get('drift_V') is not None:
        out['drift_field_V_per_cm_nominal_gap'] = round((out['drift_V'] - out['mesh_V']) / (cfg.DRIFT_GAP_MM / 10), 1)
    return out


def settings(cfg):
    lat = None
    for p in glob.glob(os.path.join(cfg.OUT_BASE, '41_pillar_lattice', 'summary.txt')):
        lat = p
    return dict(
        profile=('std-v1' if (cfg.FIT_TRIM_MM and cfg.EDGE_GUARD_MM is not None) else 'historical'),
        alignment_fit=('trimmed %g mm' % cfg.FIT_TRIM_MM) if cfg.FIT_TRIM_MM else 'plain least squares',
        plane_z_mm=cfg.det_plane_z(), match_r_mm=cfg.MATCH_R, active_r_mm=cfg.ACTIVE_R,
        dead_guard_mm=cfg.DEAD_GUARD_MM, edge_guard_mm=cfg.EDGE_GUARD_MM, cluster_link_mm=cfg.CLUSTER_LINK_MM,
        drift_gap_mm_assumed=cfg.DRIFT_GAP_MM, drift_gap_source=cfg.DRIFT_GAP_SOURCE, mask_gerber=os.path.basename(cfg.MASK_GBR_PATH or ''),
        pillar_lattice=('measured (stage 41): ' + lat) if lat else 'NOT measured -- pillar overlays use the Gerber',
        t_window_h=[cfg.T_MIN_H, cfg.T_MAX_H], min_amp=cfg.MIN_AMP, hot_pad_ratio=cfg.HOT_PAD_RATIO,
        dead_connectors=list(cfg.DEAD_CONNECTORS), n_dead_channels=len(cfg.DEAD_CHANNELS) - len(cfg.SHORTED_CHANNELS),
        n_shorted_channels=len(cfg.SHORTED_CHANNELS),
        strategy_overrides={f'{n},{h}': s for (n, h), s in cfg.STRATEGY_OVERRIDES.items()},
        m3_cut=dict(chi2=qa.M3_CHI2_CUT, min_nclus=qa.M3_MIN_NCLUS), spark_channel=cfg.SPARK_CHANNEL,
        burst_npads=cfg.BURST_NPADS)


def pads_in_denominator(cfg):
    """Pads in the efficiency denominator. The bench reads 2 FEUs = 8 of the 10 connectors, so 'not wired on
    this run' and 'wired but excluded as defective' are quoted separately (CLAUDE.md section 4)."""
    wiring, _, _ = pmap.parse_dream_wiring(cfg.run_config_path, cfg.DET_TYPE, cfg.DET_NAME)
    wired_conn = {n for n, _h in wiring.values()} - set(cfg.DEAD_CONNECTORS)
    wired_halves = {(n, h) for n, h in wiring.values() if n in wired_conn}
    ct = pmap.build_channel_table(cfg.run_config_path, cfg.MAP_CSV_PATH, det_type=cfg.DET_TYPE,
                                  det_name=cfg.DET_NAME, strategy='reverse', drop_connectors=cfg.DEAD_CONNECTORS,
                                  drop_channels=cfg.DEAD_CHANNELS, strategy_overrides=cfg.STRATEGY_OVERRIDES)
    live = set(ct.loc[ct['mapped'], 'channel_id']) - set(cfg.NOISY_PADS)
    n_wired = 64 * len(wired_halves)
    return dict(n_pads_total=pmap.N_PADS, n_wired=n_wired, n_live=len(live),
                n_excluded=pmap.N_PADS - len(live), excluded_fraction=round(1 - len(live) / pmap.N_PADS, 4),
                n_excluded_wired=n_wired - len(live),
                excluded_wired_fraction=round(1 - len(live) / n_wired, 4) if n_wired else None,
                connectors_read=sorted(wired_conn),
                connectors_declared_dead=sorted(set(cfg.DEAD_CONNECTORS) & {n for n, _h in wiring.values()}))


def _round(o):
    if isinstance(o, float):
        return round(o, 5)
    if isinstance(o, dict):
        return {k: _round(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_round(v) for v in o]
    return o


def main():
    key = sys.argv[1]
    cfg = qa.get_config(key)
    out = cfg.out_dir('std_qa')
    B = cfg.OUT_BASE
    sfx = cfg.product_suffix(True)
    sfx0 = cfg.product_suffix(False)
    missing, S = [], {}

    # --- 06 efficiency -------------------------------------------------------- #
    p = os.path.join(B, '06_efficiency', f'efficiency_summary{sfx}.txt')
    t = _read(p)
    if t:
        S['efficiency'] = dict(
            source=p, match_r_mm=_num(r'match radius R\s*:\s*([\d.]+)', t),
            eff_within=_num(r'within [\d.]+ mm\s*:\s*([\d.]+)%', t) / 100,
            eff_any_pad=_num(r'has_any \(fired\)\s*:\s*([\d.]+)%', t) / 100,
            rays_total=_num(r'clean M3 rays \(total\)\s*:\s*([\d,]+)', t, int),
            rays_active=_num(r'rays in active area\s*:\s*([\d,]+)', t, int),
            fired_not_reco=_num(r'fired-not-reco ([\d.]+)%', t) / 100 if 'fired-not-reco' in t else None,
            no_hit=_num(r'no-hit ([\d.]+)%', t) / 100 if 'no-hit' in t else None,
            rotation_deg=_num(r'rotation/scale\s*:\s*([\d.]+) deg', t),
            scale=_num(r'deg / ([\d.]+)', t), fit_rmse_mm=_num(r'fit RMSE ([\d.]+) mm', t),
            median_residual_mm=_num(r'median \|r\| residual\s*:\s*([\d.]+)', t),
            eff_vs_time_range=[_num(r'within ([\d.]+)-', t), _num(r'within [\d.]+-([\d.]+)%', t)])
    else:
        missing.append('06_efficiency')

    # --- 34 accidentals / pointing ------------------------------------------- #
    p = os.path.join(B, '34_clustering_matching', 'summary.txt')
    t = _read(p)
    if t:
        m = re.search(r'CC20\s+CEN\s+20\.00\s+0\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)', t)
        S['accidentals'] = dict(source=p, n=int(m.group(1)), eff=float(m.group(2)) / 100,
                                accidental_rate=float(m.group(4)) / 100, eff_corrected=float(m.group(5)) / 100) \
            if m else dict(source=p)
        S['pointing_sigma_mm'] = _num(r'pointing sigma used for TILE matching: ([\d.]+)', t)
        S['alignment_robust'] = dict(source=p, plane_z=_num(r'robust alignment: z = ([\d.]+)', t),
                                     scale=_num(r'robust alignment: z = [\d.]+ mm \(config [\d.]+\), scale ([\d.]+)', t))
    else:
        missing.append('34_clustering_matching (accidental subtraction, pointing)')

    # --- 12 validation --------------------------------------------------------- #
    p = os.path.join(B, '12_validation', f'validation_summary{sfx}.txt')
    t = _read(p)
    if t:
        S['validation'] = dict(source=p, n_flags=_num(r'(\d+)/\d+ tests FLAG', t, int),
                               n_tests=_num(r'\d+/(\d+) tests FLAG', t, int),
                               core_sigma_mm=[_num(r'core σ = \(([\d.]+),', t), _num(r'core σ = \([\d.]+, ([\d.]+)\)', t)],
                               flags=re.findall(r'^ {2}(\S.*?\S) {2,}FLAG {2,}', t, re.M))
    else:
        missing.append('12_validation')

    # --- 07 sparks, 09 pedestals, 05 occupancy ------------------------------------ #
    p = os.path.join(B, '07_hv_spark_qa', f'spark_qa_summary{sfx0}.txt')
    t = _read(p)
    if t:
        S['sparks'] = dict(source=p, run_h=_num(r'run duration\s*:\s*([\d.]+) h', t),
                           n=_num(r'sparks detected\s*:\s*(\d+)', t, int),
                           per_h=_num(r'\(([\d.]+) / h\)', t),
                           vetoed_fraction=_num(r'vetoed live-time\s*:\s*\d+ s \(([\d.]+)%', t) / 100
                           if 'vetoed live-time' in t else None,
                           peak_imon_uA=_num(r'peak imon \(max\)\s*:\s*([\d.]+)', t))
    else:
        missing.append('07_hv_spark_qa')
    p = os.path.join(B, '09_pedestal_qa', f'pedestal_qa_summary{sfx0}.txt')
    t = _read(p)
    if t:
        S['pedestal'] = dict(source=p, rms_median=_num(r'median ([\d.]+), 90pct', t),
                             rms_p90=_num(r'90pct ([\d.]+)', t), rms_max=_num(r'max ([\d.]+) ADC', t),
                             threshold_median=_num(r'5\*RMS\s*:\s*median ([\d.]+)', t),
                             n_noisy=_num(r'low-RMS \(noisy\) channels\s*:\s*(\d+)', t, int),
                             n_inflated=_num(r'inflated-RMS channels\s*:\s*(\d+)', t, int))
    else:
        missing.append('09_pedestal_qa (needs hits_root/)')
    p = os.path.join(B, '05_detector_deep_qa', f'deep_qa_summary{sfx}.txt')
    t = _read(p)
    if t:
        S['occupancy'] = dict(source=p, hits_per_event=_num(r'\(([\d.]+) hits/event\)', t),
                              frac_gt10_pads=_num(r'events with >10 pads: ([\d.]+)%', t) / 100
                              if 'events with >10 pads' in t else None,
                              dropouts=('no dropouts' not in t))
    else:
        missing.append('05_detector_deep_qa')

    # --- census + attribution -------------------------------------------------------- #
    p = os.path.join(B, 'std_census', 'summary.json')
    if os.path.isfile(p):
        c = json.load(open(p))
        S['census'] = dict(source=p, status=c.get('status'), counts=c['counts'],
                           n_wired_pads=c['n_wired_pads'], dead_connectors=c['dead_connectors'],
                           n_dead_channels=c['n_dead_channels'], n_shorted_groups=c['n_shorted_groups'],
                           strategy_overrides=c['strategy_overrides'], cabling_moved=c['cabling_moved'],
                           hot_pads=c['noisy_pads'], weak_pads=c['weak_pads_kept'], alignment=c['alignment'],
                           defects_proposed=os.path.join(B, 'std_census', 'defects_proposed.json'),
                           compare_config=os.path.join(B, 'std_census', 'compare_config.txt'))
        pa = os.path.join(B, 'std_census', 'attribution.json')
        if os.path.isfile(pa):
            at = json.load(open(pa))
            S['attribution'] = dict(source=pa, counts=at['counts'],
                                    halves=[dict(dream=f'FEU {h["feu"]} conn {h["dream_conn"]}', wired=h['wired'],
                                                 verdict=h['verdict'], attribution=h['attribution'])
                                            for h in at['halves']],
                                    shorted=at['shorted'])
        else:
            missing.append('std_bench_channels (bench / chamber attribution)')
    else:
        missing.append('std_census')

    # --- figures ------------------------------------------------------------------------ #
    figs = {}
    for name, pat in [('census', 'std_census/census.png'),
                      ('efficiency_map', f'06_efficiency/efficiency_map_sliding{sfx}.png'),
                      ('efficiency_pads', f'06_efficiency/map_within_20mm{sfx}.png'),
                      ('efficiency_vs_time', f'06_efficiency/efficiency_vs_time{sfx0}.png'),
                      ('hitmap', f'05_detector_deep_qa/*hitmap*{sfx}.png'),
                      ('map_validation', f'02_map_validation/*{sfx}.png'),
                      ('timing_map', '19_timing_surface/*.png'),
                      ('sparks', f'07_hv_spark_qa/*{sfx0}.png'),
                      ('pedestal', f'09_pedestal_qa/*{sfx0}.png'),
                      ('validation', f'12_validation/*{sfx}.png'),
                      ('loss_breakdown', '27_loss_breakdown/*.png'),
                      ('pillar_lattice', '41_pillar_lattice/*.png'),
                      ('drift_gap_map', '49_deform_decomposition/*.png')]:
        g = sorted(glob.glob(os.path.join(B, pat)))
        if g:
            figs[name] = g[0] if name != 'map_validation' else g[:3]
    S['figures'] = figs
    pdfs = sorted(glob.glob(os.path.join(os.path.dirname(B), '*final_qa*.pdf'))) + \
        sorted(glob.glob(os.path.join(os.path.dirname(os.path.dirname(B)), f'{cfg.RUN}*final_qa*.pdf')))
    S['reports'] = pdfs

    try:
        den = pads_in_denominator(cfg)
    except Exception as e:                         # noqa: BLE001
        den = dict(error=str(e))

    # --- flags (provisional) ---------------------------------------------------------- #
    flags = []
    eff = S.get('efficiency', {}).get('eff_within')
    if eff is not None and eff < FLAG_RULES['eff_live_min']:
        flags.append(f'live-area efficiency {eff:.1%} < {FLAG_RULES["eff_live_min"]:.0%}')
    if (den.get('excluded_wired_fraction') or 0) > FLAG_RULES['excluded_pads_max']:
        flags.append(f'{den["n_excluded_wired"]} of {den["n_wired"]} read-out pads excluded as defective')
    att = S.get('attribution', {}).get('counts', {})
    ch_def = att.get('chamber', 0) + att.get('open', 0) + att.get('bench+chamber', 0)
    if S.get('census') and ch_def > FLAG_RULES['chamber_defect_pads_max'] * S['census']['n_wired_pads']:
        flags.append(f'{ch_def} defective pads not attributed to the bench')
    if S.get('validation', {}).get('n_flags', 0) and S['validation']['n_flags'] > FLAG_RULES['validation_flags_max']:
        flags.append(f'{S["validation"]["n_flags"]} validation FLAG(s)')
    sp = S.get('sparks', {}).get('per_h')
    if sp is not None and sp > FLAG_RULES['sparks_per_h_max']:
        flags.append(f'{sp:.1f} sparks / h')
    pr = S.get('pedestal', {}).get('rms_median')
    if pr is not None and pr > FLAG_RULES['ped_rms_median_max']:
        flags.append(f'pedestal RMS median {pr:.1f} ADC')
    if S.get('census', {}).get('status', 'ok') != 'ok':
        flags.append('census without alignment (chamber not responding?)')

    rec = dict(schema=SCHEMA, made=time.strftime('%Y-%m-%d %H:%M'), code=git_state(),
               run_key=cfg.KEY, det=cfg.DET_TAG, det_name=cfg.DET_NAME, run=cfg.RUN, sub_run=cfg.SUB_RUN,
               out_base=B, operating_point=operating_point(cfg), settings=settings(cfg),
               denominator=den, **S, flags=flags, flag_rules=FLAG_RULES, missing=missing)
    # Acceptance from the chambers measured so far (detector_db/acceptance.json, `p2db.py derive-limits`): a flag is a
    # quantity worse than every reference chamber. The provisional FLAG_RULES above are the fallback without that file.
    acc_path = os.path.join(qa.REPO_ROOT, 'detector_db', 'acceptance.json')
    if os.path.isfile(acc_path):
        sys.path.insert(0, os.path.join(qa.REPO_ROOT, 'detector_db'))
        import p2db
        ev = p2db.evaluate(rec, json.load(open(acc_path))) or {}
        flags = [f for f in flags if f.startswith('census without')]
        for m, v in ev.items():
            if v['level'] == 'attention':
                flags.append(f'{p2db.METRICS[m][1]}: {v["value"]:.4g} worse than every reference chamber '
                             f'(worst {v["worst"]:.4g}, median {v["median"]:.4g})')
        rec.update(flags=flags, flag_rules=dict(source=acc_path, refs=json.load(open(acc_path))['refs']),
                   acceptance=ev)
    rec['verdict'] = ('incomplete' if 'std_census' in missing or '06_efficiency' in missing
                      else ('attention' if flags else 'ok'))
    with open(os.path.join(out, 'qa_summary.json'), 'w') as f:
        json.dump(_round(rec), f, indent=1, default=lambda o: o.item() if isinstance(o, np.generic) else str(o))
    print(f'[std_qa] {cfg.KEY}: verdict {rec["verdict"]}; flags {flags or "-"}; missing {missing or "-"}')
    print(f'[std_qa] -> {out}/qa_summary.json')


if __name__ == '__main__':
    main()
