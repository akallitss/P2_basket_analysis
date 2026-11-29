#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""CERN page "det2 with VMM and with DREAM: where the missed muons go" (29 Nov 2026).

Reads breakdown/results.json (+ results_det5.json) of det2_audit_breakdown.py and the fig_*.png of
det2_audit_figures.py, copies the figures into <page>_files/ and writes the page (unlisted). Numbers that only
exist in the audit text (cosmic_vmm_analysis/AUDIT_det2_vmm_missed_muons_20261129.md) are quoted from it.

Usage: det2_vmm_audit_page.py RESULTS_DIR OUT_HTML
"""
import argparse
import json
import os
import shutil

FIGS = ['fig_budget.png', 'fig_dream_tail.png', 'fig_spectrum.png', 'fig_angle.png', 'fig_closure.png', 'fig_pads.png',
        'fig_det5.png']
STAND_NOTE = '2026-11-19-where-do-the-missed-muons-go-the-vmm-cosmic-stand-step-by-step.html'
BENCH_NOTE = '../2026-11-26-chasing-det2s-lost-muons-a-cosmic-bench-efficiency-investigation.html'
DEFORM_NOTE = '../2026-11-27-how-det2-is-bent-reading-a-detectors-shape-from-its-pulses.html'
TITLE = 'det2 with VMM and with DREAM: where the missed muons go'
DESC = ('The same chamber on the VMM cosmic stand (19-22 Nov) and on the DREAM bench (24-25 Nov): 13.8 % of the stand '
        'muons leave no hit; 4.1 points are the chamber, 7.2 the VMM threshold cutting its low pulse-height tail, 1.1 six '
        'bad VMM channels, 0.7 dead time and timing, 0.7 not attributed. The VMM adds no loss of its own beyond its '
        'threshold.')


def p(x, d=1):
    return f'{100 * x:.{d}f}'


def fig(base, name, cap):
    return (f'<figure><a href="{base}/{name}"><img src="{base}/{name}" alt="{cap.split(".")[0]}" style="max-width:100%;height:auto"></a>'
            f'<figcaption>{cap}</figcaption></figure>')


def body(R, R5, base):
    bud = R['budget']
    tot = bud[-1]['value']
    b_ch, b_thr, b_pad = bud[0]['value'], bud[1]['value'], bud[2]['value']
    b_dead, b_chain, b_hv, b_win, b_rest = (bud[i]['value'] for i in range(3, 8))
    var = {v['label']: v for v in R['budget_variants']}
    r_lo = var['measured edges, lever - 8 ADC']['rest']
    r_hi = var['measured edges, lever - 1 ADC']['rest']
    r_24 = var['DREAM spectrum of 24 Nov (same voltages, other day)']['rest']
    cal = R['calibrations']
    x0 = cal['measured edges, pedestal = lever - 4.5 ADC']['x']
    x1 = cal['measured edges, lever - 1 ADC']['x']
    x8 = cal['measured edges, lever - 8 ADC']['x']
    xn = cal['nominal: 46 ADC, 1.07 ADC/mV x dist_mV']['x']
    mc = R['mid_classes_g6']
    tt = R['total']
    T = R['tests']
    sc, sh = R['scint'], R['shift']
    db = [d for d in R['dream_budget'] if d['sample'] == 'conn3-5']
    drows = ''.join(f'<tr><td>{d["threshold"]}</td><td><b>{d["total"]:.1f}</b></td><td>{d["small_pillars"]:.1f}</td>'
                    f'<td>{d["big_pillars"]:.2f}</td><td>{d["tail_far"]:.1f}</td><td>{d["distant"]:.2f}</td></tr>' for d in db)
    trows = ''.join(f'<tr><td>{t["tan"].strip("(]").replace(", ", " – ")}</td><td>{t["n"]:,}</td>'
                    f'<td>{t["silent"]:.1f} ± {t["err"]:.1f}</td><td>{t["pred_DREAM0"]:.1f}</td>'
                    f'<td>{t["pred"]:.1f} ± {t["dream_err"]:.1f}</td><td>{t["residual"]:+.1f}</td></tr>' for t in R['by_tan'][:7])
    crows = ''.join(f'<tr><td style="text-align:left">{c["cfg"]}</td><td>{c["n"]:,}</td><td>{c["silent"]:.1f} ± {c["err"]:.1f}</td>'
                    f'<td>{c["pred"]:.1f}</td><td>{c["residual"]:+.1f}</td></tr>' for c in R['by_cfg'])
    krows = ''.join(f'<tr><td>{k["K"]:+d}</td><td>{k["n"]}</td><td>{p(k["silent"])} ± {p(k["err"])}</td><td>{p(k["pred"])}</td></tr>'
                    .replace('<td>+0</td>', '<td>0</td>') for k in R['kscan'] if k['K'] in (-12, 0, 12, 24, 40, 64))
    g = R5['groups'] if R5 else {}
    g5 = g.get('connector 5 (chips 12, 13), all pads')
    g34 = g.get('connectors 3-4 (chips 8-11), all pads')
    det5 = ''
    if g5 and g34:
        det5 = f"""
<h2>7. A control: det5 at the same position</h2>
<p>det5 replaced det2 at P2_MID on 23 Nov, with the same VMM hybrids and the same thresholds, and it has its own DREAM long
run (9 Sep). Its signal on the stand is half of det2's in VMM units (its thicker drift gap gives more primary charge, but it runs below its mesh plateau at these
voltages), so the same thresholds sit at about 0.35 of its median signal. The same prediction, made with det5's DREAM
spectrum:</p>
<ul>
<li><b>connector 5</b> (chips 12, 13): silent {p(g5['silent'])} ± {p(g5['err'])} % against {p(g5['pred'])} % predicted;</li>
<li><b>connectors 3-4</b> (chips 8-11): {p(g34['silent'])} % against {p(g34['pred'])} %. 38 pads more than 4σ above the
prediction carry 5 points, clustered on contiguous channels. The read-out swap of 24 Nov already showed that this loss
stays with det5 (its Kapton adaptation card), not with the electronics.</li>
</ul>
{fig(base, 'fig_det5.png', 'det5 on the stand against its own DREAM spectrum cut at the VMM thresholds, per VMM chip. Where the contacts are good (chips 12, 13) the prediction holds; on chips 8-10 det5 loses muons on specific pads.')}
<p>So the MID position and its electronics do not lose muons by themselves: where the chamber's contacts are good, the
DREAM spectrum cut at the threshold is the whole story for a second chamber too.</p>"""

    return f"""
<div class="callout ok"><p><b>In one paragraph.</b> On the VMM cosmic stand {p(tot)} % of the tagged muons crossing det2
leave no hit in it. Measuring the same chamber two days later on the DREAM bench, which records every waveform down to
2.5 % of the median muon signal, splits this into <b>{p(b_ch)} points</b> that DREAM misses too (the chamber: pillars and a
zero-signal floor), <b>{p(b_thr)} points</b> of real but small pulses that fall below the VMM threshold (which sits at
{x0:.2f} of the median signal), <b>{p(b_pad)}</b> on six bad VMM channels, <b>{p(b_dead + b_chain + b_hv + b_win)}</b> of
dead time, chain losses and timing, and <b>{p(b_rest)}</b> not attributed ({100 * r_lo:+.1f} … {100 * r_hi:+.1f} for the
pedestal uncertainty). <b>The VMM adds no loss mechanism of its own beyond its threshold and a handful of bad
channels.</b></p></div>

{fig(base, 'fig_budget.png', f'Where the {p(tot)} % silent muons of det2 on the VMM stand go (REF, gain 3 and gain 6 settings, {mc["n"]:,} tested muons, weekend 19-22 Nov).')}

<h2>1. The question</h2>
<p>det2 sat at P2_MID of the VMM cosmic stand until 23 Nov, where about 14 % of the muons tagged by the two outer chambers
left no hit in it. The 20 Nov analysis of the stand (<a href="{STAND_NOTE}">where do the missed muons go</a>) could explain
only 3-5 points of that as a threshold tail and left 8-10 points as "no signal at all, not explained". Was the VMM
itself losing muons?</p>
<p>The chamber then moved to the DREAM cosmic bench (24-25 Nov, 430 / 730 V as on the stand), where it is now well
understood: a 0.7 mm tracker, every waveform recorded, the small pillars measured on a 3.0 mm lattice, the drift gap
mapped (<a href="{BENCH_NOTE}">bench efficiency</a>, <a href="{DEFORM_NOTE}">deformation</a>). That gives what the stand
could not: the pulse height each muon really leaves in this chamber, including the small ones below the VMM threshold.</p>

<h2>2. Putting the two read-outs on one scale</h2>
<p>A VMM pulse height and a DREAM pulse height are not comparable as numbers. Two things make them comparable:</p>
<ol>
<li><b>Divide by the local signal.</b> det2's gain varies by 33 % rms over connectors 3-5, and the stand and the bench
illuminate the pads differently. Every pulse height is expressed as a fraction <i>z</i> of the median muon signal of
its own pad (median of the found DREAM muons within 14 mm). Without this the two spectra do not even have the same
shape, and a fit of "scale + pedestal + missing fraction" on raw spectra invents a missing fraction of 12 % at all
pulse heights.</li>
<li><b>Measure where the threshold really is.</b> The VMM threshold in charge is threshold − pedestal. The pedestal was
taken as 40 ADC before; it is not. The noise spike at the bottom of each channel's spectrum marks its threshold edge,
and it moves linearly with the set threshold over the 3-5 Nov scan and the four gain settings. Sliding the edge back by
the set distance gives a pedestal per channel (chip medians 41-52 ADC), and the only direct pedestal measurement
(pulser-triggered neighbour read-out, 16 Nov, chips 2 and 3) says the true value is about 4.5 ADC lower still.</li>
</ol>
<p>Result: <b>the P2_MID threshold is at {x0:.2f} of the median recorded muon signal</b> ({x1:.2f} – {x8:.2f} over the
pedestal range), the same at gain 3, 4.5 and 6, because the thresholds are set by the noise and the noise grows with the
gain like the signal. The earlier 0.11 assumed pedestal 40. DREAM's own hit rule sits at 0.025.</p>
<p>A check that uses the VMM alone: applying the per-channel thresholds of one configuration to the muons recorded in
another predicts its silent share to within 1.5 points for every gain-3 and gain-6 configuration; thresholds 1.3 or 1.6
times higher would overshoot by 2-5 points.</p>

<h2>3. What DREAM sees below the VMM threshold</h2>
<p>Take the 13,711 bench tracks on connectors 3-5 (the stand's chips 8-13) and ask, for each, the largest pad pulse in
the event, however small. Then raise the threshold:</p>
<div class="tablewrap"><table class="a2tab">
<tr><th>threshold (fraction of the median)</th><th>lost [%]</th><th>small pillars</th><th>big pillars</th><th>low tail far from pillars</th><th>hit only far from the track</th></tr>
{drows}</table></div>
{fig(base, 'fig_dream_tail.png', 'det2 on the DREAM bench, connectors 3-5: tracks with no pulse above the threshold, by where they cross the chamber. The small-pillar part grows fastest at low threshold (the soft ring around each pillar); the far-from-pillar tail grows at higher threshold.')}
<p>det2 has a long low tail in its pulse-height spectrum: 4 % of the tracks lie between DREAM's threshold and 11 % of
the median, 9 % below 20 %. About half of it is the <b>soft edge of the small pillars</b>: within 0.5 mm of a lattice
point the median pulse is 360 ADC, at 0.5-1 mm 920, beyond 1.25 mm 1300, and the 0.5-1 mm ring is 30 % of the area on a
3 mm lattice. The other half is a <b>low charge tail far from pillars</b>, larger where the drift gap is thin and on
low-gain pads.</p>
<p>Two consequences matter for the stand. First, at 17 % of the median DREAM itself would lose about 11 % of the muons.
Second, that loss is nearly flat in angle: the pillar ring out to 1 mm is wider than the lateral spread of an inclined
track, so it hardly fades with angle. The 20 Nov argument "the VMM loss is flat in angle, so it is not the pillars" was
true at DREAM's threshold and false at the VMM's.</p>

<h2>4. The stand against the prediction</h2>
<p>For every stand muon: take the DREAM spectrum of its angle class, in units of the local median signal of the pad it
was predicted on, and read off the probability that its pulse is below that channel's threshold. Summed, this is the
predicted silent share. The six bad channels of section 5 are left out here ({tt['n']:,} muons, silent
{p(tt['silent'])} %, predicted {p(tt['pred'])} %, DREAM-sees-nothing {p(tt['pred0'])} %).</p>
{fig(base, 'fig_spectrum.png', 'Survival curves of the largest pad pulse per muon, in units of the local median signal. Above 0.55 of the median the stand (red) and the bench (blue, re-weighted to the stand angles) agree to 1-2 points; below, the VMM curve stops where its thresholds are (0.1-0.25). Right: zoom on the low end.')}
<p><b>By angle:</b></p>
<div class="tablewrap"><table class="a2tab">
<tr><th>tan θ</th><th>muons</th><th>stand: silent [%]</th><th>DREAM at its threshold [%]</th><th>DREAM cut at the VMM threshold [%]</th><th>difference</th></tr>
{trows}</table></div>
{fig(base, 'fig_angle.png', 'Silent share against track angle: the stand (red) follows the DREAM spectrum cut at the VMM thresholds (orange), 1-2 points above it; DREAM at its own threshold (blue) falls steeply with angle.')}
<p><b>By configuration</b> (gain 9 loses 2-6 points more than its thresholds predict: late hits and busy channels seen
in the earlier stand analyses; it is left out of the budget):</p>
<div class="tablewrap"><table class="a2tab">
<tr><th style="text-align:left">configuration</th><th>muons</th><th>silent [%]</th><th>predicted [%]</th><th>difference</th></tr>
{crows}</table></div>
<p><b>Against the threshold itself</b>: the global threshold scan of 3-5 Nov (offsets K in DAC counts relative to the
reference, pads without masked or blind neighbours) gives a long lever arm.</p>
<div class="tablewrap"><table class="a2tab">
<tr><th>K [DAC]</th><th>muons</th><th>stand: silent [%]</th><th>predicted from the DREAM spectrum [%]</th></tr>
{krows}</table></div>
{fig(base, 'fig_closure.png', 'Every comparison on one plot: silent on the stand against the prediction from the DREAM spectrum and the measured thresholds. The diagonal is a perfect prediction. Gain 9 (purple) is the only systematic outlier.')}
<p>The silent share follows det2's integral DREAM spectrum from 17 % to 60 % of the median with the right slope (the
K = +24 and +40 points scatter by 4-7 points either side, on a few hundred muons each). Over the weekend data a constant
offset of 1-2 points remains; it is the "not attributed" term of the budget once the pads and timing below are taken
out.</p>

<h2>5. Pads</h2>
{fig(base, 'fig_pads.png', 'Per pad: silent share on the stand (left), predicted from the DREAM spectrum (middle), and the deviation in standard deviations (right). The few dark-red pads carry the excess.')}
<p>276 pads have at least 50 muons. Against "prediction + constant" they scatter with χ²/ndf 9.2, and 1.8 once the 10
pads more than 3σ above are removed. Of these:</p>
<ul>
<li><b>VMM 10 channels 29, 43, 59, 60, 62 and VMM 11 channel 48</b>: 40-62 % silent against 7-13 % predicted. The DREAM
bench sees these pads normally, they are far from any big pillar, and four of them are bad again when det5 sits on the
same hybrid: <b>read-out side</b> (chip 10 or its adaptation card), {p(R['bad_excess']['excess_six'])} points.</li>
<li>9:56 sits on a big pillar, 9:17 and 9:49 are two of the pads shorted in pairs on the board, 9:27 is a bench
"dead-noisy" pad: chamber, together 0.2 points.</li>
<li>The other bench defects on these connectors (dead-but-noisy pads on connector 3, the dead pin row on connector 5) are
normal on the stand: they are bench cabling, not the board.</li>
</ul>

<h2>6. What the remaining difference is not</h2>
<div class="tablewrap"><table class="a2tab">
<tr><th style="text-align:left">test</th><th style="text-align:left">result</th><th>points</th></tr>
<tr><td style="text-align:left">dead time</td><td style="text-align:left">chip hit &lt; 1 µs or channel hit &lt; 10 µs before: {p(T['dead_time']['frac'])} % of the muons, {p(T['dead_time']['silent'], 0)} % of them silent</td><td>{p(b_dead, 2)}</td></tr>
<tr><td style="text-align:left">hit lost in the read-out chain</td><td style="text-align:left">the single-paddle logic pulses (constant height, random clock phase) are missing in {100 * sc['mean_loss']:.2f} % of {sc['n40']:,} recorded coincidences</td><td>{p(b_chain, 2)}</td></tr>
<tr><td style="text-align:left">hit at a wrong time</td><td style="text-align:left">hits near the prediction within ±3.2 ms, folded on the 92.16 µs frame: {sh["silent"]["peak"]} for {sh["silent"]["expected"]:.0f} expected at frame multiples, for {sh["silent"]["n"]:,} silent muons</td><td style="white-space:nowrap">&lt; 0.05</td></tr>
<tr><td style="text-align:left">HV events of the P2_MID supply</td><td style="text-align:left">{T['hv']['rate_h']:.0f} per hour; muons within 10 s after / 5 s before: {p(T['hv']['silent'])} % silent against {p(T['hv']['base'])} %</td><td>0.00</td></tr>
<tr><td style="text-align:left">hit outside the 140-310 ns window</td><td style="text-align:left">early or late hits</td><td>{p(b_win, 2)}</td></tr>
<tr><td style="text-align:left">time clustering</td><td style="text-align:left">silent after a silent muon {p(T['time_cluster']['after_silent'])} % against {p(T['time_cluster']['after_other'])} %</td><td>–</td></tr>
<tr><td style="text-align:left">frame phase</td><td style="text-align:left">P2_MID silent flat over the 92 µs frame (χ²/ndf {T['phase']['P2_MID']['chi2']:.1f})</td><td>–</td></tr>
<tr><td style="text-align:left">second particles, wrong tags</td><td style="text-align:left">silent 13.0 % with two hits in a tag chamber against 12.9 %; flat in tag pulse height</td><td>–</td></tr>
</table></div>
{det5}

<h2>8. The answer, and how firm it is</h2>
<ul>
<li><b>Is the VMM producing inefficiency?</b> Its threshold is: {p(b_thr)} of the {p(tot)} points exist only because it
discriminates at {x0:.2f} of the median signal where DREAM records down to 0.025. Six channels are bad on the read-out
side ({p(R['bad_excess']['excess_six'])} points). Dead time, chain and timing together are
{p(b_dead + b_chain + b_hv + b_win)} points. There is no sign of anything else.</li>
<li><b>Can the rest be explained?</b> Yes. {p(b_ch)} points are the chamber as DREAM sees it (small pillars, big
pillars, a zero-signal floor, hits only far from the track), and the threshold points are the chamber's own low tail,
about half pillar soft edge and half low charge tail.</li>
<li><b>In efficiency terms</b> (any in-time hit, per tested muon): 86.2 % on the stand; det2's DREAM data give 95.9 % at
DREAM's threshold and 88.7 % when cut at the VMM thresholds.</li>
</ul>
<div class="callout warn"><p><b>Two limits.</b> (1) The pdo pedestal of chips 8-13 is known to ±3.5 ADC only, and 3 ADC
moves the unattributed part by about 1 point ({100 * r_lo:+.1f} … {100 * r_hi:+.1f}); a 10-minute pulser run with
neighbour read-out, no HV, would fix it. (2) det2 itself is not the same every day: on the bench at identical voltages it
lost 2-2.5 points less at this threshold on 24 Nov than on 25 Nov. With the 24 Nov spectrum as reference the
unattributed part would be {p(r_24)} points. A difference below about 2.5 points between stand and bench is not a
measurement of the electronics.</p></div>

<h2>9. What would move det2's VMM efficiency</h2>
<ul>
<li>Every 0.01 of threshold (as a fraction of the median signal) is 0.4-0.5 points.</li>
<li>The spectrum scales with the gain, so +10 V on the mesh at the same thresholds is worth about 3 points. A higher VMM
gain setting does not help: the thresholds follow the noise and stay at the same charge.</li>
<li>At this threshold the soft edge of the small pillars costs 5-6 points on a 3 mm lattice; the pillar layout matters
more for the VMM than for DREAM.</li>
<li>A thicker drift gap moves the whole spectrum up (det5: 2 % DREAM loss, about 3 % at 0.15 of the median).</li>
</ul>

<h2>Side finding</h2>
<p>P2_IN (det3) loses muons in step with the 92.16 µs read-out frame: silent 7.8-12.8 % over the frame phase
(χ²/ndf {T['phase']['P2_IN']['chi2']:.1f}), carried by its chip 6 (14.5-26.8 %) and chips 5, 7. P2_MID and P2_OUT are flat.
Not followed up yet; it is at least 2 points of P2_IN's silent share.</p>

<h2>Where it is</h2>
<p>Repository <code>P2_basket_analysis</code>: <code>cosmic_vmm_analysis/AUDIT_det2_vmm_missed_muons_20261129.md</code>
(full audit), <code>det2_audit_*.py</code> (per-muon tables on HTCondor, calibration, breakdown, figures),
<code>cosmic_bench_analysis/59_vmm_threshold_emulation.py</code> (DREAM at a VMM-like threshold). Assumptions behind every
number: funnel cuts of the stand analysis, DREAM tracks ≥ 2 mm inside the live area with the trimmed alignment, measured
3.0 mm pillar lattice, pedestal = lever − 4.5 ADC, VMM unit per DREAM ADC k = 0.028; DREAM reference
<code>det2_long_repos</code> (25 Nov, 430 / 730 V).</p>
"""


def page(R, R5, base):
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<!-- ===== hub metadata (read by scripts/build_hub.py) ===================== -->
<title>{TITLE}</title>
<meta name="description" content="{DESC}">
<meta name="category" content="Analysis">
<meta name="keywords" content="P2,det2,VMM,DREAM,cosmic,efficiency,threshold,pillars">
<meta name="date" content="2026-11-29">
<meta name="updated" content="2026-11-29">
<meta name="visibility" content="unlisted">
<!-- ======================================================================= -->
<link rel="stylesheet" href="../../assets/site.css">
<style>
  .a2tab td, .a2tab th {{ text-align: center; }}
  .tablewrap {{ overflow-x: auto; }}
  figcaption {{ font-size: 0.9em; color: var(--fg-faint); }}
</style>
</head>
<body>
<header class="site-header"><div class="wrap">
  <a class="brand" href="../../">Alexandra Kallitsopoulou</a>
  <nav class="nav"><a href="../../">Home</a><a href="../../notes/">Notes</a></nav>
</div></header>

<main class="wrap">
  <article>
    <header class="note-header">
      <h1>{TITLE}</h1>
      <p class="muted">{DESC}</p>
      <div class="meta-row">
        <span class="pill">Analysis</span>
        <time datetime="2026-11-29">2026-11-29</time>
        <span class="faint">P2, det2, VMM, DREAM, cosmic stand, efficiency</span>
      </div>
    </header>

    <div class="note-body">
{body(R, R5, base)}
    </div>
  </article>
</main>

<footer class="site-footer"><div class="wrap">
  <span>Alexandra Kallitsopoulou</span>
  <span><a href="../../notes/">← all notes</a></span>
</div></footer>
</body>
</html>
"""


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('results_dir')
    ap.add_argument('out_html')
    a = ap.parse_args()
    R = json.load(open(os.path.join(a.results_dir, 'results.json')))
    p5 = os.path.join(a.results_dir, 'results_det5.json')
    R5 = json.load(open(p5)) if os.path.exists(p5) else None
    base = os.path.splitext(os.path.basename(a.out_html))[0] + '_files'
    fdir = os.path.join(os.path.dirname(os.path.abspath(a.out_html)), base)
    os.makedirs(fdir, exist_ok=True)
    for f in FIGS:
        src = os.path.join(a.results_dir, f)
        if os.path.exists(src):
            shutil.copy(src, os.path.join(fdir, f))
    open(a.out_html, 'w').write(page(R, R5, base))
    print('wrote', a.out_html, 'and', fdir)
