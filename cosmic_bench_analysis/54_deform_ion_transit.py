#!/usr/bin/env python3
"""54_deform_ion_transit.py -- how long do the ions take to cross the det2 amplification gap, and does the pulse
shape agree?  (audit open point 9; 28 Nov 2026)

RESULT ON det2 (28 Nov 2026). If the ion current is the textbook box, the November pulses give a full-gap ion
transit at 430 V of I = 130 +- 20 ns (best 106-143 ns over the shaper families that fit). Physics with the
low-field mobility gives 296 ns. They do NOT agree, and getting the electronics right makes it worse: the
documented DREAM shaper is wide and leaves even less room for the ions.
  * Physics (Garfield++ on lxplus, gas_studies/ion_transit, 20 avalanches per run). Pad current = a prompt electron
    fraction f_e = 1/lnG (0.111 at 430 V) plus an ion box of the full transit T. The box is smeared by the avalanche
    profile: the ions start 16 um above the pad, and the mean ion time is 0.456 T (the formula 1 - exp(-lnG(1-t/T))
    reproduces Garfield to 1 %). T = 296 ns for the Blanc-law mobility of the isobutane ion in Ar/iC4H10 95/5 (K0 1.65).
    The range is 259-379 ns for K0 1.3-1.9, and 395 ns for Ar+ in Ar at 116 Td (field dependence T ~ V^-0.80). Ar+
    hands its charge to isobutane within ~1 ns. The only direct Micromegas measurement at these fields (T2K gas,
    128 um, D'Ago et al., JINST 20 (2025) C04006) gives K 2.3-2.7, i.e. 188 ns for our gap, with a transit that
    LENGTHENS with voltage.
  * Shape at 430 V (24 Nov, nominal zone, T_d 118 ns). box x ion(I) x shaper fits the mean pulse to 0.2 % of the peak
    with I = 106-143 ns, chi2 16-23 for 110 dof. I = 300 ns gives chi2 7500-12300 in every family: 3-pole
    semi-Gaussian (CSA-PZC-Sallen-Key, the DREAM/AFTER architecture) with free damping, CR-RC^n, bipolar. It stays
    excluded with no drift box at all (T_d = 0: chi2 9670 against 221), so the limit does not come from the drift
    time. Loophole: a 300 ns MEAN transit fits if the transit times are spread by +-50-80 % (chi2 66-163), i.e. if
    the current is not one box. That would need ion species whose mobilities differ by 3x, or ions slowing down in
    flight; neither is expected.
  * Electronics. DREAM is the AFTER chain: PZC plus a complex-pole Sallen-Key with xi = 0.75 (1 % undershoot), and the
    AFTER datasheet defines the peaking time as 5-100 %. With that exact shape the 228 ns (5-100 %) reading of
    register 1 is wider than the pulse even with I = 0 (chi2 >= 49000). The 180 ns reading (200 ns at 0-100 %) fits
    with I = 36-85 ns, but 50x worse than the free families. Every good fit has a shaper of 150-181 ns (5-100 %).
    So the data side with the code-in-bits-[7:4] reading (180 ns, mm_dream_reconstruction) against the 228 ns of the
    audit. A long ion box is NOT hidden in the shaper, the window, the undershoot or a bipolar response.
  * Voltage dependence (mesh scan 340-430 V, no shaper model). The cross-convolution m_V x SER_430 = m_430 x SER_V
    rejects I = 0 (chi2 826 against 124). The voltage dependence fixes only a combination: centroid slope
    -12.8 +- 4.4 ns per unit ln V = -I x (0.406 p - 0.161) with T ~ V^-p. The +0.161 is the gain-driven creation
    profile and electron fraction, which the "-I/2 per ln V" reading of the audit left out. At I = 125 ns this gives
    p = 0.65 +- 0.09 (forward fits: best p = 0.6). At I = 296 ns it gives p = 0.50 +- 0.04. A 300 ns box at the
    Ar+-like p = 0.8 is excluded (cross-fit chi2 ~3400 against 124).
  * Fe55 (July). The single-pad photopeak rise is 181.3 -> 181.2 ns from 365 to 420 V (slope -3.7 +- 1.9 per ln V).
    The November response predicts 151 ns and, at I = 150 ns, p = 0.6, a slope of -33. The July pulses are slower:
    July 9 muons on the same FEU-7 board rise in 173 ns against 159 in November, and their shape gives I = 190 ns
    (T_d assumed 107 ns). So the det2 response changed between July and November (gas? the mesh leak found on
    26 Nov?), and the July-Fe55-versus-November-muon comparison of stage 46 mixes two responses.
  * Stage-49 board slope. A gap change worth one e-fold of gain shortens the ion box by 34 % and moves the mean pulse
    by -33 to -39 ns box-equivalent (I 125-150 ns, p 0.6). The emulated stage-47 T_fit moves by -43 to -75 ns. By
    voltage the same e-fold moves it by only -2 ns, consistent with the audit's -1.2. The measured -16 +- 5 ns is
    therefore 0.4-0.5 (+-0.15) of the pure-gap expectation, and 0.19 with the physics transit. "Gain map is mostly
    amplification gap" becomes WEAKER: about half the intrinsic gain variance can be gap.

Assumptions: amplification gap 150 um (Alexandra, 27 Nov); nominal-zone pads from the stage-49 map of
det2_long_repos (gap 3.6-4.4 mm, dry-gas scale); T_d(dV = 300 V) = 118 ns (stage 51 spread law, the CLAUDE.md
section-7 value), other drift points scaled by stage 51's relative drift times; Garfield gain curve (Penning r = 0.40)
for ln G(V) (slope 0.032 per V, absolute ln G 8.9 at 430 V); ion current shape from the uniform-field formula, which
Garfield++ reproduces to 1 %; event time jitter Gaussian <= 20 ns (the single-pad spread includes the trigger and is
0.16 T_d); mean pulse = sum of waveforms / sum of amplitudes, leading pad, 150-3500 ADC, not saturated, peak sample
3-27; error = bootstrap (+) 0.2 % of the peak; fit window 150-1300 ns. No lattice, alignment or guard enters
(no efficiency).

Steps (outputs in <scan run>/54_deform_ion_transit/):
  A  physics.csv          Garfield++ runs (gas_studies/ion_transit/results): T, gain, f_e, <t_ion>/T, profile
  B  mean_pulses.npz      nominal-zone mean pulses of the mesh scan (340-430 V) and drift scan (dV 50-525 V)
     centroid.csv         centroid vs ln V and the shaper-free constraint on I x p
  C  crossfit_Ip.csv      shaper-free mesh-scan cross-convolution chi2 over (I, p)
  D  shape_fits.csv       forward fits box(T_d) x ion(I, lnG) x shaper: 430 V alone, mesh scan for p, mesh + drift
  E  fe55.csv             July Fe55 photopeak rise vs mesh V (stage-46 fe55_events.pkl) with the model predictions
  F  july9.csv            July 9 det2 mesh scan 395-430 V (FEU 7, nominal pads; decoded files; cached in july9/)
  G  stage49.csv          expected stage-47 T_fit shift per e-fold of gain via gap and via voltage
     ion_transit.png, summary.txt

Usage: python3 54_deform_ion_transit.py [scan_key=det2_initial2] [--workers 6] [--quick] [--no-july] [--refit] [--rebuild]
       (C and D are cached in crossfit_Ip.csv / shape_fits.csv; --refit redoes them, --rebuild also the mean pulses)
       Garfield++ inputs: gas_studies/ion_transit/run_lxplus.sh launch|status|fetch (11 runs, 20 avalanches, 15 min)
Runtime: about 20 min with 6 workers (forward fits), plus 10 min the first time for the July extraction.
"""
import glob
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import signal
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p2_qa_config as qa        # noqa: E402
import p2_deform as pdf          # noqa: E402

REPO = os.path.dirname(HERE)
GARF = os.path.join(REPO, 'gas_studies', 'ion_transit', 'results')
RNG = np.random.default_rng(20261128)
GAP_UM = 150.0
TD300 = 118.0                    # ns, nominal zone, dV = 300 V (stage 51 spread law)
DLNG_DGAP = -0.029               # per um at 430 V (audit section 5, Magboltz)
ZONE = (3.6, 4.4)
DT = 1.0
TF = np.arange(0, 3000, DT)
TG = np.arange(100.0, 1900.0, 10.0)
FIT = (TG >= 150) & (TG <= 1300)
FLOOR = 0.002
MESH_V = [340, 350, 360, 370, 380, 390, 400, 410, 420, 430]


# ============================================================================================ model
_SHAPES = {}


def _unit_shape(kind, a, b):
    """impulse response (peak 1 at x = 1) of a shaper family; x in units of the 0-100 % peaking time."""
    key = (kind, a, b)
    if key in _SHAPES:
        return _SHAPES[key]
    x = np.arange(0, 12.0, 0.002)
    if kind == 'gamma':                                  # CR-RC^n, n = a
        y = (x * a) ** a * np.exp(-x * a)
        xs = x
    elif kind == 'aget':                                 # exp(-3z) z^3 sin z (T2K/AFTER parametrisation)
        z = x * 1.16645; y = np.exp(-3 * z) * z ** 3 * np.sin(z); xs = x
    else:
        xs = x * 10
        if kind == 'sk3':                                # PZC real pole (rho tau) x complex pair (tau, Q): DREAM/AFTER
            den = np.polymul([a, 1.0], [1.0, 1.0 / b, 1.0]); num = [1.0]
        elif kind == 'sk3cr':                            # the same with an extra CR (tau_c = a tau): bipolar
            den = np.polymul(np.polymul([1.0, 1.0], [1.0, 1.0 / b, 1.0]), [a, 1.0]); num = [a, 0.0]
        else:
            raise ValueError(kind)
        _, y = signal.impulse((num, den), T=xs)
        y = np.asarray(y)
    k = int(np.argmax(y)); y = y / y[k]
    out = (xs / xs[k], y)
    if len(_SHAPES) < 20000:
        _SHAPES[key] = out
    return out


def shaper(tp, kind='gamma', a=4.0, b=0.6, u=0.0, tau_u=1000.0):
    xs, ys = _unit_shape(kind, float(a), float(b))
    h = np.interp(TF / tp, xs, ys, right=0.0)
    if u != 0.0:                                         # slow residual undershoot (CSA decay / PZ)
        h = h - u * (1 - np.exp(-TF / tp)) * np.exp(-TF / tau_u)
    return h


def ion_current(I, lnG):
    """pad current of one avalanche's ions: i(t) ~ 1 - exp(-lnG (1 - t/I)), 0 < t < I (uniform field), unit area."""
    n = max(int(round(I / DT)), 1)
    s = (np.arange(n) + 0.5) / n
    c = 1 - np.exp(-lnG * (1 - s))
    return c / c.sum()


def ser(I, lnG, W=0.0):
    """single-avalanche pad current; W > 0 spreads the transit uniformly over I (1 +- W) (loophole test)."""
    c = np.zeros(len(TF))
    if I < 0.5:
        c[0] = 1.0
        return c
    fe = 1.0 / lnG
    c[0] = fe
    Ts = [I] if W <= 0 else np.linspace(I * (1 - W), I * (1 + W), 15)
    for T in Ts:
        ic = ion_current(T, lnG); c[:len(ic)] += (1 - fe) * ic / len(Ts)
    return c


def boxk(T):
    n = max(int(round(T / DT)), 1)
    return np.ones(n) / n


def fconv(a, b):
    n = len(TF); m = 1 << int(np.ceil(np.log2(n + len(b))))
    return np.fft.irfft(np.fft.rfft(a, m) * np.fft.rfft(b, m), m)[:n]


def response(I, lnG, h, Td=0.0, sig=0.0, bin10=True, W=0.0):
    y = fconv(ser(I, lnG, W), h)
    if Td > 0.5:
        y = fconv(y, boxk(Td))
    if bin10:
        y = fconv(y, boxk(10.0))
    if sig >= 0.5:
        x = np.arange(-int(4 * sig), int(4 * sig) + 1) * DT
        g = np.exp(-0.5 * (x / sig) ** 2); y = np.convolve(y, g / g.sum(), mode='same')
    return y


def on_grid(y, t0, tg=TG):
    return np.interp(tg - t0, TF, y, left=0.0, right=y[-1])


def sampled_rise(y, nphase=12, ts=60.0, frac=0.3):
    """parabola peak - 30 % leading edge (linear interpolation) on 60 ns samples, as the analyzers, phase-averaged."""
    out = []
    for ph in np.arange(nphase) * ts / nphase:
        tt = np.arange(0, 32) * ts + ph
        w = np.interp(tt, TF, y, left=0.0, right=0.0)
        i = int(np.argmax(w))
        if i < 1 or i > 30:
            continue
        y1, y2, y3 = w[i - 1], w[i], w[i + 1]
        den = y1 - 2 * y2 + y3
        off = float(np.clip(0.5 * (y1 - y3) / den if abs(den) > 1e-12 else 0.0, -1, 1))
        amp = y2 - 0.25 * (y1 - y3) * off
        lev = frac * amp; j = i
        while j > 0 and w[j] > lev:
            j -= 1
        out.append(tt[i] + off * ts - (tt[j] + (lev - w[j]) / (w[j + 1] - w[j]) * ts))
    return float(np.mean(out))


def t5_100(h):
    i = int(np.argmax(h))
    return TF[i] - TF[int(np.argmax(h > 0.05 * h[i]))]


# ============================================================================================ A. physics
def physics():
    rows = []
    for f in sorted(glob.glob(os.path.join(GARF, '*_signal.csv'))):
        k = os.path.basename(f)[:-11]
        s = pd.read_csv(f); g = pd.read_csv(os.path.join(GARF, k + '_gain.csv'))
        meta = dict(l.split(None, 1) for l in open(os.path.join(GARF, k + '_meta.txt')))
        y0 = pd.read_csv(os.path.join(GARF, k + '_ion_start.csv')).y_um
        T = float(meta['gap_cm']) / float(meta['vion_cm_ns'])
        ie = -s.i_electron.to_numpy(); ii = -s.i_ion.to_numpy(); t = s.t_ns.to_numpy()
        G = g['ne'].mean(); L = np.log(G)
        sg = (np.arange(10000) + 0.5) / 1e4; c = 1 - np.exp(-L * (1 - sg))
        rows.append(dict(run=k, mobility=k.split('_')[0], V=float(meta['V']), E_Vcm=float(meta['E_Vcm']),
                         K_293K=float(meta['mobility_cm2_Vs']), T_full=T, gain=G, lnG=L, n_aval=len(g),
                         f_e=ie.sum() / (ie.sum() + ii.sum()), t_ion_mean=(t * ii).sum() / ii.sum(),
                         t_ion_over_T=(t * ii).sum() / ii.sum() / T, analytic_over_T=(sg * c).sum() / c.sum(),
                         t90=t[np.searchsorted(np.cumsum(ii) / ii.sum(), 0.9)], y_ion_um=y0.mean(), inv_alpha_um=GAP_UM / L))
    return pd.DataFrame(rows)


# ============================================================================================ B. mean pulses
def mean_pulse(wf, ftst, amp):
    tb = ((np.arange(32)[None, :] * 60 + ftst[:, None] * 10) // 10).astype(int)
    nb = 32 * 6 + 6
    num = np.bincount(tb.ravel(), weights=wf.ravel(), minlength=nb)
    den = np.bincount(tb.ravel(), weights=np.repeat(amp, 32), minlength=nb)
    m = num / np.where(den > 0, den, np.nan); ok = np.isfinite(m)
    return np.interp(TG, (np.arange(nb) * 10.0)[ok], m[ok])


def mp_boot(wf, ftst, amp, nb=100):
    m = mean_pulse(wf, ftst, amp)
    B = [mean_pulse(wf[i], ftst[i], amp[i]) for i in (RNG.integers(0, len(amp), len(amp)) for _ in range(nb))]
    return m, np.std(B, 0), len(amp)


def leading_pulses(d, gap):
    """nominal-zone leading pad per event of one stage-51 sub-run cache."""
    R = pd.read_pickle(d + '/wf_table.pkl'); WF = np.load(d + '/wf.npy')
    F = pdf.features(WF, R.ftst.to_numpy())
    R['amp'] = F.amp.to_numpy(); R['imax'] = F.imax.to_numpy(); R['rise'] = F.rise.to_numpy()
    R['row'] = np.arange(len(R)); R['gap'] = gap.reindex(R.channel_id.to_numpy()).to_numpy()
    h = R[R.is_hit & R.good & ~R.saturated].sort_values('amp', ascending=False).drop_duplicates('eventId')
    s = h[(h.amp > 150) & (h.amp < 3500) & (h.imax >= 3) & (h.imax <= 27) & (h.gap >= ZONE[0]) & (h.gap < ZONE[1])]
    return WF[s.row.to_numpy()].astype(np.float32), s.ftst.to_numpy(), s.amp.to_numpy(), s.rise.to_numpy()


def build_mean_pulses(d51, gap, out, rebuild=False):
    f = os.path.join(out, 'mean_pulses.npz')
    if os.path.isfile(f) and not rebuild:
        z = np.load(f, allow_pickle=True)
        return z['mesh'].item(), z['drift'].item(), z['rise'].item()
    C = {}
    for d in sorted(glob.glob(os.path.join(d51, '*_det2_*'))):
        a, b = map(int, os.path.basename(d).split('_')[-2:])
        C[os.path.basename(d)] = (a, b) + leading_pulses(d, gap)
        print('  pulses', os.path.basename(d), len(C[os.path.basename(d)][4]), flush=True)

    def pool(names, amp=None):
        wf = np.concatenate([C[n][2] for n in names]); ft = np.concatenate([C[n][3] for n in names])
        am = np.concatenate([C[n][4] for n in names]); ri = np.concatenate([C[n][5] for n in names])
        k = np.ones(len(am), bool) if amp is None else (am >= amp[0]) & (am < amp[1])
        return wf[k], ft[k], am[k], ri[k]
    mesh, drift, rise = {}, {}, {}
    nm430 = ['alignment_det2_430_730', 'drift_scan_det2_430_730']
    for amp in [None, (250, 700)]:
        for V in MESH_V:
            names = nm430 if V == 430 else [f'mesh_scan_det2_{V}_{V + 300}']
            wf, ft, am, ri = pool(names, amp)
            mesh[(amp, V)] = mp_boot(wf, ft, am)
            if amp is None:
                rise[V] = (np.nanmedian(ri), 1.2533 * np.nanstd(ri) / np.sqrt(len(ri)))
    for n_ in C:
        if n_.startswith('drift_scan'):
            a, b = C[n_][:2]; dv = b - a
            if dv < 50 or dv == 300:
                continue
            wf, ft, am, _ = pool([n_])
            drift[dv] = mp_boot(wf, ft, am, nb=50)
    np.savez(f, mesh=mesh, drift=drift, rise=rise, allow_pickle=True)
    return mesh, drift, rise


def centroid(m, lo=150, hi=1000):
    k = (TG >= lo) & (TG <= hi)
    return np.sum(TG[k] * m[k]) / np.sum(m[k])


def fwhm(t, y):
    i = int(np.argmax(y)); h = y[i] / 2
    l = np.flatnonzero(y[:i] < h)[-1]; r = np.flatnonzero(y[i:] < h)[0] + i
    return np.interp(h, [y[r], y[r - 1]], [t[r], t[r - 1]]) - np.interp(h, [y[l], y[l + 1]], [t[l], t[l + 1]])


# ============================================================================================ fits
class Ctx:
    """shared fit context (set once per worker)."""
    mesh = drift = lng = dtrel = None


def lng_of(V):
    return float(np.interp(V, Ctx.lng[0], Ctx.lng[1]))


def datasets(which, amp=None):
    S = []
    if which in ('single', 'mesh', 'joint'):
        for V in ([430] if which == 'single' else MESH_V):
            m, e, n = Ctx.mesh[(amp, V)]
            S.append(dict(kind='mesh', V=V, Td=TD300, m=m, e=np.hypot(e, FLOOR)))
    if which == 'joint':
        for dv in sorted(Ctx.drift):
            m, e, n = Ctx.drift[dv]
            S.append(dict(kind='drift', V=430, Td=TD300 * Ctx.dtrel[dv], m=m, e=np.hypot(e, FLOOR)))
    return S


PNAMES = ['tp', 'a', 'b', 'u', 'tau_u', 'sig', 't0']
DEF = dict(tp=200.0, a=4.0, b=0.7, u=0.01, tau_u=1500.0, sig=8.0, t0=200.0)
LO = dict(tp=40, a=1.0, b=0.3, u=-0.05, tau_u=500, sig=0, t0=0)
HI = dict(tp=600, a=12.0, b=3.0, u=0.3, tau_u=20000, sig=20, t0=450)


def fit(S, I430, kind, fix=None, p=0.85, W=0.0):
    fix = dict(fix or {})
    if kind == 'gamma':
        fix.setdefault('b', 0.0)
    lo_, hi_ = dict(LO), dict(HI)
    if kind == 'sk3cr':
        lo_['a'], hi_['a'] = 0.3, 200.0
    free = [k for k in PNAMES if k not in fix]

    def unpack(q):
        d = dict(fix); d.update(zip(free, q)); return d

    def resid(q):
        d = unpack(q)
        h = shaper(d['tp'], kind, d['a'], d['b'], d['u'], d['tau_u'])
        out = []
        for s in S:
            y = response(I430 * (430.0 / s['V']) ** p, lng_of(s['V']), h, s['Td'], d['sig'], W=W)
            g = on_grid(y, d['t0']); w = 1 / s['e'] ** 2
            A = np.sum((w * g * s['m'])[FIT]) / max(np.sum((w * g * g)[FIT]), 1e-30)
            out.append(((A * g - s['m']) / s['e'])[FIT])
        return np.concatenate(out)
    best = None
    for tp0 in ([fix['tp']] if 'tp' in fix else [120, 200, 300]):
        for a0 in ([fix['a']] if 'a' in fix else ([3.0, 6.0] if kind == 'gamma' else [0.7, 2.0])):
            p0 = dict(DEF, tp=tp0, a=a0); p0['t0'] = max(60.0, 330 - 0.6 * tp0 - 0.4 * I430)
            lo = np.array([lo_[k] for k in free]); hi = np.array([hi_[k] for k in free])
            x0 = np.clip([p0[k] for k in free], lo + 1e-6, hi - 1e-6)
            try:
                r = least_squares(resid, x0, bounds=(lo, hi), x_scale='jac', max_nfev=3000)
            except Exception:
                continue
            if best is None or r.cost < best.cost:
                best = r
    d = unpack(best.x)
    d['t5_100'] = t5_100(shaper(d['tp'], kind, d['a'], d['b']))
    return 2 * best.cost, d, len(best.fun) - len(best.x)


def _init(mesh, drift, lng, dtrel):
    Ctx.mesh, Ctx.drift, Ctx.lng, Ctx.dtrel = mesh, drift, lng, dtrel


def _job(a):
    which, amp, p, kind, lab, fx, I = a
    S = datasets('single' if which.startswith('single') else which, amp); W = 0.0
    if which == 'single_td0':
        S = [dict(x, Td=0.0) for x in S]
    elif which.startswith('single_spread'):
        W = float(which[len('single_spread'):]) / 100
    c2, d, ndf = fit(S, I, kind, dict(fx), p, W)
    return dict(set=which, amp='250-700' if amp else 'all', p=p, kind=kind, shaper=lab, I=I, chi2=c2, ndf=ndf,
                **{k: float(v) for k, v in d.items()})


# ============================================================================================ C. cross-fit
def conv_ser(m, I, lg, dt=0.0):
    tf = TF + TG[0]
    y = fconv(np.interp(tf - dt, TG, m, left=0, right=m[-1]), ser(I, lg))
    return np.interp(TG, tf, y)


def cross_chi2(mesh, I, p, amp=None, free_dt=False, Vs=MESH_V[:-1], ref=430):
    """sum over V of | A m_V (x) SER(I, lnG_ref) - m_ref (x) SER(I (ref/V)^p, lnG_V) |^2 / err^2: no shaper, no drift box."""
    m0, e0, _ = mesh[(amp, ref)]; e0 = np.hypot(e0, FLOOR); tot = 0.0; dts = {}
    for V in Vs:
        m, e, _ = mesh[(amp, V)]; e = np.hypot(e, FLOOR)
        IV = I * (ref / V) ** p
        rhs = conv_ser(m0, IV, lng_of(V)); er = conv_ser(e0, IV, lng_of(V))
        el = conv_ser(e, I, lng_of(ref))

        def r(q):
            lhs = conv_ser(m, I, lng_of(ref), q[1] if free_dt else 0.0) * q[0]
            return ((lhs - rhs) / np.sqrt((el * q[0]) ** 2 + er ** 2))[FIT]
        rr = least_squares(r, [1.0, 0.0] if free_dt else [1.0]); tot += 2 * rr.cost
        dts[V] = rr.x[1] if free_dt else 0.0
    return tot, dts


def _cross_job(a):
    I, p, amp, fd = a
    return dict(I=I, p=p, amp='250-700' if amp else 'all', free_dt=fd, chi2=cross_chi2(Ctx.mesh, I, p, amp, fd)[0])


# ============================================================================================ F. July 9 extraction
J9 = '/local/home/ak271430/Documents/PostDocSaclay/data/Cosmic_Bench/p2_det1_det2_long_run_mesh_scan_7-9-26/'
J9_SUBS = {V: f'scan_mesh_{V}V_drift_{V + 170}V' for V in range(395, 435, 5)}


def july_extract(sub, out_npz, gap, nmax=80000):
    import p2_waveforms as pw
    import p2_study_cache as sc
    ct = sc.channel_table(qa.get_config('det2_hvscan1'))
    ct = ct[ct.feu == 7].copy(); ct['gap'] = gap.reindex(ct.channel_id.to_numpy()).to_numpy()
    det = np.zeros(512, bool); det[ct.channel.to_numpy()] = True
    nom = np.zeros(512, bool); nom[ct.channel[(ct.gap >= ZONE[0]) & (ct.gap < ZONE[1])].to_numpy()] = True
    W, F = [], []; nev = 0
    for path in sorted(glob.glob(J9 + sub + '/decoded_root/*_07.root')):
        ped = pw.pedestal_from_data(path); rms = pw.noise_rms_from_data(path, ped)
        for evs, ts, ft, wf in pw.iter_decoded_events(path, step=2000):
            w = pw.subtract_common_noise(wf - ped[None, :, None]); w[:, ~det, :] = 0
            pk = w.max(2); nab = (w > 3 * rms[None, :, None]).sum(2)
            hit = (pk > 5 * rms[None, :]) & (nab >= 3) & (rms[None, :] > 0.5)
            pk2 = np.where(hit, pk, -1); ich = pk2.argmax(1); ok = pk2.max(1) > 0
            iev = np.flatnonzero(ok); ich = ich[ok]
            keep = (wf[iev, ich, :].max(1) < 4091) & nom[ich]
            W.append(w[iev[keep], ich[keep], :].astype(np.float32)); F.append(ft[iev[keep]])
            nev += len(evs)
            if nev >= nmax:
                break
        if nev >= nmax:
            break
    W = np.vstack(W); Ft = np.concatenate(F); fe = pdf.features(W, Ft)
    s = ((fe.amp > 150) & (fe.amp < 3500) & (fe.imax >= 3) & (fe.imax <= 27)).to_numpy()
    np.savez_compressed(out_npz, wf=W[s], ftst=Ft[s], amp=fe.amp.to_numpy()[s], rise=fe.rise.to_numpy()[s], nev=nev)


def _july_job(a):
    sub, f, gap = a
    if not os.path.isfile(f):
        july_extract(sub, f, gap)
    return sub


# ============================================================================================ G. stage-49 translation
def fbox(y, T):
    """y (x) box(T) / T with a continuous T (cumulative-sum interpolation), for fits of T."""
    c = np.concatenate([[0.0], np.cumsum(y) * DT]); te = np.concatenate([[TF[0] - DT / 2], TF + DT / 2])
    return (np.interp(TF, te, c) - np.interp(TF - T, te, c, left=0.0)) / T


def tfit_shift(h, I0, p, L0, lever, Tref=125.0):
    """stage-47-like T_fit (cross-convolution, free T, dt0, scale; T_ref fixed) of a pad whose gain is one e-fold
    higher, via the amplification gap (I ~ g^(1+p)) or via the mesh voltage (I ~ V^-p)."""
    if lever == 'gap':
        I1 = I0 * ((GAP_UM + 1 / DLNG_DGAP) / GAP_UM) ** (1 + p)
    else:
        dV = 1 / np.polyfit(Ctx.lng[0], Ctx.lng[1], 1)[0]
        I1 = I0 * (430.0 / (430.0 + dV)) ** p
    ref = response(I0, L0, h, Tref, bin10=False); pad = response(I1, L0 + 1, h, Tref, bin10=False)
    bp = fbox(pad, Tref)
    k = (TF > 50) & (TF < 1600)

    def r(q):
        T, dt, A = q
        return (A * np.interp(TF - dt, TF, bp, left=0) - fbox(ref, T))[k] / ref.max()
    best = None
    for T0 in (Tref - 90, Tref - 45, Tref, Tref + 45):
        rr = least_squares(r, [T0, 0.0, 1.0], bounds=([1, -150, 0.2], [500, 150, 5]), x_scale=[10.0, 5.0, 0.1])
        if best is None or rr.cost < best.cost:
            best = rr
    q = best.x
    mean = lambda I, Lg: np.sum(TF * ser(I, Lg)) / np.sum(ser(I, Lg))
    return q[0] - Tref, q[1], I1, 2 * (mean(I1, L0 + 1) - mean(I0, L0))


def fe55_table():
    cfg = qa.get_config('det2_long_repos')
    E = pd.read_pickle(cfg.out_dir('46_deform_fe55_vs_mip') + '/fe55_events.pkl')
    E = E[~E.sat_any].copy(); E['rise'] = E.tm - E.t
    rows = []
    for hv, g in E.groupby('hv'):
        h, b = np.histogram(g.q, bins=np.geomspace(100, 5000, 200)); c = np.sqrt(b[1:] * b[:-1])
        qpk = c[np.argmax(h * (c > np.median(g.q)))]
        for _ in range(5):
            qpk = g[(g.q > 0.8 * qpk) & (g.q < 1.2 * qpk)].q.median()
        s = g[(g.q > 0.85 * qpk) & (g.q < 1.15 * qpk) & (g.rise > 0) & (g.rise < 600)]
        for lab, ss in [('all', s), ('single_pad', s[s.n_nb == 0])]:
            r = ss.rise.to_numpy(); bs = [np.median(RNG.choice(r, len(r))) for _ in range(200)]
            rows.append(dict(hv=hv, sel=lab, n=len(r), q_peak=qpk, amp=ss.a.median(), rise=np.median(r), e_rise=np.std(bs)))
    return pd.DataFrame(rows)


def slope(x, y, e=None):
    x = np.asarray(x, float); y = np.asarray(y, float)
    w = None if e is None else 1 / np.asarray(e, float)
    p, cov = np.polyfit(x, y, 1, w=w, cov='unscaled' if e is not None else True)
    if e is not None:
        res = (y - np.polyval(p, x)) * w; s2 = max(1.0, np.sum(res ** 2) / max(len(x) - 2, 1))
        cov = cov * s2
    return p[0], np.sqrt(cov[0, 0])


def parab_min(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float); i = int(np.argmin(y))
    if 0 < i < len(x) - 1:
        a, b, _ = np.polyfit(x[i - 1:i + 2], y[i - 1:i + 2], 2)
        if a > 0:
            return float(np.clip(-b / (2 * a), x[i - 1], x[i + 1]))
    return float(x[i])


# ============================================================================================ main
def main():
    argv = sys.argv[1:]
    args = [a for i, a in enumerate(argv) if not a.startswith('--') and not (i > 0 and argv[i - 1] == '--workers')]
    scan_key = args[0] if args else 'det2_initial2'
    nw = int(sys.argv[sys.argv.index('--workers') + 1]) if '--workers' in sys.argv else 6
    quick = '--quick' in sys.argv
    cfg = qa.get_config(scan_key); cfg_r = qa.get_config('det2_long_repos')
    d51 = os.path.abspath(os.path.join(cfg.OUT_BASE, '..', '51_deform_scan_waveforms'))
    out = os.path.abspath(os.path.join(cfg.OUT_BASE, '..', '54_deform_ion_transit')); os.makedirs(out, exist_ok=True)
    gap = pd.read_csv(cfg_r.out_dir('49_deform_decomposition') + '/pads.csv').set_index('channel_id').gap
    L = []

    def say(s=''):
        print(s, flush=True); L.append(s)

    # ---------------------------------------------------------------- A
    P = physics(); P.to_csv(f'{out}/physics.csv', index=False)
    c = P[P.mobility == 'central'].sort_values('V')
    lng = (c.V.to_numpy(), c.lnG.to_numpy())
    a430 = P[P.V == 430].set_index('mobility')
    p_ar = np.log(P[(P.mobility == 'arplus') & (P.V == 340)].T_full.iloc[0] / a430.loc['arplus', 'T_full']) / np.log(430 / 340)
    F430 = (1 - a430.loc['central', 'f_e']) * a430.loc['central', 't_ion_over_T']
    F340 = (1 - c.f_e.iloc[0]) * c.t_ion_over_T.iloc[0]
    prof = (F430 - F340) / np.log(430 / 340)           # d[(1-f_e) <t>/T]/d ln V from the gain change alone
    say(f'54_deform_ion_transit ({scan_key}; nominal zone {ZONE[0]}-{ZONE[1]} mm of the det2_long_repos stage-49 map; '
        f'amplification gap {GAP_UM:g} um; T_d(dV 300) = {TD300:g} ns)')
    say('ASSUMPTIONS: run det2_initial2 (24 Nov 2026 mesh scan 340-430 V at dV = 300 V, drift scan dV 50-525 V at mesh 430 V, '
        'alignment run 430/730 V), plus det2_long_repos stage-46 Fe55 events (July 18, mesh 365-420 V, drift +280 V, FEU 3) and the '
        'July 9 det2 long run + mesh scan (395-430 V at dV 170 V, FEU 7). Nominal zone = pads with stage-49 drift gap 3.6-4.4 mm '
        '(dry-gas scale; the 1.11 scale factor does not enter). T_d(dV 300 V) = 118 ns (stage 51 spread law); other drift points '
        'scaled by the stage-51 relative drift times. No pillar lattice, alignment or guard enters (pulse shapes only, no '
        'efficiency; the stage-51 extraction used the series alignment only to tag track-near pads). Gas Ar/iC4H10 95/5 with '
        '~0.6 % water (not in the Garfield runs). ln G(V) from Garfield (Penning r 0.40). Ion current = uniform-field box '
        'unless stated. Event time jitter Gaussian <= 20 ns. Errors: bootstrap (+) 0.2 % of the peak.')
    say('')
    say('[A] physics: Garfield++ microscopic avalanche (Magboltz, Ar/iC4H10 95/5, Penning r 0.40, 293 K, 1 atm) and ion '
        'drift (AvalancheMC, mobility tables), parallel-plate 150 um, 20 avalanches per run')
    for _, r in P.sort_values(['mobility', 'V']).iterrows():
        say(f'   {r.run:12s} V {r.V:3.0f}  K {r.K_293K:.2f} cm2/Vs  T(full gap) {r.T_full:5.0f} ns  gain {r.gain:6.0f} (ln {r.lnG:.2f})  '
            f'f_e {r.f_e:.3f} (1/lnG {1 / r.lnG:.3f})  <t_ion> {r.t_ion_mean:5.1f} ns = {r.t_ion_over_T:.3f} T '
            f'(formula {r.analytic_over_T:.3f})  ions start {r.y_ion_um:.0f} um above the pad')
    say(f'   ion current = box of the full transit T smeared by the creation profile, 1 - exp(-lnG (1 - t/T)); Garfield and '
        f'the formula agree to 1 %. Mobilities: central = Blanc law 1/K = 0.95/K(ion,Ar) + 0.05/K(ion,iC4H10) with '
        f'K(ion,Ar) 1.79 (CO2+ in Ar 1.9(1), Deisting et al. NIM A 2016, reduced-mass scaled to m = 57) and K(C8Hn+,iC4H10) '
        f'0.65 (Garfield table, JINST 14 P04010) -> K0 1.65 (1.77 at 293 K); fast/slow ends K0 1.88 / 1.29; Ar+ in Ar '
        f'(Garfield table, field dependent: T ~ V^-{p_ar:.2f}); t2k = 2.6 cm2/Vs, the value measured in a 128 um Micromegas '
        f'(T2K gas Ar/CF4/iC4H10 95/3/2, D\'Ago et al. JINST 20 (2025) C04006: 147.8 / 149.3 / 152.7 / 161.3 ns at '
        f'350 / 360 / 370 / 380 V, i.e. the transit LENGTHENS with V there).')
    say(f'   charge transfer: Ar+ (15.8 eV) -> iC4H10 (10.6 eV) at ~1e-9 cm3/s and 1.2e18 cm-3 of isobutane takes ~1 ns; the ions '
        f'that cross the gap are isobutane fragments / C4H9+ (proton affinity of isobutene 802 kJ/mol > water 691: no '
        f'transfer to the 0.6 % water, clustering not included).')
    say(f'   PHYSICS: T(430 V) = {a430.loc["central", "T_full"]:.0f} ns (low-field Blanc), {a430.loc["fast", "T_full"]:.0f}-'
        f'{a430.loc["slow", "T_full"]:.0f} ns over the mobility range, {a430.loc["arplus", "T_full"]:.0f} ns for Ar+; '
        f'{a430.loc["t2k", "T_full"]:.0f} ns with the T2K-measured mobility. Profile/electron-fraction term: '
        f'd[(1-f_e)<t>/T]/d ln V = {prof:+.3f} (gain alone), against -{F430:.3f} p from T ~ V^-p.')

    # ---------------------------------------------------------------- B
    mesh, drift, rise_nov = build_mean_pulses(d51, gap, out, '--rebuild' in sys.argv)
    dt51 = pd.read_csv(d51 + '/drift_times.csv'); dt51 = dt51[dt51.zone == 'nominal'].drop_duplicates('dV').set_index('dV')['T']
    dtrel = {dv: dt51[dv] / dt51[300] for dv in drift}
    _init(mesh, drift, lng, dtrel)
    say('')
    say('[B] mean pulses (nominal zone, leading pad, 150-3500 ADC): n per mesh V ' +
        ' '.join(f'{V}:{mesh[(None, V)][2]}' for V in MESH_V))
    CE = []
    for amp in [None, (250, 700)]:
        for V in MESH_V:
            m = mesh[(amp, V)][0]
            CE.append(dict(amp='all' if amp is None else '250-700', V=V, centroid=centroid(m), fwhm=fwhm(TG, m), n=mesh[(amp, V)][2]))
    CE = pd.DataFrame(CE); CE.to_csv(f'{out}/centroid.csv', index=False)
    for a_ in ['all', '250-700']:
        q = CE[CE.amp == a_]
        sc_, esc = slope(np.log(q.V / 430), q.centroid)
        sf_, _ = slope(np.log(q.V / 430), q.fwhm)
        say(f'   {a_:7s}: centroid (150-1000 ns) slope {sc_:+.1f} +- {esc:.1f} ns per unit ln V, FWHM slope {sf_:+.1f}; '
            f'shaper-free constraint I x ({F430:.3f} p - {prof:.3f}) = {-sc_:.1f} +- {esc:.1f} ns -> '
            + ', '.join(f'I = {I_:.0f} ns: p = {((-sc_) / I_ + prof) / F430:.2f} +- {esc / I_ / F430:.2f}' for I_ in (125, 200, 296)))
        if a_ == 'all':
            cen_sl, cen_e = sc_, esc
    say('   (the naive -I/2 per ln V ignores that a higher gain starts the ions closer to the pad and lowers the prompt '
        f'fraction: that term is +{prof:.3f} I per unit ln V against -{F430:.3f} I for p = 1)')

    # ---------------------------------------------------------------- C
    Is_c = [0, 25, 50, 75, 100, 125, 150, 200, 250, 300, 350]
    ps_c = [1.0, 0.85, 0.6, 0.4, 0.2, 0.0, -0.5, -1.0]
    jobs = [(I, p, amp, fd) for amp in [None, (250, 700)] for fd in [False, True] for p in ps_c for I in Is_c]
    if os.path.isfile(f'{out}/crossfit_Ip.csv') and '--refit' not in sys.argv and '--rebuild' not in sys.argv:
        CX = pd.read_csv(f'{out}/crossfit_Ip.csv')
    else:
        with Pool(nw, initializer=_init, initargs=(mesh, drift, lng, dtrel)) as pool:
            CX = pd.DataFrame(pool.map(_cross_job, jobs))
        CX.to_csv(f'{out}/crossfit_Ip.csv', index=False)
    say('')
    say('[C] shaper-free cross-convolution over the mesh scan (m_V x SER(I) = m_430 x SER(I (430/V)^p), free scale; '
        f'{9 * FIT.sum()} points): chi2')
    for amp in ['all', '250-700']:
        for fd in [False, True]:
            q = CX[(CX.amp == amp) & (CX.free_dt == fd)]
            say(f'   amp {amp}, {"free delay per V" if fd else "no delay"}:   p \\ I ' + ''.join(f'{I:7d}' for I in Is_c))
            for p in ps_c:
                say(f'      {p:+5.2f}            ' + ''.join(f'{v:7.0f}' for v in q[q.p == p].sort_values('I').chi2))
    q = CX[(CX.amp == 'all') & (~CX.free_dt)]
    valley = q.loc[q.groupby('p').chi2.idxmin()].sort_values('p')
    say('   valley (best I per p, amp all, no delay): ' + ', '.join(f'p {r.p:+.2f}: I {r.I:.0f} ({r.chi2:.0f})' for _, r in valley.iterrows())
        + f';  I = 0: {q[q.I == 0].chi2.iloc[0]:.0f}')

    # ---------------------------------------------------------------- D
    doc = (('a', 1.0), ('b', 0.667))
    shp = [('sk3', 'semi-Gaussian 3-pole free', ()), ('gamma', 'CR-RC^n free', ()),
           ('sk3', 'AFTER doc (xi 0.75) tp free', doc), ('sk3', 'AFTER doc, 180 ns (5-100 %)', doc + (('tp', 200.0),)),
           ('sk3', 'AFTER doc, 228 ns (5-100 %)', doc + (('tp', 253.3),)), ('sk3cr', 'bipolar (extra CR)', ())]
    Is = [0, 50, 75, 100, 125, 150, 175, 200, 250, 300] if not quick else [0, 100, 150, 200, 300]
    jobs = [('single', None, 0.85, k, lab, fx, I) for k, lab, fx in shp for I in Is]
    ps_d = [1.0, 0.85, 0.6, 0.4, 0.2, 0.0] if not quick else [0.85, 0.4]
    jobs += [('mesh', None, p, k, lab, fx, I) for p in ps_d for k, lab, fx in shp[:2] for I in Is]
    jobs += [('joint', None, p, 'sk3', shp[0][1], (), I) for p in ([0.85, 0.6] if not quick else [0.6]) for I in [50, 100, 150, 200, 300]]
    jobs += [(w, None, 0.85, 'sk3', shp[0][1], (), I) for w in ('single_td0', 'single_spread50', 'single_spread80') for I in [150, 200, 300]]
    if os.path.isfile(f'{out}/shape_fits.csv') and '--refit' not in sys.argv and '--rebuild' not in sys.argv:
        D = pd.read_csv(f'{out}/shape_fits.csv')
        todo = [j for j in jobs if not ((D.set == j[0]) & (D.shaper == j[4]) & (D.p == j[2]) & (D.I == j[6])).any()]
        if todo:
            with Pool(nw, initializer=_init, initargs=(mesh, drift, lng, dtrel)) as pool:
                D = pd.concat([D, pd.DataFrame(pool.map(_job, todo))], ignore_index=True)
            D.to_csv(f'{out}/shape_fits.csv', index=False)
    else:
        with Pool(nw, initializer=_init, initargs=(mesh, drift, lng, dtrel)) as pool:
            D = pd.DataFrame(pool.map(_job, jobs))
        D.to_csv(f'{out}/shape_fits.csv', index=False)
    say('')
    say(f'[D] forward fits box(T_d) x [f_e delta + (1-f_e) ion(I (430/V)^p, lnG(V))] x shaper x jitter (<= 20 ns); chi2 '
        f'(errors: bootstrap (+) {FLOOR * 100:.1f} % of the peak, so chi2/ndf < 1 is normal)')
    best_single = {}
    for k, lab, fx in shp:
        q = D[(D.set == 'single') & (D.shaper == lab)].sort_values('I')
        Ib = parab_min(q.I, q.chi2); rb = q.loc[q.chi2.idxmin()]; best_single[lab] = (Ib, rb)
        say(f'   430 V alone, {lab:30s}: ' + ' '.join(f'{I:.0f}:{c2:.0f}' for I, c2 in zip(q.I, q.chi2))
            + f'  (ndf {int(q.ndf.iloc[0])}) -> I = {Ib:.0f} ns; shaper at the best point 0-100 % {rb.tp:.0f} ns, '
            f'5-100 % {rb.t5_100:.0f} ns')
    good = [v[0] for k, v in best_single.items() if v[1].chi2 < 10 * min(w[1].chi2 for w in best_single.values())]
    I_shape = np.mean(good)
    say(f'   I from the 430 V shape over the families within 10x of the best chi2: {", ".join(f"{g:.0f}" for g in good)} ns '
        f'-> I = {I_shape:.0f} ns, range {min(good):.0f}-{max(good):.0f}')
    for k, lab, fx in shp[:2]:
        for p in ps_d:
            q = D[(D.set == 'mesh') & (D.shaper == lab) & (D.p == p)].sort_values('I')
            say(f'   mesh scan, {lab:24s} p {p:+.2f}: ' + ' '.join(f'{I:.0f}:{c2:.0f}' for I, c2 in zip(q.I, q.chi2))
                + f'  -> I = {parab_min(q.I, q.chi2):.0f}')
    for w, txt in [('single_td0', 'no drift box (T_d = 0)'), ('single_spread50', 'transit spread +-50 %'),
                   ('single_spread80', 'transit spread +-80 %')]:
        q = D[D.set == w].sort_values('I')
        say(f'   430 V alone, semi-Gaussian free, {txt:24s}: ' + ' '.join(f'{I:.0f}:{c2:.0f}' for I, c2 in zip(q.I, q.chi2)))
    for p in sorted(D[D.set == 'joint'].p.unique()):
        q = D[(D.set == 'joint') & (D.p == p)].sort_values('I')
        say(f'   mesh + drift scan (T_d = 118 x stage-51 ratios), semi-Gaussian free, p {p:+.2f}: '
            + ' '.join(f'{I:.0f}:{c2:.0f}' for I, c2 in zip(q.I, q.chi2)) + f'  (ndf {int(q.ndf.iloc[0])})')

    # best responses for E-G
    def resp_row(lab, I):
        q = D[(D.set == 'single') & (D.shaper == lab)]
        return q.iloc[(q.I - I).abs().argmin()]

    # ---------------------------------------------------------------- E
    FE = fe55_table(); FE.to_csv(f'{out}/fe55.csv', index=False)
    say('')
    say('[E] Fe55 (July 18, FEU 3, 12 x 5 min, mesh 365-420 V, photopeak +-15 %, lead pad): rise = time_of_max - 30 % time')
    for sel in ['all', 'single_pad']:
        q = FE[FE.sel == sel]
        s_, e_ = slope(np.log(q.hv / 420), q.rise, q.e_rise)
        say(f'   {sel:10s}: ' + ' '.join(f'{h}:{r:.1f}' for h, r in zip(q.hv, q.rise)) + f'  slope {s_:+.1f} +- {e_:.1f} ns per ln V')
        if sel == 'single_pad':
            fe_sl, fe_e, fe420 = s_, e_, q[q.hv == 420].rise.iloc[0]
    PR = []
    for k, lab, fx in shp[:2]:
        for I in [100, 150, 200, 300]:
            r = resp_row(lab, I); h = shaper(r.tp, k, r.a, r.b, r.u, r.tau_u)
            for p in [1.0, 0.6, 0.3, 0.0]:
                rs = {V: sampled_rise(response(I * (430 / V) ** p, lng_of(V), h, 0.0, 0.0, False)) for V in (365, 380, 400, 420)}
                sl = np.polyfit(np.log(np.array(list(rs)) / 420), list(rs.values()), 1)[0]
                mu = sampled_rise(response(I, lng_of(430), h, TD300, 0.0, False))
                PR.append(dict(shaper=lab, I=I, p=p, chi2_430=r.chi2, fe_rise420=rs[420], fe_slope=sl, muon_rise430=mu))
    PR = pd.DataFrame(PR); PR.to_csv(f'{out}/fe55_model.csv', index=False)
    for _, r in PR[PR.shaper == shp[0][1]].iterrows():
        say(f'   model (November response, {r.shaper}, I {r.I:.0f}, p {r.p:+.1f}; 430 V chi2 {r.chi2_430:.0f}): Fe55 rise(420) '
            f'{r.fe_rise420:.0f} ns, slope {r.fe_slope:+.0f} ns per ln V; muon rise(430, T_d 118) {r.muon_rise430:.0f} ns')
    say(f'   measured: Fe55 single-pad rise {fe420:.1f} ns at 420 V, slope {fe_sl:+.1f} +- {fe_e:.1f}; November muon rise '
        f'(nominal zone, 430/730) {rise_nov[430][0]:.1f} +- {rise_nov[430][1]:.1f} ns')

    # ---------------------------------------------------------------- F
    if '--no-july' not in sys.argv:
        jd = os.path.join(out, 'july9'); os.makedirs(jd, exist_ok=True)
        tasks = [(J9_SUBS[V], os.path.join(jd, J9_SUBS[V] + '.npz'), gap) for V in J9_SUBS]
        tasks.append(('long_run_mesh_430V_drift_600V', os.path.join(jd, 'long_run_mesh_430V_drift_600V.npz'), gap))
        with Pool(min(3, nw)) as pool:
            pool.map(_july_job, tasks)
        jm, jr = {}, {}
        for V in J9_SUBS:
            files = [os.path.join(jd, J9_SUBS[V] + '.npz')] + ([os.path.join(jd, 'long_run_mesh_430V_drift_600V.npz')] if V == 430 else [])
            z = [np.load(f) for f in files]
            wf = np.concatenate([a['wf'] for a in z]); ft = np.concatenate([a['ftst'] for a in z])
            am = np.concatenate([a['amp'] for a in z]); ri = np.concatenate([a['rise'] for a in z])
            jm[(None, V)] = mp_boot(wf, ft, am); jr[V] = (np.nanmedian(ri), 1.2533 * np.nanstd(ri) / np.sqrt(np.isfinite(ri).sum()))
        JV = sorted(J9_SUBS)
        J = pd.DataFrame([dict(V=V, n=jm[(None, V)][2], centroid=centroid(jm[(None, V)][0]), fwhm=fwhm(TG, jm[(None, V)][0]),
                               rise=jr[V][0], e_rise=jr[V][1]) for V in JV])
        jsl, jse = slope(np.log(J.V / 430), J.centroid)
        rsl, rse = slope(np.log(J.V / 430), J.rise, J.e_rise)
        jx = {}
        for I in [0, 50, 100, 150, 200, 300]:
            for p in [1.0, 0.6, 0.3, 0.0]:
                jx[(I, p)] = cross_chi2(jm, I, p, None, False, Vs=JV[:-1])[0]
        Td_j = TD300 * dt51[175] / dt51[300]
        S = [dict(kind='mesh', V=430, Td=Td_j, m=jm[(None, 430)][0], e=np.hypot(jm[(None, 430)][1], FLOOR))]
        jfit = {I: fit(S, I, 'sk3', {}, 0.85) for I in [0, 100, 150, 200, 250, 300]}
        J.to_csv(f'{out}/july9.csv', index=False)
        say('')
        say(f'[F] July 9 det2 (FEU 7 connectors 4-7, nominal pads by the November map, no tracking; mesh 395-430 V at '
            f'dV 170 V; 430 V = scan point + long run): n ' + ' '.join(f'{V}:{n}' for V, n in zip(J.V, J.n)))
        say(f'   centroid slope {jsl:+.1f} +- {jse:.1f} ns per ln V, rise slope {rsl:+.1f} +- {rse:.1f}; muon rise at 430 V '
            f'{J.rise.iloc[-1]:.1f} ns (November {rise_nov[430][0]:.1f} at T_d 118; July T_d ~ {Td_j:.0f} ns at dV 170 if the gas was the same)')
        say('   cross-fit chi2 (I, p): ' + ' '.join(f'{I}/{p:g}:{v:.0f}' for (I, p), v in jx.items()))
        say(f'   430 V shape (semi-Gaussian free, T_d {Td_j:.0f}): ' + ' '.join(f'{I}:{v[0]:.0f}' for I, v in jfit.items())
            + f'  -> I(July) = {parab_min(list(jfit), [v[0] for v in jfit.values()]):.0f} ns')

    # ---------------------------------------------------------------- G
    G = []
    for lab, I0, p in [(shp[0][1], 125, 0.6), (shp[0][1], 125, 0.85), (shp[1][1], 100, 0.85), (shp[0][1], 150, 0.6),
                       (shp[0][1], 296, 0.8), (shp[0][1], 296, 0.5), (shp[0][1], 200, 0.5)]:
        k = 'sk3' if lab == shp[0][1] else 'gamma'
        r = resp_row(lab, min(I0, 200)); h = shaper(r.tp, k, r.a, r.b, r.u, r.tau_u)
        for lever in ['gap', 'voltage']:
            dT, dt0, I1, dbox = tfit_shift(h, I0, p, lng_of(430), lever)
            G.append(dict(shaper=lab, I=I0, p=p, lever=lever, I_after=I1, dTfit_per_efold=dT, dt0=dt0, box_equiv=dbox))
    G = pd.DataFrame(G); G.to_csv(f'{out}/stage49.csv', index=False)
    say('')
    say(f'[G] expected stage-47 T_fit shift per e-fold of gain (T_ref 125 ns, free T, delay and scale), gap lever: '
        f'1 e-fold = {-1 / DLNG_DGAP:.1f} um thinner, I ~ g^(1+p); voltage lever: +{1 / np.polyfit(lng[0], lng[1], 1)[0]:.0f} V')
    for _, r in G.iterrows():
        say(f'   {r.shaper:26s} I {r.I:3.0f} p {r.p:.2f} {r.lever:7s}: I -> {r.I_after:5.0f} ns; emulated T_fit {r.dTfit_per_efold:+6.1f} ns '
            f'(delay {r.dt0:+5.1f}); box-equivalent 2 x d<t> {r.box_equiv:+6.1f} ns')
    for I_, p_ in [(125, 0.6), (150, 0.6), (296, 0.8)]:
        g_ = G[(G.lever == 'gap') & (G.I == I_) & (G.p == p_)].iloc[0]
        say(f'   measured stage-49 slope -16 +- 5 ns per e-fold against I {I_} / p {p_}: share of the gain variation that can be gap '
            f'{16 / -g_.box_equiv:.2f} +- {5 / -g_.box_equiv:.2f} (box-equivalent), {16 / -g_.dTfit_per_efold:.2f} (emulated T_fit)')

    # ---------------------------------------------------------------- summary
    say('')
    say('ANSWER: data (box-shaped ion current) I(430 V) = %.0f ns (%.0f-%.0f over the shaper families), physics %.0f ns (low-field Blanc; %.0f-%.0f '
        'with the mobility range, %.0f with the T2K-measured Micromegas mobility). They do not agree; the documented '
        'DREAM/AFTER shaper makes it worse, not better (it leaves less room for the ions).' % (
            I_shape, min(good), max(good), a430.loc['central', 'T_full'], a430.loc['fast', 'T_full'], a430.loc['slow', 'T_full'],
            a430.loc['t2k', 'T_full']))
    with open(f'{out}/summary.txt', 'w') as f:
        f.write('\n'.join(L) + '\n')

    # ---------------------------------------------------------------- figure
    C1, C2, C3, C4 = '#257de0', '#f47230', '#00b894', '#f2a600'
    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    m430, e430, _ = mesh[(None, 430)]
    a = ax[0, 0]; a.plot(TG, m430, 'k.', ms=3, label='data, 430/730 V, nominal zone')
    for (lab, I), col in [((shp[0][1], 125), C1), ((shp[0][1], 300), C2), ((shp[3][1], 100), C3)]:
        r = resp_row(lab, I); k = 'sk3'
        h = shaper(r.tp, k, r.a, r.b, r.u, r.tau_u)
        y = on_grid(response(I * 1.0, lng_of(430), h, TD300, r.sig), r.t0)
        A = np.sum((y * m430)[FIT]) / np.sum((y * y)[FIT])
        a.plot(TG, A * y, color=col, lw=1.5, label=f'{lab}, I = {I} ns (chi2 {r.chi2:.0f})')
    a.set_xlim(100, 1300); a.set_xlabel('time [ns]'); a.set_ylabel('mean pulse / amplitude'); a.legend(fontsize=8)
    a.set_title('430 V mean pulse: box(118) x ion(I) x shaper')
    a = ax[0, 1]
    for (k, lab, fx), col in zip(shp, [C1, C2, C3, C4, '#ee7fac', '#008a17']):
        q = D[(D.set == 'single') & (D.shaper == lab)].sort_values('I')
        a.semilogy(q.I, q.chi2, 'o-', color=col, lw=1.5, ms=4, label=lab)
    a.axvline(a430.loc['central', 'T_full'], color='grey', ls='--', lw=1, label='physics, low-field mobility')
    a.axvline(a430.loc['t2k', 'T_full'], color='grey', ls=':', lw=1, label='T2K-measured mobility')
    a.set_xlabel('ion transit I at 430 V [ns]'); a.set_ylabel('chi2 (430 V shape, 110 dof)'); a.legend(fontsize=7, loc='center left'); a.set_title('shape alone')
    a = ax[1, 0]
    q = CX[(CX.amp == 'all') & (~CX.free_dt)]
    Z = q.pivot(index='p', columns='I', values='chi2')
    im = a.pcolormesh(Z.columns, Z.index, np.log10(Z.to_numpy()), cmap='Blues_r', shading='nearest')
    fig.colorbar(im, ax=a, label='log10 chi2 (shaper-free cross-fit)')
    a.plot(valley.I, valley.p, 'w-o', ms=3, lw=1)
    a.plot([a430.loc['central', 'T_full']], [1.0], 's', color=C2, label='low-field K, p = 1')
    a.plot([a430.loc['arplus', 'T_full']], [p_ar], 'D', color=C4, label=f'Ar+ table, p = {p_ar:.2f}')
    a.axvspan(min(good), max(good), color=C3, alpha=0.15, label='I from the 430 V shape')
    a.set_xlim(-15, 420); a.set_xlabel('I at 430 V [ns]'); a.set_ylabel('p  (I ~ V^-p)'); a.legend(fontsize=7, loc='lower right')
    a.set_title('mesh-scan voltage dependence')
    a = ax[1, 1]
    for sel, col in [('single_pad', C1), ('all', C2)]:
        q = FE[FE.sel == sel]; a.errorbar(q.hv, q.rise, q.e_rise, fmt='o', color=col, ms=4, label=f'Fe55 July, {sel}')
    for (I, p), ls in [((150, 0.6), '-'), ((150, 0.0), '--'), ((200, 0.3), ':')]:
        r = PR[(PR.shaper == shp[0][1]) & (PR.I == I) & (PR.p == p)].iloc[0]
        V = np.array([365, 420]); a.plot(V, fe420 + r.fe_slope * np.log(V / 420), color='k', ls=ls, lw=1,
                                         label=f'model slope I {I} p {p:g} (shifted to data)')
    a.set_xlabel('mesh V'); a.set_ylabel('rise [ns]'); a.legend(fontsize=7); a.set_title(f'Fe55 rise vs mesh V (November response predicts {PR[(PR.shaper == shp[0][1]) & (PR.I == 150)].fe_rise420.iloc[0]:.0f} ns)', fontsize=10)
    fig.tight_layout(); fig.savefig(f'{out}/ion_transit.png', dpi=110)
    print('wrote', out)


if __name__ == '__main__':
    main()
