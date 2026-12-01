"""Step 4. Integration-window and pedestal-estimator optimisation (Q cut only, no other cut).

Why: the false hits are dominated by random noise pulses (SiPM dark counts, presumably), which scale with the window
length. A shorter window, or one aligned to the event trigger time, keeps most of the signal and less noise.

Configurations
  pedestal : mean[1:151] (current), median[1:151], median[1:211]   (median ignores isolated noise pulses)
  window   : fixed  [219,500) current, [240,460), [250,420), [260,400), [270,380)
             aligned to t0 (MID18 CH5 CFD30 per event, analysis/pmt_trigger_waveform_20261105/overlay_trigger_reference.csv)
             [t0-70, t0+180), [t0-60, t0+130), [t0-55, t0+90), [t0-50, t0+60)
  noise control: the same-length window starting at sample 700 (fixed) or t0+400 (aligned) -> Q_off

For every configuration and channel: iterative Gaussian fit of the Q pedestal (and of Q_off), then a fine scan
N = 2 .. 14. Per plane: observed hit rate p(N) and fake rate f(N) (= plane hit in the off window, fibre channels only).
Configurations are compared at the SAME plane fake rate (2 % and 4 %), interpolated in N, because sigma, and hence
the meaning of N, changes with the window.

Outputs (results/05_integration_window): window_scan.csv (all N), window_compare.csv (at fixed fake rate),
                                         window_compare.png, pulse_timing.png
"""
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parents[1]
from config import RUN, WAVE, EVENT_CSV
OUT = BASE / 'results' / '05_integration_window'
OUT.mkdir(exist_ok=True)
MIDS = (3, 13, 5, 7)
NEV = 1599
NF = {5: [7, 15, 20], 7: [7, 15, 20]}
NSCAN = np.round(np.arange(2, 14.01, 0.25), 2)
PED = {'mean_1_151': ('mean', 1, 151), 'median_1_151': ('median', 1, 151), 'median_1_211': ('median', 1, 211)}
WIN = {'fixed_219_500': ('fixed', 219, 500), 'fixed_240_460': ('fixed', 240, 460), 'fixed_250_420': ('fixed', 250, 420),
       'fixed_260_400': ('fixed', 260, 400), 'fixed_270_380': ('fixed', 270, 380),
       'aligned_m70_p180': ('aligned', -70, 180), 'aligned_m60_p130': ('aligned', -60, 130),
       'aligned_m55_p90': ('aligned', -55, 90), 'aligned_m50_p60': ('aligned', -50, 60)}

t0 = np.array([float(r['trigger_sample']) for r in
               csv.DictReader(open(RUN / 'analysis/pmt_trigger_waveform_20261105/overlay_trigger_reference.csv'))])
t0i = np.rint(t0).astype(int)
pmt = np.zeros(NEV, bool)
for r in csv.DictReader(open(EVENT_CSV)):
    pmt[int(r['event'])] = r['PMT_selected'] == '1'


def read_mid(m):
    r = np.concatenate([np.fromfile(f, 'u1').reshape(-1, 65536)
                        for f in sorted((WAVE / f'Run_16240_Wave_MID_{m}').glob('*.dat'))])
    assert np.array_equal(r[:, 7:11].copy().view('<u4').ravel(), np.arange(NEV))
    return r[:, 64:].copy().view('<u2').reshape(-1, 1023, 32).transpose(0, 2, 1).astype(np.float64)


def gauss(x, a, m, s):
    return a * np.exp(-0.5 * ((x - m) / s) ** 2)


def fit(v):
    m0 = np.median(v); s0 = 1.4826 * np.median(np.abs(v - m0)) + 1e-9
    w = s0 / 4
    e = np.arange(m0 - 8 * s0, m0 + 8 * s0 + w, w)
    h, _ = np.histogram(v, e); c = .5 * (e[1:] + e[:-1])
    p = [h.max(), m0, s0]
    for _ in range(6):
        sel = (c > p[1] - 2.5 * p[2]) & (c < p[1] + 1.5 * p[2])
        try:
            p, _ = curve_fit(gauss, c[sel], h[sel], p0=p, sigma=np.sqrt(np.maximum(h[sel], 1)), maxfev=20000)
        except RuntimeError:
            break
        p[2] = abs(p[2])
    return p[1], p[2]


def window_sum(cs, kind, a, b, shift=0):
    """Sum of samples [a,b) (fixed) or [t0+a, t0+b) (aligned) from cumulative sums cs[..., k] = sum(x[..., :k])."""
    if kind == 'fixed':
        lo = np.full(NEV, a + shift); hi = np.full(NEV, b + shift)
    else:
        lo = np.clip(t0i + a + shift, 0, 1023); hi = np.clip(t0i + b + shift, 0, 1023)
    e = np.arange(NEV)
    return cs[e, :, hi] - cs[e, :, lo]          # [event, ch]


# ---------- compute Q and Q_off for all configurations ----------
Q = {}      # (ped, win) -> [mid, ch, event] arrays of (Q, Qoff)
timing = {}
for mi, m in enumerate(MIDS):
    a = read_mid(m)
    for pk, (how, p0, p1) in PED.items():
        ped = (np.median if how == 'median' else np.mean)(a[..., p0:p1], axis=-1)
        s = ped[..., None] - a
        cs = np.concatenate([np.zeros(s.shape[:2] + (1,)), np.cumsum(s, -1)], -1)
        for wk, (kind, w0, w1) in WIN.items():
            q = window_sum(cs, kind, w0, w1)
            if kind == 'fixed':
                qo = window_sum(cs, 'fixed', 700, 700 + (w1 - w0))
            else:
                qo = window_sum(cs, 'aligned', 400, 400 + (w1 - w0))
            Q.setdefault((pk, wk), np.zeros((2, 4, 32, NEV)))
            Q[(pk, wk)][0, mi] = q.T; Q[(pk, wk)][1, mi] = qo.T
    # timing of big pulses (current definition) for the figure
    s = a[..., 1:151].mean(-1)[..., None] - a
    q = s[..., 219:500].sum(-1)
    big = q > 10 * 1.4826 * np.median(np.abs(q - np.median(q, 0)), 0)
    big[:, NF.get(m, [])] = False
    ev, ch = np.nonzero(big)
    pkx = 219 + np.argmax(s[ev, ch, 219:500], -1)
    timing[m] = (pkx, pkx - t0[ev])
    print(f'MID{m} done')

# ---------- fits, scans ----------
NFm = np.zeros((4, 32), bool); NFm[2, NF[5]] = True; NFm[3, NF[7]] = True
rows = []
for (pk, wk), A in Q.items():
    MU = np.zeros((2, 4, 32)); SG = np.zeros((2, 4, 32))
    for k in range(2):
        for i in range(4):
            for c in range(32):
                MU[k, i, c], SG[k, i, c] = fit(A[k, i, c])
    sig_med = float(np.median(SG[0][~NFm]))
    for N in NSCAN:
        pos = A[0] > (MU[0] + N * SG[0])[..., None]
        off = A[1] > (MU[1] + N * SG[1])[..., None]
        for pop, em in (('all_1599', np.ones(NEV, bool)), ('PMT_1344', pmt)):
            P = pos[..., em]; O = off[..., em]
            pl = (P & ~NFm[..., None]).any(1); fp = (O & ~NFm[..., None]).any(1)
            h1, h2 = pl[0] & pl[1], pl[2] & pl[3]
            r = dict(pedestal=pk, window=wk, length=WIN[wk][2] - WIN[wk][1], population=pop, N=float(N),
                     sigma_median=round(sig_med, 1),
                     nofibre_pass=int(P[NFm].sum()), nofibre_off=int(O[NFm].sum()),
                     H1=int(h1.sum()), H2=int(h2.sum()), four=int((h1 & h2).sum()),
                     H2_given_H1=100 * (h1 & h2).sum() / max(h1.sum(), 1),
                     H1_given_H2=100 * (h1 & h2).sum() / max(h2.sum(), 1))
            for i, m in enumerate(MIDS):
                r[f'hit_MID{m}'] = 100 * pl[i].mean(); r[f'fake_MID{m}'] = 100 * fp[i].mean()
                r[f'true_MID{m}'] = 100 * (1 - (1 - pl[i].mean()) / max(1 - fp[i].mean(), 1e-9))
            r['fake_plane_mean'] = np.mean([r[f'fake_MID{m}'] for m in MIDS])
            rows.append(r)
    print(pk, wk, 'sigma', round(sig_med))


def wcsv(name, rr):
    with open(OUT / name, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rr[0])); w.writeheader()
        for r in rr:
            w.writerow({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})


wcsv('window_scan.csv', rows)

# ---------- compare at fixed plane fake rate (mean over 4 planes), PMT_1344 ----------
comp = []
for pop in ('PMT_1344', 'all_1599'):
    for (pk, wk) in Q:
        R = [r for r in rows if r['pedestal'] == pk and r['window'] == wk and r['population'] == pop]
        f = np.array([r['fake_plane_mean'] for r in R])          # decreasing in N
        for target in (4.0, 2.0, 1.0):
            if not (f.min() <= target <= f.max()):
                continue
            j = np.flatnonzero(f <= target)[0]
            lo, hi = R[max(j - 1, 0)], R[j]
            t = 0 if j == 0 else (lo['fake_plane_mean'] - target) / (lo['fake_plane_mean'] - hi['fake_plane_mean'])
            ip = lambda k: (1 - t) * lo[k] + t * hi[k]
            c = dict(population=pop, target_fake_pct=target, pedestal=pk, window=wk, length=WIN[wk][2] - WIN[wk][1],
                     N=round(ip('N'), 2), sigma_median=lo['sigma_median'])
            for k in ('nofibre_pass', 'nofibre_off', 'H1', 'H2', 'four', 'H2_given_H1', 'H1_given_H2'):
                c[k] = round(ip(k), 1)
            for m in MIDS:
                c[f'hit_MID{m}'] = round(ip(f'hit_MID{m}'), 2); c[f'true_MID{m}'] = round(ip(f'true_MID{m}'), 2)
            comp.append(c)
wcsv('window_compare.csv', comp)

# ---------- figures ----------
fig, ax = plt.subplots(1, 4, figsize=(22, 5))
cols = {p: c for p, c in zip(PED, ('C0', 'C1', 'C2'))}
for (pk, wk) in Q:
    R = [r for r in rows if r['pedestal'] == pk and r['window'] == wk and r['population'] == 'PMT_1344']
    f = [r['fake_plane_mean'] for r in R]
    ls = '-' if wk == 'fixed_219_500' else ('--' if wk.startswith('aligned') else ':')
    lw = 2.5 if (pk == 'mean_1_151' and wk == 'fixed_219_500') else 1
    for i, m in enumerate(MIDS):
        ax[i].plot(f, [r[f'hit_MID{m}'] for r in R], ls, color=cols[pk], lw=lw, alpha=.8)
for i, m in enumerate(MIDS):
    ax[i].set_xscale('log'); ax[i].set_xlim(0.3, 30); ax[i].grid(alpha=.3)
    ax[i].set_xlabel('plane fake rate (off window, mean of 4 planes) %'); ax[i].set_ylabel(f'MID{m} observed plane hit % (PMT 1,344)')
    ax[i].set_title(f'MID{m}: higher = more signal at the same fake rate')
from matplotlib.lines import Line2D
ax[0].legend([Line2D([], [], color=c) for c in cols.values()] +
             [Line2D([], [], color='k', ls=s) for s in ('-', ':', '--')] + [Line2D([], [], color='C0', lw=2.5)],
             list(PED) + ['fixed 219-500', 'fixed shorter', 't0-aligned', 'current definition'], fontsize=7)
fig.tight_layout(); fig.savefig(OUT / 'window_compare.png', dpi=120)

fig, ax = plt.subplots(1, 2, figsize=(12, 4))
for m in MIDS:
    ax[0].hist(timing[m][0], np.arange(200, 520, 5), histtype='step', label=f'MID{m}')
    ax[1].hist(timing[m][1], np.arange(-150, 200, 5), histtype='step', label=f'MID{m}')
ax[0].set_xlabel('peak sample of large pulses (Q > 10 robust σ)'); ax[1].set_xlabel('peak sample − t0 (MID18 CH5 CFD30)')
for x in ax:
    x.legend(); x.grid(alpha=.3)
fig.tight_layout(); fig.savefig(OUT / 'pulse_timing.png', dpi=120)
