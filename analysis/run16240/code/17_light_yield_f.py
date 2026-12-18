"""Step 17. Effective light fraction f (ageing, coupling, PDE ...) from AMPLITUDES, then a check on hit RATES.

Amplitude = cluster charge of a plane: sum of Q over its hit channels.
Events: clean module crossings, selected the same way on both sides:
  H1 planes (MID3, MID13): both H1 planes hit;  H2 planes (MID5, MID7): both H2 planes hit.
Simulation (step-16 conventions: 'swapped' plane mapping, measured gain, quantile thresholds, real noise):
  p.e. per channel N = noiseless peak / simulation gain; N' ~ Binomial(N, f); signal scaled by N'/N;
  then real noise, thresholds and the same event selection are applied again.
f per plane = minimum of the Kolmogorov-Smirnov distance between data and simulated cluster-charge distributions
(shape only; no rate information). Uncertainty: 300 bootstrap resamples of the data events.
Then the rates of the simulation with the fitted f are compared with the data.
Output: results/17_light_yield_f/summary.json, f_scan.csv, amplitude_MID*.png
"""
import csv
import json
import numpy as np
from config import RESULTS, MIDS, SIM_CAMPAIGNS
from simdata import calibration, load_data, load_local, to_daq, MAP, PE

OUT = RESULTS / '17_light_yield_f'
OUT.mkdir(parents=True, exist_ok=True)
# 2026-12-07: final geometry (fibre shift 20 mm) -> f = 0.725 / 0.75 / 0.50 / 0.40. The 2026-11-13 geometry gave
# 0.60 / 0.575 / 0.45 / 0.325; f belongs to the geometry it was fitted with (step 67).
F = np.round(np.arange(0.25, 1.0001, 0.025), 3)   # thinning only: f <= 1
K = 4
rng = np.random.default_rng(16240017)

T, USE, SPE = calibration()
QS, pmt, R, noise_pool = load_data(USE)
Pl, Gl, _ = load_local(SIM_CAMPAIGNS)
Pd, Gd = to_daq(Pl, Gl, MAP)
NSIM = len(Pd)
Q0 = Pd * (SPE[:, None] / Gd * R[:, None])[None]          # data-like signal Q, f = 1
NPE = np.rint(Pd / Gd[None]).astype(np.int64)                # p.e. per channel


def hits_and_q(q):
    return (q > T[None]) & USE[None], q


def selection(h):
    pl = h.any(2)
    return np.stack([pl[:, 0] & pl[:, 1]] * 2 + [pl[:, 2] & pl[:, 3]] * 2, 1)   # event x plane: module pair hit


def cluster(h, q):
    return (q * h).sum(2)


dh, dq = hits_and_q(QS[pmt])
dsel, dcl = selection(dh), cluster(dh, QS[pmt])
data_amp = [dcl[dsel[:, i], i] for i in range(4)]


def sim_at(fvec):
    """fvec: f per plane -> list of K (hits, q) overlays."""
    out = []
    for _ in range(K):
        thin = rng.binomial(NPE, np.broadcast_to(np.asarray(fvec)[None, :, None], NPE.shape))
        scale = np.where(NPE > 0, thin / np.maximum(NPE, 1), 0.)
        q = Q0 * scale + noise_pool[rng.integers(0, len(noise_pool), NSIM)]
        out.append(hits_and_q(q))
    return out


def ks(a, b):
    a, b = np.sort(a), np.sort(b)
    x = np.concatenate([a, b])
    return float(np.max(np.abs(np.searchsorted(a, x, 'right') / len(a) - np.searchsorted(b, x, 'right') / len(b))))


# scan a common f for all planes; the plane amplitude depends mainly on its own f (selection uses the partner plane)
sim_amp = {}
for f in F:
    amps = [[] for _ in range(4)]
    for h, q in sim_at([f] * 4):
        s, c = selection(h), cluster(h, q)
        for i in range(4):
            amps[i].append(c[s[:, i], i])
    sim_amp[f] = [np.concatenate(a) for a in amps]

scan, fbest, fboot = [], np.zeros(4), np.zeros((300, 4))
for i in range(4):
    d = [ks(data_amp[i], sim_amp[f][i]) for f in F]
    fbest[i] = F[int(np.argmin(d))]
    for bi in range(300):
        bs = rng.choice(data_amp[i], len(data_amp[i]))
        fboot[bi, i] = F[int(np.argmin([ks(bs, sim_amp[f][i]) for f in F]))]
    for f, dd in zip(F, d):
        scan.append(dict(mid=MIDS[i], f=float(f), ks=dd, sim_median=float(np.median(sim_amp[f][i])) / PE[i],
                         data_median=float(np.median(data_amp[i])) / PE[i]))
with open(OUT / 'f_scan.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(scan[0])); w.writeheader(); w.writerows(scan)


def rates(hl):
    r = {}
    for k in ['MID3', 'MID13', 'MID5', 'MID7', 'H1', 'H2', 'four', 'H1_given_H2', 'H2_given_H1']:
        vals = []
        for h in hl:
            pl = h.any(2); h1, h2 = pl[:, 0] & pl[:, 1], pl[:, 2] & pl[:, 3]; f4 = h1 & h2
            v = dict(MID3=pl[:, 0].mean(), MID13=pl[:, 1].mean(), MID5=pl[:, 2].mean(), MID7=pl[:, 3].mean(), H1=h1.mean(),
                     H2=h2.mean(), four=f4.mean(), H1_given_H2=f4.sum() / h2.sum(), H2_given_H1=f4.sum() / h1.sum())[k]
            vals.append(100 * v)
        r[k] = float(np.mean(vals))
    return r


data_rates = rates([dh])
sim_f1 = rates([h for h, _ in sim_at([1.0] * 4)])
sim_ffit = rates([h for h, _ in sim_at(fbest)])
module_f = [float(np.mean(fbest[:2]))] * 2 + [float(np.mean(fbest[2:]))] * 2
summary = dict(
    events=dict(data=int(pmt.sum()), sim=int(NSIM)), selection_counts=dict(data=[int(len(a)) for a in data_amp]),
    f_per_plane={f'MID{m}': dict(f=float(fbest[i]), boot_16_84=[float(np.percentile(fboot[:, i], 16)), float(np.percentile(fboot[:, i], 84))],
                                 data_median_pe=float(np.median(data_amp[i]) / PE[i]),
                                 sim_median_pe_f1=float(np.median(sim_amp[1.0][i]) / PE[i]))
                 for i, m in enumerate(MIDS)},
    rates=dict(data=data_rates, sim_f1=sim_f1, sim_fitted_f=sim_ffit,
               ratio_data_over_sim_f1={k: data_rates[k] / sim_f1[k] for k in data_rates},
               ratio_data_over_sim_fitted={k: data_rates[k] / sim_ffit[k] for k in data_rates}),
    note='f lumps ageing, coupling, PDE and any gain/pulse-shape difference; p.e. in units of the per-plane step-62 charge (config.PE_PLANE)')
(OUT / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, axs = plt.subplots(2, 2, figsize=(12, 8))
bins = np.arange(0, 60, 1.5)
for i, m in enumerate(MIDS):
    ax = axs[i // 2, i % 2]
    ax.hist(data_amp[i] / PE[i], bins=bins, density=True, histtype='step', color='k', lw=1.5, label=f'data ({len(data_amp[i])})')
    ax.hist(sim_amp[1.0][i] / PE[i], bins=bins, density=True, histtype='step', color='tab:blue', label='simulation f = 1')
    ax.hist(sim_amp[fbest[i]][i] / PE[i], bins=bins, density=True, histtype='step', color='r', label=f'simulation f = {fbest[i]:.3f}')
    ax.set_title(f'MID{m}: cluster charge, module-pair events'); ax.set_xlabel(f'p.e. (1 p.e. = {PE[i]:,.0f} ADCxsample, step 62)'); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(OUT / 'amplitude_data_vs_sim.png', dpi=120)
print(json.dumps(dict(f={k: (v['f'], [round(x, 3) for x in v['boot_16_84']], round(v['data_median_pe'], 1), round(v['sim_median_pe_f1'], 1))
                         for k, v in summary['f_per_plane'].items()},
                      data={k: round(v, 1) for k, v in data_rates.items()}, sim_f1={k: round(v, 1) for k, v in sim_f1.items()},
                      sim_fit={k: round(v, 1) for k, v in sim_ffit.items()}), indent=1))
