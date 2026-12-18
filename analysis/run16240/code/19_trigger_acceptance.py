"""Step 19. Trigger acceptance: PMT time difference vs hodoscope response, data vs simulation.

Data: for the 1,344 PMT-selected events, category of the hodoscope response
      none / x-only (MID3 or MID5, no y plane) / y-only (MID13 or MID7, no x plane) / both,
      in bins of the PMT time difference dt = CH1 - CH5 (samples).
Simulation (step-17 convention, f applied): the same categories; bar crossing points x_T1 (z = 80 mm) and
      y_T2 (z = -75 mm) from the primary track.
Model: dt = gamma + alpha * x_T1 + beta * y_T2 + Gauss(0, sigma)  (light propagation along the bars + jitter);
      a fraction eps of triggers is 'blind' (no hodoscope response whatever the position; position-independent).
Fit: multinomial likelihood of the (dt bin x category) table; eps fixed to 0 or free.
Output: results/19_trigger_acceptance/summary.json, table.csv, dt_category.png
"""
import csv
import json
import numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr
from config import RESULTS, TRIGGER_CSV
from simdata import criterion, load_data, load_sim, sim_q

OUT = RESULTS / '19_trigger_acceptance'
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(16240019)
EDGES = np.array([-30, -6, -4, -3, -2, -1, 0, 1, 2, 3, 4, 6, 30], float)
CATS = ('none', 'x_only', 'y_only', 'both')

T, USE, SPE, F = criterion()
QS, pmt, R, noise = load_data(USE)
rows = list(csv.DictReader(open(TRIGGER_CSV)))
dt = np.array([float(r['CH1_minus_CH5_samples']) if r['CH1_minus_CH5_samples'] not in ('', 'nan') else np.nan for r in rows])


def category(h):
    x = h[:, [0, 2]].any(1); y = h[:, [1, 3]].any(1)
    return np.select([~x & ~y, x & ~y, ~x & y], [0, 1, 2], 3)


hd = ((QS > T[None]) & USE[None]).any(2)
cd = category(hd)[pmt]; dd = dt[pmt]
N = np.zeros((len(EDGES) - 1, 4))
for b in range(len(EDGES) - 1):
    m = (dd >= EDGES[b]) & (dd < EDGES[b + 1])
    for c in range(4):
        N[b, c] = (m & (cd == c)).sum()

Pd, Gd, E = load_sim(('primary_dir_x', 'primary_dir_y', 'primary_dir_z', 'primary_x_mm', 'primary_y_mm', 'primary_z_mm'))


def proj(z, ax):
    t = (z - E['primary_z_mm']) / E['primary_dir_z']
    return E[f'primary_{ax}_mm'] + t * E[f'primary_dir_{ax}']


xT1, yT2 = proj(80., 'x'), proj(-75., 'y')
cs = np.concatenate([category(((sim_q(Pd, Gd, SPE, R, noise, F, rng) > T[None]) & USE[None]).any(2)) for _ in range(3)])
X = np.tile(xT1, 3); Y = np.tile(yT2, 3)
onehot = np.eye(4)[cs]


def predict(p, eps):
    g, a, b, ls = p
    mu = g + a * X + b * Y; s = np.exp(ls)
    cdf = ndtr((EDGES[None, :] - mu[:, None]) / s)
    pb = np.diff(cdf, axis=1)                                # event x bin
    tab = pb.T @ onehot / len(X)                             # bin x category
    blind = np.zeros_like(tab); blind[:, 0] = tab.sum(1)     # blind triggers: same dt distribution, category none
    return (1 - eps) * tab + eps * blind


def nll(p, eps):
    q = predict(p, eps); q = q / q.sum()
    return -(N * np.log(np.maximum(q, 1e-12))).sum()


fits = {}
for name in ('eps_0', 'eps_free'):
    best = None
    for a0 in (-0.05, 0.05):
        for b0 in (-0.05, 0.05):
            if name == 'eps_0':
                r = minimize(lambda p: nll(p, 0.), [0., a0, b0, np.log(2.)], method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-4, fatol=1e-4))
                cand = (r.fun, list(r.x) + [0.])
            else:
                r = minimize(lambda p: nll(p[:4], 1 / (1 + np.exp(-p[4]))), [0., a0, b0, np.log(2.), -1.5], method='Nelder-Mead',
                             options=dict(maxiter=8000, xatol=1e-4, fatol=1e-4))
                cand = (r.fun, list(r.x[:4]) + [float(1 / (1 + np.exp(-r.x[4])))])
            if best is None or cand[0] < best[0]:
                best = cand
    p, eps = best[1][:4], best[1][4]
    q = predict(p, eps); q = q / q.sum() * N.sum()
    chi2 = float((((N - q) ** 2) / np.maximum(q, 1)).sum())
    fits[name] = dict(nll=float(best[0]), gamma=float(p[0]), alpha_samples_per_mm=float(p[1]), beta_samples_per_mm=float(p[2]),
                      sigma_samples=float(np.exp(p[3])), eps=float(eps), chi2=chi2, ndf=int(N.size - 1 - (5 if name == 'eps_free' else 4)),
                      predicted=q.tolist(),
                      category_totals_pct={c: float(100 * q[:, i].sum() / N.sum()) for i, c in enumerate(CATS)})
summary = dict(bins=EDGES.tolist(), categories=CATS, data=N.tolist(),
               data_totals_pct={c: float(100 * N[:, i].sum() / N.sum()) for i, c in enumerate(CATS)},
               sim_totals_pct_no_timing={c: float(100 * (cs == i).mean()) for i, c in enumerate(CATS)},
               fits=fits, delta_nll=fits['eps_0']['nll'] - fits['eps_free']['nll'])
(OUT / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
with open(OUT / 'table.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['dt_low', 'dt_high', *[f'data_{c}' for c in CATS], *[f'fit_eps0_{c}' for c in CATS], *[f'fit_epsfree_{c}' for c in CATS]])
    for b in range(len(EDGES) - 1):
        w.writerow([EDGES[b], EDGES[b + 1], *N[b].astype(int), *np.round(fits['eps_0']['predicted'][b], 1), *np.round(fits['eps_free']['predicted'][b], 1)])

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, axs = plt.subplots(1, 4, figsize=(17, 4))
xc = np.arange(len(EDGES) - 1)
for i, c in enumerate(CATS):
    ax = axs[i]
    ax.errorbar(xc, N[:, i], np.sqrt(N[:, i]), fmt='ko', ms=4, label='data')
    ax.plot(xc, np.array(fits['eps_0']['predicted'])[:, i], 'b-', label='sim, eps = 0')
    ax.plot(xc, np.array(fits['eps_free']['predicted'])[:, i], 'r--', label=f'sim, eps = {fits["eps_free"]["eps"]:.2f}')
    ax.set_xticks(xc); ax.set_xticklabels([f'{EDGES[b]:.0f}..{EDGES[b + 1]:.0f}' for b in xc], rotation=60, fontsize=7)
    ax.set_title(f'hodoscope response: {c}'); ax.set_xlabel('PMT dt (samples)'); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig(OUT / 'dt_category.png', dpi=120)
print(json.dumps({k: v for k, v in summary.items() if k not in ('fits', 'data')}, indent=1))
for k, v in fits.items():
    print(k, {a: (round(b, 4) if isinstance(b, float) else b) for a, b in v.items() if a != 'predicted'})
