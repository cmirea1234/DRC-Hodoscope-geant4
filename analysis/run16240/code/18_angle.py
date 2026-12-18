"""Step 18. Muon slope distribution from the hit positions of parallel planes (data vs simulation).

For the parallel pairs MID3-MID5 and MID13-MID7 (H1 at z~+20 mm, H2 at z~-20 mm) the charge-weighted hit
centroids give D = c(H1) + c(H2) in mm. H1 and H2 number their fibres in opposite directions (step 14), so D is
the H1-H2 position difference up to a constant, i.e. ~40 mm x slope + offset. The same formula and the same
event selection (both planes of the pair hit) are applied to data and simulation (step-17 light fraction).
The simulation is used to calibrate D against the true slope (primary direction).
Output: results/18_angle/summary.json, D_data_vs_sim.png
"""
import json
import numpy as np
from config import RESULTS, MIDS
from simdata import criterion, load_data, load_sim, sim_q, positions_mm, SIM_AXIS

OUT = RESULTS / '18_angle'
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(16240018)
T, USE, SPE, F = criterion()
QS, pmt, R, noise_pool = load_data(USE)
Pd, Gd, E = load_sim(('primary_dir_x', 'primary_dir_y', 'primary_dir_z', 'primary_zenith_deg'))
POS = positions_mm()
PAIRS = ((0, 2), (1, 3))           # (MID3, MID5), (MID13, MID7)


def centroid(q, h, p):
    w = q[:, p] * h[:, p]
    return (w * POS[p]).sum(1) / np.maximum(w.sum(1), 1e-9)


def pair_D(q):
    h = (q > T[None]) & USE[None]
    pl = h.any(2)
    out = []
    for a, b in PAIRS:
        s = pl[:, a] & pl[:, b]
        out.append((s, centroid(q, h, a) + centroid(q, h, b)))
    return out


dD = pair_D(QS[pmt])
K = 5
sD = [[], []]; sT = [[], []]
slope = {'x': E['primary_dir_x'] / -E['primary_dir_z'], 'y': E['primary_dir_y'] / -E['primary_dir_z']}
for _ in range(K):
    for k, (s, D) in enumerate(pair_D(sim_q(Pd, Gd, SPE, R, noise_pool, F, rng))):
        sD[k].append(D[s]); sT[k].append(slope[SIM_AXIS[PAIRS[k][0]]][s])
sD = [np.concatenate(x) for x in sD]; sT = [np.concatenate(x) for x in sT]

summary = dict(pairs={})
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, axs = plt.subplots(2, 2, figsize=(12, 8))
for k, (a, b) in enumerate(PAIRS):
    name = f'MID{MIDS[a]}-MID{MIDS[b]}'
    dd = dD[k][1][dD[k][0]]
    slope_fit = np.polyfit(sT[k], sD[k], 1)                 # D = b * tan + a  (simulation)
    t_data = (dd - slope_fit[1]) / slope_fit[0]; t_sim = (sD[k] - slope_fit[1]) / slope_fit[0]
    q = lambda x: [float(v) for v in np.percentile(x, [16, 50, 84])]
    ks_n = len(dd) * len(sD[k]) / (len(dd) + len(sD[k]))
    a_, b_ = np.sort(dd), np.sort(sD[k]); xx = np.concatenate([a_, b_])
    ks = float(np.max(np.abs(np.searchsorted(a_, xx, 'right') / len(a_) - np.searchsorted(b_, xx, 'right') / len(b_))))
    from scipy.stats import kstwo
    summary['pairs'][name] = dict(
        events=dict(data=int(dD[k][0].sum()), sim=int(len(sD[k]) / K)),
        sim_calibration=dict(mm_per_unit_slope=float(slope_fit[0]), offset_mm=float(slope_fit[1]),
                             corr_D_true=float(np.corrcoef(sT[k], sD[k])[0, 1])),
        D_mm=dict(data_16_50_84=q(dd), sim_16_50_84=q(sD[k]), data_std=float(dd.std()), sim_std=float(sD[k].std())),
        slope=dict(data_16_50_84=q(t_data), sim_16_50_84=q(t_sim), sim_true_16_50_84=q(sT[k])),
        ks=dict(distance=ks, p_value=float(kstwo.sf(ks, int(round(ks_n))))))
    ax = axs[0, k]
    bins = np.linspace(min(dd.min(), np.percentile(sD[k], 0.5)), max(dd.max(), np.percentile(sD[k], 99.5)), 30)
    ax.hist(dd, bins=bins, density=True, histtype='step', color='k', lw=1.5, label=f'data ({len(dd)})')
    ax.hist(sD[k], bins=bins, density=True, histtype='step', color='r', label=f'simulation ({len(sD[k]) // K})')
    ax.set_title(f'{name}: D = c(H1) + c(H2)  (KS p = {summary["pairs"][name]["ks"]["p_value"]:.2f})'); ax.set_xlabel('D (mm)'); ax.legend(fontsize=8)
    ax = axs[1, k]
    ax.plot(sT[k][::3], sD[k][::3], ',', color='r', alpha=.4)
    xs = np.linspace(sT[k].min(), sT[k].max(), 10); ax.plot(xs, np.polyval(slope_fit, xs), 'k-')
    ax.set_title(f'simulation: D vs true slope (corr {summary["pairs"][name]["sim_calibration"]["corr_D_true"]:.2f})')
    ax.set_xlabel('true slope (tan)'); ax.set_ylabel('D (mm)')
fig.tight_layout(); fig.savefig(OUT / 'D_data_vs_sim.png', dpi=120)
(OUT / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=1))
