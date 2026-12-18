"""Step 21. (1) Rate scan in the light fraction f with the final (step-12) criterion; (2) efficiency at normal incidence.

Conventions as steps 16-19 (simdata.py): 'swapped' plane mapping, measured SPE gain, data Q/peak ratio, real noise,
per-channel quantile thresholds, the five excluded MID3 channels.

(1) f scan: the same f on all four planes, f = 0.05 .. 1.00. Per-trigger rates for MID3/13/5/7, H1, H2, four planes and
    the conditional rates. For each quantity: the f where the simulation equals the data, and the f range where the
    simulation is within the data 68% interval (binomial, Wilson).
    Also a module-wise scan (H1 f on MID3/13 only, H2 f on MID5/7 only) for H1 and H2.
(2) Normal-incidence efficiency (intrinsic): simulated triggered muons with zenith < 5 deg (and < 10 deg) whose primary
    track crosses the active fibre core of all four planes (mid*_primary_active_core_track_mm > 0). Efficiency of each
    plane, H1 (MID3 & MID13), H2 (MID5 & MID7) and all four, for f = 1, the step-17 f and its bootstrap 16 / 84% ends.
    The five excluded MID3 channels are excluded here too (as in the data); a variant with all channels is given.
Output: results/21_f_scan_and_efficiency/summary.json, f_scan_rates.csv, normal_efficiency.csv, f_scan_rates.png
"""
import csv
import json
import numpy as np
from config import F_SUMMARY, RESULTS, MIDS
from simdata import criterion, load_data, load_sim, sim_q, MAP

OUT = RESULTS / '21_f_scan_and_efficiency'
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(16240021)
K = 6
FGRID = np.round(np.arange(0.05, 1.0001, 0.025), 3)
KEYS = ['MID3', 'MID13', 'MID5', 'MID7', 'H1', 'H2', 'four', 'H1_given_H2', 'H2_given_H1']

T, USE, SPE, F = criterion()
QS, pmt, R, noise = load_data(USE)
TRACK = [f'mid{m}_primary_active_core_track_mm' for m in (1, 9, 15, 13)]   # sim plane order 0..3
Pd, Gd, E = load_sim(('primary_zenith_deg', *TRACK))
fsum = json.loads(F_SUMMARY.read_text())['f_per_plane']
F16 = np.array([fsum[f'MID{m}']['boot_16_84'][0] for m in MIDS]); F84 = np.array([fsum[f'MID{m}']['boot_16_84'][1] for m in MIDS])


def counts(h):
    pl = h.any(2); h1 = pl[:, 0] & pl[:, 1]; h2 = pl[:, 2] & pl[:, 3]; f4 = h1 & h2
    n = len(pl)
    return dict(MID3=(pl[:, 0].sum(), n), MID13=(pl[:, 1].sum(), n), MID5=(pl[:, 2].sum(), n), MID7=(pl[:, 3].sum(), n),
                H1=(h1.sum(), n), H2=(h2.sum(), n), four=(f4.sum(), n), H1_given_H2=(f4.sum(), h2.sum()), H2_given_H1=(f4.sum(), h1.sum()))


def wilson(k, n, z=1.0):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; w = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * p, 100 * (c - w), 100 * (c + w)


def sim_hits(fvec, use=USE):
    return [(sim_q(Pd, Gd, SPE, R, noise, fvec, rng) > T[None]) & use[None] for _ in range(K)]


def sim_rates(hl):
    out = {}
    for k in KEYS:
        c = [counts(h)[k] for h in hl]
        out[k] = 100 * sum(a for a, _ in c) / sum(b for _, b in c)
    return out


# ---------------- (1) f scan ----------------
dc = counts((QS[pmt] > T[None]) & USE[None])
data = {k: wilson(*dc[k]) for k in KEYS}
scan = {f: sim_rates(sim_hits([f] * 4)) for f in FGRID}
mod = {}
for f in FGRID:
    r1 = sim_rates(sim_hits([f, f, 1., 1.])); r2 = sim_rates(sim_hits([1., 1., f, f]))
    mod[f] = dict(H1=r1['H1'], H2=r2['H2'])


def crossing(xs, ys, target):
    """f values where the (noisy, mostly monotone) curve crosses target; linear interpolation; None if never."""
    xs, ys = np.asarray(xs), np.asarray(ys) - target
    hits = [float(xs[i] - ys[i] * (xs[i + 1] - xs[i]) / (ys[i + 1] - ys[i])) for i in range(len(xs) - 1) if ys[i] == 0 or ys[i] * ys[i + 1] < 0]
    return hits


def f_match(curve, d):
    c, lo, hi = crossing(FGRID, curve, d[0]), crossing(FGRID, curve, d[1]), crossing(FGRID, curve, d[2])
    within = [float(f) for f, v in zip(FGRID, curve) if d[1] <= v <= d[2]]
    return dict(f_equal=c, f_within_68=[min(within), max(within)] if within else None,
                sim_at_f1=float(curve[-1]), sim_min_over_scan=float(min(curve)), sim_max_over_scan=float(max(curve)))


match_common = {k: f_match([scan[f][k] for f in FGRID], data[k]) for k in KEYS}
match_module = {k: f_match([mod[f][k] for f in FGRID], data[k]) for k in ('H1', 'H2')}
with open(OUT / 'f_scan_rates.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['f', *[f'sim_{k}' for k in KEYS], 'sim_H1_only_H1_scaled', 'sim_H2_only_H2_scaled'])
    for f in FGRID:
        w.writerow([f, *[round(scan[f][k], 2) for k in KEYS], round(mod[f]['H1'], 2), round(mod[f]['H2'], 2)])
r_fit = sim_rates(sim_hits(F))

# ---------------- (2) normal incidence ----------------
trk = np.stack([E[TRACK[MAP['sim_plane'][i]]] for i in range(4)], 1)     # data-plane order
cross = (trk > 0).all(1)
eff = {}
rows = []
for cut in (5., 10.):
    sel = cross & (E['primary_zenith_deg'] < cut)
    for name, fv in (('f=1', np.ones(4)), ('f_fit', F), ('f_boot16', F16), ('f_boot84', F84)):
        for chan in ('excl_5_MID3', 'all_channels'):
            use = USE.copy()
            if chan == 'all_channels':
                use[0, :] = True          # MID3: all 32 fibres; H2 no-fibre DAQ channels stay excluded
            hl = [h[sel] for h in sim_hits(fv, use)]
            nmu = int(sel.sum())
            # efficiency averaged over K noise overlays; 68% interval from the number of distinct simulated muons
            res = {}
            for k in ('MID3', 'MID13', 'MID5', 'MID7', 'H1', 'H2', 'four'):
                p = np.mean([counts(h)[k][0] / nmu for h in hl])
                res[k] = (100 * p, *wilson(p * nmu, nmu)[1:])
            eff[f'zenith<{cut:.0f}', name, chan] = dict(muons=nmu, f=[float(x) for x in fv], **{k: [round(x, 2) for x in v] for k, v in res.items()})
            rows.append([cut, name, chan, nmu, *[f'{x:.4g}' for x in fv], *[round(res[k][0], 2) for k in res], *[f'{res[k][1]:.1f}-{res[k][2]:.1f}' for k in res]])
with open(OUT / 'normal_efficiency.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    ks = ('MID3', 'MID13', 'MID5', 'MID7', 'H1', 'H2', 'four')
    w.writerow(['zenith_max_deg', 'f_set', 'channels', 'muons', 'f_MID3', 'f_MID13', 'f_MID5', 'f_MID7', *[f'eff_{k}_pct' for k in ks], *[f'eff_{k}_68pct' for k in ks]])
    w.writerows(rows)

summary = dict(
    events=dict(data_triggers=int(pmt.sum()), sim_triggers=int(len(Pd)),
                sim_cross_all_four=int(cross.sum()), sim_cross_zenith_lt5=int((cross & (E['primary_zenith_deg'] < 5)).sum()),
                sim_cross_zenith_lt10=int((cross & (E['primary_zenith_deg'] < 10)).sum())),
    data_rates_pct_with_68={k: [round(x, 2) for x in v] for k, v in data.items()},
    f_scan_common=dict(grid=[float(FGRID[0]), float(FGRID[-1]), 0.025], match=match_common),
    f_scan_module=match_module,
    sim_rates_at_step17_f={k: round(v, 2) for k, v in r_fit.items()},
    normal_incidence_efficiency={' | '.join(k): v for k, v in eff.items()},
    notes=['f lumps ageing, optical coupling, PDE and gain differences (effective light fraction)',
           'normal-incidence: triggered simulated muons only; crossing = primary track length in the active fibre core > 0 in all four planes',
           'all_channels: MID3 CH1/21/22/23/29 included (assumes they would work); H2 no-fibre DAQ channels stay excluded'])
(OUT / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, axs = plt.subplots(1, 3, figsize=(16, 4.5))
for ax, ks in zip(axs, (('MID3', 'MID13', 'MID5', 'MID7'), ('H1', 'H2', 'four'), ('H1_given_H2', 'H2_given_H1'))):
    for j, k in enumerate(ks):
        col = f'C{j}'
        ax.plot(FGRID, [scan[f][k] for f in FGRID], '-', color=col, label=f'sim {k}')
        ax.axhspan(data[k][1], data[k][2], color=col, alpha=0.2)
        ax.axhline(data[k][0], color=col, ls='--', lw=1)
    ax.set_xlabel('light fraction f (same on all planes)'); ax.set_ylabel('rate per trigger (%)' if ks[0] != 'H1_given_H2' else 'conditional rate (%)')
    ax.legend(fontsize=8); ax.set_title('simulation (lines) vs data (band = 68%)')
fig.tight_layout(); fig.savefig(OUT / 'f_scan_rates.png', dpi=120)
print(json.dumps(dict(events=summary['events'], data={k: round(v[0], 1) for k, v in data.items()},
                      match={k: (v['f_equal'], v['f_within_68'], round(v['sim_min_over_scan'], 1), round(v['sim_at_f1'], 1)) for k, v in match_common.items()},
                      module=match_module), indent=1))
for k, v in eff.items():
    print(k, v['muons'], {a: v[a][0] for a in ('MID3', 'MID13', 'MID5', 'MID7', 'H1', 'H2', 'four')})
