"""Step 24. Paper versions of the deck figures G1, G2, G3, G5 and G6 (style of step 23), and two numbers on the analysis sample.

Figures (results/24_paper_figures_b/*.pdf, *.png; style as step 23: 'Variable [unit]', US spelling, 300 dpi PNG + PDF):
  threshold_examples     (G1) per-channel threshold examples, MID5 CH21 (fiber) and CH7 (no fiber)
  occupancy_data_sim     (G2) hit fraction per channel along each plane, data vs simulation (step-17 f)
  amplitude_light_yield  (G3) cluster charge, data vs simulation f = 1 and step-17 f
  slope_data_sim         (G5) H1-H2 position difference D, data vs simulation (step-17 f)
  response_vs_dt         (G6) response category vs PMT time difference (moved here from step 23; legend above the panels)
Numbers (summary.json), final criterion (step 12, chosen p from its summary), analysis sample of steps 16-23, same definitions as step 7:
  H1_cross_given_H2_hit   P(primary crosses both H1 active regions | H2 hit)            (step 7: 34.25%)
  H1_given_H2             P(H1 hit | H2 hit)                                            (step 7: 37.08%)
  hit_share_from_not_cross  per plane: share of the plane's hits in events where the primary does not cross its active region
                          (step 7: MID3 55.7 / MID13 69.1 / MID5 27.1 / MID7 54.3%)
  for f from the amplitudes (step 17) and f = 1; K noise overlays.
"""
import csv
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from config import RESULTS, MIDS
from simdata import criterion, load_data, load_sim, sim_q, positions_mm, MAP, PE

from figure_options import figure_options

OUT, SUMMARY, FORMATS, LABELS = figure_options('24_paper_figures_b')
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(16240024)
plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'legend.fontsize': 7.5, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
                     'axes.titlesize': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'lines.linewidth': 1.4, 'pdf.fonttype': 42})
DATA, SIMF, SIM1, NOISEC = '#202020', '#c8501e', '#a0a0a0', '#b9c9d6'
summary = {}


def save(fig, name):
    for ext in FORMATS:
        fig.savefig(OUT / f'{name}.{ext}', dpi=300, bbox_inches='tight', pad_inches=0.02)
    plt.close(fig)


T, USE, SPE, F = criterion()
QS, pmt, R, noise_pool = load_data(USE)
TH = {(int(r['mid']), int(r['channel'])): r for r in csv.DictReader(open(RESULTS / '12_per_channel_threshold/channel_thresholds.csv'))}

# ---------------- threshold examples (G1) ----------------
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), sharey=True)
for j, (ax, (m, c, lab)) in enumerate(zip(axs, ((5, 21, 'fiber channel'), (5, 7, 'no-fiber channel')))):
    i = MIDS.index(m)
    q = QS[pmt, i, c] / PE[i]; nz = noise_pool[:, i, c] / PE[i]
    edges = np.arange(-2, 20, 0.2)
    ax.hist(nz, edges, weights=np.full(len(nz), len(q) / len(nz)), color=NOISEC, label='Noise windows (scaled)')
    ax.hist(q, edges, histtype='step', color=DATA, lw=1.1, label='Signal window')
    r = TH[(m, c)]
    ax.axvline(float(r['threshold_pe']), color='#c0392b', lw=1.4, label=f'Quantile threshold ({float(r["threshold_pe"]):.2f} p.e.)')
    ax.axvline(float(r['endpoint_threshold_pe']), color='#e08a2b', lw=1.2, ls='-.', label=f'Noise endpoint ({float(r["endpoint_threshold_pe"]):.2f} p.e.)')
    ax.axvline(float(r['old_threshold_pe']), color='#707070', lw=1.0, ls='--', label=f'Common μ + 6.65σ ({float(r["old_threshold_pe"]):.2f} p.e.)')
    ax.set_yscale('log'); ax.set_ylim(0.5, 2e4); ax.set_xlim(-2, 20)
    ax.set_xlabel('Q [p.e.]'); ax.set_title(f'({"ab"[j]}) {LABELS[m]} CH{c}, {lab}', loc='left')
    ax.legend(loc='upper right', fontsize=6.5)
axs[0].set_ylabel('Events / 0.2 p.e.')
fig.tight_layout(); save(fig, 'threshold_examples')

# ---------------- simulation, final convention ----------------
TRK = [f'mid{m}_primary_active_core_track_mm' for m in (1, 9, 15, 13)]
Pd, Gd, E = load_sim(TRK)
cross = np.stack([E[TRK[MAP['sim_plane'][i]]] > 0 for i in range(4)], 1)     # data-plane order
POS = positions_mm()
hd = (QS[pmt] > T[None]) & USE[None]
K = 6
sims = {}
for name, f in (('f1', np.ones(4)), ('f', F)):
    qs = [sim_q(Pd, Gd, SPE, R, noise_pool, f, rng) for _ in range(K)]
    sims[name] = [(q, (q > T[None]) & USE[None]) for q in qs]
cat = lambda name: (np.concatenate([q for q, _ in sims[name]]), np.concatenate([h for _, h in sims[name]]))

# ---------------- numbers ----------------
nums = {}
for name in ('f', 'f1'):
    a, b, share = [], [], {k: [] for k in ('MID3', 'MID13', 'MID5', 'MID7')}
    c1 = cross[:, 0] & cross[:, 1]
    for _, h in sims[name]:
        pl = h.any(2); h1 = pl[:, 0] & pl[:, 1]; h2 = pl[:, 2] & pl[:, 3]
        a.append(c1[h2].mean()); b.append((h1 & h2).sum() / h2.sum())
        for i, k in enumerate(share):
            share[k].append((pl[:, i] & ~cross[:, i]).sum() / pl[:, i].sum())
    n_h2 = np.mean([(h.any(2)[:, 2] & h.any(2)[:, 3]).sum() for _, h in sims[name]])
    se = lambda p, n: 100 * np.sqrt(p * (1 - p) / n)
    nums[name] = dict(f=[round(float(x), 3) for x in (F if name == 'f' else np.ones(4))],
                      H1_cross_given_H2_hit_pct=[round(100 * np.mean(a), 2), round(se(np.mean(a), n_h2), 2)],
                      H1_given_H2_pct=[round(100 * np.mean(b), 2), round(se(np.mean(b), n_h2), 2)],
                      hit_share_from_not_cross_pct={k: round(100 * np.mean(v), 2) for k, v in share.items()})
pd = hd.any(2); dh2 = pd[:, 2] & pd[:, 3]
summary['numbers'] = dict(sim_triggers=int(len(Pd)), overlays=K, criterion=f"step 12 per-channel quantile, p = {json.load(open(RESULTS / '12_per_channel_threshold/summary.json'))['p_per_channel_pct']:g}%",
                          sim=dict(f_from_amplitudes=nums['f'], f_equal_1=nums['f1']),
                          data_H1_given_H2_pct=round(100 * (pd[:, 0] & pd[:, 1] & dh2).sum() / dh2.sum(), 2),
                          step7_previous=dict(H1_cross_given_H2_hit=34.25, H1_given_H2=37.08,
                                              hit_share_from_not_cross=dict(MID3=55.74, MID13=69.09, MID5=27.06, MID7=54.31),
                                              note='5,500 events incl. GeomNav-warning tasks, mu + 6.65 sigma, f = 1'))

# ---------------- occupancy (G2) ----------------
_, hsf = cat('f')
fig, axs = plt.subplots(1, 4, figsize=(7.0, 2.1))
for i, (ax, m) in enumerate(zip(axs, MIDS)):
    ok = [c for c in np.argsort(POS[i]) if USE[i, c]]
    x = POS[i][ok]
    ax.plot(x, hd[:, i, ok].mean(0) * 100, 'o-', color=DATA, ms=2.2, lw=0.9, label='Data')
    ax.plot(x, hsf[:, i, ok].mean(0) * 100, '^-', color=SIMF, ms=2.2, lw=0.9, label='Simulation (f applied)')
    ax.set_title(LABELS[m]); ax.set_xlabel('Position [mm]'); ax.set_ylim(0, None)
axs[0].set_ylabel('Hit fraction per channel [%]')
fig.legend(*axs[0].get_legend_handles_labels(), loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=2)
fig.tight_layout(); save(fig, 'occupancy_data_sim')


# ---------------- amplitudes (G3) ----------------
def amps(q, h):
    pl = h.any(2)
    sel = np.stack([pl[:, 0] & pl[:, 1]] * 2 + [pl[:, 2] & pl[:, 3]] * 2, 1)
    cl = (q * h).sum(2)
    return [cl[sel[:, i], i] / PE[i] for i in range(4)]


da = amps(QS[pmt], hd); s1 = amps(*cat('f1')); sf = amps(*cat('f'))
fig, axs = plt.subplots(2, 2, figsize=(7.0, 4.4))
for i, (ax, m) in enumerate(zip(axs.flat, MIDS)):
    b = np.arange(0, 60 if i < 2 else 30, 2.3 if i < 2 else 1.3)   # non-integer width: no aliasing with integer p.e.
    ax.hist(s1[i], b, density=True, histtype='step', color=SIM1, lw=1.1, label='Simulation, f = 1')
    ax.hist(sf[i], b, density=True, histtype='stepfilled', color=SIMF, alpha=.35, label=f'Simulation, f = {F[i]:.3f}'.rstrip('0') if round(F[i] * 1000) % 10 else f'Simulation, f = {F[i]:.2f}')
    ax.hist(da[i], b, density=True, histtype='step', color=DATA, lw=1.3, label=f'Data ({len(da[i])} events)')
    ax.set_title(f'({"abcd"[i]}) {LABELS[m]}', loc='left'); ax.set_xlabel('Cluster charge [p.e.]'); ax.set_yticklabels([])
    ax.set_ylim(0, ax.get_ylim()[1] * 1.5); ax.legend(loc='upper right', fontsize=7)
fig.supylabel('Normalized counts [arb. units]', fontsize=9)
fig.tight_layout(); save(fig, 'amplitude_light_yield')


# ---------------- position difference D (G5) ----------------
def pairD(q, h):
    pl = h.any(2); out = []
    for a, b in ((0, 2), (1, 3)):
        s = pl[:, a] & pl[:, b]
        ca = (q[:, a] * h[:, a] * POS[a]).sum(1) / np.maximum((q[:, a] * h[:, a]).sum(1), 1e-9)
        cb = (q[:, b] * h[:, b] * POS[b]).sum(1) / np.maximum((q[:, b] * h[:, b]).sum(1), 1e-9)
        out.append((ca + cb)[s])
    return out


dD = pairD(QS[pmt], hd); sD = pairD(*cat('f'))
S18 = json.loads((RESULTS / '18_angle/summary.json').read_text())['pairs']
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=True)
for k, (ax, name, axis) in enumerate(zip(axs, ('MID3-MID5', 'MID13-MID7'), ('X', 'Y'))):
    b = np.linspace(10, 32, 34)
    ax.hist(sD[k], b, density=True, histtype='stepfilled', color=SIMF, alpha=.35, label='Simulation')
    ax.hist(dD[k], b, density=True, histtype='step', color=DATA, lw=1.3, label=f'Data ({len(dD[k])} events)')
    pair = f'{LABELS[MIDS[k]]}–{LABELS[MIDS[k+2]]}'
    if pair.startswith('MID'):
        pair += f' ({axis})'
    ax.set_title(f'({"ab"[k]}) {pair}: KS p = {S18[name]["ks"]["p_value"]:.2f}', loc='left')
    ax.set_xlabel('D [mm]'); ax.set_yticklabels([]); ax.legend(loc='upper left')
axs[0].set_ylabel('Normalized counts [arb. units]')
fig.tight_layout(); save(fig, 'slope_data_sim')

# ---------------- response vs dt (G6) ----------------
S19 = json.loads((RESULTS / '19_trigger_acceptance/summary.json').read_text())
N = np.array(S19['data']); edges = S19['bins']
lab = [f'{edges[b]:.0f} to {edges[b + 1]:.0f}' for b in range(len(edges) - 1)]
lab[0] = f'< {edges[1]:.0f}'; lab[-1] = f'> {edges[-2]:.0f}'
frac = N / N.sum(1, keepdims=True) * 100
cols = ('#a0a0a0', '#1f5fa8', '#c8501e', '#2e8b57'); names = ('No hit', 'X planes only', 'Y planes only', 'X and Y planes')
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), gridspec_kw=dict(width_ratios=[3.2, 1]))
bottom = np.zeros(len(lab))
for c in range(4):
    axs[0].bar(np.arange(len(lab)), frac[:, c], 0.8, bottom=bottom, color=cols[c], label=names[c]); bottom += frac[:, c]
for b in range(len(lab)):
    axs[0].text(b, 101, f'{int(N[b].sum())}', ha='center', va='bottom', fontsize=6.5)
axs[0].set_xticks(np.arange(len(lab))); axs[0].set_xticklabels(lab, rotation=45, ha='right')
axs[0].set_xlabel('PMT time difference CH1 − CH5 [samples]'); axs[0].set_ylabel('Fraction [%]'); axs[0].set_ylim(0, 110)
tot = [[S19['data_totals_pct'][k] for k in S19['categories']], [S19['sim_totals_pct_no_timing'][k] for k in S19['categories']]]
bottom = np.zeros(2)
for c in range(4):
    v = np.array([tot[0][c], tot[1][c]])
    axs[1].bar([0, 1], v, 0.6, bottom=bottom, color=cols[c])
    for j in range(2):
        if v[j] >= 6:
            axs[1].text(j, bottom[j] + v[j] / 2, f'{v[j]:.0f}', ha='center', va='center', fontsize=7, color='white', fontweight='bold')
    bottom += v
axs[1].set_xticks([0, 1]); axs[1].set_xticklabels(['Data', 'Simulation']); axs[1].set_ylim(0, 110)
axs[1].set_ylabel('Fraction [%]'); axs[1].set_title('All triggers', fontsize=8)
fig.tight_layout(rect=(0, 0, 1, 0.92))
fig.legend(*axs[0].get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(0.5, 1.0), ncol=4)
save(fig, 'response_vs_dt')

(OUT / SUMMARY).write_text(json.dumps(summary, indent=1) + '\n')
print(json.dumps(summary, indent=1))
